//! Phase 2 — `consensus`: Soft-mask-respecting, mixture-aware consensus assembler (`replaces ivar_consensus`).
//!
//! Emits:
//! 1. Biological consensus FASTA with Step-16-compatible headers (`>Consensus_<contig>_threshold_<t>_quality_<q>`).
//! 2. Structured `ConsensusReport` JSON (`bircon-consensus/2`) recording every IUPAC ambiguity base,
//!    applied indels, sub-consensus deletions, low-depth contigs, sites rescued from untrimmed primer
//!    AF drag, and the workflow-gating `is_sample_mixture` flag.

use anyhow::{ bail, Result };
use serde::{ Deserialize, Serialize };
use std::collections::{ BTreeSet, HashMap };
use std::path::Path;

use crate::bam::{ stream_bam_primary_reads, BamRead, IndelKind };
use crate::call::{ merge_read_pair_observations, MergedFragment };
use crate::pack::{ iupac_from_mask, LoadedPack };
use crate::primers::{ CompiledSoftMask, PrimerReport };

fn default_min_mapq() -> u8 {
    20
}

#[derive(Debug, Clone)]
pub struct ConsensusParams {
    pub min_qual: u8,                // default 20
    pub min_mapq: u8,                // default 20
    pub min_freq: f64,               // default 0.75
    pub min_ambig_allele_freq: f64,  // default 0.10
    pub min_indel_freq: f64,         // default 0.80
    pub min_depth: u32,              // default 5
    pub no_consensus_indels: bool,   // default false
    pub mixture_min_sites: usize,    // default 6 coding intermediate-AF SNVs
    pub mixture_min_regions: usize,  // default 2 distinct landmarks/segments
}

impl Default for ConsensusParams {
    fn default() -> Self {
        Self {
            min_qual: 20,
            min_mapq: 20,
            min_freq: 0.75,
            min_ambig_allele_freq: 0.10,
            min_indel_freq: 0.80,
            min_depth: 5,
            no_consensus_indels: false,
            mixture_min_sites: 6,
            mixture_min_regions: 2,
        }
    }
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct AmbiguityRecord {
    pub contig: String,
    pub pos: u32,
    pub ref_base: char,
    pub called_iupac: char,
    pub raw_unmasked_call: char,
    pub depth: u32,
    pub counts_acgt: [u32; 4],
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct AppliedConsensusIndel {
    pub contig: String,
    pub anchor_pos: u32,
    pub indel_type: String, // "INS" or "DEL"
    pub sequence_or_len: String,
    pub support_reads: u32,
    pub spanning_depth: u32,
    pub freq: f64,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct SubConsensusDeletionRecord {
    pub contig: String,
    pub pos: u32,
    pub ref_base: char,
    pub called_base: char,
    pub del_depth: u32,
    pub depth: u32,
    pub del_freq: f64,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct PrimerRescueRecord {
    pub contig: String,
    pub pos: u32,
    pub ref_base: char,
    pub raw_call_without_mask: char,
    pub clean_call_with_mask: char,
    pub raw_alt_freq: f64,
    pub clean_alt_freq: f64,
    pub raw_depth: u32,
    pub clean_depth: u32,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct ContigConsensusSummary {
    pub contig: String,
    pub ref_length: usize,
    pub expected_assembled_length: usize,
    pub assembled_length: usize,
    pub length_invariant_verified: bool,
    pub non_n_bases: usize,
    pub n_bases: usize,
    pub iupac_ambig_bases: usize,
    pub coverage_ge_min_depth: f64,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct ConsensusReport {
    pub schema_version: String,
    pub profile_pack: String,
    pub pack_version: String,
    pub snapshot_date: String,
    pub primer_scheme_inferred: String,
    pub mask_policy: String,
    pub min_qual: u8,
    #[serde(default = "default_min_mapq")]
    pub min_mapq: u8,
    pub min_freq: f64,
    pub min_indel_freq: f64,
    pub min_depth: u32,
    #[serde(default)]
    pub no_consensus_indels: bool,
    /// Workflow gate: when `true`, downstream mosaic callers (`eggman` / `rhiztype`) MUST withhold chimeric mosaic calls!
    pub is_sample_mixture: bool,
    pub mixture_gate_reason: String,
    pub n_intermediate_af_coding_sites: usize,
    pub n_landmarks_with_intermediate_af: usize,
    pub n_primer_drag_rescued_sites: usize,
    pub n_contigs_expected: usize,
    pub contigs_missing: Vec<String>,
    #[serde(default)]
    pub contigs_insufficient_depth: Vec<String>,
    pub contigs: Vec<ContigConsensusSummary>,
    pub ambiguities: Vec<AmbiguityRecord>,
    pub indels_applied: Vec<AppliedConsensusIndel>,
    #[serde(default)]
    pub sub_consensus_deletions: Vec<SubConsensusDeletionRecord>,
    pub primer_rescues: Vec<PrimerRescueRecord>,
}

/// Call a single reference position from `[A, C, G, T]` counts + canonical `total_dp` (`ACGT + spanning_DEL`)
/// at `min_depth` and `min_freq` (`0.75`).
pub fn call_base_from_counts(
    counts: [u32; 4],
    total_dp: u32,
    min_depth: u32,
    min_freq: f64,
    min_ambig_allele_freq: f64,
) -> char {
    let acgt_sum: u32 = counts.iter().sum();
    let dp: u32 = total_dp.max(acgt_sum);
    if dp < min_depth
        || acgt_sum < min_depth
        || dp == 0
        || (acgt_sum as u64) * 2 < (dp as u64)
    {
        return 'N';
    }
    let mut order: [(usize, u32); 4] = [
        (0, counts[0]),
        (1, counts[1]),
        (2, counts[2]),
        (3, counts[3]),
    ];
    order.sort_by(|a, b| b.1.cmp(&a.1).then_with(|| a.0.cmp(&b.0)));

    let top_f = (order[0].1 as f64) / (dp as f64);
    if top_f >= min_freq {
        return b"ACGT"[order[0].0] as char;
    }
    let second_f = (order[1].1 as f64) / (dp as f64);
    // Low-depth sequencing-noise guard: if top allele >= 0.50 and no runner-up allele reaches min_ambig_allele_freq (10%), call plurality
    if top_f >= 0.50 && second_f < min_ambig_allele_freq {
        return b"ACGT"[order[0].0] as char;
    }

    // Include every allele exceeding `min_ambig_allele_freq` (default 10%), so 3+ allele mixtures
    // (e.g. `[40, 38, 11, 11]` or `[740, 131, 129, 0]`) never drop a genuine >=10% allele!
    let mut bitmask = 0u8;
    for &(b_idx, cnt) in &order {
        if cnt == 0 {
            break;
        }
        let f = (cnt as f64) / (dp as f64);
        if bitmask == 0 || f >= min_ambig_allele_freq {
            bitmask |= 1u8 << b_idx;
        }
    }
    iupac_from_mask(bitmask)
}

pub fn build_consensus_from_bam(
    bam_path: &Path,
    pack: &LoadedPack,
    primer_report: Option<&PrimerReport>,
    params: &ConsensusParams,
) -> Result<(String, ConsensusReport)> {
    // NaN-safe bounds check: min_indel_freq must be finite and in (0.0, 1.0]
    if !(params.min_indel_freq > 0.0 && params.min_indel_freq <= 1.0) {
        bail!(
            "Invalid min_indel_freq={}: expected finite value in (0.0, 1.0]",
            params.min_indel_freq
        );
    }

    let contig_names: Vec<String> = pack.ref_seqs.keys().cloned().collect();
    let n_c = contig_names.len();
    let mask = CompiledSoftMask::from_report(primer_report, &contig_names, &pack.ref_seqs);

    let mut counts_u: Vec<Vec<[u32; 4]>> = contig_names
        .iter()
        .map(|k| vec![[0u32; 4]; pack.ref_seqs[k].len()])
        .collect();
    let mut counts_r: Vec<Vec<[u32; 4]>> = contig_names
        .iter()
        .map(|k| vec![[0u32; 4]; pack.ref_seqs[k].len()])
        .collect();
    let mut del_cov_u: Vec<Vec<u32>> = contig_names
        .iter()
        .map(|k| vec![0u32; pack.ref_seqs[k].len()])
        .collect();
    let mut del_cov_r: Vec<Vec<u32>> = contig_names
        .iter()
        .map(|k| vec![0u32; pack.ref_seqs[k].len()])
        .collect();
    let mut contig_mapped_reads = vec![0u64; n_c];
    let mut indels_u: HashMap<(usize, u32, IndelKind), u32> = HashMap::new();
    let mut mate_cache: HashMap<(usize, String), BamRead> = HashMap::new();

    let mut process_frag = |frag: MergedFragment| {
        let cidx = frag.contig_idx;
        let clen = counts_u[cidx].len() as u32;
        for b in &frag.raw_q_bases {
            counts_r[cidx][(b.r_pos - 1) as usize][b.base as usize] += 1;
        }
        for b in &frag.unmasked_q_bases {
            counts_u[cidx][(b.r_pos - 1) as usize][b.base as usize] += 1;
        }
        for ind in &frag.raw_indels {
            if let IndelKind::Deletion(dlen) = ind.kind {
                let s1 = ind.anchor_pos + 1;
                let e1 = (ind.anchor_pos + dlen).min(clen);
                for p in s1..=e1 {
                    del_cov_r[cidx][(p - 1) as usize] += 1;
                }
            }
        }
        for ind in frag.unmasked_indels {
            if let IndelKind::Deletion(dlen) = ind.kind {
                let s1 = ind.anchor_pos + 1;
                let e1 = (ind.anchor_pos + dlen).min(clen);
                for p in s1..=e1 {
                    del_cov_u[cidx][(p - 1) as usize] += 1;
                }
            }
            *indels_u
                .entry((cidx, ind.anchor_pos, ind.kind))
                .or_insert(0) += 1;
        }
    };

    let stream_stats = stream_bam_primary_reads(
        bam_path,
        &contig_names,
        &pack.ref_seqs,
        params.min_mapq,
        |r: BamRead| {
            contig_mapped_reads[r.contig_idx] += 1;
            if r.can_pair_same_contig {
                let key = (r.contig_idx, r.qname.clone());
                if let Some(m1) = mate_cache.remove(&key) {
                    process_frag(merge_read_pair_observations(
                        &m1,
                        Some(&r),
                        &mask,
                        params.min_qual,
                    ));
                } else {
                    mate_cache.insert(key, r);
                }
            } else {
                process_frag(merge_read_pair_observations(&r, None, &mask, params.min_qual));
            }
            Ok(())
        },
    )?;
    for (_k, orphan) in mate_cache {
        process_frag(merge_read_pair_observations(
            &orphan,
            None,
            &mask,
            params.min_qual,
        ));
    }

    if stream_stats.primary_mapped_passing_mapq == 0 {
        if stream_stats.primary_mapped_total > 0 {
            bail!(
                "Zero primary mapped reads passed min_mapq={} (filtered all {} primary mapped reads) in {}",
                params.min_mapq,
                stream_stats.primary_mapped_total,
                bam_path.display()
            );
        }
        bail!(
            "Zero primary mapped reads in BAM {}; refusing to exit 0 on empty input",
            bam_path.display()
        );
    }

    let mut fasta_out = String::new();
    let mut contig_summaries = Vec::new();
    let mut ambiguities = Vec::new();
    let mut indels_applied = Vec::new();
    let mut sub_consensus_deletions = Vec::new();
    let mut primer_rescues = Vec::new();
    let mut n_inter_sites = 0usize;
    let mut landmarks_hit: BTreeSet<String> = BTreeSet::new();

    let mut contigs_missing = Vec::new();
    let mut contigs_insufficient_depth = Vec::new();

    for cidx in 0..n_c {
        // Skip unrepresented segments in split-reference BAMs (`bamtools_split_ref` keeps 8-SQ header),
        // while explicitly recording missing contigs in `ConsensusReport.contigs_missing`!
        if contig_mapped_reads[cidx] == 0 {
            contigs_missing.push(contig_names[cidx].clone());
            continue;
        }
        let cname = &contig_names[cidx];
        let rseq = &pack.ref_seqs[cname];
        let rlen = rseq.len();

        // Index consensus-passing deletions (`freq >= min_indel_freq`, canonical `DP >= min_depth`)
        // and insertions anchored at `p` unless `no_consensus_indels` is active.
        let mut deleted_mask = vec![false; rlen];
        let mut insertions_after: HashMap<u32, Vec<u8>> = HashMap::new();
        let mut total_deleted_bases = 0usize;
        let mut total_inserted_bases = 0usize;

        if !params.no_consensus_indels {
            // Collect & sort candidate indels on this contig deterministically by `(pos, Reverse(cnt), kind)`
            let mut contig_indels: Vec<(u32, IndelKind, u32)> = indels_u
                .iter()
                .filter(|&(&(ic, _, _), _)| ic == cidx)
                .map(|(&(_, pos, ref kind), &cnt)| (pos, kind.clone(), cnt))
                .collect();
            contig_indels.sort_by(|a, b| {
                a.0.cmp(&b.0)
                    .then_with(|| b.2.cmp(&a.2))
                    .then_with(|| a.1.cmp(&b.1))
            });

            for (anchor, kind, cnt) in contig_indels {
                if anchor == 0 || (anchor as usize) > rlen {
                    continue;
                }
                let dp_idx = match kind {
                    IndelKind::Deletion(_) => (anchor as usize).min(rlen - 1),
                    IndelKind::Insertion(_) => (anchor - 1) as usize,
                };
                let sp = (counts_u[cidx][dp_idx].iter().sum::<u32>() + del_cov_u[cidx][dp_idx])
                    .max(cnt);
                if sp < params.min_depth {
                    continue;
                }
                let freq = (cnt as f64) / (sp as f64);
                if freq < params.min_indel_freq {
                    continue;
                }
                match kind {
                    IndelKind::Deletion(dlen) => {
                        let s1 = anchor + 1;
                        let e1 = (anchor + dlen).min(rlen as u32);
                        if s1 <= e1 && !(s1..=e1).any(|p| deleted_mask[(p - 1) as usize]) {
                            for p in s1..=e1 {
                                deleted_mask[(p - 1) as usize] = true;
                                total_deleted_bases += 1;
                            }
                            indels_applied.push(AppliedConsensusIndel {
                                contig: cname.clone(),
                                anchor_pos: anchor,
                                indel_type: "DEL".to_string(),
                                sequence_or_len: dlen.to_string(),
                                support_reads: cnt,
                                spanning_depth: sp,
                                freq: (freq * 1e6).round() / 1e6,
                            });
                        }
                    }
                    IndelKind::Insertion(seq) => {
                        // Do not anchor an insertion onto a deleted anchor base (AXOMEME defect audit)
                        if !deleted_mask[(anchor - 1) as usize]
                            && !insertions_after.contains_key(&anchor)
                        {
                            let s_str = String::from_utf8_lossy(&seq).into_owned();
                            total_inserted_bases += seq.len();
                            insertions_after.insert(anchor, seq);
                            indels_applied.push(AppliedConsensusIndel {
                                contig: cname.clone(),
                                anchor_pos: anchor,
                                indel_type: "INS".to_string(),
                                sequence_or_len: s_str,
                                support_reads: cnt,
                                spanning_depth: sp,
                                freq: (freq * 1e6).round() / 1e6,
                            });
                        }
                    }
                }
            }
        }

        let mut seq_chars: Vec<u8> = Vec::with_capacity(rlen + 64);
        let mut non_n = 0usize;
        let mut n_cnt = 0usize;
        let mut iupac_cnt = 0usize;
        let mut cov_sites = 0usize;

        for (i, &ref_byte) in rseq.iter().enumerate() {
            let pos1 = (i + 1) as u32;
            let cu = counts_u[cidx][i];
            let cr = counts_r[cidx][i];
            let base_dp_u: u32 = cu.iter().sum();
            let del_u: u32 = del_cov_u[cidx][i];
            let dp_u: u32 = base_dp_u + del_u;
            let dp_r: u32 = cr.iter().sum::<u32>() + del_cov_r[cidx][i];

            if dp_u >= params.min_depth {
                cov_sites += 1;
            }

            if !deleted_mask[i] {
                // Canonical depth check: if total canonical DP < min_depth, non-deleted base depth < min_depth,
                // or `acgt_sum * 2 < dp` (majority deletion not excised from consensus), emit 'N' (1 character!).
                let clean_ch = call_base_from_counts(
                    cu,
                    dp_u,
                    params.min_depth,
                    params.min_freq,
                    params.min_ambig_allele_freq,
                );
                let raw_ch = call_base_from_counts(
                    cr,
                    dp_r,
                    params.min_depth,
                    params.min_freq,
                    params.min_ambig_allele_freq,
                );

                let rb = ref_byte as char;
                if dp_u >= params.min_depth
                    && del_u > 0
                    && (del_u as f64) / (dp_u as f64) >= 0.25
                {
                    let del_f = (del_u as f64) / (dp_u as f64);
                    sub_consensus_deletions.push(SubConsensusDeletionRecord {
                        contig: cname.clone(),
                        pos: pos1,
                        ref_base: rb,
                        called_base: clean_ch,
                        del_depth: del_u,
                        depth: dp_u,
                        del_freq: (del_f * 1e6).round() / 1e6,
                    });
                }

                if mask.is_in_any_footprint(cidx, pos1)
                    && dp_u >= params.min_depth
                    && clean_ch != raw_ch
                    && clean_ch != 'N'
                {
                    let ref_idx = match ref_byte {
                        b'A' => 0usize,
                        b'C' => 1,
                        b'G' => 2,
                        b'T' => 3,
                        _ => 0,
                    };
                    let raw_alt_f =
                        (dp_r.saturating_sub(cr[ref_idx]) as f64) / (dp_r.max(1) as f64);
                    let cln_alt_f =
                        (dp_u.saturating_sub(cu[ref_idx]) as f64) / (dp_u.max(1) as f64);
                    primer_rescues.push(PrimerRescueRecord {
                        contig: cname.clone(),
                        pos: pos1,
                        ref_base: rb,
                        raw_call_without_mask: raw_ch,
                        clean_call_with_mask: clean_ch,
                        raw_alt_freq: (raw_alt_f * 1e4).round() / 1e4,
                        clean_alt_freq: (cln_alt_f * 1e4).round() / 1e4,
                        raw_depth: dp_r,
                        clean_depth: dp_u,
                    });
                }

                if clean_ch == 'N' {
                    n_cnt += 1;
                } else {
                    non_n += 1;
                    if !matches!(clean_ch, 'A' | 'C' | 'G' | 'T') {
                        iupac_cnt += 1;
                        ambiguities.push(AmbiguityRecord {
                            contig: cname.clone(),
                            pos: pos1,
                            ref_base: rb,
                            called_iupac: clean_ch,
                            raw_unmasked_call: raw_ch,
                            depth: dp_u,
                            counts_acgt: cu,
                        });
                    }
                }
                seq_chars.push(clean_ch as u8);

                // Evaluate intermediate-AF mixture evidence at clean coding positions (`dp_u >= 20`, second or minor allele in `[0.10, 0.50]` or alt in `[0.10, 0.65]`)
                let in_coding = if pack.manifest.is_segmented {
                    true
                } else {
                    pos1 >= pack.manifest.coding_start && pos1 <= pack.manifest.coding_end
                };
                if in_coding && dp_u >= 20 {
                    let mut sorted_c = cu;
                    sorted_c.sort_unstable_by(|a, b| b.cmp(a));
                    let second_af = (sorted_c[1] as f64) / (dp_u as f64);
                    if second_af >= 0.10 && sorted_c[1] >= 4 {
                        n_inter_sites += 1;
                        if pack.manifest.is_segmented {
                            landmarks_hit.insert(cname.clone());
                        } else {
                            for lm in &pack.manifest.landmarks {
                                if pos1 >= lm.start && pos1 <= lm.end {
                                    landmarks_hit.insert(lm.short_name.clone());
                                    break;
                                }
                            }
                        }
                    }
                }
            }

            if let Some(ins_seq) = insertions_after.get(&pos1) {
                non_n += ins_seq.len();
                seq_chars.extend_from_slice(ins_seq);
            }
        }

        let expected_assembled_len = rlen - total_deleted_bases + total_inserted_bases;
        assert_eq!(
            seq_chars.len(),
            expected_assembled_len,
            "Reference-anchored consensus length invariant violated on {}",
            cname
        );

        // Only emit FASTA record if at least one non-N base was assembled; track low-depth contigs explicitly.
        if non_n > 0 {
            fasta_out.push_str(&format!(
                ">Consensus_{}_threshold_{}_quality_{}\n",
                cname, params.min_freq, params.min_qual
            ));
            for chunk in seq_chars.chunks(80) {
                fasta_out.push_str(std::str::from_utf8(chunk).unwrap_or(""));
                fasta_out.push('\n');
            }
        } else {
            contigs_insufficient_depth.push(cname.clone());
        }

        contig_summaries.push(ContigConsensusSummary {
            contig: cname.clone(),
            ref_length: rlen,
            expected_assembled_length: expected_assembled_len,
            assembled_length: seq_chars.len(),
            length_invariant_verified: seq_chars.len() == expected_assembled_len,
            non_n_bases: non_n,
            n_bases: n_cnt,
            iupac_ambig_bases: iupac_cnt,
            coverage_ge_min_depth: ((cov_sites as f64) / (rlen.max(1) as f64) * 1e4).round() / 1e4,
        });
    }

    // Never exit 0 with an empty or header-only consensus FASTA (IVAR_DEFECTS [B4])!
    if fasta_out.is_empty() {
        bail!(
            "Zero non-N consensus bases assembled across all contigs in {}; refusing to exit 0 with empty FASTA",
            bam_path.display()
        );
    }

    let min_reg = if n_c == 1 && pack.manifest.landmarks.len() <= 1 {
        1
    } else {
        params.mixture_min_regions
    };
    let is_sample_mixture =
        n_inter_sites >= params.mixture_min_sites && landmarks_hit.len() >= min_reg;
    let mixture_gate_reason = if is_sample_mixture {
        format!(
            "GATE_BLOCK_MOSAIC: {} unmasked DP>=20 polymorphic sites (minor AF>=0.10) across {} landmarks/segments ({})",
            n_inter_sites,
            landmarks_hit.len(),
            landmarks_hit.iter().cloned().collect::<Vec<_>>().join(",")
        )
    } else {
        format!(
            "PASS_CLONAL_OR_TRACE: {} polymorphic sites across {} landmarks/segments (below gate {}/{})",
            n_inter_sites,
            landmarks_hit.len(),
            params.mixture_min_sites,
            min_reg
        )
    };

    let report = ConsensusReport {
        schema_version: "bircon-consensus/2".to_string(),
        profile_pack: pack.pack_name.clone(),
        pack_version: pack.manifest.pack_version.clone(),
        snapshot_date: pack.manifest.snapshot_date.clone(),
        primer_scheme_inferred: primer_report
            .map(|r| r.primer_scheme_inferred.clone())
            .unwrap_or_else(|| "none".to_string()),
        mask_policy: primer_report
            .map(|r| r.mask_policy.clone())
            .unwrap_or_else(|| "none".to_string()),
        min_qual: params.min_qual,
        min_mapq: params.min_mapq,
        min_freq: params.min_freq,
        min_indel_freq: params.min_indel_freq,
        min_depth: params.min_depth,
        no_consensus_indels: params.no_consensus_indels,
        is_sample_mixture,
        mixture_gate_reason,
        n_intermediate_af_coding_sites: n_inter_sites,
        n_landmarks_with_intermediate_af: landmarks_hit.len(),
        n_primer_drag_rescued_sites: primer_rescues.len(),
        n_contigs_expected: n_c,
        contigs_missing,
        contigs_insufficient_depth,
        contigs: contig_summaries,
        ambiguities,
        indels_applied,
        sub_consensus_deletions,
        primer_rescues,
    };

    Ok((fasta_out, report))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::pack::{ CodonHit, CodingProduct, EggmanManifest };
    use flate2::write::GzEncoder;
    use flate2::Compression;
    use std::collections::BTreeMap;
    use std::io::Write;
    use std::path::PathBuf;

    struct SynthRead<'a> {
        qname: &'a str,
        ref_id: i32,
        pos0: i32,
        mapq: u8,
        flag: u16,
        cigar: &'a [(u32, u32)], // (len, op: 0=M, 1=I, 2=D)
        seq: &'a [u8],
        qual: u8,
    }

    fn encode_bam_bytes(refs: &[(&str, u32)], reads: &[SynthRead<'_>]) -> Vec<u8> {
        let mut raw = Vec::new();
        raw.extend_from_slice(b"BAM\x01");
        let sam_hdr = b"@HD\tVN:1.6\tSO:coordinate\n";
        raw.extend_from_slice(&(sam_hdr.len() as i32).to_le_bytes());
        raw.extend_from_slice(sam_hdr);
        raw.extend_from_slice(&(refs.len() as i32).to_le_bytes());
        for &(rname, rlen) in refs {
            let l_name = (rname.len() + 1) as i32;
            raw.extend_from_slice(&l_name.to_le_bytes());
            raw.extend_from_slice(rname.as_bytes());
            raw.push(0);
            raw.extend_from_slice(&(rlen as i32).to_le_bytes());
        }
        for rd in reads {
            let l_read_name = (rd.qname.len() + 1) as u8;
            let l_seq = rd.seq.len();
            let packed_seq_len = l_seq.div_ceil(2);
            let mut rec = Vec::new();
            rec.extend_from_slice(&rd.ref_id.to_le_bytes());
            rec.extend_from_slice(&rd.pos0.to_le_bytes());
            rec.push(l_read_name);
            rec.push(rd.mapq);
            rec.extend_from_slice(&4680u16.to_le_bytes());
            rec.extend_from_slice(&(rd.cigar.len() as u16).to_le_bytes());
            rec.extend_from_slice(&rd.flag.to_le_bytes());
            rec.extend_from_slice(&(l_seq as i32).to_le_bytes());
            rec.extend_from_slice(&(-1i32).to_le_bytes());
            rec.extend_from_slice(&(-1i32).to_le_bytes());
            rec.extend_from_slice(&0i32.to_le_bytes());
            rec.extend_from_slice(rd.qname.as_bytes());
            rec.push(0);
            for &(clen, cop) in rd.cigar {
                let word = (clen << 4) | (cop & 0x0f);
                rec.extend_from_slice(&word.to_le_bytes());
            }
            let mut packed = vec![0u8; packed_seq_len];
            for (idx, &b) in rd.seq.iter().enumerate() {
                let nib = match b.to_ascii_uppercase() {
                    b'A' => 1u8,
                    b'C' => 2,
                    b'G' => 4,
                    b'T' => 8,
                    _ => 15,
                };
                if idx.is_multiple_of(2) {
                    packed[idx / 2] |= nib << 4;
                } else {
                    packed[idx / 2] |= nib;
                }
            }
            rec.extend_from_slice(&packed);
            rec.extend(std::iter::repeat_n(rd.qual, l_seq));

            raw.extend_from_slice(&(rec.len() as i32).to_le_bytes());
            raw.extend_from_slice(&rec);
        }

        let mut gz = GzEncoder::new(Vec::new(), Compression::default());
        gz.write_all(&raw).unwrap();
        gz.finish().unwrap()
    }

    fn write_temp_bam(tag: &str, bytes: &[u8]) -> PathBuf {
        let p = std::env::temp_dir().join(format!(
            "bircon_cons_test_{}_{}.bam",
            std::process::id(),
            tag
        ));
        std::fs::write(&p, bytes).unwrap();
        p
    }

    fn build_synth_pack(contigs: &[(&str, &[u8])], is_segmented: bool) -> LoadedPack {
        let total_len: u32 = contigs.iter().map(|(_, s)| s.len() as u32).sum();
        let mut cur = 1u32;
        let mut lms = Vec::new();
        let mut ref_seqs = BTreeMap::new();
        let mut products = Vec::new();
        let mut pos_to_codons: HashMap<(String, u32), Vec<CodonHit>> = HashMap::new();

        for (p_idx, &(cname, seq)) in contigs.iter().enumerate() {
            let slen = seq.len() as u32;
            lms.push(serde_json::json!({
                "short_name": cname,
                "start": cur,
                "end": cur + slen - 1,
            }));
            cur += slen;
            ref_seqs.insert(cname.to_string(), seq.to_vec());
            let coords: Vec<u32> = (1..=slen).collect();
            let codons: Vec<[u32; 3]> = coords.as_chunks::<3>().0.to_vec();
            for (c_idx, trip) in codons.iter().enumerate() {
                for (off, &gp) in trip.iter().enumerate() {
                    pos_to_codons
                        .entry((cname.to_string(), gp))
                        .or_default()
                        .push(CodonHit {
                            product_idx: p_idx,
                            codon_1based: (c_idx + 1) as u32,
                            offset_in_codon: off as u8,
                        });
                }
            }
            products.push(CodingProduct {
                name: cname.to_string(),
                contig: cname.to_string(),
                is_primary_orf: true,
                codons,
            });
        }

        let manifest: EggmanManifest = serde_json::from_value(serde_json::json!({
            "pathogen_name": "synthetic_test",
            "reference_name": contigs[0].0,
            "pack_version": "0.2.0",
            "snapshot_date": "2026-12-01",
            "ref_full_len": total_len,
            "coding_start": 1,
            "coding_end": total_len,
            "is_segmented": is_segmented,
            "forbid_intra_segment_recomb": is_segmented,
            "landmarks": lms,
        }))
        .unwrap();

        LoadedPack {
            pack_name: "synth_pack".to_string(),
            manifest,
            ref_seqs,
            products,
            pos_to_codons,
        }
    }

    #[test]
    fn test_ivar_defect_regressions_a1_a2_a3() {
        let params = ConsensusParams::default();
        assert!((params.min_freq - 0.75).abs() < 1e-9);
        assert_eq!(params.min_mapq, 20);
        assert!(!params.no_consensus_indels);

        // [A1] 51/49 two-lineage mixture MUST emit IUPAC 'R' (A|G), never silently collapse to 'A'
        let c_51_49 = call_base_from_counts(
            [51, 0, 49, 0],
            100,
            params.min_depth,
            params.min_freq,
            params.min_ambig_allele_freq,
        );
        assert_eq!(c_51_49, 'R');

        // 3+ allele mixtures MUST include all alleles >= min_ambig_allele_freq (10%) without integer-tie drops
        let c_four = call_base_from_counts(
            [40, 38, 11, 11],
            100,
            params.min_depth,
            params.min_freq,
            params.min_ambig_allele_freq,
        );
        assert_eq!(c_four, 'N');
        let c_three = call_base_from_counts(
            [740, 131, 129, 0],
            1000,
            params.min_depth,
            params.min_freq,
            params.min_ambig_allele_freq,
        );
        assert_eq!(c_three, 'V');

        // [A2] Quality-passing depth < min_depth (5) MUST emit 'N', even if 2 reads agree 100%
        let c_low_qdp = call_base_from_counts(
            [2, 0, 0, 0],
            2,
            params.min_depth,
            params.min_freq,
            params.min_ambig_allele_freq,
        );
        assert_eq!(c_low_qdp, 'N');

        // [A3] Zero quality-passing bases at a deletion-token position MUST emit 'N' (1 char), never empty
        let c_zero = call_base_from_counts(
            [0, 0, 0, 0],
            10,
            params.min_depth,
            params.min_freq,
            params.min_ambig_allele_freq,
        );
        assert_eq!(c_zero, 'N');
    }

    #[test]
    fn test_no_consensus_indels_and_majority_del_emits_n() {
        let params = ConsensusParams::default();

        // H7b: When deletion is >= 50% (strictly `acgt_sum * 2 < dp`, e.g. 15 intact 'A' + 85 DEL = 100 DP),
        // `call_base_from_counts` MUST emit 'N', NOT the 15% minority 'A'!
        assert_eq!(
            call_base_from_counts(
                [15, 0, 0, 0],
                100,
                params.min_depth,
                params.min_freq,
                params.min_ambig_allele_freq
            ),
            'N'
        );
        assert_eq!(
            call_base_from_counts(
                [40, 0, 0, 0],
                100,
                params.min_depth,
                params.min_freq,
                params.min_ambig_allele_freq
            ),
            'N'
        );

        // End-to-end BAM test: 30-nt reference with an 85% 6-nt deletion spanning positions 11..=16 (anchor 10)
        let ref_seq = b"ACGTACGTACGGGGGGACGTACGTACGTAC";
        let pack = build_synth_pack(&[("PA", ref_seq)], false);
        let del_seq = b"ACGTACGTACACGTACGTACGTAC"; // 24 nt (10M6D14M)

        let names: Vec<String> = (0..100).map(|i| format!("r{}", i)).collect();
        let mut reads = Vec::new();
        for (idx, qn) in names.iter().enumerate() {
            if idx < 85 {
                // 85 / 100 = 85% carrying 6-nt deletion at 11..=16
                reads.push(SynthRead {
                    qname: qn,
                    ref_id: 0,
                    pos0: 0,
                    mapq: 60,
                    flag: 0,
                    cigar: &[(10, 0), (6, 2), (14, 0)],
                    seq: del_seq,
                    qual: 35,
                });
            } else {
                // 15 / 100 = 15% intact reference (`acgt_sum = 15 >= min_depth = 5`, yet `15 * 2 < 100`)
                reads.push(SynthRead {
                    qname: qn,
                    ref_id: 0,
                    pos0: 0,
                    mapq: 60,
                    flag: 0,
                    cigar: &[(30, 0)],
                    seq: ref_seq,
                    qual: 35,
                });
            }
        }

        let bam_bytes = encode_bam_bytes(&[("PA", 30)], &reads);
        let bam_path = write_temp_bam("no_indels_dvg", &bam_bytes);

        // 1. Default (`no_consensus_indels = false`): 85% >= 80%, deletion is applied (24-nt output)
        let (fasta_del, rep_del) =
            build_consensus_from_bam(&bam_path, &pack, None, &params).unwrap();
        assert_eq!(rep_del.schema_version, "bircon-consensus/2");
        assert_eq!(rep_del.indels_applied.len(), 1);
        assert_eq!(rep_del.contigs[0].assembled_length, 24);
        assert!(rep_del.sub_consensus_deletions.is_empty());
        assert!(fasta_del.contains("ACGTACGTACACGTACGTACGTAC"));

        // 2. `--no-consensus-indels`: deletion is NOT applied; length stays 30 nt and 11..=16 emit 'NNNNNN' (NOT 'GGGGGG'!)
        let mut no_indel_params = params.clone();
        no_indel_params.no_consensus_indels = true;
        let (fasta_keep, rep_keep) =
            build_consensus_from_bam(&bam_path, &pack, None, &no_indel_params).unwrap();
        let _ = std::fs::remove_file(&bam_path);

        assert!(rep_keep.no_consensus_indels);
        assert!(rep_keep.indels_applied.is_empty());
        assert_eq!(rep_keep.contigs[0].assembled_length, 30);
        assert!(fasta_keep.contains("ACGTACGTACNNNNNNACGTACGTACGTAC"));
        assert_eq!(rep_keep.sub_consensus_deletions.len(), 6);
        for (k, rec) in rep_keep.sub_consensus_deletions.iter().enumerate() {
            assert_eq!(rec.pos, 11 + (k as u32));
            assert_eq!(rec.called_base, 'N');
            assert_eq!(rec.del_depth, 85);
            assert_eq!(rec.depth, 100);
            assert!((rec.del_freq - 0.85).abs() < 1e-6);
        }
    }

    #[test]
    fn test_deterministic_equal_count_indel_tiebreak() {
        let ref_seq = b"ACGTACGTACGGGGGGACGTACGTACGTAC";
        let pack = build_synth_pack(&[("SEG1", ref_seq)], false);
        let del3_seq = b"ACGTACGTACGGGACGTACGTACGTAC"; // 10M3D17M (27 nt)
        let del6_seq = b"ACGTACGTACACGTACGTACGTAC"; // 10M6D14M (24 nt)

        let names: Vec<String> = (0..20).map(|i| format!("tie_{}", i)).collect();
        let mut reads = Vec::new();
        for (i, qn) in names.iter().enumerate() {
            if i < 10 {
                reads.push(SynthRead {
                    qname: qn,
                    ref_id: 0,
                    pos0: 0,
                    mapq: 60,
                    flag: 0,
                    cigar: &[(10, 0), (3, 2), (17, 0)],
                    seq: del3_seq,
                    qual: 35,
                });
            } else {
                reads.push(SynthRead {
                    qname: qn,
                    ref_id: 0,
                    pos0: 0,
                    mapq: 60,
                    flag: 0,
                    cigar: &[(10, 0), (6, 2), (14, 0)],
                    seq: del6_seq,
                    qual: 35,
                });
            }
        }

        let bam_bytes = encode_bam_bytes(&[("SEG1", 30)], &reads);
        let bam_path = write_temp_bam("tiebreak", &bam_bytes);

        let params = ConsensusParams {
            min_indel_freq: 0.45,
            ..ConsensusParams::default()
        };

        // Run repeatedly across fresh HashMap seeds to confirm deterministic `(pos, Reverse(cnt), kind)` ordering
        for _ in 0..8 {
            let (_fa, rep) = build_consensus_from_bam(&bam_path, &pack, None, &params).unwrap();
            assert_eq!(rep.indels_applied.len(), 1);
            // Deletion(3) < Deletion(6) in `IndelKind::Ord`, so `3` always wins equal-count tie at anchor 10
            assert_eq!(rep.indels_applied[0].sequence_or_len, "3");
        }
        let _ = std::fs::remove_file(&bam_path);
    }

    #[test]
    fn test_low_depth_contig_tracked() {
        let s1 = b"ACGTACGTACGTACGTACGTACGT";
        let s2 = b"TTTTCCCCGGGGAAAATTTTCCCC";
        let s3 = b"GGGGCCCCAAAATTTTGGGGCCCC";
        let pack = build_synth_pack(&[("HA", s1), ("NA", s2), ("PB2", s3)], true);

        let names: Vec<String> = (0..12).map(|i| format!("seg_r{}", i)).collect();
        let mut reads = Vec::new();
        // HA: 10 reads (>= min_depth 5)
        for qn in names.iter().take(10) {
            reads.push(SynthRead {
                qname: qn,
                ref_id: 0,
                pos0: 0,
                mapq: 60,
                flag: 0,
                cigar: &[(24, 0)],
                seq: s1,
                qual: 35,
            });
        }
        // NA: 2 reads (< min_depth 5 -> all 'N', tracked in `contigs_insufficient_depth`)
        for qn in names.iter().skip(10) {
            reads.push(SynthRead {
                qname: qn,
                ref_id: 1,
                pos0: 0,
                mapq: 60,
                flag: 0,
                cigar: &[(24, 0)],
                seq: s2,
                qual: 35,
            });
        }
        // PB2: 0 reads -> tracked in `contigs_missing`

        let bam_bytes = encode_bam_bytes(&[("HA", 24), ("NA", 24), ("PB2", 24)], &reads);
        let bam_path = write_temp_bam("low_dp_seg", &bam_bytes);

        let params = ConsensusParams::default();
        let (fasta, rep) = build_consensus_from_bam(&bam_path, &pack, None, &params).unwrap();
        assert!(fasta.contains(">Consensus_HA_"));
        assert!(!fasta.contains(">Consensus_NA_"));
        assert!(!fasta.contains(">Consensus_PB2_"));
        assert_eq!(rep.contigs_insufficient_depth, vec!["NA".to_string()]);
        assert_eq!(rep.contigs_missing, vec!["PB2".to_string()]);

        // Verify NaN and out-of-range `min_indel_freq` rejection
        for bad_freq in [f64::NAN, 0.0, -0.1, 1.01, f64::INFINITY] {
            let bad_p = ConsensusParams {
                min_indel_freq: bad_freq,
                ..ConsensusParams::default()
            };
            assert!(build_consensus_from_bam(&bam_path, &pack, None, &bad_p).is_err());
        }

        // Verify descriptive `min_mapq` zero-read error when `min_mapq` filters all mapped reads
        let high_mapq_p = ConsensusParams {
            min_mapq: 70,
            ..ConsensusParams::default()
        };
        let err_msg = build_consensus_from_bam(&bam_path, &pack, None, &high_mapq_p)
            .unwrap_err()
            .to_string();
        assert!(err_msg.contains("min_mapq=70"));
        assert!(err_msg.contains("12"));

        let _ = std::fs::remove_file(&bam_path);
    }
}
