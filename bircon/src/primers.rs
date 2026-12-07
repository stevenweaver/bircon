//! Phase 1 — `primers`: BED-optional 5' cliff detection, dropout & Tn5-tagmentation guards,
//! dual 5'-intact vs 3'-pretrimmed BED library scheme matching, mate-overlap confirmation,
//! and soft-mask interval + bitvector emission.

use anyhow::{ Context, Result };
use serde::{ Deserialize, Serialize };
use std::collections::{ BTreeMap, HashMap };
use std::fs;
use std::path::Path;

use crate::pack::canonical_contig_alias;

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "SCREAMING_SNAKE_CASE")]
pub enum CliffCategory {
    OverlappedInternal,
    UnoverlappedInternal,
    SegmentTerminus,
    RejectDropoutOrEdge,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct DetectedCliff {
    pub contig: String,
    pub pos: u32, // 1-based
    pub strand: char,
    pub s_pos: u32,
    pub s_cluster: u32,
    pub mu_w: f64,
    pub z: f64,
    pub start_fraction: f64,
    pub d_in: f64,
    pub d_past: f64,
    pub d_through: f64,
    pub is_tn5_stagger_pair: bool,
    pub category: CliffCategory,
    pub mate_primer_ref_interior_alt: u64,
    pub mate_primer_alt_interior_ref: u64,
    pub mate_overlap_tested: u64,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct BedPrimerInterval {
    pub contig: String,
    pub start: u32, // 1-based inclusive
    pub end: u32,   // 1-based inclusive
    pub name: String,
    pub pool: String,
    pub strand: char,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct SchemeMatchScore {
    pub scheme_name: String,
    pub n_primers_total: usize,
    pub intact_5prime_hits: usize,
    pub intact_5prime_fraction: f64,
    pub pretrimmed_3prime_hits: usize,
    pub pretrimmed_3prime_fraction: f64,
    pub best_fraction: f64,
    pub inferred_primer_state: String, // "intact_untrimmed" or "pretrimmed_at_3prime"
}

/// Active soft-mask interval used by `call` and `consensus` to exclude primer-derived read bases
/// without trimming reads (preserving fragment mate geometry for Phase 3).
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct SoftMaskInterval {
    pub contig: String,
    pub start: u32, // 1-based inclusive
    pub end: u32,   // 1-based inclusive
    pub strand: char,
    /// Only mask reads that fail to span across the outer primer boundary when overlapped coverage exists!
    pub has_overlapping_through_coverage: bool,
    pub source: String,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct MateOverlapSummary {
    pub pairs_evaluated: u64,
    pub overlapping_q20_bases: u64,
    pub both_interior_mismatch_rate: f64,
    pub primer_ref_interior_alt: u64,
    pub primer_alt_interior_ref: u64,
    pub asymmetry_ratio: f64,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct PrimerReport {
    pub schema_version: String,
    pub library_structure_inferred: String, // "tiled_amplicon", "segment_end_amplicon", "shotgun_like", "low_coverage"
    pub primer_scheme_inferred: String,     // BED scheme name, "denovo", or "none"
    pub primer_state: String,               // "intact_untrimmed", "pretrimmed_at_3prime", "denovo", "none"
    pub mask_policy: String,                // "bed_adopted_intact", "bed_adopted_pretrimmed", "denovo_cliffs", "none"
    pub z_threshold: f64,
    pub min_start_fraction: f64,
    pub footprint_len_k: u32,
    pub scheme_scores: Vec<SchemeMatchScore>,
    pub mate_overlap: MateOverlapSummary,
    pub n_overlapped_internal_cliffs: usize,
    pub n_unoverlapped_dropout_cliffs: usize,
    pub n_segment_terminus_cliffs: usize,
    pub n_tn5_pairs_suppressed: usize,
    pub soft_mask_intervals: Vec<SoftMaskInterval>,
    /// Hex-encoded reference bitvector per contig (`bit (p-1)%8` of byte `(p-1)/8` == 1 iff position `p` is in an active mask interval)
    pub reference_mask_bitvectors_hex: BTreeMap<String, String>,
    pub cliffs: Vec<DetectedCliff>,
}

#[derive(Debug, Clone)]
pub struct PrimerDetectParams {
    pub window_nt: usize,        // default 200
    pub epsilon: f64,            // default 1.0
    pub z_threshold: f64,        // calibrated default 15.0
    pub min_start_fraction: f64, // calibrated default 0.10
    pub footprint_k: u32,        // default 28
    pub bed_match_min_frac: f64, // default 0.45
}

impl Default for PrimerDetectParams {
    fn default() -> Self {
        Self {
            window_nt: 200,
            epsilon: 1.0,
            z_threshold: 15.0,
            min_start_fraction: 0.10,
            footprint_k: 28,
            bed_match_min_frac: 0.45,
        }
    }
}

/// Compute Design A cliff statistic:
///   `Z(i) = (s(i) - mu_w(i)) / sqrt(mu_w(i) + eps)`
/// over `1..=len` (`s` is 0-indexed of length `len`, representing positions `1..=len`),
/// excluding `i` itself from `mu_w(i)`.
pub fn compute_cliff_z(s: &[u32], window_nt: usize, eps: f64) -> Vec<(f64, f64)> {
    let len = s.len();
    if len == 0 {
        return Vec::new();
    }
    let half = window_nt / 2;
    let mut pref = vec![0u64; len + 1];
    for i in 0..len {
        pref[i + 1] = pref[i] + (s[i] as u64);
    }
    let mut out = Vec::with_capacity(len);
    for i in 0..len {
        let a = i.saturating_sub(half);
        let b = (i + half).min(len - 1);
        let m = (b - a + 1).saturating_sub(1);
        let mu = if m > 0 {
            let win_sum = (pref[b + 1] - pref[a]) - (s[i] as u64);
            (win_sum as f64) / (m as f64)
        } else {
            0.0
        };
        let z = ((s[i] as f64) - mu) / (mu + eps).sqrt();
        out.push((mu, z));
    }
    out
}

fn mean_slice_u32(arr: &[u32], a0: usize, b0_incl: usize) -> f64 {
    if arr.is_empty() || a0 > b0_incl || b0_incl >= arr.len() {
        return 0.0;
    }
    let sum: u64 = arr[a0..=b0_incl].iter().map(|&x| x as u64).sum();
    (sum as f64) / ((b0_incl - a0 + 1) as f64)
}

/// Parse a standard 6-column primer BED file (`0-based half-open [start, end)` -> `1-based [start+1, end]`).
pub fn parse_primer_bed(
    text: &str,
    known_contigs: &BTreeMap<String, Vec<u8>>,
) -> Vec<BedPrimerInterval> {
    let mut out = Vec::new();
    for raw in text.lines() {
        let line = raw.trim();
        if line.is_empty() || line.starts_with('#') || line.starts_with("track") {
            continue;
        }
        let cols: Vec<&str> = line.split('\t').collect();
        if cols.len() < 6 {
            continue;
        }
        let Ok(s0) = cols[1].trim().parse::<u32>() else { continue };
        let Ok(e0) = cols[2].trim().parse::<u32>() else { continue };
        if e0 <= s0 {
            continue;
        }
        let strand = cols[5].trim().chars().next().unwrap_or('+');
        if strand != '+' && strand != '-' {
            continue;
        }
        let contig = canonical_contig_alias(cols[0], known_contigs);
        out.push(BedPrimerInterval {
            contig,
            start: s0 + 1,
            end: e0,
            name: cols[3].trim().to_string(),
            pool: cols[4].trim().to_string(),
            strand,
        });
    }
    out
}

pub fn load_bed_library(
    bed_dir: &Path,
    known_contigs: &BTreeMap<String, Vec<u8>>,
) -> Result<BTreeMap<String, Vec<BedPrimerInterval>>> {
    let mut lib = BTreeMap::new();
    if !bed_dir.exists() {
        return Ok(lib);
    }
    if bed_dir.is_file() {
        let stem = bed_dir
            .file_stem()
            .and_then(|s| s.to_str())
            .unwrap_or("custom")
            .trim_end_matches(".primer")
            .to_string();
        let txt = fs::read_to_string(bed_dir)?;
        let intervals = parse_primer_bed(&txt, known_contigs);
        if !intervals.is_empty() {
            lib.insert(stem, intervals);
        }
        return Ok(lib);
    }
    let mut entries: Vec<_> = fs::read_dir(bed_dir)
        .with_context(|| format!("reading BED dir {}", bed_dir.display()))?
        .filter_map(|e| e.ok())
        .collect();
    entries.sort_by_key(|e| e.file_name());
    for ent in entries {
        let p = ent.path();
        if p.extension().and_then(|s| s.to_str()) == Some("bed") {
            let stem = p
                .file_stem()
                .and_then(|s| s.to_str())
                .unwrap_or("scheme")
                .trim_end_matches(".primer")
                .to_string();
            let txt = fs::read_to_string(&p)?;
            let intervals = parse_primer_bed(&txt, known_contigs);
            if !intervals.is_empty() {
                lib.insert(stem, intervals);
            }
        }
    }
    Ok(lib)
}

/// Core table-level cliff & BED scheme inference engine (works on both native & WASM!).
pub fn detect_cliffs_and_scheme_from_arrays(
    contig_arrays: &[(String, Vec<u32>, Vec<u32>, Vec<u32>)], // (contig, s_fwd, s_rev, depth) 0-indexed [0..len)
    bed_library: &BTreeMap<String, Vec<BedPrimerInterval>>,
    params: &PrimerDetectParams,
) -> PrimerReport {
    let mut all_cliffs: Vec<DetectedCliff> = Vec::new();
    let mut tot_len = 0usize;
    let mut tot_cov5 = 0usize;
    let mut depth_by_contig: HashMap<String, &[u32]> = HashMap::new();

    for (cname, s_fwd, s_rev, depth) in contig_arrays {
        let len = depth.len();
        tot_len += len;
        tot_cov5 += depth.iter().filter(|&&d| d >= 5).count();
        depth_by_contig.insert(cname.clone(), depth.as_slice());

        let zf = compute_cliff_z(s_fwd, params.window_nt, params.epsilon);
        let zr = compute_cliff_z(s_rev, params.window_nt, params.epsilon);

        let mut contig_cliffs: Vec<DetectedCliff> = Vec::new();

        for (strand, s_arr, z_arr) in [('+', s_fwd.as_slice(), &zf), ('-', s_rev.as_slice(), &zr)] {
            for i in 0..len {
                let (mu_w, zi) = z_arr[i];
                // Keep Z >= 8.0 candidates for sensitive BED terminal matching; filter by params.z_threshold for de novo
                if zi < 8.0 {
                    continue;
                }
                let mut is_max = true;
                let j_lo = i.saturating_sub(3);
                let j_hi = (i + 3).min(len - 1);
                for j in j_lo..=j_hi {
                    if j == i {
                        continue;
                    }
                    if (j < i && z_arr[j].1 >= zi) || (j > i && z_arr[j].1 > zi) {
                        is_max = false;
                        break;
                    }
                }
                if !is_max {
                    continue;
                }
                let c_lo = i.saturating_sub(2);
                let c_hi = (i + 2).min(len - 1);
                let s_cluster: u32 = s_arr[c_lo..=c_hi].iter().sum();
                if s_cluster < 5 {
                    continue;
                }

                let pos1 = (i + 1) as u32;
                let (d_in, d_past, d_through) = if strand == '+' {
                    let din = mean_slice_u32(depth, i, (i + 29).min(len - 1));
                    let dpast = if i + 30 < len {
                        mean_slice_u32(depth, i + 30, (i + 59).min(len - 1))
                    } else {
                        din
                    };
                    let dthr = if i > 0 {
                        mean_slice_u32(depth, i.saturating_sub(30), i - 1)
                    } else {
                        0.0
                    };
                    (din, dpast, dthr)
                } else {
                    let din = mean_slice_u32(depth, i.saturating_sub(29), i);
                    let dpast = if i >= 30 {
                        mean_slice_u32(depth, i.saturating_sub(59), i - 30)
                    } else {
                        din
                    };
                    let dthr = if i + 1 < len {
                        mean_slice_u32(depth, i + 1, (i + 30).min(len - 1))
                    } else {
                        0.0
                    };
                    (din, dpast, dthr)
                };

                let cat = if d_in < 10.0 || d_past < 5.0 || d_past < 0.20 * d_in {
                    CliffCategory::RejectDropoutOrEdge
                } else if (strand == '+' && pos1 <= 5) || (strand == '-' && pos1 >= (len as u32).saturating_sub(4)) {
                    CliffCategory::SegmentTerminus
                } else if d_through < 10.0 || d_through < 0.05 * d_in {
                    CliffCategory::UnoverlappedInternal
                } else {
                    CliffCategory::OverlappedInternal
                };

                let start_fraction = (s_cluster as f64) / d_in.max(1.0);
                contig_cliffs.push(DetectedCliff {
                    contig: cname.clone(),
                    pos: pos1,
                    strand,
                    s_pos: s_arr[i],
                    s_cluster,
                    mu_w: (mu_w * 1000.0).round() / 1000.0,
                    z: (zi * 100.0).round() / 100.0,
                    start_fraction: (start_fraction * 10000.0).round() / 10000.0,
                    d_in: (d_in * 10.0).round() / 10.0,
                    d_past: (d_past * 10.0).round() / 10.0,
                    d_through: (d_through * 10.0).round() / 10.0,
                    is_tn5_stagger_pair: false,
                    category: cat,
                    mate_primer_ref_interior_alt: 0,
                    mate_primer_alt_interior_ref: 0,
                    mate_overlap_tested: 0,
                });
            }
        }

        // Mark symmetric Tn5 9-bp staggered cuts (`pos_- - pos_+ in 7..=9`)
        let fwd_positions: std::collections::HashSet<u32> = contig_cliffs
            .iter()
            .filter(|c| c.strand == '+' && c.category != CliffCategory::RejectDropoutOrEdge)
            .map(|c| c.pos)
            .collect();
        let rev_positions: std::collections::HashSet<u32> = contig_cliffs
            .iter()
            .filter(|c| c.strand == '-' && c.category != CliffCategory::RejectDropoutOrEdge)
            .map(|c| c.pos)
            .collect();

        for cl in &mut contig_cliffs {
            if cl.category == CliffCategory::SegmentTerminus {
                continue;
            }
            if cl.strand == '+' {
                if (7..=9).any(|d| rev_positions.contains(&(cl.pos + d))) {
                    cl.is_tn5_stagger_pair = true;
                }
            } else if (7..=9).any(|d| cl.pos > d && fwd_positions.contains(&(cl.pos - d))) {
                cl.is_tn5_stagger_pair = true;
            }
        }

        all_cliffs.extend(contig_cliffs);
    }

    // Score BED schemes against valid detected cliffs (within +-3 nt) for BOTH 5'-intact and 3'-pretrimmed states
    let valid_for_bed: Vec<&DetectedCliff> = all_cliffs
        .iter()
        .filter(|c| c.category != CliffCategory::RejectDropoutOrEdge)
        .collect();

    let mut scheme_scores = Vec::new();
    for (sname, bed_primers) in bed_library {
        let relevant: Vec<&BedPrimerInterval> = bed_primers
            .iter()
            .filter(|bp| depth_by_contig.contains_key(&bp.contig))
            .collect();
        if relevant.is_empty() {
            continue;
        }
        let n_tot = relevant.len();
        let mut hits_5p = 0usize;
        let mut hits_3p = 0usize;
        for bp in &relevant {
            let p5 = if bp.strand == '+' { bp.start } else { bp.end };
            let p3 = if bp.strand == '+' {
                bp.end + 1
            } else {
                bp.start.saturating_sub(1)
            };
            if valid_for_bed
                .iter()
                .any(|c| c.contig == bp.contig && c.strand == bp.strand && c.pos.abs_diff(p5) <= 3)
            {
                hits_5p += 1;
            }
            if p3 > 0
                && valid_for_bed
                    .iter()
                    .any(|c| c.contig == bp.contig && c.strand == bp.strand && c.pos.abs_diff(p3) <= 3)
            {
                hits_3p += 1;
            }
        }
        let f5 = (hits_5p as f64) / (n_tot as f64);
        let f3 = (hits_3p as f64) / (n_tot as f64);
        let (best_f, state) = if f5 >= f3 {
            (f5, "intact_untrimmed".to_string())
        } else {
            (f3, "pretrimmed_at_3prime".to_string())
        };
        scheme_scores.push(SchemeMatchScore {
            scheme_name: sname.clone(),
            n_primers_total: n_tot,
             intact_5prime_hits: hits_5p,
            intact_5prime_fraction: (f5 * 10000.0).round() / 10000.0,
            pretrimmed_3prime_hits: hits_3p,
            pretrimmed_3prime_fraction: (f3 * 10000.0).round() / 10000.0,
            best_fraction: (best_f * 10000.0).round() / 10000.0,
            inferred_primer_state: state,
        });
    }
    scheme_scores.sort_by(|a, b| {
        b.best_fraction
            .partial_cmp(&a.best_fraction)
            .unwrap_or(std::cmp::Ordering::Equal)
            .then_with(|| a.scheme_name.cmp(&b.scheme_name))
    });

    // Strong empirical cliffs passing calibrated (Z, start_fraction) and non-Tn5 filter
    let strong_cliffs: Vec<DetectedCliff> = all_cliffs
        .into_iter()
        .filter(|c| c.z >= params.z_threshold && c.start_fraction >= params.min_start_fraction)
        .collect();

    let n_tn5_suppressed = strong_cliffs.iter().filter(|c| c.is_tn5_stagger_pair).count();
    let non_tn5_strong: Vec<&DetectedCliff> = strong_cliffs
        .iter()
        .filter(|c| !c.is_tn5_stagger_pair)
        .collect();

    let n_ov = non_tn5_strong
        .iter()
        .filter(|c| c.category == CliffCategory::OverlappedInternal)
        .count();
    let n_un = non_tn5_strong
        .iter()
        .filter(|c| c.category == CliffCategory::UnoverlappedInternal)
        .count();
    let n_term = non_tn5_strong
        .iter()
        .filter(|c| c.category == CliffCategory::SegmentTerminus)
        .count();

    let cov_frac = (tot_cov5 as f64) / (tot_len.max(1) as f64);
    let best_bed = scheme_scores
        .first()
        .filter(|s| s.best_fraction >= params.bed_match_min_frac);

    let library_structure_inferred = if cov_frac < 0.50 && best_bed.is_none() {
        "low_coverage".to_string()
    } else if best_bed.is_some() || n_ov + n_un >= 4 {
        "tiled_amplicon".to_string()
    } else if n_term >= 2 {
        "segment_end_amplicon".to_string()
    } else {
        "shotgun_like".to_string()
    };

    let mut soft_mask_intervals = Vec::new();
    let (primer_scheme_inferred, primer_state, mask_policy) = if let Some(win) = best_bed {
        let bed_list = &bed_library[&win.scheme_name];
        let mut n_bed_active = 0usize;
        for bp in bed_list {
            let Some(&d_arr) = depth_by_contig.get(&bp.contig) else { continue };
            let clen = d_arr.len() as u32;
            let s = bp.start.clamp(1, clen);
            let e = bp.end.clamp(s, clen);
            // Only soft-mask intervals that have continuing through-coverage from an adjacent overlapping
            // amplicon (`s > 1` on '+' or `e < clen` on '-'). For whole-segment Influenza A RT-PCR
            // (`MBTuni12/13`), primers bind the 12/13-nt non-coding UTRs outside CDS-trimmed references
            // (`PP755589..PP755596`, `ATG...STOP`), so `s == 1` and `e == clen` are unoverlapped segment
            // termini where masking `[1..20]` would destroy start/stop codons!
            let is_terminus = (bp.strand == '+' && s == 1) || (bp.strand == '-' && e == clen);
            let d_through = if bp.strand == '+' {
                if s > 1 {
                    mean_slice_u32(d_arr, (s as usize - 1).saturating_sub(30), (s - 2) as usize)
                } else {
                    0.0
                }
            } else if e < clen {
                mean_slice_u32(d_arr, e as usize, ((e as usize) + 29).min(d_arr.len() - 1))
            } else {
                0.0
            };
            let active = !is_terminus && d_through >= 10.0;
            if active {
                n_bed_active += 1;
            }
            let src_prefix = if is_terminus {
                "bed_unoverlapped_terminus"
            } else {
                "bed"
            };
            soft_mask_intervals.push(SoftMaskInterval {
                contig: bp.contig.clone(),
                start: s,
                end: e,
                strand: bp.strand,
                has_overlapping_through_coverage: active,
                source: format!("{}:{}:{}", src_prefix, win.scheme_name, bp.name),
            });
        }
        // If all BED primers are unoverlapped segment termini (`n_bed_active == 0`, e.g. `flu_h5n1_universal`),
        // soft-mask any empirical internal rescue-tile cliffs (`n_ov > 0`) AND state the terminal policy explicitly!
        if n_bed_active == 0 {
            for c in &non_tn5_strong {
                if c.category != CliffCategory::OverlappedInternal {
                    continue;
                }
                let clen = depth_by_contig
                    .get(&c.contig)
                    .map(|d| d.len() as u32)
                    .unwrap_or(c.pos);
                let (s, e) = if c.strand == '+' {
                    (c.pos, (c.pos + params.footprint_k - 1).min(clen))
                } else {
                    (c.pos.saturating_sub(params.footprint_k - 1).max(1), c.pos)
                };
                soft_mask_intervals.push(SoftMaskInterval {
                    contig: c.contig.clone(),
                    start: s,
                    end: e,
                    strand: c.strand,
                    has_overlapping_through_coverage: true,
                    source: format!("denovo_cliff:{}:{}{}", c.contig, c.pos, c.strand),
                });
            }
            let pol = if n_ov > 0 {
                "segment_termini_unoverlapped_plus_denovo_internal_cliffs".to_string()
            } else {
                "segment_termini_unoverlapped_no_mask".to_string()
            };
            (win.scheme_name.clone(), win.inferred_primer_state.clone(), pol)
        } else {
            let pol = if win.inferred_primer_state == "intact_untrimmed" {
                "bed_adopted_intact".to_string()
            } else {
                "bed_adopted_pretrimmed".to_string()
            };
            (win.scheme_name.clone(), win.inferred_primer_state.clone(), pol)
        }
    } else if n_ov > 0 {
        for c in &non_tn5_strong {
            if c.category != CliffCategory::OverlappedInternal {
                continue;
            }
            let clen = depth_by_contig
                .get(&c.contig)
                .map(|d| d.len() as u32)
                .unwrap_or(c.pos);
            let (s, e) = if c.strand == '+' {
                (c.pos, (c.pos + params.footprint_k - 1).min(clen))
            } else {
                (c.pos.saturating_sub(params.footprint_k - 1).max(1), c.pos)
            };
            soft_mask_intervals.push(SoftMaskInterval {
                contig: c.contig.clone(),
                start: s,
                end: e,
                strand: c.strand,
                has_overlapping_through_coverage: true,
                source: format!("denovo_cliff:{}:{}{}", c.contig, c.pos, c.strand),
            });
        }
        (
            "denovo".to_string(),
            "denovo".to_string(),
            "denovo_cliffs".to_string(),
        )
    } else {
        ("none".to_string(), "none".to_string(), "none".to_string())
    };

    // Build packed hex bitvector per contig over active overlapped mask intervals
    let mut reference_mask_bitvectors_hex = BTreeMap::new();
    for (cname, _, _, depth) in contig_arrays {
        let n_bytes = (depth.len() + 7) / 8;
        let mut bits = vec![0u8; n_bytes];
        for iv in &soft_mask_intervals {
            if &iv.contig == cname && iv.has_overlapping_through_coverage {
                for p in iv.start..=iv.end {
                    let idx0 = (p - 1) as usize;
                    if idx0 < depth.len() {
                        bits[idx0 / 8] |= 1u8 << (idx0 % 8);
                    }
                }
            }
        }
        let mut hex = String::with_capacity(bits.len() * 2);
        for b in bits {
            use std::fmt::Write;
            let _ = write!(&mut hex, "{:02x}", b);
        }
        reference_mask_bitvectors_hex.insert(cname.clone(), hex);
    }

    PrimerReport {
        schema_version: "bircon-primers/1".to_string(),
        library_structure_inferred,
        primer_scheme_inferred,
        primer_state,
        mask_policy,
        z_threshold: params.z_threshold,
        min_start_fraction: params.min_start_fraction,
        footprint_len_k: params.footprint_k,
        scheme_scores,
        mate_overlap: MateOverlapSummary {
            pairs_evaluated: 0,
            overlapping_q20_bases: 0,
            both_interior_mismatch_rate: 0.0,
            primer_ref_interior_alt: 0,
            primer_alt_interior_ref: 0,
            asymmetry_ratio: 1.0,
        },
        n_overlapped_internal_cliffs: n_ov,
        n_unoverlapped_dropout_cliffs: n_un,
        n_segment_terminus_cliffs: n_term,
        n_tn5_pairs_suppressed: n_tn5_suppressed,
        soft_mask_intervals,
        reference_mask_bitvectors_hex,
        cliffs: strong_cliffs,
    }
}

#[cfg(not(target_arch = "wasm32"))]
pub fn analyze_bam_primers(
    bam_path: &Path,
    ref_seqs: &BTreeMap<String, Vec<u8>>,
    bed_dir: Option<&Path>,
    params: &PrimerDetectParams,
) -> Result<PrimerReport> {
    use crate::bam::{ stream_bam_primary_reads, BamRead };

    let contig_names: Vec<String> = ref_seqs.keys().cloned().collect();
    let n_c = contig_names.len();
    let mut s_fwd: Vec<Vec<u32>> = contig_names
        .iter()
        .map(|k| vec![0u32; ref_seqs[k].len()])
        .collect();
    let mut s_rev: Vec<Vec<u32>> = contig_names
        .iter()
        .map(|k| vec![0u32; ref_seqs[k].len()])
        .collect();
    let mut depth_diff: Vec<Vec<i64>> = contig_names
        .iter()
        .map(|k| vec![0i64; ref_seqs[k].len() + 2])
        .collect();

    let mut n_mapped_reads = 0u64;
    stream_bam_primary_reads(bam_path, &contig_names, ref_seqs, |r: BamRead| {
        n_mapped_reads += 1;
        let cidx = r.contig_idx;
        let len = s_fwd[cidx].len() as u32;
        if r.is_rev {
            s_rev[cidx][(r.right_pos - 1) as usize] += 1;
        } else {
            s_fwd[cidx][(r.left_pos - 1) as usize] += 1;
        }
        // Fast approximate contiguous span coverage for cliff profiling (bases exact check for M blocks)
        if !r.bases.is_empty() {
            let mut seg_s = r.bases[0].r_pos;
            let mut seg_e = seg_s;
            for b in r.bases.iter().skip(1) {
                if b.r_pos == seg_e + 1 {
                    seg_e = b.r_pos;
                } else {
                    depth_diff[cidx][(seg_s - 1) as usize] += 1;
                    depth_diff[cidx][(seg_e.min(len)) as usize] -= 1;
                    seg_s = b.r_pos;
                    seg_e = b.r_pos;
                }
            }
            depth_diff[cidx][(seg_s - 1) as usize] += 1;
            depth_diff[cidx][(seg_e.min(len)) as usize] -= 1;
        }
        Ok(())
    })?;
    if n_mapped_reads == 0 {
        anyhow::bail!(
            "Zero primary mapped reads in BAM {}; refusing to exit 0 on empty input",
            bam_path.display()
        );
    }

    let mut contig_arrays = Vec::with_capacity(n_c);
    for cidx in 0..n_c {
        let len = s_fwd[cidx].len();
        let mut depth = vec![0u32; len];
        let mut cur = 0i64;
        for i in 0..len {
            cur += depth_diff[cidx][i];
            depth[i] = cur.max(0) as u32;
        }
        contig_arrays.push((
            contig_names[cidx].clone(),
            std::mem::take(&mut s_fwd[cidx]),
            std::mem::take(&mut s_rev[cidx]),
            depth,
        ));
    }

    let bed_lib = if let Some(bd) = bed_dir {
        load_bed_library(bd, ref_seqs)?
    } else {
        BTreeMap::new()
    };

    let mut report = detect_cliffs_and_scheme_from_arrays(&contig_arrays, &bed_lib, params);

    // Second streaming pass for mate-overlap confirmation per cliff & run-wide
    let mut cliff_lookup_fwd: Vec<Vec<Option<usize>>> = contig_names
        .iter()
        .map(|k| vec![None; ref_seqs[k].len() + 1])
        .collect();
    let mut cliff_lookup_rev: Vec<Vec<Option<usize>>> = contig_names
        .iter()
        .map(|k| vec![None; ref_seqs[k].len() + 1])
        .collect();
    let name_to_idx: HashMap<&str, usize> = contig_names
        .iter()
        .enumerate()
        .map(|(i, s)| (s.as_str(), i))
        .collect();

    for (ci, cl) in report.cliffs.iter().enumerate() {
        if cl.category == CliffCategory::RejectDropoutOrEdge {
            continue;
        }
        let Some(&cidx) = name_to_idx.get(cl.contig.as_str()) else { continue };
        let clen = ref_seqs[&cl.contig].len() as u32;
        if cl.strand == '+' {
            let hi = (cl.pos + params.footprint_k - 1).min(clen);
            for p in cl.pos..=hi {
                cliff_lookup_fwd[cidx][p as usize] = Some(ci);
            }
        } else {
            let lo = cl.pos.saturating_sub(params.footprint_k - 1).max(1);
            for p in lo..=cl.pos {
                cliff_lookup_rev[cidx][p as usize] = Some(ci);
            }
        }
    }

    let ref_vec: Vec<&[u8]> = contig_names.iter().map(|k| ref_seqs[k].as_slice()).collect();
    let mut mate_cache: HashMap<(usize, String), BamRead> = HashMap::new();
    let mut pairs_eval = 0u64;
    let mut ov_bases = 0u64;
    let mut int_tot = 0u64;
    let mut int_dis = 0u64;
    let mut p_ref_i_alt = 0u64;
    let mut p_alt_i_ref = 0u64;
    let k_u32 = params.footprint_k;

    stream_bam_primary_reads(bam_path, &contig_names, ref_seqs, |r: BamRead| {
        if !r.can_pair_same_contig {
            return Ok(());
        }
        let key = (r.contig_idx, r.qname.clone());
        let Some(m1) = mate_cache.remove(&key) else {
            mate_cache.insert(key, r);
            return Ok(());
        };
        pairs_eval += 1;
        let cidx = r.contig_idx;
        let rseq = ref_vec[cidx];

        let mut i1 = 0usize;
        let mut i2 = 0usize;
        while i1 < m1.bases.len() && i2 < r.bases.len() {
            let b1 = m1.bases[i1];
            let b2 = r.bases[i2];
            if b1.r_pos < b2.r_pos {
                i1 += 1;
                continue;
            }
            if b2.r_pos < b1.r_pos {
                i2 += 1;
                continue;
            }
            i1 += 1;
            i2 += 1;
            if b1.qual < 20 || b2.qual < 20 {
                continue;
            }
            let rp = b1.r_pos;
            ov_bases += 1;
            let d5_1 = if m1.is_rev {
                m1.right_pos.saturating_sub(rp)
            } else {
                rp.saturating_sub(m1.left_pos)
            };
            let d5_2 = if r.is_rev {
                r.right_pos.saturating_sub(rp)
            } else {
                rp.saturating_sub(r.left_pos)
            };
            if d5_1 >= k_u32 && d5_2 >= k_u32 {
                int_tot += 1;
                if b1.base != b2.base {
                    int_dis += 1;
                }
            }

            let ci_m1 = if m1.is_rev {
                cliff_lookup_rev[cidx][rp as usize].filter(|&ci| m1.right_pos.abs_diff(report.cliffs[ci].pos) <= 2 && d5_1 < k_u32)
            } else {
                cliff_lookup_fwd[cidx][rp as usize].filter(|&ci| m1.left_pos.abs_diff(report.cliffs[ci].pos) <= 2 && d5_1 < k_u32)
            };
            let ci_m2 = if r.is_rev {
                cliff_lookup_rev[cidx][rp as usize].filter(|&ci| r.right_pos.abs_diff(report.cliffs[ci].pos) <= 2 && d5_2 < k_u32)
            } else {
                cliff_lookup_fwd[cidx][rp as usize].filter(|&ci| r.left_pos.abs_diff(report.cliffs[ci].pos) <= 2 && d5_2 < k_u32)
            };

            if (ci_m1.is_some() && ci_m2.is_none() && d5_2 >= k_u32)
                || (ci_m2.is_some() && ci_m1.is_none() && d5_1 >= k_u32)
            {
                let (pb, ib, ci) = if let Some(ci1) = ci_m1 {
                    (b1.base, b2.base, ci1)
                } else {
                    (b2.base, b1.base, ci_m2.unwrap())
                };
                report.cliffs[ci].mate_overlap_tested += 1;
                let ref_b = match rseq[(rp - 1) as usize] {
                    b'A' => 0,
                    b'C' => 1,
                    b'G' => 2,
                    b'T' => 3,
                    _ => 4,
                };
                if pb != ib && ref_b < 4 {
                    if pb == ref_b && ib != ref_b {
                        p_ref_i_alt += 1;
                        report.cliffs[ci].mate_primer_ref_interior_alt += 1;
                    } else if pb != ref_b && ib == ref_b {
                        p_alt_i_ref += 1;
                        report.cliffs[ci].mate_primer_alt_interior_ref += 1;
                    }
                }
            }
        }
        Ok(())
    })?;

    report.mate_overlap = MateOverlapSummary {
        pairs_evaluated: pairs_eval,
        overlapping_q20_bases: ov_bases,
        both_interior_mismatch_rate: ((int_dis as f64) / (int_tot.max(1) as f64) * 1e6).round() / 1e6,
        primer_ref_interior_alt: p_ref_i_alt,
        primer_alt_interior_ref: p_alt_i_ref,
        asymmetry_ratio: (((p_ref_i_alt as f64) / (p_alt_i_ref.max(1) as f64)) * 100.0).round() / 100.0,
    };

    Ok(report)
}

/// Fast per-contig soft-mask evaluator used by `call`, `consensus`, and `phasing`.
pub struct CompiledSoftMask {
    /// Per contig: `[0..=len]` list of `(fwd_outer_start, rev_outer_end)` boundaries requiring through-spanning reads
    fwd_start_bound: Vec<Vec<Option<u32>>>,
    rev_end_bound: Vec<Vec<Option<u32>>>,
}

impl CompiledSoftMask {
    pub fn from_report(
        report: Option<&PrimerReport>,
        contig_names: &[String],
        ref_seqs: &BTreeMap<String, Vec<u8>>,
    ) -> Self {
        let mut fwd_start_bound: Vec<Vec<Option<u32>>> = contig_names
            .iter()
            .map(|k| vec![None; ref_seqs[k].len() + 2])
            .collect();
        let mut rev_end_bound: Vec<Vec<Option<u32>>> = contig_names
            .iter()
            .map(|k| vec![None; ref_seqs[k].len() + 2])
            .collect();
        let name_to_idx: HashMap<&str, usize> = contig_names
            .iter()
            .enumerate()
            .map(|(i, s)| (s.as_str(), i))
            .collect();

        if let Some(rep) = report {
            for iv in &rep.soft_mask_intervals {
                if !iv.has_overlapping_through_coverage {
                    continue;
                }
                let Some(&cidx) = name_to_idx.get(iv.contig.as_str()) else { continue };
                let clen = ref_seqs[&iv.contig].len() as u32;
                let s = iv.start.clamp(1, clen);
                let e = iv.end.clamp(s, clen);
                if iv.strand == '+' {
                    for p in s..=e {
                        let slot = &mut fwd_start_bound[cidx][p as usize];
                        *slot = Some(slot.map_or(s, |old| old.min(s)));
                    }
                } else {
                    for p in s..=e {
                        let slot = &mut rev_end_bound[cidx][p as usize];
                        *slot = Some(slot.map_or(e, |old| old.max(e)));
                    }
                }
            }
        }
        Self {
            fwd_start_bound,
            rev_end_bound,
        }
    }

    /// Returns `true` if base `r_pos` on a read spanning `[left_pos, right_pos]` is primer-contaminated
    /// and therefore soft-masked (ineligible for allele counting while preserving alignment!).
    #[inline]
    pub fn is_masked(&self, contig_idx: usize, r_pos: u32, left_pos: u32, right_pos: u32) -> bool {
        if let Some(fs) = self.fwd_start_bound[contig_idx][r_pos as usize] {
            if left_pos >= fs.saturating_sub(3) {
                return true;
            }
        }
        if let Some(re) = self.rev_end_bound[contig_idx][r_pos as usize] {
            if right_pos <= re + 3 {
                return true;
            }
        }
        false
    }

    #[inline]
    pub fn is_in_any_footprint(&self, contig_idx: usize, r_pos: u32) -> bool {
        self.fwd_start_bound[contig_idx][r_pos as usize].is_some()
            || self.rev_end_bound[contig_idx][r_pos as usize].is_some()
    }
}
