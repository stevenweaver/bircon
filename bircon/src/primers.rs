//! Phase 1 — `primers`: BED-optional 5' cliff detection, dropout & Tn5-tagmentation guards,
//! embedded + external dual 5'-intact vs 3'-pretrimmed BED library scheme matching, mate-overlap
//! confirmation, and soft-mask interval + bitvector emission.

use anyhow::{ Context, Result };
use serde::{ Deserialize, Serialize };
use std::collections::{ BTreeMap, HashMap };
use std::fs;
use std::path::Path;

use crate::pack::canonical_contig_alias;

fn default_min_mapq() -> u8 {
    20
}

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

/// Soft-mask interval inspected by `call`, `consensus`, and `demix` to exclude primer-derived read bases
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
    pub mask_policy: String, // "bed_adopted_intact", "bed_adopted_intact_no_overlap", "bed_adopted_pretrimmed", "segment_termini_unoverlapped_no_mask", "segment_termini_unoverlapped_plus_denovo_internal_cliffs", "denovo_cliffs", "none"
    #[serde(default = "default_min_mapq")]
    pub min_mapq: u8,
    #[serde(default)]
    pub pretrimmed_suspected: bool,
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
    pub min_mapq: u8,            // default 20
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
            min_mapq: 20,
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
    for (i, &val) in s.iter().enumerate() {
        pref[i + 1] = pref[i] + (val as u64);
    }
    let mut out = Vec::with_capacity(len);
    for (i, &si) in s.iter().enumerate() {
        let a = i.saturating_sub(half);
        let b = (i + half).min(len - 1);
        let m = (b - a + 1).saturating_sub(1);
        let mu = if m > 0 {
            let win_sum = (pref[b + 1] - pref[a]) - (si as u64);
            (win_sum as f64) / (m as f64)
        } else {
            0.0
        };
        let z = ((si as f64) - mu) / (mu + eps).sqrt();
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

/// Built-in primer BED library compiled directly into the binary for zero-config CLI and WASM runs.
pub fn default_bed_library(
    known_contigs: &BTreeMap<String, Vec<u8>>,
) -> BTreeMap<String, Vec<BedPrimerInterval>> {
    const EMBEDDED_SCHEMES: &[(&str, &str)] = &[
        ("artic_v3", include_str!("../schemes/artic_v3.bed")),
        ("artic_v4.1", include_str!("../schemes/artic_v4.1.bed")),
        ("artic_v5.3.2", include_str!("../schemes/artic_v5.3.2.bed")),
        (
            "flu_h5n1_universal",
            include_str!("../schemes/flu_h5n1_universal.bed"),
        ),
    ];
    let mut lib = BTreeMap::new();
    for &(name, txt) in EMBEDDED_SCHEMES {
        let intervals = parse_primer_bed(txt, known_contigs);
        if !intervals.is_empty() {
            lib.insert(name.to_string(), intervals);
        }
    }
    lib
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

/// `(contig, s_fwd, s_rev, depth)` 0-indexed `[0..len)` table tuple for cliff & scheme detection.
pub type ContigStartDepthArray = (String, Vec<u32>, Vec<u32>, Vec<u32>);

/// Core table-level cliff & BED scheme inference engine (works on both native & WASM!).
pub fn detect_cliffs_and_scheme_from_arrays(
    contig_arrays: &[ContigStartDepthArray],
    bed_library: &BTreeMap<String, Vec<BedPrimerInterval>>,
    params: &PrimerDetectParams,
) -> PrimerReport {
    let mut all_cliffs: Vec<DetectedCliff> = Vec::new();
    let mut tot_len = 0usize;
    let mut tot_cov5 = 0usize;
    let mut depth_by_contig: HashMap<String, &[u32]> = HashMap::new();

    for (cname, s_fwd, s_rev, depth) in contig_arrays {
        let len = depth.len();
        if len == 0 || s_fwd.len() != len || s_rev.len() != len {
            continue;
        }
        tot_len += len;
        tot_cov5 += depth.iter().filter(|&&d| d >= 5).count();
        depth_by_contig.insert(cname.clone(), depth.as_slice());

        let zf = compute_cliff_z(s_fwd, params.window_nt, params.epsilon);
        let zr = compute_cliff_z(s_rev, params.window_nt, params.epsilon);

        let mut contig_cliffs: Vec<DetectedCliff> = Vec::new();

        for (strand, s_arr, z_arr) in [('+', s_fwd.as_slice(), &zf), ('-', s_rev.as_slice(), &zr)] {
            for (i, &(mu_w, zi)) in z_arr.iter().enumerate() {
                // Keep Z >= 8.0 candidates for sensitive BED terminal matching; filter by params.z_threshold for de novo
                if zi < 8.0 {
                    continue;
                }
                let mut is_max = true;
                let j_lo = i.saturating_sub(3);
                let j_hi = (i + 3).min(len - 1);
                for (j, &(_, zj)) in z_arr.iter().enumerate().take(j_hi + 1).skip(j_lo) {
                    if j == i {
                        continue;
                    }
                    if (j < i && zj >= zi) || (j > i && zj > zi) {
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
                } else if (strand == '+' && pos1 <= 5)
                    || (strand == '-' && pos1 >= (len as u32).saturating_sub(4))
                {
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
                cl.is_tn5_stagger_pair = (7..=9).any(|d| rev_positions.contains(&(cl.pos + d)));
            } else {
                cl.is_tn5_stagger_pair =
                    (7..=9).any(|d| cl.pos > d && fwd_positions.contains(&(cl.pos - d)));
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
            .filter(|bp| depth_by_contig.get(&bp.contig).is_some_and(|d| !d.is_empty()))
            .collect();
        if relevant.is_empty() {
            continue;
        }
        // `flu_h5n1_universal` coordinates are strictly CDS-trimmed (`PP755589..PP755596`, `ATG..STOP`);
        // disqualify it whenever any matched segment length differs from its `-` primer `bp.end` (e.g. UTR-inclusive reference).
        if sname == "flu_h5n1_universal"
            && relevant.iter().any(|bp| {
                bp.strand == '-'
                    && depth_by_contig
                        .get(&bp.contig)
                        .is_some_and(|d| (d.len() as u32) != bp.end)
            })
        {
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
                && valid_for_bed.iter().any(|c| {
                    c.contig == bp.contig && c.strand == bp.strand && c.pos.abs_diff(p3) <= 3
                })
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

    let all_bed_termini = best_bed.is_some_and(|win| {
        let mut saw_any = false;
        for bp in &bed_library[&win.scheme_name] {
            let Some(&d_arr) = depth_by_contig.get(&bp.contig) else {
                continue;
            };
            if d_arr.is_empty() {
                continue;
            }
            saw_any = true;
            let clen = d_arr.len() as u32;
            let s = bp.start.clamp(1, clen);
            let e = bp.end.clamp(s, clen);
            let is_terminus = (bp.strand == '+' && s == 1) || (bp.strand == '-' && e == clen);
            if !is_terminus {
                return false;
            }
        }
        saw_any
    });

    // Check `all_bed_termini` BEFORE `best_bed.is_some()` so whole-segment RT-PCR (`flu_h5n1_universal`,
    // even with >= 4 internal rescue-tile cliffs) is classified as `"segment_end_amplicon"` (`H6`).
    let library_structure_inferred = if cov_frac < 0.50 && best_bed.is_none() {
        "low_coverage".to_string()
    } else if all_bed_termini {
        "segment_end_amplicon".to_string()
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
        let is_pretrimmed = win.inferred_primer_state == "pretrimmed_at_3prime";
        let mut n_bed_active = 0usize;
        for bp in bed_list {
            let Some(&d_arr) = depth_by_contig.get(&bp.contig) else { continue };
            if d_arr.is_empty() {
                continue;
            }
            let clen = d_arr.len() as u32;
            let s = bp.start.clamp(1, clen);
            let e = bp.end.clamp(s, clen);
            // Only soft-mask intervals when primers are intact AND continuing through-coverage exists
            // from an adjacent overlapping amplicon (`s > 1` on '+' or `e < clen` on '-').
            // Pre-trimmed BAMs (`pretrimmed_at_3prime`) already have primer sequences removed prior to alignment
            // and therefore emit 0 active soft-mask intervals!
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
            let active = !is_pretrimmed && !is_terminus && d_through >= 10.0;
            if active {
                n_bed_active += 1;
            }
            let src_prefix = if is_pretrimmed {
                "bed_pretrimmed"
            } else if is_terminus {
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
        if is_pretrimmed {
            (
                win.scheme_name.clone(),
                win.inferred_primer_state.clone(),
                "bed_adopted_pretrimmed".to_string(),
            )
        } else if all_bed_termini {
            // Whole-segment primers (`flu_h5n1_universal`) are all unoverlapped segment termini (`n_bed_active == 0`);
            // soft-mask any empirical internal rescue-tile cliffs (`n_ov > 0`) and state the terminal policy explicitly.
            for c in &non_tn5_strong {
                if c.category != CliffCategory::OverlappedInternal {
                    continue;
                }
                let Some(&d_arr) = depth_by_contig.get(&c.contig) else {
                    continue;
                };
                if d_arr.is_empty() {
                    continue;
                }
                let clen = d_arr.len() as u32;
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
        } else if n_bed_active == 0 {
            (
                win.scheme_name.clone(),
                win.inferred_primer_state.clone(),
                "bed_adopted_intact_no_overlap".to_string(),
            )
        } else {
            (
                win.scheme_name.clone(),
                win.inferred_primer_state.clone(),
                "bed_adopted_intact".to_string(),
            )
        }
    } else if n_ov > 0 {
        for c in &non_tn5_strong {
            if c.category != CliffCategory::OverlappedInternal {
                continue;
            }
            let Some(&d_arr) = depth_by_contig.get(&c.contig) else {
                continue;
            };
            if d_arr.is_empty() {
                continue;
            }
            let clen = d_arr.len() as u32;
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
        let n_bytes = depth.len().div_ceil(8);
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

    let pretrimmed_suspected = primer_state == "pretrimmed_at_3prime";

    PrimerReport {
        schema_version: "bircon-primers/1".to_string(),
        library_structure_inferred,
        primer_scheme_inferred,
        primer_state,
        mask_policy,
        min_mapq: params.min_mapq,
        pretrimmed_suspected,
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

    let stream_stats =
        stream_bam_primary_reads(bam_path, &contig_names, ref_seqs, params.min_mapq, |r: BamRead| {
            let cidx = r.contig_idx;
            let len = s_fwd[cidx].len() as u32;
            if len == 0 {
                return Ok(());
            }
            if r.is_rev {
                let idx = (r.right_pos.clamp(1, len) - 1) as usize;
                s_rev[cidx][idx] += 1;
            } else {
                let idx = (r.left_pos.clamp(1, len) - 1) as usize;
                s_fwd[cidx][idx] += 1;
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
    if stream_stats.primary_mapped_passing_mapq == 0 {
        if stream_stats.primary_mapped_total > 0 {
            anyhow::bail!(
                "Zero primary mapped reads passing min_mapq={} in BAM {} ({} primary mapped reads were filtered out by MAPQ)",
                params.min_mapq,
                bam_path.display(),
                stream_stats.primary_mapped_total
            );
        }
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
        for (i, slot) in depth.iter_mut().enumerate() {
            cur += depth_diff[cidx][i];
            *slot = cur.max(0) as u32;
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
        default_bed_library(ref_seqs)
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
        if clen == 0 {
            continue;
        }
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

    stream_bam_primary_reads(bam_path, &contig_names, ref_seqs, params.min_mapq, |r: BamRead| {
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
            if (rp as usize) > rseq.len() || rp == 0 {
                continue;
            }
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
                cliff_lookup_rev[cidx][rp as usize]
                    .filter(|&ci| m1.right_pos.abs_diff(report.cliffs[ci].pos) <= 2 && d5_1 < k_u32)
            } else {
                cliff_lookup_fwd[cidx][rp as usize]
                    .filter(|&ci| m1.left_pos.abs_diff(report.cliffs[ci].pos) <= 2 && d5_1 < k_u32)
            };
            let ci_m2 = if r.is_rev {
                cliff_lookup_rev[cidx][rp as usize]
                    .filter(|&ci| r.right_pos.abs_diff(report.cliffs[ci].pos) <= 2 && d5_2 < k_u32)
            } else {
                cliff_lookup_fwd[cidx][rp as usize]
                    .filter(|&ci| r.left_pos.abs_diff(report.cliffs[ci].pos) <= 2 && d5_2 < k_u32)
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
        both_interior_mismatch_rate: ((int_dis as f64) / (int_tot.max(1) as f64) * 1e6).round()
            / 1e6,
        primer_ref_interior_alt: p_ref_i_alt,
        primer_alt_interior_ref: p_alt_i_ref,
        asymmetry_ratio: (((p_ref_i_alt as f64) / (p_alt_i_ref.max(1) as f64)) * 100.0).round()
            / 100.0,
    };

    // Compute `pretrimmed_suspected` AFTER `report.mate_overlap` is populated.
    let tot_primer_interior_disc =
        report.mate_overlap.primer_ref_interior_alt + report.mate_overlap.primer_alt_interior_ref;
    report.pretrimmed_suspected = report.primer_state == "pretrimmed_at_3prime"
        || (report.primer_scheme_inferred == "denovo"
            && report.n_overlapped_internal_cliffs >= 4
            && tot_primer_interior_disc >= 4
            && report.mate_overlap.asymmetry_ratio < 1.5);

    Ok(report)
}

/// Fast per-contig soft-mask evaluator used by `call`, `consensus`, and `demix`.
pub struct CompiledSoftMask {
    contig_lens: Vec<u32>,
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
        let contig_lens: Vec<u32> = contig_names
            .iter()
            .map(|k| ref_seqs.get(k).map_or(0, |v| v.len() as u32))
            .collect();
        let mut fwd_start_bound: Vec<Vec<Option<u32>>> = contig_lens
            .iter()
            .map(|&clen| vec![None; (clen as usize) + 2])
            .collect();
        let mut rev_end_bound: Vec<Vec<Option<u32>>> = contig_lens
            .iter()
            .map(|&clen| vec![None; (clen as usize) + 2])
            .collect();
        let name_to_idx: HashMap<&str, usize> = contig_names
            .iter()
            .enumerate()
            .map(|(i, s)| (s.as_str(), i))
            .collect();

        if let Some(rep) = report {
            // Double-guard against activating soft-masks on pre-trimmed BAMs (even from precomputed JSON reports)
            if rep.primer_state != "pretrimmed_at_3prime"
                && rep.mask_policy != "bed_adopted_pretrimmed"
            {
                for iv in &rep.soft_mask_intervals {
                    if !iv.has_overlapping_through_coverage {
                        continue;
                    }
                    let Some(&cidx) = name_to_idx.get(iv.contig.as_str()) else { continue };
                    let clen = contig_lens[cidx];
                    if clen == 0 {
                        continue;
                    }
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
        }
        Self {
            contig_lens,
            fwd_start_bound,
            rev_end_bound,
        }
    }

    #[inline]
    pub fn contig_len(&self, contig_idx: usize) -> u32 {
        self.contig_lens.get(contig_idx).copied().unwrap_or(0)
    }

    /// Returns `true` if base `r_pos` on a read spanning `[left_pos, right_pos]` is primer-contaminated
    /// and therefore soft-masked (ineligible for allele counting while preserving alignment!).
    #[inline]
    pub fn is_masked(&self, contig_idx: usize, r_pos: u32, left_pos: u32, right_pos: u32) -> bool {
        if self
            .fwd_start_bound
            .get(contig_idx)
            .and_then(|v| v.get(r_pos as usize))
            .and_then(|&x| x)
            .is_some_and(|fs| left_pos >= fs.saturating_sub(3))
        {
            return true;
        }
        if self
            .rev_end_bound
            .get(contig_idx)
            .and_then(|v| v.get(r_pos as usize))
            .and_then(|&x| x)
            .is_some_and(|re| right_pos <= re + 3)
        {
            return true;
        }
        false
    }

    #[inline]
    pub fn is_in_any_footprint(&self, contig_idx: usize, r_pos: u32) -> bool {
        self.fwd_start_bound
            .get(contig_idx)
            .and_then(|v| v.get(r_pos as usize))
            .and_then(|&x| x)
            .is_some()
            || self
                .rev_end_bound
                .get(contig_idx)
                .and_then(|v| v.get(r_pos as usize))
                .and_then(|&x| x)
                .is_some()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_pretrimmed_bed_produces_zero_active_masks() {
        let sc2_len = 29_903usize;
        let known = BTreeMap::from([("NC_045512.2".to_string(), vec![b'A'; sc2_len])]);
        let bed_lib = default_bed_library(&known);
        assert_eq!(bed_lib.len(), 4); // 3 SC2 ARTIC schemes + flu_h5n1_universal

        let v41 = &bed_lib["artic_v4.1"];
        let mut s_fwd = vec![0u32; sc2_len];
        let mut s_rev = vec![0u32; sc2_len];
        let depth = vec![120u32; sc2_len];

        // Simulate reads pre-trimmed at 3' primer ends (`bp.end + 1` on '+', `bp.start - 1` on '-')
        for bp in v41 {
            if bp.strand == '+' {
                let p3 = (bp.end + 1) as usize;
                if (1..=sc2_len).contains(&p3) {
                    s_fwd[p3 - 1] += 60;
                }
            } else if bp.start > 1 {
                let p3 = (bp.start - 1) as usize;
                if (1..=sc2_len).contains(&p3) {
                    s_rev[p3 - 1] += 60;
                }
            }
        }

        let arrays = vec![("NC_045512.2".to_string(), s_fwd, s_rev, depth)];
        let params = PrimerDetectParams::default();
        let rep = detect_cliffs_and_scheme_from_arrays(&arrays, &bed_lib, &params);

        assert_eq!(rep.primer_scheme_inferred, "artic_v4.1");
        assert_eq!(rep.primer_state, "pretrimmed_at_3prime");
        assert_eq!(rep.mask_policy, "bed_adopted_pretrimmed");
        assert_eq!(rep.library_structure_inferred, "tiled_amplicon");
        assert!(rep.pretrimmed_suspected);
        assert_eq!(
            rep.soft_mask_intervals
                .iter()
                .filter(|iv| iv.has_overlapping_through_coverage)
                .count(),
            0,
            "pretrimmed BED must emit zero active soft-mask intervals"
        );
        assert!(
            rep.soft_mask_intervals
                .iter()
                .all(|iv| !iv.source.starts_with("denovo_cliff:")),
            "pretrimmed BED must not fall into denovo_cliff rescue loop"
        );

        // Verify CompiledSoftMask double-guard even if an interval had has_overlapping_through_coverage=true
        let mut tampered = rep.clone();
        tampered.soft_mask_intervals[0].has_overlapping_through_coverage = true;
        let contig_names = vec!["NC_045512.2".to_string()];
        let compiled = CompiledSoftMask::from_report(Some(&tampered), &contig_names, &known);
        assert_eq!(compiled.contig_len(0), sc2_len as u32);
        let iv0 = &tampered.soft_mask_intervals[0];
        assert!(!compiled.is_in_any_footprint(0, iv0.start));
        assert!(!compiled.is_masked(0, iv0.start, iv0.start, iv0.end + 100));
    }

    #[test]
    fn test_intact_bed_masks_untrimmed_primer_bases() {
        let sc2_len = 29_903usize;
        let known = BTreeMap::from([("NC_045512.2".to_string(), vec![b'A'; sc2_len])]);
        let bed_lib = default_bed_library(&known);
        let v41 = &bed_lib["artic_v4.1"];

        let mut s_fwd = vec![0u32; sc2_len];
        let mut s_rev = vec![0u32; sc2_len];
        let depth = vec![120u32; sc2_len];

        // Simulate untrimmed 5' primer starts (`bp.start` on '+', `bp.end` on '-')
        for bp in v41 {
            if bp.strand == '+' {
                s_fwd[(bp.start - 1) as usize] += 60;
            } else {
                s_rev[(bp.end - 1) as usize] += 60;
            }
        }

        let arrays = vec![("NC_045512.2".to_string(), s_fwd, s_rev, depth)];
        let rep =
            detect_cliffs_and_scheme_from_arrays(&arrays, &bed_lib, &PrimerDetectParams::default());

        assert_eq!(rep.primer_scheme_inferred, "artic_v4.1");
        assert_eq!(rep.primer_state, "intact_untrimmed");
        assert_eq!(rep.mask_policy, "bed_adopted_intact");
        assert_eq!(rep.library_structure_inferred, "tiled_amplicon");
        assert!(!rep.pretrimmed_suspected);
        let active_cnt = rep
            .soft_mask_intervals
            .iter()
            .filter(|iv| iv.has_overlapping_through_coverage)
            .count();
        assert!(active_cnt > 100, "expected active overlapped ARTIC v4.1 masks");

        let contig_names = vec!["NC_045512.2".to_string()];
        let mask = CompiledSoftMask::from_report(Some(&rep), &contig_names, &known);
        assert_eq!(mask.contig_len(0), sc2_len as u32);

        // Pick an internal '+' primer with `start > 200`:
        let internal_fwd = rep
            .soft_mask_intervals
            .iter()
            .find(|iv| iv.strand == '+' && iv.has_overlapping_through_coverage && iv.start > 200)
            .expect("internal active + primer");
        let p_mid = internal_fwd.start + 5;
        // Read originating at this primer's 5' start IS masked at `p_mid`:
        assert!(mask.is_masked(0, p_mid, internal_fwd.start, internal_fwd.start + 149));
        // Overlapping read spanning across `internal_fwd.start` from an upstream amplicon is NOT masked:
        assert!(!mask.is_masked(0, p_mid, internal_fwd.start - 80, internal_fwd.end + 40));

        // Intact non-terminus BED with zero through-coverage (`n_bed_active == 0`) emits `bed_adopted_intact_no_overlap`
        // and tolerates empty (`len == 0`) contigs without panicking:
        let custom_bed = parse_primer_bed(
            "NC_045512.2\t100\t125\tTILE1_L\t1\t+\nNC_045512.2\t375\t400\tTILE1_R\t1\t-\n",
            &known,
        );
        let custom_lib = BTreeMap::from([("single_tile".to_string(), custom_bed)]);
        let mut sf_single = vec![0u32; 600];
        let mut sr_single = vec![0u32; 600];
        let mut dp_single = vec![0u32; 600];
        for d in &mut dp_single[100..400] {
            *d = 80;
        }
        sf_single[100] = 75;
        sr_single[399] = 75;
        let rep_no_ov = detect_cliffs_and_scheme_from_arrays(
            &[
                ("NC_045512.2".to_string(), sf_single, sr_single, dp_single),
                ("EMPTY_CONTIG".to_string(), Vec::new(), Vec::new(), Vec::new()),
            ],
            &custom_lib,
            &PrimerDetectParams::default(),
        );
        assert_eq!(rep_no_ov.primer_scheme_inferred, "single_tile");
        assert_eq!(rep_no_ov.primer_state, "intact_untrimmed");
        assert_eq!(rep_no_ov.mask_policy, "bed_adopted_intact_no_overlap");
    }

    #[test]
    fn test_flu_universal_inferred_as_segment_end_amplicon() {
        let segs: &[(&str, usize)] = &[
            ("PB2", 2280),
            ("PB1", 2274),
            ("PA", 2151),
            ("HA", 1704),
            ("NP", 1497),
            ("NA", 1410),
            ("MP", 982),
            ("NS", 838),
        ];
        let known: BTreeMap<String, Vec<u8>> = segs
            .iter()
            .map(|&(name, len)| (name.to_string(), vec![b'A'; len]))
            .collect();
        let bed_lib = default_bed_library(&known);
        assert!(bed_lib.contains_key("flu_h5n1_universal"));

        // Include 4 internal rescue-tile cliffs (`n_ov >= 4`) alongside the 16 segment termini (`H6`)
        let mut arrays = Vec::new();
        for &(name, len) in segs {
            let mut sf = vec![0u32; len];
            let mut sr = vec![0u32; len];
            let dp = vec![150u32; len];
            sf[0] = 80;
            sr[len - 1] = 80;
            if name == "PB2" || name == "HA" {
                sf[400] = 75;
                sr[800] = 75;
            }
            arrays.push((name.to_string(), sf, sr, dp));
        }

        let rep =
            detect_cliffs_and_scheme_from_arrays(&arrays, &bed_lib, &PrimerDetectParams::default());
        assert_eq!(rep.primer_scheme_inferred, "flu_h5n1_universal");
        assert_eq!(
            rep.library_structure_inferred, "segment_end_amplicon",
            "whole-segment flu_h5n1_universal must stay segment_end_amplicon even with >=4 rescue cliffs (H6)"
        );
        assert_eq!(
            rep.mask_policy,
            "segment_termini_unoverlapped_plus_denovo_internal_cliffs"
        );
        // Segment termini (1..=20 and clen-19..=clen) remain unmasked, while internal rescue cliffs are masked:
        assert!(rep
            .soft_mask_intervals
            .iter()
            .filter(|iv| iv.source.starts_with("bed_unoverlapped_terminus:"))
            .all(|iv| !iv.has_overlapping_through_coverage));
        assert_eq!(
            rep.soft_mask_intervals
                .iter()
                .filter(|iv| iv.has_overlapping_through_coverage)
                .count(),
            4
        );

        // Disqualify `flu_h5n1_universal` when segment lengths include UTRs (`!= bp.end`):
        let mut utr_arrays = Vec::new();
        for &(name, len) in segs {
            let utr_len = len + 45;
            let mut sf = vec![0u32; utr_len];
            let mut sr = vec![0u32; utr_len];
            let dp = vec![150u32; utr_len];
            sf[0] = 80;
            sr[utr_len - 1] = 80;
            utr_arrays.push((name.to_string(), sf, sr, dp));
        }
        let rep_utr = detect_cliffs_and_scheme_from_arrays(
            &utr_arrays,
            &bed_lib,
            &PrimerDetectParams::default(),
        );
        assert_ne!(
            rep_utr.primer_scheme_inferred, "flu_h5n1_universal",
            "UTR-inclusive flu contigs must disqualify CDS-coordinate flu_h5n1_universal"
        );
        assert_eq!(rep_utr.library_structure_inferred, "segment_end_amplicon");
        assert_eq!(
            rep_utr
                .soft_mask_intervals
                .iter()
                .filter(|iv| iv.has_overlapping_through_coverage)
                .count(),
            0
        );
    }
}
