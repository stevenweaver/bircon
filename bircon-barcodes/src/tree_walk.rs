//! Pango designation alias expansion, UShER mutation-tree walk, and X* recombinant splicing.
//!
//! Handles the two hard edge cases that naive root-to-tip walks get wrong:
//!   1. Back-mutations / reversions along a lineage path (e.g. A->T then T->A returning to ref)
//!   2. Multi-parent X* recombinants (2-way, 3-way, 5-way mosaics) plus post-recombination
//!      private branch substitutions on X* sublineages (e.g. XBB -> XBB.1 -> XBB.1.5).

use anyhow::{ anyhow, bail, Result };
use serde::{ Deserialize, Serialize };
use std::collections::{ BTreeMap, HashMap };

#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
pub struct NucMut {
    pub pos: u32, // 1-based reference coordinate
    pub ref_base: char,
    pub alt_base: char,
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct SpliceSegment {
    pub donor_lineage: String,
    pub start: u32, // 1-based inclusive
    pub end: u32,   // 1-based inclusive
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct RecombinantSpec {
    pub lineage: String,
    pub segments: Vec<SpliceSegment>,
    pub post_recomb_mutations: Vec<NucMut>,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct UsherNode {
    pub node_id: String,
    pub parent_id: Option<String>,
    pub mutations: Vec<NucMut>,
    pub assigned_lineage: Option<String>,
}

/// Parse an EGGMAN / compendium splice barcode string such as:
///   "B.1.617.2:266-21562|BA.1:21563-25469|B.1.617.2:25470-29674"
pub fn parse_splice_barcode(formula: &str) -> Result<Vec<SpliceSegment>> {
    let mut out = Vec::new();
    for part in formula.split('|') {
        let part = part.trim();
        if part.is_empty() {
            continue;
        }
        let (donor, range_s) = part
            .split_once(':')
            .ok_or_else(|| anyhow!("Invalid splice segment (missing ':'): {}", part))?;
        let (start_s, end_s) = range_s
            .split_once('-')
            .ok_or_else(|| anyhow!("Invalid coordinate range (missing '-'): {}", range_s))?;
        let start: u32 = start_s.trim().parse()?;
        let end: u32 = end_s.trim().parse()?;
        if start == 0 || end < start {
            bail!("Invalid 1-based closed interval {}-{} in {}", start, end, part);
        }
        out.push(SpliceSegment {
            donor_lineage: donor.trim().to_string(),
            start,
            end,
        });
    }
    if out.is_empty() {
        bail!("Empty splice barcode formula");
    }
    Ok(out)
}

/// Expand a Pango lineage name using `alias_key.json` rules while preserving recombinant roots.
///
/// Supports:
/// - Bare aliases without suffixes (e.g. `"JN"` -> `"B.1.1.529.2.86.1"`, `"EG"` -> `"XBB.1.9.2"`)
/// - Iterative multi-hop aliases (e.g. `"HK.3"` -> `"EG.5.1.1.3"` -> `"XBB.1.9.2.5.1.1.3"`)
/// - Array-valued recombinant roots in `alias_key.json` (both `X*` such as `"XBB": ["BJ.1", "BM.1.1.1"]`
///   and non-`X` array-valued recombinant entries)
/// - Rejecting malformed empty/dot-delimited names such as trailing-dot `"JN."` (`("JN.", false)`).
pub fn expand_pango_alias(
    lineage: &str,
    alias_map: &BTreeMap<String, serde_json::Value>,
) -> (String, bool) {
    if lineage.is_empty()
        || lineage.trim() != lineage
        || lineage.split('.').any(|seg| seg.is_empty())
    {
        return (lineage.to_string(), false);
    }

    let mut cur = lineage.to_string();
    let mut visited_prefixes = std::collections::BTreeSet::new();

    loop {
        let (prefix, rest) = match cur.split_once('.') {
            Some((p, r)) => (p, Some(r)),
            None => (cur.as_str(), None),
        };

        if !visited_prefixes.insert(prefix.to_string()) {
            let is_rec = prefix.starts_with('X');
            return (cur, is_rec);
        }

        match alias_map.get(prefix) {
            Some(val) => {
                if let Some(arr) = val.as_array() {
                    let is_rec = !arr.is_empty() || prefix.starts_with('X');
                    return (cur, is_rec);
                }
                if let Some(target) = val.as_str() {
                    if target.is_empty() || target.split('.').any(|seg| seg.is_empty()) {
                        let is_rec = prefix.starts_with('X');
                        return (cur, is_rec);
                    }
                    cur = match rest {
                        Some(r) => format!("{}.{}", target, r),
                        None => target.to_string(),
                    };
                    continue;
                }
                let is_rec = prefix.starts_with('X');
                return (cur, is_rec);
            }
            None => {
                let is_rec = prefix.starts_with('X');
                return (cur, is_rec);
            }
        }
    }
}

/// Walk from root to `target_node_id` on an UShER tree, tracking net allele state per 1-based position
/// and removing positions that revert back to `ref_seq[pos - 1]`.
pub fn walk_root_to_node_alleles(
    nodes: &HashMap<String, UsherNode>,
    target_node_id: &str,
    ref_seq: &[u8],
) -> Result<BTreeMap<u32, char>> {
    let mut path = Vec::new();
    let mut cur = target_node_id;
    let mut guard = 0usize;
    loop {
        guard += 1;
        if guard > nodes.len() + 2 {
            bail!("Cycle detected in tree walk at node {}", cur);
        }
        let node = nodes
            .get(cur)
            .ok_or_else(|| anyhow!("Unknown node_id {} during tree walk", cur))?;
        path.push(node);
        match &node.parent_id {
            Some(pid) => cur = pid.as_str(),
            None => break,
        }
    }
    path.reverse();

    let mut state: BTreeMap<u32, char> = BTreeMap::new();
    for node in path {
        apply_mutations_with_reversion(&mut state, &node.mutations, ref_seq)?;
    }
    Ok(state)
}

/// Apply ordered branch mutations to an allele state map, dropping any site that reverts to `ref_seq`.
pub fn apply_mutations_with_reversion(
    state: &mut BTreeMap<u32, char>,
    mutations: &[NucMut],
    ref_seq: &[u8],
) -> Result<()> {
    for m in mutations {
        let idx = (m.pos as usize).checked_sub(1).ok_or_else(|| anyhow!("0-pos mutation"))?;
        if idx >= ref_seq.len() {
            bail!("Mutation pos {} exceeds reference length {}", m.pos, ref_seq.len());
        }
        let root_ref = (ref_seq[idx] as char).to_ascii_uppercase();
        let alt = m.alt_base.to_ascii_uppercase();
        if alt == root_ref {
            state.remove(&m.pos);
        } else {
            state.insert(m.pos, alt);
        }
    }
    Ok(())
}

/// Construct the defining allele map `{pos_1based -> alt_base}` for an X* recombinant (or X* sublineage)
/// by splicing its donor allele maps over each genomic breakpoint interval and then applying
/// `post_recomb_mutations` (handling reversions to `ref_seq`).
pub fn derive_recombinant_alleles(
    spec: &RecombinantSpec,
    donor_alleles: &BTreeMap<String, BTreeMap<u32, char>>,
    ref_seq: &[u8],
) -> Result<BTreeMap<u32, char>> {
    let mut merged: BTreeMap<u32, char> = BTreeMap::new();
    let mut prev_end = 0u32;
    for seg in &spec.segments {
        if prev_end > 0 && seg.start <= prev_end {
            bail!(
                "Overlapping or unsorted splice intervals in {}: {} <= {}",
                spec.lineage,
                seg.start,
                prev_end
            );
        }
        let d_map = donor_alleles.get(&seg.donor_lineage).ok_or_else(|| {
            anyhow!(
                "Missing donor lineage '{}' required by recombinant '{}'",
                seg.donor_lineage,
                spec.lineage
            )
        })?;
        for (&pos, &alt) in d_map.range(seg.start..=seg.end) {
            merged.insert(pos, alt);
        }
        prev_end = seg.end;
    }
    apply_mutations_with_reversion(&mut merged, &spec.post_recomb_mutations, ref_seq)?;
    Ok(merged)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_tree_walk_reversion_and_recombinant_splicing() {
        // 30-nt toy reference (all 'A')
        let ref_seq = vec![b'A'; 30];

        let mut nodes = HashMap::new();
        nodes.insert(
            "root".to_string(),
            UsherNode {
                node_id: "root".to_string(),
                parent_id: None,
                mutations: vec![],
                assigned_lineage: Some("B".to_string()),
            },
        );
        nodes.insert(
            "n_donor1".to_string(),
            UsherNode {
                node_id: "n_donor1".to_string(),
                parent_id: Some("root".to_string()),
                mutations: vec![
                    NucMut { pos: 5, ref_base: 'A', alt_base: 'G' },
                    NucMut { pos: 12, ref_base: 'A', alt_base: 'C' },
                    NucMut { pos: 25, ref_base: 'A', alt_base: 'T' },
                ],
                assigned_lineage: Some("BJ.1".to_string()),
            },
        );
        // Sublineage with a reversion at pos 12 back to 'A'
        nodes.insert(
            "n_donor1_rev".to_string(),
            UsherNode {
                node_id: "n_donor1_rev".to_string(),
                parent_id: Some("n_donor1".to_string()),
                mutations: vec![NucMut { pos: 12, ref_base: 'C', alt_base: 'A' }],
                assigned_lineage: Some("BJ.1.1".to_string()),
            },
        );
        nodes.insert(
            "n_donor2".to_string(),
            UsherNode {
                node_id: "n_donor2".to_string(),
                parent_id: Some("root".to_string()),
                mutations: vec![
                    NucMut { pos: 6, ref_base: 'A', alt_base: 'T' },
                    NucMut { pos: 20, ref_base: 'A', alt_base: 'G' },
                    NucMut { pos: 28, ref_base: 'A', alt_base: 'C' },
                ],
                assigned_lineage: Some("BM.1.1.1".to_string()),
            },
        );

        let bj1 = walk_root_to_node_alleles(&nodes, "n_donor1", &ref_seq).unwrap();
        assert_eq!(bj1.len(), 3);
        let bj1_rev = walk_root_to_node_alleles(&nodes, "n_donor1_rev", &ref_seq).unwrap();
        assert_eq!(bj1_rev.len(), 2);
        assert!(!bj1_rev.contains_key(&12));

        let bm = walk_root_to_node_alleles(&nodes, "n_donor2", &ref_seq).unwrap();
        let mut donors = BTreeMap::new();
        donors.insert("BJ.1".to_string(), bj1);
        donors.insert("BM.1.1.1".to_string(), bm);

        // XBB.1.5-like recombinant: BJ.1 on 1..15, BM.1.1.1 on 16..30, plus private mut 22 A->T and reversion 28 C->A
        let segs = parse_splice_barcode("BJ.1:1-15|BM.1.1.1:16-30").unwrap();
        let spec = RecombinantSpec {
            lineage: "XBB.1.5".to_string(),
            segments: segs,
            post_recomb_mutations: vec![
                NucMut { pos: 22, ref_base: 'A', alt_base: 'T' },
                NucMut { pos: 28, ref_base: 'C', alt_base: 'A' },
            ],
        };
        let xbb15 = derive_recombinant_alleles(&spec, &donors, &ref_seq).unwrap();
        // Should carry 5:G and 12:C from BJ.1 (not 25:T), 20:G from BM.1.1.1 (not 6:T, and 28 reverted!), plus 22:T
        let expected: BTreeMap<u32, char> = [(5, 'G'), (12, 'C'), (20, 'G'), (22, 'T')]
            .into_iter()
            .collect();
        assert_eq!(xbb15, expected);
    }

    #[test]
    fn test_expand_pango_alias_bare_multihop_trailing_dot_and_array_recombinants() {
        let alias_map: BTreeMap<String, serde_json::Value> = serde_json::from_value(
            serde_json::json!({
                "A": "",
                "B": "",
                "BA": "B.1.1.529",
                "JN": "BA.2.86.1",
                "XBB": ["BJ.1", "BM.1.1.1"],
                "EG": "XBB.1.9.2",
                "HK": "EG.5.1.1",
                "REC": ["BA.1", "BA.2"],
                "RB": "REC.1",
                "CYCA": "CYCB.1",
                "CYCB": "CYCA.1"
            }),
        )
        .unwrap();

        // Bare and multi-hop non-recombinant aliases
        assert_eq!(
            expand_pango_alias("JN", &alias_map),
            ("B.1.1.529.2.86.1".to_string(), false)
        );
        assert_eq!(
            expand_pango_alias("JN.1", &alias_map),
            ("B.1.1.529.2.86.1.1".to_string(), false)
        );
        assert_eq!(
            expand_pango_alias("B.1", &alias_map),
            ("B.1".to_string(), false)
        );

        // Bare and multi-hop recombinant aliases (X* and array-valued roots)
        assert_eq!(
            expand_pango_alias("EG", &alias_map),
            ("XBB.1.9.2".to_string(), true)
        );
        assert_eq!(
            expand_pango_alias("HK", &alias_map),
            ("XBB.1.9.2.5.1.1".to_string(), true)
        );
        assert_eq!(
            expand_pango_alias("HK.3", &alias_map),
            ("XBB.1.9.2.5.1.1.3".to_string(), true)
        );
        assert_eq!(
            expand_pango_alias("XBB", &alias_map),
            ("XBB".to_string(), true)
        );
        assert_eq!(
            expand_pango_alias("XBB.1.5", &alias_map),
            ("XBB.1.5".to_string(), true)
        );
        assert_eq!(
            expand_pango_alias("XEC.2", &alias_map),
            ("XEC.2".to_string(), true)
        );

        // Non-X array-valued recombinant root and its sublineage alias
        assert_eq!(
            expand_pango_alias("REC", &alias_map),
            ("REC".to_string(), true)
        );
        assert_eq!(
            expand_pango_alias("REC.4", &alias_map),
            ("REC.4".to_string(), true)
        );
        assert_eq!(
            expand_pango_alias("RB", &alias_map),
            ("REC.1".to_string(), true)
        );
        assert_eq!(
            expand_pango_alias("RB.2", &alias_map),
            ("REC.1.2".to_string(), true)
        );

        // Reject malformed trailing/leading/empty dot segments
        assert_eq!(
            expand_pango_alias("JN.", &alias_map),
            ("JN.".to_string(), false)
        );
        assert_eq!(
            expand_pango_alias("XBB.", &alias_map),
            ("XBB.".to_string(), false)
        );
        assert_eq!(
            expand_pango_alias(".1", &alias_map),
            (".1".to_string(), false)
        );
        assert_eq!(
            expand_pango_alias("JN..1", &alias_map),
            ("JN..1".to_string(), false)
        );
        assert_eq!(
            expand_pango_alias("", &alias_map),
            ("".to_string(), false)
        );

        // Malformed cyclic alias map terminates safely
        let (cyc_out, cyc_rec) = expand_pango_alias("CYCA.2", &alias_map);
        assert!(!cyc_rec);
        assert!(cyc_out.ends_with(".2"));
    }
}
