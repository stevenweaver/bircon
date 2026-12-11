# bircon-barcodes (Repo B)

Deterministic barcode sidecar builder consuming declarative EGGMAN packs (`sars_cov2_wuhan`, `influenza_a_8seg`) read-only, plus multi-parent `X*` recombinant splicing and UShER/Pango reversion-aware JSON mutation-tree walk support.

## Features
- **Option A Coarse Sidecar Mode (`bircon-barcodes build`):** Derives exact 1-based allele matrices over the 11 SARS-CoV-2 parental waves (`NC_045512.2` coding coordinates `266..29674`) and per-segment donor matrices over the 8 Influenza A segments (`PB2..NS`, skipping `>50% 'N'` unsequenced partial-reassortant donor segments while preserving `total_lineages_searched = |L|` and whole-genome constellation mappings).
- **Recombinant `X*` Mode (`--include-certified-recombinants`):** Splices multi-parent `hxb2_barcode` intervals (2-way `XBB`/`XEC`, 3-way `XD`/`XBC`, 5-way `XAY`) and layers post-recombination branch substitutions (e.g., `XBB.1.5` `S:F486P`, `XBB.1.16` `S:K478R`) with full back-mutation reversion handling.
- **UShER JSON Tree-Walk & Pango Alias Resolver (`bircon-barcodes walk-usher`):** Walks a serialized JSON array of `UsherNode` records from root to `--node-id` with full reversion handling against `--ref-fasta`, paired with iterative multi-hop Pango `alias_key.json` expansion (supporting bare aliases, multi-hop chains, and array-valued recombinant roots).
- **Byte-Identical Provenance (`bircon-barcodes verify`):** Embeds SHA-256 digests (`bircon-sha256`) of every upstream input file, pinned `designation_release` / `usher_tree_date`, and canonical matrix state.

## `bircon-barcodes walk-usher` JSON Schema

### Input `--tree-json` (`Vec<UsherNode>`)
`--tree-json` expects a JSON array of node objects (`UsherNode`), where the root node has `"parent_id": null` and each mutation uses 1-based reference coordinates:

```json
[
  {
    "node_id": "node_root",
    "parent_id": null,
    "mutations": [],
    "assigned_lineage": "B"
  },
  {
    "node_id": "node_tip",
    "parent_id": "node_root",
    "mutations": [
      { "pos": 241, "ref_base": "C", "alt_base": "T" },
      { "pos": 23403, "ref_base": "A", "alt_base": "G" }
    ],
    "assigned_lineage": "JN.1"
  }
]
```

### Input `--alias-key-json`
Standard Pango `alias_key.json` object mapping alias prefixes either to string parent lineages (`"JN": "B.1.1.529.2.86.1"`, `"A": ""`, `"B": ""`) or to donor-lineage string arrays for recombinant roots (`"XBB": ["BJ.1", "BM.1.1.1"]`).

### Output `--out-json`
```json
{
  "alleles": {
    "241": "T",
    "23403": "G"
  },
  "expanded_alias": "B.1.1.529.2.86.1.1",
  "is_recombinant": false,
  "lineage": "JN.1",
  "node_id": "node_tip"
}
```
