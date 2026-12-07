# bircon-barcodes (Repo B)

Deterministic barcode sidecar builder consuming declarative EGGMAN packs (`sars_cov2_wuhan`, `influenza_a_8seg`) read-only, plus multi-parent `X*` recombinant splicing and UShER/Pango reversion-aware tree walk support.

## Features
- **Option A Coarse Sidecar Mode (`bircon-barcodes build`):** Derives exact 1-based allele matrices over the 11 SARS-CoV-2 parental waves (`NC_045512.2` coding coordinates `266..29674`) and per-segment donor matrices over the 8 Influenza A segments (`PB2..NS`, skipping `>50% 'N'` unsequenced partial-reassortant donor segments while preserving `total_lineages_searched = |L|` and whole-genome constellation mappings).
- **Recombinant `X*` Mode (`--include-certified-recombinants`):** Splices multi-parent `hxb2_barcode` intervals (2-way `XBB`/`XEC`, 3-way `XD`/`XBC`, 5-way `XAY`) and layers post-recombination branch substitutions (e.g., `XBB.1.5` `S:F486P`, `XBB.1.16` `S:K478R`) with full back-mutation reversion handling.
- **UShER Tree-Walk & Alias Resolver (`bircon-barcodes walk-usher`):** Walks Newick + branch mutation tables with full reversion handling and Pango `alias_key.json` expansion.
- **Byte-Identical Provenance (`bircon-barcodes verify`):** Embeds SHA-256 digests of every upstream input file, pinned `designation_release` / `usher_tree_date`, and canonical matrix state.
