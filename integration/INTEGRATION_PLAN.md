# Galaxy Workflow & Schema Integration Plan (`brc-precomputed`, `brc-analytics`, `brc-surveillance`)

Per Open Decision #5, no spoke repositories or frozen `.ga` workflows were modified directly. This directory contains the complete drop-in artifacts ready for merge once `brc-precomputed` (`feat/production-nightly-and-eggman`) settles.

---

## 1. Surgical Galaxy Workflow Replacement (`sars-cov-2-fixed-reference-consensus.ga` & `h5n1-fixed-reference-consensus.ga`)

Both frozen production workflows share **Steps 0–16** identically:
- **Steps 0–7**: `paired input` → `tp_find_and_replace` (reference header canonicalization) → `bwa_mem` → `samtools_view -F 4` → `bamtools_split_ref` → `__APPLY_RULES__` (`sample × contig`).
- **Step 8 (`ivar_consensus` → `bircon_consensus`)**:
  - Output `consensus` emits FASTA with `>Consensus_<contig>_threshold_0.75_quality_20` headers so **Steps 9, 14, 15, 16 (`^(.+)\t>Consensus_(.+)_threshold.+` → `>$1|$2`), and 17 require zero edits**.
  - Output `consensus_report` emits per-base IUPAC ambiguity records, applied indels, rescued primer-dragged positions, and `is_sample_mixture`.
- **Step 10 (`ivar_variants` → `bircon_call`)**:
  - Output `output_variants_tabular` preserves the exact output connection name consumed by **Step 11 → Step 12 (`collapse_dataset` with `one_header: true`) → Step 13**, with `REGION` as column 1 so multi-segment H5N1 tables concatenate cleanly without losing segment identity.
  - Fixes three defects in `ivar_variants`: (1) excludes untrimmed primer-derived bases via soft-masking, (2) deduplicates overlapping R1/R2 mates per DNA molecule, and (3) groups `cis` multi-nucleotide codon changes (`MNM` / `SPLIT_CODON_MNM`) across the SARS-CoV-2 `nt 13,468` `-1` frameshift and Influenza A spliced `M2` (split codon 9 `[25, 26, 715]`) and `NS2` products.

### Critical Structural Change: Gating Mosaic Calling on `is_sample_mixture`

In `h5n1-fixed-reference-consensus.ga` (Step 20: `rhiztype_multiseg` / `eggman`) and the upcoming SC2 EGGMAN step:
1. Add `bircon_primers_and_demix` on Step 5's unsplit per-sample mapped BAM (`Filter failed mapped BAMs` output), emitting `primer_report` + `SampleMixtureResult` JSON per run.
2. **Gate Step 20 (`eggman` / `rhiztype_multiseg`)** using [`bircon_mosaic_gate.xml`](./galaxy/bircon_mosaic_gate.xml) (`bircon gate-mosaic --consensus-json ... --demix-json ... --in-fasta ... --out-fasta ...`) between Step 19 and Step 20:
   - Reads `ConsensusReport.is_sample_mixture` AND `SampleMixtureResult.verdict` directly in Rust (`bircon gate-mosaic` and `bircon demix --consensus-json`).
   - Samples with `CLONAL` or `ISOLATE_MOSAIC` (`is_sample_mixture == false`) pass their consensus FASTA through into `eggman` whole-sequence mosaic naming.
   - Samples with `is_sample_mixture == true` or `verdict == "SAMPLE_MIXTURE"` (wastewater or co-infections) emit `SampleMixtureResult` + `gated_receipt` (`mosaic_calling_permitted: false`) and **withhold** (0-byte FASTA) whole-consensus `eggman` mosaic calling, preventing chimeric "franken-consensus" sequences from ever reaching `eggman`.

---

## 2. Schema & Client-Side WASM Wiring

- **`brc-analytics` (`feature/rhiztype-h5n1-integration`)**:
  - Add [`sample_mixture_results.yaml`](./sample_mixture_results.yaml) alongside `catalog/py_package/catalog_build/schema/precomputed_results.yaml`.
  - Add [`sampleMixtureResults.ts`](./sampleMixtureResults.ts) as a **sibling** of `PrecomputedResult` (run-level cardinality vs sequence-level cardinality).
- **`brc-surveillance` (`main`)**:
  - Load `bircon/pkg/bircon.js` + `bircon/pkg/bircon_bg.wasm` (`wasm-bindgen --target web` ES-module bundle) in a dedicated Web Worker following `eggman-worker.js`, exporting strictly `bircon_version`, `primers_from_table_json`, and `screen_variant_table_json` for lightweight client-side dossier inspection (never shipping BAMs or combinatorial support search to the browser).
