# `bircon` — \*eon-Native Read-Level Primer Cliff Masking, Codon/MNM Calling, Mixture-Aware Consensus, `cis/trans` Phasing, and Beta-Binomial MDL Deconvolution

Standalone Rust library, CLI binary (`bircon`), and table-level WebAssembly target (`wasm32-unknown-unknown`) replacing `ivar_consensus` + `ivar_variants` and adding read-level `cis/trans` mosaic disambiguation and Beta-Binomial MDL lineage deconvolution over declarative EGGMAN packs.

## Subcommands

| Subcommand | Inputs | Outputs | Role |
|---|---|---|---|
| `bircon primers` | BAM, `--pack` or `--ref-fasta`, optional `--bed-dir` / `--min-mapq` | `PrimerReport` JSON (cliffs, scheme match, mate-overlap cross-check, hex bitvector, soft-mask intervals) | BED-optional 5'-cliff detection (embedded BED scheme fallback) + Tn5 9-bp stagger filter + dual intact/3'-pretrimmed scheme matching |
| `bircon call` | BAM, `--pack`, optional `--mask-json` / `--bed-dir` / `--auto-primers <true\|false>` / `--min-mapq` | Tabular `bircon-call/2` TSV + optional `CallReport` JSON | Paired-molecule deduplicated, soft-mask-respecting, MNM & codon-aware variant caller (`nt 13,468` `-1` frameshift; spliced `M2`/`NS2`; `PB1-F2`/`PA-X`) |
| `bircon consensus` | BAM, `--pack`, optional `--mask-json` / `--bed-dir` / `--auto-primers <true\|false>` / `--no-consensus-indels` / `--min-mapq` | Consensus FASTA + `ConsensusReport` (`bircon-consensus/2`) JSON | Rescues primer-dragged sites via spanning template reads; emits IUPAC ambiguity records, `n_contigs_expected` / `contigs_missing`, sub-consensus deletion diagnostics, and workflow-gating `is_sample_mixture` flag |
| `bircon demix` | `--bam` or `--variants`, `--pack`, `--barcodes`, optional `--consensus-json` / `--max-support` / `--auto-primers <true\|false>` / `--min-mapq` | `SampleMixtureResult` (`bircon-sample-mixture/2`) JSON | Beta-Binomial MDL sparse deconvolution preserving full `\|L\|`, invariant-site `(p_bg, rho_hat)`, per-sample/per-segment covered-site equivalence classes (`member_lineages`, `identifiability`), continuous-frequency novel residual column (`DESIGN.md:146`), segmented flu constellation concordance, and multi-breakpoint `cis/trans` fragment phasing (`CLONAL`, `SAMPLE_MIXTURE`, `ISOLATE_MOSAIC`, `INDETERMINATE`) |
| `bircon gate-mosaic` | `--consensus-json`, optional `--demix-json`, `--in-fasta` | Clonal-gated FASTA + receipt JSON | Hard workflow edge gate: withholds chimeric consensus FASTAs (0-byte output + `mosaic_calling_permitted: false`) whenever `is_sample_mixture == true` or `verdict == "SAMPLE_MIXTURE"` before `eggman` / `rhiztype` |

## Core Methodological & Operational Invariants (`IVAR_DEFECTS.md` Compliance)

1. **Single Canonical Depth (`DP`) Definition Everywhere:** Both `bircon call` and `bircon consensus` define site depth identically as post-quality (`>= min_qual`), primer-soft-masked, paired-molecule-deduplicated `ACGT + spanning_DEL` molecule support (`counts_unmasked[p].sum() + del_cov_unmasked[p]`). SNVs, deletions, insertions, coverage gates, and frequencies all share this single denominator.
2. **Mixture-Aware Consensus Default (`--min-freq 0.75`):** Never defaults to simple plurality (`t = 0`); sub-threshold polymorphic sites emit exact IUPAC ambiguity codes (`R/Y/S/W/K/M/B/D/H/V`) and trigger `is_sample_mixture` when genome-wide polymorphic sites + invariant-site Beta-Binomial overdispersion indicate a multi-lineage mixture.
3. **Alignment-Derived Indel Quality Gate:** Indel events are scored from actual alignment Phred qualities (mean Phred quality of inserted bases for `INS`; flanking aligned base qualities for `DEL`) rather than synthetic quality exemptions.
4. **Reference-Anchored Coordinates & Assembled Length Invariant:** Every emitted contig verifies `assembled_length == reference_length - deleted_bases + inserted_bases` (`length_invariant_verified = true`), padding uncovered 5'/3' ends with `N`. On multi-segment references (8-segment Influenza A), split single-segment BAMs emit only populated segments while preserving column-1 reference-aware BED primer matching (`(contig_idx, pos)`).
5. **Fail-Closed Empty-Input Guard:** Any zero-read BAM or all-`N` consensus assembly exits non-zero (`exit code 1`) across all four subcommands (`primers`, `call`, `consensus`, `demix`).

## Build & Test

```bash
# Native CLI & unit tests
cargo build --release -p bircon
cargo test -p bircon

# Optional table-level WebAssembly ES-module bundle
cargo build --release -p bircon --target wasm32-unknown-unknown
wasm-bindgen --target web --out-dir bircon/pkg target/wasm32-unknown-unknown/release/bircon.wasm
```

Targets:
- Native CLI: `target/release/bircon`
- Table-level WASM + JS/TS ES-module bundle (`wasm-bindgen --target web`): `pkg/bircon.js`, `pkg/bircon_bg.wasm`, `pkg/bircon.d.ts` (`bircon_version`, `primers_from_table_json`, `screen_variant_table_json`)
