# `bircon`

Read-level primer cliff soft-masking, codon/MNM-aware variant calling, mixture-aware consensus generation, physical `cis`/`trans` fragment phasing, and Beta-Binomial Minimum Description Length (MDL) lineage deconvolution for viral surveillance (SARS-CoV-2, 8-segment influenza A, and declarative EGGMAN profile packs).

`bircon` replaces multi-process `samtools mpileup | ivar consensus | ivar variants` and L1 frequency-regression demixing pipelines with a single direct-BAM Rust workspace (`bircon`, `bircon-barcodes`, and `bircon-sha256`) and a table-level WebAssembly screening target.

---

## Workspace Layout

| Path | Description |
|---|---|
| [`bircon/`](./bircon) | Core library, native CLI (`primers`, `call`, `consensus`, `demix`, `gate-mosaic`), bundled primer BED schemes (`schemes/`), and `wasm32-unknown-unknown` target |
| [`bircon-barcodes/`](./bircon-barcodes) | Deterministic barcode sidecar builder from declarative EGGMAN packs, `X*` multi-parent recombinant splicing, and Pango/UShER tree walks (`build`, `walk-usher`, `verify`) |
| [`bircon-sha256/`](./bircon-sha256) | Zero-dependency FIPS 180-4 SHA-256 implementation shared across native CLI crates and `wasm32-unknown-unknown` |
| [`integration/`](./integration) | Drop-in Galaxy tool wrappers (`integration/galaxy/*.xml`), LinkML schema (`sample_mixture_results.yaml`), and TypeScript definitions (`sampleMixtureResults.ts`) |
| [`DESIGN.md`](./DESIGN.md) | Architectural specification for primer cliff soft-masking, Beta-Binomial MDL deconvolution, and `cis`/`trans` mosaic disambiguation |
| [`RESULTS.md`](./RESULTS.md) | Empirical validation across `6,136` SARS-CoV-2/H5N1 BAMs, synthetic & wet-lab spike-in benchmarks, and a full `5,264`-BAM H5N1 production shadow pass |
| [`IVAR_DEFECTS.md`](./IVAR_DEFECTS.md) | Adversarial source audit of `iVar v1.4.4` motivating `bircon`'s canonical molecule-depth and mixture-consensus invariants |
| [`FREYJA_DEFECTS.md`](./FREYJA_DEFECTS.md) | Adversarial source audit of `Freyja v2.0.7` motivating Beta-Binomial MDL support selection and covered-site identifiability equivalence classes |

---

## Subcommands (`bircon`)

| Subcommand | Role |
|---|---|
| `bircon primers` | BED-optional 5' read-start cliff detection ($Z_{\pm} \ge 15.0,\; f_{\text{start}} \ge 0.10$), MAPQ filtering (`--min-mapq 20`), boundary-spanning tagmentation soft-masking, mate-overlap cross-check, and primer-scheme inference |
| `bircon call` | Paired-molecule deduplicated, soft-mask-respecting, read-backed `cis`/`trans` codon & multi-nucleotide mutation (`MNM`) caller (supports SARS-CoV-2 `nt 13,468` `-1` frameshift, spliced influenza `M2`/`NS2`, and overlapping `PB1-F2`/`PA-X` products) |
| `bircon consensus` | Mixture-aware consensus caller (`--min-freq 0.75`, decoupled `--min-indel-freq`, `--no-consensus-indels`) with post-quality molecule-depth gating, IUPAC ambiguity records, contig-completeness tracking, and `is_sample_mixture` flagging |
| `bircon demix` | Two-part Beta-Binomial MDL sparse deconvolution (`bircon-sample-mixture/2`) with invariant-site `(p_bg, rho_hat)` estimation, dynamic covered-site `identifiability` equivalence classes (`member_lineages`), continuous novel-residual haplotype mass, segmented-virus constellation reconciliation, and multi-breakpoint `cis`/`trans` fragment linkage |
| `bircon gate-mosaic` | Hard workflow edge gate withholding chimeric mixture consensus FASTAs (`0`-byte output + `mosaic_calling_permitted: false`) upstream of whole-sequence recombination callers |

---

## Build & Test

```bash
# Build native CLI binaries (bircon and bircon-barcodes)
cargo build --release --workspace

# Run unit tests
cargo test --workspace

# Optional: build table-level WebAssembly ES-module bundle
cargo build --release -p bircon --target wasm32-unknown-unknown
wasm-bindgen --target web --out-dir bircon/pkg target/wasm32-unknown-unknown/release/bircon.wasm
```

---

## License

GNU Affero General Public License v3.0 or later (`AGPL-3.0-or-later`).
