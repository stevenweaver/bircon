# \*eon-Native Replacement for iVar + Freyja

Nov 21, 2026 · @Steven

Design and scoping for the BRC + Surveillance stack. Scoping only — no spoke repos edited, nothing pushed.

## Verdict

The replacement is worth building, but two thirds of the brief's premise does not hold, and one fact changes the hardest part of the design.

Three checks against the live stack:

1. **Freyja is not deployed.** It appears only in `src/brcpre/cli.py` and `triage.py` as a triage signal, and in two test files. No frozen workflow calls `freyja_variants` or `freyja_demix`. So there is nothing to replace — this is building demix capability we do not have, not swapping an implementation. That is a better project, but it is a different one, and it means no baseline to benchmark against on our own cohort.
2. **No primer trimming exists at all.** `ivar_trim` appears in no frozen workflow. Both production pipelines run bwa-mem, `samtools view`, split by reference, then `ivar consensus` and `ivar variants` with no primer handling anywhere. Every amplicon-overlap artifact the brief describes is therefore already in our published H5N1 and SARS-CoV-2 consensus sequences. This is the most urgent item in the brief and it is a gap, not a replacement.
3. **The EGGMAN packs cannot support the demix design as written.** `sars_cov2_wuhan` holds **11 profiles** as full consensus sequences in `profiles.fasta` (B, B.1.1.7, B.1.617.2, BA.1, BA.2, …); `influenza_a_8seg` holds **10** (EA1–EA4, NAm\_B313, NAm\_D1, NAm\_B36, NAm\_C2, …). The brief proposes MDL demix "over the EGGMAN pack's diagnostic SNP matrix". There is no such matrix in either pack, and 11 parental waves is three orders of magnitude coarser than the \~4,000 micro-lineages an UShER-derived barcode set resolves.

Point 3 is the real design decision and it is not a detail — it determines whether this tool can answer the wastewater question at all. It gets its own section below.

What holds up: the primer problem is real and unaddressed; the franken-consensus critique of `ivar consensus` on sewage is correct; the cis/trans phasing idea is genuinely novel against both iVar and Freyja and is the one piece here that no existing tool does; and codon-aware calling is a real gap with precedent in our own cawlign work.

My recommendation is to **split the brief into two projects** and not build one tool. Primer masking plus codon-aware variants and consensus is well-posed, high-value, and buildable now. MDL demix is blocked on a barcode decision that is Steven's to make, and should not start until it is made.

## What is actually live

Everything below was read off disk on 2026-11-21, not taken from the brief.

| Claim in brief | Verified state |
| --- | --- |
| Paths under `~/projects/programming/` | Correct — `brc-precomputed`, `brc-analytics`, `brc-surveillance` all present |
| `brc-analytics` on `feature/rhiztype-h5n1-integration` | Correct, HEAD `3098f762` |
| `brc-precomputed` branch | Actually `feat/production-nightly-and-eggman`, HEAD `974dfaf` |
| `brc-surveillance` | On `main`, HEAD `41ef45d` |
| EGGMAN at `<eggman-root>/bin/eggman` | Correct — arch-dispatch shim to `eggman-aarch64` |
| Packs `influenza_a_8seg` + `sars_cov2_wuhan` | Correct, plus a third: `sarbecovirus_wuhan` |
| Workflows use bwa-mem + iVar | Correct — `bwa_mem`, `ivar_consensus` 1.4.4, `ivar_variants` 1.4.4 |
| `ivar_trim` in the pipeline | **Absent** — no primer trimming in any frozen workflow |
| Freyja in the stack | **Absent** from all workflows; only a triage signal in `cli.py`/`triage.py` |
| H5N1 5,012 SRA runs | Ledger shows 6,545 runs / 17 studies in `cohort-h5n1-0.3dev`; 29,182 / 94 in `backfill-h5n1` |
| SARS-CoV-2 1,124 runs / 57 BioProjects | Ledger shows 2,609 runs / 84 studies in `cohort-sc2-0.3dev` |
| Pack holds a diagnostic SNP matrix | **No** — `profiles.fasta` holds 11 (SC2) and 10 (flu) full consensus sequences |

Pack manifests are richer than the brief implies, and this matters for the design. `sars_cov2_wuhan` is `pack_version` `2026.11-pango-sc2`, snapshot `2026-11-16`, with `is_segmented: false`, coding bounds 266..29674, and 10 named landmarks. `influenza_a_8seg` is `2026.11-genoflu-sra`, same snapshot, `is_segmented: true`, `forbid_intra_segment_recomb: true`, `ref_full_len` 13,136, 8 landmarks, plus keys the SC2 pack lacks: `locus_scopes`, `basal_trunks`, `ghost_relabel_rule`, `align_founder_keys`, `epi_founder_order`, `epi_founder_penalty`, `epi_certified_replacements`.

The SC2 manifest also records that **XDV is withheld for OOD validation** — 11 parental waves plus 11 X\* recombinant profiles in curation, with one held out. That is a ready-made held-out test case for any demix implementation.

The frozen SC2 workflow runs 19 steps; H5N1 runs 23 and already ends in a `rhiztype_multiseg` call. Both share steps 0–14 almost exactly. The pipeline shape we would be modifying is: paired input → reference fixup → `bwa_mem` → `samtools_view` → split by reference → `ivar_consensus` → `ivar_variants` → collapse → awk reshaping.

EGGMAN's current CLI takes FASTA only — `--fasta`, `--pack`, `--gamma` (default 7.0), `--min-snps` (default 5), `--p-thresh` (default 1e-4), with CSV and JSON output. It has no BAM, pileup or read-level input path at all. Anything read-level is new surface, not a flag on the existing binary.

## The pack-resolution problem

This is the decision the rest of the demix design waits on, and the brief's stated goal cannot be met as written.

The brief wants one declarative EGGMAN profile pack to serve both EGGMAN's recombination calling and lineage abundance deconvolution. The problem is that those two jobs want opposite things from a reference set, and no single curated pack satisfies both.

EGGMAN's packs are deliberately coarse and curated: 11 SC2 parental waves, 10 flu genotypes, each a full consensus sequence, each certified under a 4-gate guarded caller. Coarseness is a feature there — it is what makes a mosaic call stable and nameable, and what lets `forbid_intra_segment_recomb` mean something. Demix wants the opposite: a large, fine-grained, frequently updated set of lineage-defining allele vectors, because a wastewater sample's actual composition is a sparse mixture over recent micro-lineages, not over 2021 parental waves.

Demixing a 2026 sewage sample onto 11 parental profiles does not give a coarse answer. It gives a **wrong** one, because every genuinely circulating lineage is unrepresented, and L1-regularized fitting will distribute that unexplained mass across whichever parental profiles happen to share alleles with it. The residual term the brief asks for would absorb most of the sample, and the reported abundances would be artifacts of allele sharing.

Three ways out:

| Option | What it means | Cost | Honest assessment |
| --- | --- | --- | --- |
| **A. Coarse-only demix** | Demix onto the existing 11/10 profiles; report parental-wave composition and a large residual | Low — no new pack artifact | Answers "which parental backbones are present", not "which lineages". Defensible for flu genotype mixtures, near-useless for SC2 wastewater surveillance |
| **B. Hand-curated barcode matrix** | Curate a lineage × position × allele table ourselves from scratch, versioned on our snapshot cadence | High — permanent, recurring curation burden | Re-derives by hand what a public phylogeny already encodes. Not worth it |
| **C. Derive barcodes from Pango + UShER** | Compute the barcode matrix ourselves from `cov-lineages/pango-designation` and an UShER global tree, both pinned | Medium — we write and own the derivation | Same resolution as any other barcode set, from the primary sources, with the derivation auditable and ours |

**Recommendation: C.** The key point is that a lineage barcode set is not an original data product — it is a derivation. The chain is Pango lineage designations (a curated community repo with its own review process) → the UShER global phylogeny built on those designations → per-lineage defining-allele barcodes computed from that tree. Taking barcodes from a downstream tool means depending on the last and thinnest link in that chain when both upstream sources are public, versioned and independently citable.

So we go to the primary sources. Pin a `designation_release` and an `usher_tree_date`, walk the tree ourselves, and emit the barcode matrix as a pack sidecar. That gives full micro-lineage resolution, a deterministic and reproducible build, a citable upstream, and barcode semantics that are ours to audit rather than inherited from someone else's implementation choices.

**What this costs.** We own the derivation, and the hard part is the recombinant X\* lineages, whose defining allele sets are not simple root-to-node paths on the tree. Other implementations have accumulated quiet fixes in exactly that area which we will not inherit. This is real work and should be scoped as such, not as a scripting afternoon. It is also the part to test hardest, and the SC2 pack's withheld XDV gives us a ready-made case to test it on.

**On nomenclature.** The concern that a fine-grained barcode set splits naming away from EGGMAN's curated packs is real but small, and it is solved by a crosswalk from barcode lineages to EGGMAN profile labels rather than by discarding resolution. EGGMAN keeps naming mosaics over curated profiles; demix reports micro-lineages; a mapping table relates them. Two vocabularies at different resolutions, explicitly bridged, is the right architecture — collapsing them loses information in whichever direction you collapse.

**Option B, to be explicit about why not.** Hand-curating a four-thousand-lineage allele matrix and keeping it current is a standing obligation, and it would be re-deriving by hand what the UShER tree already encodes. C gets the same independence from downstream tooling at a fraction of the cost, because the derivation is mechanical once the sources are pinned.

**The flu caveat.** All of this is SARS-CoV-2 only — there is no Pango/UShER equivalent for H5N1. Flu demix falls back to option A over the 10 genotype profiles. For flu that is more defensible: reassortment among a small set of named genotypes is much closer to what the pack actually represents, and `forbid_intra_segment_recomb` plus per-segment genotype assignment is close to the real question. So the recommendation is C for SC2 and A for flu, which means the demix subcommand needs two modes rather than one.

## Spoke and repo ownership map

&#91;embedded content: stage ownership · 6 stages, 1 new crate\]

One new Rust crate owns the read-level work; everything already built stays where it is.

**Why a new crate rather than extending an existing spoke.** EGGMAN takes FASTA and reasons over whole sequences against curated profiles; adding BAM parsing, pileup, primer geometry and read-pair phasing to it would roughly double its surface and couple a stable certified caller to a fast-moving read-level codebase. `bushwhacker` is MDL over alignments for phylogenetic graph induction — the MDL machinery is conceptually adjacent but the data model is unrelated (site patterns across taxa, not allele depths at reference positions). `cawlign` is the closest in spirit and the right place to borrow codon-aware alignment logic from, but it is an aligner, not a variant caller.

So: a new crate, with EGGMAN's pack format as its reference-data contract and `cawlign`'s codon handling as a design reference. The pack format is the integration point, not a shared binary.

| Stage | Owner | Change |
| --- | --- | --- |
| FASTQ → BAM | Galaxy `bwa_mem` + `samtools_view`, driven by `brc-precomputed` | None |
| Primer detection and masking | New crate | New capability — nothing does this today |
| MNM / codon-aware variant calling | New crate | Replaces `ivar_variants` |
| Consensus with mixture awareness | New crate | Replaces `ivar_consensus` |
| MDL lineage demix | New crate, separate subcommand | New capability, blocked on the barcode decision |
| cis/trans mosaic disambiguation | New crate | New capability — no existing tool does this |
| Mosaic ancestry naming | `veg/eggman`, unchanged | Gains an upstream mixture guard |
| Schema and serving | `brc-analytics` | New `SampleMixtureResult` type |
| Dossier rendering | `brc-surveillance` | Consumes the new type; WASM build of the crate |

The `mixture flag gates this edge` note on the diagram is the most important structural point. Today's H5N1 workflow pipes consensus straight into `rhiztype_multiseg`, and the SC2 one would pipe into EGGMAN the same way. If 76.5% of wastewater runs are mixtures, then EGGMAN is being handed chimeric sequences and asked whether they are recombinants — a question it cannot answer correctly on that input. **The mixture flag must gate entry to mosaic calling, not just annotate the output.** That is a change to the workflow graph, not only a new tool.

## Design A — BED-optional primer cliff masking

This is the piece I would build first. It needs no barcode decision, it fixes a defect already in our published data, and it is the most tractable of the three.

**The signal.** Amplicon sequencing produces read 5' ends that pile up at a small number of fixed reference positions — the primer 3' termini. Shotgun WGS produces 5' ends that are approximately uniform. So let `s(i)` be the count of reads whose leftmost aligned base is position `i` (strand-separated: forward reads give left ends, reverse reads give right ends), and `d(i)` the local depth. The cliff statistic at position `i` is

```latex
Z(i) = \frac{s(i) - \mu_w(i)}{\sqrt{\mu_w(i) + \varepsilon}}
```

where `\mu_w(i)` is the mean start count over a window `w` (say 200 nt) excluding `i` itself. Under a Poisson null for shotgun data `Z` is approximately standard normal; at a true primer terminus it is enormous, because hundreds or thousands of reads begin at exactly the same base.

**Detection, not just masking.** Run `Z` genome-wide and take positions above a threshold as candidate primer termini. The *number and spacing* of those positions is itself the library-strategy classifier the brief asks for — a run with 90 sharp start positions spaced 300–400 nt apart is ARTIC-like regardless of what `LibraryStrategy` claims; a run with none is shotgun. This directly addresses the SRA metadata chaos without trusting any metadata field.

**Scheme matching when a BED is available.** Given a library of known schemes (ARTIC v3/v4.1/v5.3.2, Midnight, Swift, flu MBTuni12/13), score each by the fraction of its BED termini recovered within ±3 nt of a detected cliff. If the best scheme matches above some fraction, adopt its BED and use exact primer coordinates. Otherwise fall back to de novo masking at the detected cliffs. This is strictly better than today, where no BED is used at all.

**Masking rather than trimming.** iVar trims primer sequence off reads. I would instead mark the first `k` bases after each cliff as *ineligible for allele counting* while leaving them aligned, because trimming loses the mate-pair geometry that Design C needs. A soft mask keeps the read intact and only affects the pileup.

**Mate-overlap cross-check.** In a paired library, the overlapping region of a read pair is sequenced twice. If one mate carries the reference allele in its primer-derived region and the other carries the alternate at the same position, that is direct evidence of primer contamination rather than biology. Counting these disagreements gives an independent confirmation of each candidate cliff and a per-position contamination rate.

**Data structures.** A `Vec<u32>` of start counts per strand per reference position; a rolling-window mean maintained in one pass; cliff positions in a sorted `Vec<u32>` for binary search during pileup; the mask itself as a bitvector over the reference. All O(genome length), single pass over the BAM, negligible memory at these genome sizes.

**The failure mode I would plan for.** Amplicon dropout produces a sharp coverage edge that looks like a cliff but has no primer. Conversely, a genuine deletion at a primer site removes the cliff. The discriminator is that a primer cliff has high start density *with continuing coverage past it*, whereas a dropout edge has start density falling to near zero. Worth encoding explicitly, because getting it wrong masks real variants.

**Validation that would convince me.** Take runs where the scheme is reliably known from BioSample, hide that metadata, and check the detector recovers the right scheme. Then compare allele frequencies at amplicon-overlap positions before and after masking — the brief's claim is that true 100% variants are being dragged toward 50%, and that is directly measurable on our own cohort. If that effect is not visible in our data, the whole motivation weakens and we should know before building more.

## Design B — MDL lineage deconvolution

The MDL framing is the right one and it genuinely improves on Freyja's L1 penalty. The weight λ in an L1 problem is a free parameter chosen by cross-validation or by hand; under MDL the penalty is a code length, so the number of lineages is selected rather than tuned. That is the same argument BUSHWHACKER makes about topology, and it transfers cleanly.

**The model.** Let `B` be the barcode matrix, `B[l][j] ∈ {0,1}` for lineage `l` at defining position `j`; let `n_j` be the alternate-allele count at position `j` and `d_j` the depth. For an abundance vector `θ` on the simplex, the expected alternate frequency at `j` is `p_j(θ) = Σ_l θ_l B[l][j]`. Two-part code length over a candidate support `S ⊆ lineages`:

```latex
L(S, \theta) = \underbrace{\log_2\binom{|L|}{|S|} + |S| \cdot \tfrac{1}{2}\log_2 N}_{\text{model}} \; - \underbrace{\sum_j \log_2 \Pr(n_j \mid d_j, p_j(\theta))}_{\text{data}}
```

The model term charges `log C(|L|,|S|)` nats to name which lineages are present — the combinadic index, exactly BUSHWHACKER's device — plus a half-log-N per estimated abundance, the standard Rissanen parameter cost. The data term is the negative log-likelihood of the observed allele counts, Binomial or Beta-Binomial per position. Minimize over `S` and `θ` jointly; a lineage enters the support only if it buys more in likelihood than it costs to name.

**Critically, the model term must use the real `|L|`.** With C's vendored barcodes that is \~4,000 and `log2 C(4000, 5) ≈ 50` bits — a substantial, principled penalty. If someone later swaps in a pruned candidate set, `|L|` must still be the size of the set searched, not the size after pruning, or the penalty silently collapses and the method reverts to unregularized NNLS. This is the single easiest way to get this wrong.

**Overdispersion is not optional.** Wastewater allele counts are badly overdispersed relative to Binomial — PCR duplication, uneven amplicon efficiency, degraded template. A Binomial likelihood makes the data term enormous, which swamps the model term and admits lineages freely. Beta-Binomial with a per-run dispersion estimated from positions that are invariant across all barcodes is the version I would build. Freyja sidesteps this by not being likelihood-based; MDL cannot.

**Residual and novel haplotype mass.** Add one synthetic column to `B` representing "not explained by any known lineage", with a free per-position allele frequency. Its code length is the cost of transmitting those frequencies directly, which is high — so it only wins when a genuinely unmodelled haplotype is present. Its fitted mass is the reportable novel fraction, and it is also the honest escape hatch for option A: demixing 2026 sewage onto 11 parental profiles should produce a residual near 1.0, and that number is the method telling you the reference set is inadequate rather than silently fabricating composition.

**Optimization.** The support search is combinatorial. Forward stepwise selection — add the single lineage that most reduces total code length, stop when no addition reduces it — is adequate: true supports in wastewater are small (typically under 10), and the code-length objective is a natural stopping rule, unlike L1 where you must pick λ. Inner `θ` optimization at fixed support is a small constrained convex problem, solvable by projected gradient or EM in microseconds.

**The segmented flu case.** For `influenza_a_8seg`, with `forbid_intra_segment_recomb: true`, the right model is **one independent demix per segment**, then a joint consistency step. Each segment gets its own `θ`. If all eight segments return the same dominant genotype, the sample is clonal. If segment 4 says one genotype and segment 6 another at similar abundance, that is a reassortment signal — and this is exactly what the whole-genome approach cannot see, because concatenating segments forces one `θ` over a sample that does not have one. The per-segment profile of `θ` vectors is a genuinely more informative output than a single abundance vector, and it is where the flu side of this tool earns its keep even with only 10 profiles.

## Design C — cis/trans mosaic disambiguation

This is the most original idea in the brief and the one with no equivalent in iVar, Freyja, or EGGMAN as it stands. It is also the one with the hardest physical limit, and that limit should be designed around from the start rather than discovered later.

**The question.** A sample shows alleles from lineage A and lineage B. Two explanations: one recombinant virion carrying both (ISOLATE\_MOSAIC), or two separate virions co-occurring (SAMPLE\_MIXTURE). Consensus-level methods cannot tell these apart — the consensus looks identical either way — and that is precisely the confound in the brief, where a franken-consensus from sewage masquerades as a recombinant in EGGMAN.

**The test.** For a pair of lineage-defining positions `j1 < j2` both spanned by the same read or read pair, classify each spanning fragment by which lineage's allele it carries at each position. Build the 2×2 table of A/B at `j1` against A/B at `j2`:

- A true recombinant gives fragments that are consistently `A` at `j1` and `B` at `j2` — the off-diagonal is populated and the configuration is reproducible across fragments.
- A mixture gives fragments that are `A,A` or `B,B` — the diagonal is populated, because each fragment comes from one virion or the other.

Fisher's exact test on that table gives a per-pair linkage p-value; the sign of the association says which configuration. Aggregating over all informative position pairs gives a per-sample call with a confidence, and — for a recombinant — a breakpoint interval bracketed by the last cis-linked A position and the first cis-linked B position.

**The hard limit, stated plainly.** This only works for position pairs *within one fragment*. With 2×150 bp Illumina and a typical insert, that is roughly a 300–500 nt reach. Lineage-defining positions are often much further apart than that, and the most interesting SARS-CoV-2 recombination breakpoints are in spike, where defining sites can be kilobases apart. So:

- Many position pairs will have **zero** spanning fragments. The method must report `INDETERMINATE` for those, not guess.
- The achievable output is honest and useful but partial: a confident call where fragments reach, and an explicit statement of coverage where they do not.
- The fraction of lineage-defining position pairs that are physically linkable at our read lengths is measurable right now, from existing BAMs, before any code is written. **I would measure that first**, because if it is very low for SC2, Design C is a flu-and-dense-regions tool rather than a general one, and that changes how much it is worth investing.

**Why it still matters even when partial.** The gate on EGGMAN does not need a full breakpoint map. It needs to answer "is this consensus safe to call ancestry on?" A single strongly trans-linked position pair is sufficient evidence of a mixture to withhold the mosaic call. One informative pair protects the downstream result.

**Interaction with Design A.** This is why masking rather than trimming matters. iVar-style trimming removes primer-derived sequence from the read, which can remove exactly the span that linked two positions. Soft-masking keeps the fragment geometry intact while excluding contaminated bases from allele counting.

**Data structures.** One pass over name-sorted or position-sorted BAM with a mate cache; for each fragment, the vector of lineage-defining positions it covers and the allele at each; accumulate into a sparse map from position pair to 2×2 counts. Only pairs with both positions in the pack's defining set are tracked, so the map stays small.

## Contracts and provenance

**CLI.** Four subcommands on one binary, each independently useful:

| Subcommand | In | Out | Replaces |
| --- | --- | --- | --- |
| `primers` | BAM, optional BED library | Primer cliff report, inferred scheme, mask bitvector | Nothing — new |
| `call` | BAM, pack, optional mask | Variant table with MNM/codon annotation | `ivar_variants` |
| `consensus` | BAM, pack, optional mask | FASTA + per-base ambiguity and mixture flag | `ivar_consensus` |
| `demix` | BAM or variant table, pack, derived barcodes | Abundance vector, residual mass, cis/trans verdict | Nothing — new capability |

Splitting `primers` out as its own subcommand matters: it can run across the whole existing cohort as a pure audit, producing the evidence for whether primer contamination is really affecting our published data, without committing to any of the rest.

**Provenance.** Every output carries the existing `WorkflowProvenance` fields (`profile_pack`, `pack_version`, `snapshot_date`) plus four new ones: `designation_release` and `usher_tree_date` (the pinned Pango designation release and UShER tree snapshot the barcodes were derived from, both null for flu), `primer_scheme_inferred` (the detected scheme or `denovo` or `none`), and `mask_policy`. The first two are what make the barcode build reproducible and are non-negotiable.

**Schema.** `SampleMixtureResult` as a sibling of `PrecomputedResult`, not a field on it — they have different cardinality (one mixture result per run; EGGMAN results per sequence) and different lifetimes. Proposed shape:

```latex
\texttt{SampleMixtureResult} = \{\,\texttt{run\_id},\ \texttt{abundances}[\,(\texttt{lineage}, \theta, \texttt{ci})\,],\ \texttt{residual\_mass},\ \texttt{verdict},\ \texttt{n\_informative\_pairs},\ \texttt{breakpoint\_ci},\ \texttt{provenance}\,\}
```

where `verdict ∈ {CLONAL, SAMPLE_MIXTURE, ISOLATE_MOSAIC, INDETERMINATE}`. For segmented pathogens, `abundances` is per-segment and a `segment_concordance` field carries the reassortment signal.

`INDETERMINATE` must be a first-class value, not an error. Given Design C's reach limit it will be common, and a schema that cannot express "we could not tell" will push that uncertainty into a wrong binary call.

**Galaxy wiring.** The two frozen workflows share steps 0–14. Replacing steps 8 and 10 with two calls to the new tool is a small, surgical diff; adding `primers` before them and `demix` after is additive. Both existing `.ga` files stay structurally intact, which matters for the nightly runner.

**WASM.** `primers` and `demix` over a variant table are plausible WASM targets for client-side screening in `brc-surveillance`, following the existing `eggman-worker.js` pattern. `call` and `consensus` over a BAM are not — the input is too large to ship to a browser. Scope the WASM target to the table-level operations only.

## Phased plan and open decisions

&#91;embedded content: phased plan · 5 phases, 2 gates\]

The ordering inverts the brief. The brief leads with demix; I would do it last, because it is the only phase blocked on a decision and the only one whose value depends on an external data source.

**Phase 0 is the one I would start today.** Run a cliff scan across the existing H5N1 and SC2 cohorts and measure allele-frequency behaviour at amplicon overlaps. This writes no tool and commits to nothing. It answers whether the brief's central motivation — primer contamination dragging true variants toward 50% — is actually visible in our data. If it is, Phase 1 is justified by evidence from our own cohort rather than by argument. If it is not, we have saved the whole effort. Either way we learn something about data we have already published.

**Open decisions for Steven:**

1. **The barcode question (blocks Phase 4).** Option A, B, or C from the pack-resolution section. My recommendation is C for SC2 with a crosswalk to EGGMAN labels, A for flu. This is the one real decision; everything else is sequencing.
2. **Does Phase 0's result gate Phase 1?** I would say yes — but if the primer gap is considered self-evidently worth fixing regardless of measured effect size, Phase 1 can start in parallel.
3. **Naming.** The brief asks for a name in the \*eon/EGGMAN family. Options worth considering: something in the EGGMAN family since the pack format is the shared contract, or a standalone name since this is a read-level tool and EGGMAN is a sequence-level one. I would lean standalone — coupling the names implies a coupling of release cycles we would not actually want. Worth noting the existing family already has a four-way `rhiz*` collision problem; adding a near-homonym to EGGMAN would repeat that mistake.
4. **Is `brc-precomputed` the right driver?** It is on `feat/production-nightly-and-eggman`, not a release branch. Adding four new tool invocations to the nightly runner while that branch is in flight needs a merge plan.
5. **Who owns the new crate?** It is not obviously any current spoke's. A new tab, or an existing owner taking it on, should be settled before code exists rather than after.

## Risks and what I would not build

**Where this is weaker than what it replaces.**

iVar is battle-tested across five years of SARS-CoV-2 surveillance, and a fresh implementation of consensus calling will have edge-case bugs it worked out long ago — indel representation, ambiguity codes at low depth, behaviour at coverage boundaries. Replacing it means owning those cases ourselves. Since we are not treating iVar as a reference, we cannot discharge that risk by diffing against it: it has to be discharged against a truth set we build, which is more work and a higher standard.

The same applies to demix. There is no in-house baseline and we are not adopting an external tool's output as one, so correctness has to be established against known mixture proportions — published spike-in series where the answer is known by construction. That is the right standard regardless, but it means demix cannot be validated on our own cohort alone, because our cohort has no ground truth.

**What I would not build.**

I would not hand-curate a barcode matrix. The recurring cost is real and permanent, and it re-derives by hand what a pinned Pango release and UShER tree already encode.

I would not build demix before phases 0–3. It is the most interesting part of the brief and the least ready: it depends on an unmade decision, an external data source, and a validation set we do not yet have.

I would not put the MDL demix into the WASM build. Client-side screening of a variant table is reasonable; running a combinatorial support search in a browser is not.

**Validation gates before anything replaces anything in production:**

- [ ] Phase 0 shows measurable AF drag at amplicon overlaps in our own cohort
- [ ] Primer scheme detector recovers the right scheme on runs where BioSample records it, with metadata hidden
- [ ] New consensus matches a hand-built truth set of high-depth single-lineage isolates, where the correct base is unambiguous at every position
- [ ] Every consensus disagreement against that truth set is individually reviewed and explained, not tolerated as an aggregate error rate
- [ ] New variant caller reproduces known variants in those same isolates, with MNM groupings inspected by hand
- [ ] Barcode derivation from a pinned Pango release plus UShER tree rebuilds byte-identically on a second machine
- [ ] Derived barcodes reproduce the defining allele sets of a sample of lineages checked against their pango-designation records
- [ ] Demix reproduces known proportions on a published spike-in series with ground-truth mixture fractions
- [ ] cis/trans verdict correctly separates a simulated recombinant from a simulated co-infection
- [ ] XDV, withheld in the SC2 pack for OOD validation, is correctly handled as novel rather than forced onto known profiles

The last one is worth calling out: Sergei already built a held-out case into the pack. It is the right OOD test for the residual-mass term and it costs nothing to use.

**The honest summary.** The brief describes one tool; the work is really two projects with different readiness. Primer masking and codon-aware calling fix a defect that exists in our published data right now and need no decisions from anyone. MDL demix is a research project with a dependency on a barcode decision and no validation set in hand. Running them as one effort means the ready half waits for the blocked half.
