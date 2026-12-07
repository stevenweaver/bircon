# What is actually wrong with iVar 1.4.4

> Method: 83 candidate findings, each put to 3 independent adversarial refuters;
> 2 of 3 had to fail to refute. Claims use the refuters' NARROWED wording.
> Scope: `andersen-lab/ivar` `v1.4.4-2-g076fdc7` (read-only source audit).

*Code review · for scoping a replacement*





**Scope:** `andersen-lab/ivar` `v1.4.4-2-g076fdc7` (read-only source checkout)

**Pipeline reviewed against:** bwa-mem → samtools view → split by reference → `ivar consensus` → `ivar variants`. No primer trimming.

**Pathogens:** SARS-CoV-2, influenza A (8 segments). Wastewater, frequently multi-lineage.

**Method:** 83 candidate findings, each put to 3 independent refuters; 2 of 3 had to fail to refute. Claims below use the refuters' *narrowed* wording, not the original. Every citation re-read in the checkout.

**Date:** 2026-11-21



iVar is not broken in the way a crash is broken. It is **under-specified in exactly the regime you run it in**: the consensus caller resolves multi-lineage mixtures to a plurality base with no ambiguity marker and no phasing, and it gates coverage on *raw* mpileup depth rather than quality-passing depth — so low-quality regions return confident bases instead of N.


Three defects affect your output today; all three are in the consensus path, all three are silent, and none is a bug you could have noticed from iVar's stderr. The rest of the serious material (segfaults, heap overflows, data loss) lives in `ivar trim`, `trimadapter`, `filtervariants` and `removereads` — code your pipeline never executes.


**For a replacement:** the design-level items in §4 are the specification. The implementation bugs are not worth porting around — they are worth leaving behind.

## Bottom line by severity

*Severity after refutation. Several original "high" ratings were downgraded by 2 of 3 refuters; those downgrades are reflected here and noted in the entries.*

| Area | Affects us now | Worst confirmed consequence |
| --- | --- | --- |
| **Consensus math on mixtures** | Yes — design | Chimeric sequence carried by no real virion, unmarked |
| **Consensus depth/quality gating** | Yes — bug | Confident base from a handful of reads at nominal depth 200 |
| **Consensus length/coordinates** | Conditional | Silent 1-base drop; 5′/3′ truncation if `-aa` ever absent |
| **Variant PASS statistics** | Yes — annotation only | PASS uninformative at fixed non-reference sites |
| **Codon / AA annotation** | Only with `-g` | Wrong AA identity and position; segfault on name mismatch |
| **Primer trim / adapter / filtervariants** | No | Segfaults, heap overflow, silent read loss |
| **Test coverage & CI** | Indirect | `-m` gate untested; CI likely never ran |

## What bites us today

Defects reachable by the pipeline exactly as configured: `ivar consensus` and `ivar variants`, no `-g`, no `-r`, no trimming. Ordered most severe first. The last line of each entry answers whether it is already in published H5N1/SC2 consensus data.

**[A1]**
### Default `-t 0` collapses a multi-lineage mixture to the plurality base, with IUPAC codes only on exact integer depth ties


`High` `Methodological` `By design`


```
`src/ivar.cpp:437` `g_args.min_threshold = 0;` — consensus default

`src/call_consensus_pileup.cpp:120-123` `cur_threshold = threshold * total_max_depth` → 0

`src/call_consensus_pileup.cpp:124-135` ambiguity loop; first disjunct `max_depth In published data: yes, if any consensus was generated at default `-t`.
This is the single highest-value thing to check. Grep your wrapper for an explicit `-t`; absent one, every mixed site in every wastewater consensus is a silent plurality call. Mitigation is pipeline-side only — set `-t 0.5`+ for ambiguity codes, or treat consensus as unusable for mixtures and work from `ivar variants` frequencies.

**[A2]**
### The `-m` depth gate tests raw mpileup depth, so a position with almost no quality-passing bases still gets a confident base instead of N


`High` `Implementation` `Inconsistent w/ variants`


```
`src/call_consensus_pileup.cpp:200` `mdepth = stoi(cell);` — mpileup column 4, raw

`src/call_consensus_pileup.cpp:222` `if (mdepth >= min_depth)` — gate

`src/call_consensus_pileup.cpp:223` quality filtering happens *inside* the branch

`src/allele_functions.cpp:140` `if (q >= min_qual)` — the actual filter

Contrast `src/call_variants.cpp:120` `if (pdepth In published data: yes, wherever coverage is low-quality rather than low-depth.
Check the mpileup `-Q` flag in the wrapper. This is the mechanism by which bad regions come back as confident bases rather than N.

**[A3]**
### A position whose only quality-passing allele is a deletion token emits zero characters — no N, no gap — shortening the consensus by one


`Medium (downgraded)` `Implementation`


```
`src/call_consensus_pileup.cpp:25` `if (ad.size() == 0) return t;` — gap path, runs *before*

`src/call_consensus_pileup.cpp:26` `format_alleles(ad);` → `:6-11` erases every allele whose `nuc[0]=='-'`

`src/call_consensus_pileup.cpp:52-54` `t.nuc=""`, then `for (i ` deletion token, `ad` is non-empty, so the early-return gap path at `:25` is skipped. `format_alleles` then erases the `'-'` allele, leaving an empty vector, and the function returns an **empty string** — written at `:194` as zero characters. An all-low-quality position with no indel token would correctly emit N. The `.qual.txt` loses the same character, so the two files stay length-consistent and nothing flags it.


**Refuter correction applied — original overstated:** The original framed this as a general frameshift affecting all downstream codons, and claimed a discontinuous length change as a deletion crosses 50%. **All three refuters rejected that framing and I have dropped it.** The `'*'` deletion-span case (`:150` suppressing output when `n=='*'`) is *intended* deletion behaviour, not a defect; deletions legitimately shorten a consensus. The real, narrow defect is the one-base drop above, where a base that exists in the reads vanishes with no N. The 50/50 threshold claim was never checked and I am not asserting it.


> In published data: possible but rare.
Needs every base at a position below `-q` with a deletion token present — plausible in indel-rich or homopolymer regions of low-quality wastewater libraries, not common. Detectable cheaply: assert consensus length against reference length per segment. That assertion is worth adding regardless, because it also catches A4.

**[A4]**
### Leading and trailing uncovered positions are never padded; "Reference length" is a count of input lines, so the loss is invisible


`Medium` `Methodological` `Depends on `-aa``


```
`src/call_consensus_pileup.cpp:214-215` `if (prev_pos == 0) prev_pos = pos;` — "No -/N before alignment starts"

`src/call_consensus_pileup.cpp:216-220` gap-fill only between lines

`src/call_consensus_pileup.cpp:240` writes only `"\n"` — no 3′ padding

`src/call_consensus_pileup.cpp:244` `"Reference length: " In published data: only if any mpileup invocation lacked `-aa`.
You are protected as long as every call uses `-aa` with no region restriction. Verify in the wrapper, then add the per-segment length assertion. Note the related trap: after splitting by reference, a segment with no reads yields an empty or absent record, not an all-N segment.

**[A5]**
### PASS compares ALT against the REF count only, so at fixed non-reference sites a handful of error reads is declared significant


`Medium (downgraded)` `Methodological` `Annotation only`


```
`src/call_variants.cpp:158-159` `kt_fisher_exact((err*mdepth), (1-err)*mdepth, it->depth, ref_it->depth, ...)`

`src/call_variants.cpp:125-133` when REF absent, a synthetic allele with `a.depth = 0` is pushed → n22 = 0

`src/call_variants.cpp:3` `const float sig_level = 0.01;` — hard-coded, no CLI option
```


**Wrong output:** The observed row is (ALT_DP, REF_DP), not (ALT_DP, depth − ALT_DP), so PASS tracks *how much REF is present* rather than total depth. At any position where the sample is 100% non-reference — every lineage-defining SNP relative to Wuhan-Hu-1, any flu segment on a divergent reference — REF_DP is 0 and a minor allele that merely clears `-t 0.03` gets a tiny p-value. At a genuine 3-allele mixture the minor allele is tested against only the REF fraction, never the dominant alt, so p-values are systematically too small.


**Refuter corrections applied:** Downgraded from high to medium: PASS is an annotation column, it filters no rows, and the `-t` frequency floor and `min_depth` both run first. The original's specific p-values (2.4e-8, 0.31, etc.) were hand-computed and both refuters flagged them as approximate — **I am not reproducing them**; the mechanism is what holds. The original also asserted no test covers a REF-absent site; one refuter declined to confirm that, so I state it as unverified.


Two compounding defects in the same expression, both confirmed in the checkout. **(a)** `:157` `err = pow(10, (-1 * (it->mean_qual) / 10));` — `mean_qual` is `uint8_t` (`allele_functions.h:13`), so this is integer division: Q37 → 1e-3, not 2e-4. Error is quantised to whole decades, always overstated, by up to ~8×. On binned NovaSeq qualities every bin is mis-mapped. **(b)** `kt_fisher_exact` takes `int` args, so `err*mdepth` is floored; below depth 1/err the null expects *zero* errors and PASS degenerates to a read-count rule, with a discontinuity where `err*mdepth` first reaches 1. The project's own fixture encodes this: `tests/test_variants_reverse_strand.cpp:36` expects PVAL 0.000290613, which is P(X=0) with n11=0.


> In published data: yes — every PASS flag in every variants TSV is computed this way.
Nucleotide-level POS/REF/ALT/ALT_FREQ are unaffected. Treat PASS as uninformative for your use and filter on ALT_FREQ, ALT_DP and strand yourself. Do not use PASS as the iSNV acceptance criterion: it is uncorrected across ~30 kb per sample (and ×8 for flu) at a hard-coded α of 0.01 that `docs/MANUAL.md:165` wrongly documents as 0.05.

**[A6]**
### TOTAL_DP means different things on different rows of the same file; ALT_RV is always 0 for indels


`Low–Medium` `Usability` `Implementation`


```
`src/call_variants.cpp:14-30` `get_frequency_depth` returns `total_depth` (raw `mdepth`) for `'+'/'-'`, `pos_depth` (post-`-q`, gaps excluded unless `-G`) for SNVs

`src/call_variants.cpp:150` both printed under one header `TOTAL_DP` (`:52`)

`src/call_variants.cpp:158` the Fisher test always uses raw `mdepth`

`src/allele_functions.cpp:113` `transform(... ::toupper)` precedes `:119` lowercase strand test
```


**Wrong output:** Two separate confirmed items. **(a)** Within one position, an SNV row and a deletion row report different TOTAL_DP, and neither equals the depth the p-value used — so p-values cannot be recomputed from the TSV. SNV ALT_FREQ denominators exclude deleted reads by default, inflating AF inside a mixed deletion. **(b)** Because the indel string is uppercased at `:113` before the lowercase strand test at `:119`, `forward` can never go false for an indel: **ALT_RV is identically 0 for every insertion and deletion row**. SNV strand counts are unaffected.


> In published data: yes, both.
Consequence is bounded: the indel ALT_RV column is meaningless, so any strand-based QC on SC2 lineage-defining deletions (ORF1a 3675-3677, S 69-70, 144) or flu NA/NS deletions in your TSVs is wrong. iVar applies no strand filter itself, so calls are unaffected.

## What would bite us if we changed configuration

Real, confirmed defects that the current setup happens to dodge. These are the constraints on any change to the pipeline — each one is a reason a plausible next step is unavailable.

**[B1]**
### Adding quality trimming via `ivar trim -q` with no BED segfaults on the first read


`Blocks a remediation path` `Implementation`


```
`src/trim_primer_quality.cpp:554-560` `primers` populated only `if (!bed.empty())`

`src/trim_primer_quality.cpp:649` `get_overlapping_primers(...)` called unconditionally for every read

`src/trim_primer_quality.cpp:405` `int high = primers.size();` → 0

`src/trim_primer_quality.cpp:356-359` `while (low Not in published data — no trim step runs.
Recorded because it disqualifies the natural remediation.

**[B2]**
### Primer BED column 1 is parsed and never used: all primers apply to every reference


`Blocks flu trimming` `Methodological`


```
`src/primer_bed.cpp:65-67` stores the chrom column; `src/primer_bed.cpp:5` exposes `get_region()`

`src/trim_primer_quality.cpp` — 859 lines containing no reference to `core.tid`, `target_name` or `get_region`

Matching is purely positional: `:396-402`, `:412-413`, `:426-427`, `:440-441`
```


On a multi-reference BAM a primer listed for segment 1 soft-clips reads on segments 2–8 that start at the same coordinate, destroying real template. For 8-segment influenza A, where all segments start at position 1 and primer sites cluster at the termini, this is the single biggest reason your flu pipeline cannot simply adopt `ivar trim`. Your per-reference split would mask it only if you also split the BED per segment — which iVar's docs never mention.


**Refuter note:** Refuters trimmed "essentially every segment" to the accurate narrower statement: mis-clipping requires a read start falling inside another segment's primer interval with a matching strand. Also one citation in the original was wrong — `remove_reads_from_amplicon.cpp` does not call `get_region`; there is no `get_region` consumer anywhere in `src/`.


> Not in published data.
Hard constraint on ever adopting iVar trim for flu.

**[B3]**
### Enabling `-g`/`-r` for AA annotation: segfault on contig-name mismatch, plus wrong codons and AA positions


`Medium` `Both`


```
`src/ref_seq.cpp:45,105` `seq = fai_fetch(...)` — never NULL-checked before `*(seq + ...)` at `:80,:90,:137,:147`

Contrast `src/ref_seq.cpp:28-30` — `get_base` *does* guard with `if (seq)`

`src/ref_seq.cpp:205` `gff.query_features(pos, "CDS")`; `src/parse_gff.cpp:153-163` matches by coordinate only, ignoring seqid

`src/ref_seq.cpp:159` `codon[alt_pos - 1 - codon_start_pos] = alt;` — no bounds check on a `new char[3]`
```


I verified the guard asymmetry directly. Because `get_base` silently falls back to the mpileup base when the contig is missing, a run *looks healthy* until the first variant lands inside any GFF CDS — then `fai_fetch` returns NULL and `ivar variants` takes SIGSEGV. Trigger: BAM header says `MN908947.3` while `-r` says `NC_045512.2`, or flu segments named differently across BAM / FASTA / GFF. For your 8-segment split, **name consistency across all three becomes a hard requirement**, and `query_features` ignoring seqid means a multi-segment GFF annotates variants against whichever segment's CDS overlaps that coordinate.


Three further annotation defects, all confirmed, all `-g`-only:


- **No phasing.** `call_variants.cpp:170` passes a single `char alt`; `ref_seq.cpp:159` substitutes exactly one base into the otherwise-reference codon. Two real changes in one codon become two rows, each with the wrong AA. Refuters correctly narrowed this: the rows are accurate as single-site effects and are only wrong when the changes are in *cis* — and phasing is not recoverable from a per-position pileup anyway. Medium, not high.

- **No exon joining.** Nothing in `src/` joins features sharing an ID or Parent. POS_AA restarts at 1 per CDS segment (`ref_seq.cpp:232-238`), so flu M2 (join ~26..51 + ~740..1007) and NS2/NEP get exon-2 numbering from 1. Refuters corrected one detail: junction codons are N-padded by the bounds guard at `:72-92`, giving X, *not* codons fabricated from intron bases.

- **POS_AA ignores phase and edit offset.** `ref_seq.cpp:230-239` uses neither `get_phase()` nor the `edit_offset` that `get_codon` applies, so POS_AA disagrees with the codon on its own row — 1/3 of positions at phase 1, 2/3 at phase 2. Standard SC2 and flu GFFs are mostly phase 0, which limits this.



> Not in published data — you run bare `ivar variants`.
With no `-g`, the GFF_FEATURE…POS_AA columns are all NA (`src/ivar.cpp:403-405`) and none of this reaches you. The flip side: **you have no usable AA annotation for the spliced flu products at all**, and turning `-g` on would not give you correct ones.

**[B4]**
### Operational failure modes that exit 0


`Medium` `Implementation`


```
`src/call_consensus_pileup.cpp:166-167` and `src/call_variants.cpp:39` — output `ofstream`s opened with no `is_open()`/`fail()` check anywhere

`src/ivar.cpp:391-395`, `:470-474` — unknown option or missing option argument → `print_usage(); return 0;`

`src/ivar.cpp:672-676` — unknown subcommand → usage, `res` still 0 from `:288`

`src/ivar.cpp:424,482` — only `isatty()` is tested, never whether data arrived

`src/ivar.cpp:446,449` — consensus `-t`/`-c` via `atof`, no clamp (contrast variants `:420-423`)
```


These compound into one class: **a green job with missing or empty output.** An unwritable or nonexistent `-p` directory streams the whole mpileup into a failed stream, prints the normal "Reference length" summary, and exits 0. Empty stdin from a failed upstream `samtools mpileup` yields `>Consensus_..._threshold_0_quality_20\n\n` — a header with a zero-length sequence — and exits 0. A mistyped flag (`-Q 20` for `-q 20`, or `ivar consenus`) prints help to stdout and exits 0. A percent-style `-t 50` produces an all-N consensus and exits 0; a typo'd `-t 0.5O` parses as 0, i.e. silently back to A1.


**Refuter correction applied:** Refuters downgraded these from high to medium throughout: each is operator or environment error rather than a data-dependent bug, and `set -o pipefail` plus a downstream output-existence check catches all of them. One claim in the original was wrong and is dropped — missing *required* arguments do return −1 (`:399-401`, `:478-480`); it is unknown flags and bad subcommands that return 0.


> In published data: would appear as a missing or empty file, not as wrong numbers.
Your per-segment split makes the empty-input case routine — a flu segment with no reads legitimately produces a zero-length "successful" consensus. Worth an explicit non-empty assertion per segment. Also worth checking: if the split BAMs keep the full 8-SQ header and mpileup runs `-aa`, iVar concatenates all 8 references into *one* FASTA record (`call_consensus_pileup.cpp:191` discards the reference column; one header at `:170-175`). Reheader on split, or use `-r SEG`.

**[B5]**
### Subcommands with memory-safety defects that you never invoke


`Low for us` `Implementation`


- `ivar trimadapter` — `suffix_tree.h:10` `MAX_SIZE = 300`; `suffix_tree.cpp:139-143` fills `str_ind[MAX_SIZE]` from read+adapter with no length check. Stack corruption once read + adapter + 2 > 300, i.e. certain on 2×300 MiSeq. Non-ACGTN characters give `alphabet.find` = npos used as an index. Paired-end (`-f2`) is a silent no-op (`:272-277` has no body). Undocumented — absent from `print_usage` (`:52-54`) but dispatched at `:641`.

- `ivar filtervariants -f ` — `ivar.cpp:584-596` reallocs `*files` (i.e. `files[0]`, a filename string) instead of the pointer array; heap overflow past 100 entries. Separately it rejects iVar's own output: `get_common_variants.cpp:3-7` has `NUM_FIELDS = 19` against the 20-column header at `call_variants.cpp:41-61`, and `:24-29` reads `fields[19]` out of bounds. **The only cross-replicate filter in iVar is dead.**

- `ivar removereads` — `ivar.cpp:545` passes `g_args.region`, which no removereads option ever sets; `remove_reads_from_amplicon.cpp:45-55` then defaults to header reference 0. On a multi-segment BAM, output contains only segment-1 reads.

- `ivar trim` defaults — `trim_primer_quality.cpp:638` divides by `read_itr` with no zero guard: SIGFPE on a header-only BAM (routine for a zero-read flu segment). `iterate_aln` (`:531-543`) increments before dereferencing, so `alns[0]` — the first read — is never processed; the 1001st is also lost. Per-read CIGAR leak at `:85-88` never freed by callers `:695-700`, `:733-737`.



> Not in published data.
Listed so none of these is mistaken for an available building block.

## Methodological vs implementation

The distinction that matters for scoping: design problems are specification for a replacement; bugs are not worth porting around.

### Design-level — a reimplementation must decide these differently


**1. Mixtures need an explicit model.** iVar's consensus is per-site plurality with optional threshold-based IUPAC. There is no phasing, no haplotype state, no notion that a wastewater sample *is* several genomes. For multi-lineage input the right output is not a sequence at all — it is per-site frequencies plus an abundance estimate. Any replacement should refuse to emit a single consensus for a mixture, or emit it only with explicit ambiguity and a mixture flag.


**2. "Depth" must mean one thing.** iVar uses raw depth for the consensus gate, post-quality ungapped depth for SNV frequencies, raw depth for indel frequencies, and raw depth in the Fisher test — four denominators, one `TOTAL_DP` column. Pick one definition, report it, and use it everywhere.


**3. Indels should not be quality-exempt.** `allele_functions.cpp:120` assigns `q = min_qual` to every indel because mpileup gives no insertion qualities. That is a real limitation, but the consequence — indel alleles from quality-failed reads surviving a `-q` cull that removes the base calls around them — drives A3 and the indel/SNV denominator split. A replacement should derive indel support from alignment-level evidence, not a synthetic constant.


**4. The variant null model is wrong for amplicon mixtures.** The test is a 2×2 Fisher against a fabricated second sample of expected errors, with `err` taken from the ALT allele's own mean quality. No overdispersion, no PCR-duplicate or amplicon-level term, and strand counts are collected and printed but never tested. Mean-Phred averaging (`allele_functions.cpp:162-164`) also understates error by Jensen's inequality. For overdispersed amplicon data, use a beta-binomial or an empirical error model, and actually test strand.


**5. Coordinates must be reference-anchored.** iVar's consensus length is "number of mpileup lines seen." A replacement should take the reference, emit reference length by construction, and make that invariant checkable.


**6. Annotation needs the transcript, not the CDS interval.** Per-site codon substitution into a reference codon, no exon joining, phase ignored in POS_AA, `"CDS"` matched as an exact string so mat_peptide is unreachable. Spliced flu products (M2, NS2/NEP) and ribosomal slippage (ORF1ab) cannot be expressed in this model at all — the only mechanism is the `EditPosition`/`EditSequence` insertion hack, which cannot represent a −1 slip or a splice.

Implementation bugs — **just broken, no design content**: the A3 ordering defect; `toupper` before the strand test killing indel ALT_RV; integer division in the Phred conversion and the `int` truncation of the Fisher cells; the unchecked `fai_fetch` NULL and missing bounds guard in the alt-codon path; `case 'k'` falling through into a dead `case 'g'` (`ivar.cpp:466-469`; `'g'` is not even in `consensus_opt_str` at `:247`); the per-allele `new double[2]` leaked by the `continue` at `call_variants.cpp:136-137`; the stringstream `clear()`-not-`str("")` growth at `call_consensus_pileup.cpp:179,236`; every item in B5. None of these is a tradeoff. They are the signature of code without sanitizer or valgrind coverage.

### Provenance: how much of this is actually tested


I verified these against the build files directly, and they bear on how much confidence the version number carries.


**The `-m` gate has zero test coverage.** Both callers of `call_consensus_from_plup` in `tests/` pass `min_depth = 0` (`test_consensus_min_depth.cpp:44,47,50` — the test *named* min_depth — and `test_consensus_seq_id.cpp:41,43,46`), against a fixture whose depth never exceeds 3. So `:222` is always true and the else branch at `:228-235` never executes. The N-masking your consensus quality depends on would pass `make check` if it were deleted.


**Dead code confirmed.** `grep -c vcf_writer src/Makefile.am` → 0: there is no VCF output, and `vcf_writer.cpp` is an unlinked stub with its own `main`. `grep -c test_ref_seq tests/Makefile.am` → 0: the ribosomal-slippage codon tests are never built, and inside that file every check is `num_success = ...` rather than `+=`, so only the last assertion would count.


**No fixture has more than one contig.** All mpileups, the reference FASTA and both GFFs use seqid `test`. Multi-segment concatenation and seqid-blind GFF annotation — the two defects most relevant to your 8-segment flu work — are structurally invisible to the suite.


**CI probably never ran on this version.** `.github/workflows/ccpp.yml:16` targets `ubuntu-22.04` (changed by HEAD `076fdc7`) while `:23` installs `gcc-7`, which jammy does not package; and only `CC` is pinned, never `CXX`, so the C++ would build with the runner's default g++ anyway. Treat "v1.4.4 passed CI" as unsupported.

## Not confirmed — checked and dismissed

Raised during review, then killed or materially narrowed by refuters. Recorded so you know each was examined rather than missed.

- **Consensus output is not reproducible across re-sorted BAMs.**
False. `std::sort` instability does not affect emitted bases — all equal-depth alleles are merged regardless of order. Only averaged quality can differ in the last floating-point digits.

- **The deletion-token drop causes a frameshift in all downstream codons.**
Overstated. It is a one-base drop; deletions legitimately shorten a consensus, and the majority-`'*'` case is intended behaviour, not a defect.

- **Insertion-length mixtures fabricate an insertion no read supports.**
Narrowed to near-nothing. The emitted sequence is the plurality or shared-prefix allele. The integer truncation of the gate is under one read. I also found the original mis-stated the denominator: `:120` uses `total_indel_depth`, not `total_max_depth`, for offsets i>0.

- **The stringstream leak retains the whole 8-segment pileup and causes OOM with truncated output.**
Overstated. Memory grows with one invocation's pileup text only, and the split-by-reference pipeline prevents cross-segment accumulation. The ~1 GB figure needs ~20,000× depth; samtools' default `-d` is 8000.

- **`-g` is silently accepted and ignored by `ivar consensus`.**
Wrong direction. `'g'` is absent from `consensus_opt_str`, so getopt rejects it. The real defect is only the `case 'k'` fallthrough into dead code.

- **Uncorrected α implies hundreds of false PASS calls per sample.**
Does not follow. PASS is only evaluated on alleles already past `-t` and `min_depth`, and annotates rather than filters. The documentation error (0.05 vs the hard-coded 0.01) is real; the inflated count is not.

- **`-x` underflow corrupts `max_primer_len` and reroutes all paired reads.**
False. The unsigned wrap cancels in `get_length() = end - start + 1`, so `max_primer_len` and `isize_flag` stay correct. One edge primer becomes unmatchable; that is all.

- **The per-read CIGAR leak explains the upstream "2-hour runtime" reports.**
Unsupported speculation, dropped. The leak is real at ~32 B per mapped read; the causal link to those reports is not.

- **Malformed BED lines reliably flip `isize_flag` for every read.**
Overstated. `start`/`end` are indeterminate, so downstream behaviour is undefined, not predictably bad. Also the uninitialised case needs fewer than 5 columns, not fewer than 9, and short lines do warn (`parse_gff.cpp:40`).

- **The quality window's `uint8_t` truncation is a latent overflow.**
Unreachable, dropped. The shrinking 3′ window (4→1) is real but a minor, arguably intentional boundary effect.

- **Empty-nuc alleles from `'#'`/`' '` desync the quality string.**
The desync does not occur for well-formed pileups. The empty-ALT row is real but dormant: it needs `--reverse-del` or spliced alignments, and bwa-mem emits no N CIGAR ops.

- **`vcf_writer.cpp` is non-compiling and would be UB.**
Overstated. The missing return is a warning; `rec->rid = rec->rid` is a harmless typo. It is dead scaffolding with no runtime impact — provenance only.

- **The `-f` amplicon filter is a no-op for single-end reads and loses data silently.**
Both halves narrowed. With `isize == 0` it checks a zero-width point at the read end — weak, not vacuous. And the run prints a strand warning plus a "100% ignored" summary, so the loss is noisy.

- **The test suite's indel assertions are why upstream #96/#126 stay open.**
Unverifiable causal claim, dropped. The tests do lock in the documented indel behaviour, which is a maintenance cost; the inference about maintainer motive is not supported.

- **Upstream issue numbers and their open/closed status.**
Several refuters declined to confirm these, and I did not fetch GitHub for this review. Every claim above rests on the checkout alone; treat issue references in the source material as unverified.


All citations verified by direct read of `andersen-lab/ivar` at `076fdc7`. Nothing in that tree was edited, built or executed. Severity ratings are post-refutation and differ from the original candidate set where noted; disagreements between refuters and the original claim are stated rather than resolved silently.
