# What is actually wrong with Freyja 2.0.7

> Method: 77 candidate findings, each put to 3 independent adversarial refuters;
> 2 of 3 had to fail to refute. Claims use the refuters' NARROWED wording.
> Scope: `andersen-lab/Freyja` `v2.0.7-31-gc45dc57` (read-only source audit).

*Code review · for scoping a replacement*

**Scope:** `andersen-lab/Freyja` `v2.0.7-31-gc45dc57` (read-only source checkout). 4,478 lines of Python. Nothing in that tree was edited, built or executed; cvxpy was not installed and the test suite was not run.

**Method:** 77 candidate findings, each put to 3 independent refuters; 2 of 3 had to fail to refute. Claims below use the refuters' *narrowed* wording, not the original. Line numbers were re-checked against the file and differ from the candidate findings by ±1–3 lines in places; the numbers here are the verified ones.

**Why this audit exists:** we do not deploy Freyja — it appears only as a triage signal in our code. This is (a) a catalogue of what is wrong and (b) the specification input for an *eon-native replacement. A defect we would inherit by copying Freyja's approach is highly relevant even though we never run Freyja.

**Date:** 2026-11-21

**Companion:** `IVAR_DEFECTS.md` — iVar is Freyja's usual upstream for variant calls, consumed via `read_snv_frequencies_ivar`. §5 and §6 (L6) state what Freyja does and does not inherit from it.

Freyja's core estimator is sound as an optimisation problem and wrong as a statistical one: it minimises a `log2(depth+1)`-weighted L1 residual on precomputed `ALT_FREQ` over the simplex (`sample_deconv.py:186-194`), discarding the read counts it was handed (`:78` selects `ALT_DP` and nothing ever uses it), so there is no variance model, no standard errors, no information criterion, and no way to express overdispersion — the dominant wastewater noise source.

The number of reported lineages is therefore a tuning knob (`--eps`, default 1e-3, cut at `:240` with no renormalisation), not an inference; there is no novel-haplotype term, so `sum(x)==1` forces unexplained signal onto the nearest known barcodes; and no rank, conditioning or tie diagnostic exists anywhere, although about a quarter to a third of the 3,992 shipped lineages have a nearest barcode neighbour one allele away.

The reproducibility picture is worse than the statistics. The barcode matrix is rebuilt nightly from a tree held in a GitHub secret and pushed straight to `main` with no test, no lineage-count bound and no review — the only gate is `git status --porcelain` on the feather file (`update_barcodes.yml:66-77`, confirmed) — while the demix output records no barcode version, hash or date (`_cli.py:278-279`), so an archived abundance estimate cannot be tied to the inputs that produced it.

Severity: no silent-wrong-number defect in the default path that a crash would have caught, but several silent-plausible-output paths (empty variant file → "100% lineage B, resid 0.0, exit 0"; `freyja plot` folding every lineage into "Other" above ~100 samples). **For a replacement, §6 is the specification and §7 is the list of Freyja decisions worth keeping.**

## Bottom line by severity

*Severity after refutation. Several original "high" ratings were downgraded by 2 of 3 refuters; those downgrades are reflected here and noted in the entries.*

| Area | Severity | Worst confirmed consequence | Would we inherit it? |
| --- | --- | --- | --- |
| **Objective: L1 on frequencies, counts discarded** | High (design) | No variance model, no SE, no IC-based selection; overdispersion inexpressible | No — Beta-Binomial fixes it |
| **No novel/residual mass term** | High (design) | Novel lineage or recombinant silently projected onto known barcodes at confident abundance | No — explicit residual column fixes it |
| **Barcode provenance unrecorded + nightly auto-push** | High (process) | Archived demix TSV cannot be regenerated; time series mixes barcode generations | Only if we copy the auto-publish pattern |
| **No identifiability / tie diagnostic** | High (design) | ~25-30% of lineages 1 allele from a neighbour; split reported as a point estimate with no flag | **Partly — MDL does not fix this** |
| **Lineage count set by `--eps`, not selected** | High (design) | Lineage count is a user cutoff; L1 penalty on a simplex is mathematically vacuous | No — MDL fixes it |
| **Segment-blind data model (flu)** | High (design) | One abundance vector for 8 independently reassorting segments; position keys collide | No — per-segment demix fixes it |
| **Dropout encoded as `ALT_FREQ = 0`** | High (design) | Missing site becomes positive evidence of absence at ingestion (`:140`) | No — if ingestion keeps a coverage mask |
| **Bootstrap scope** | High (statistical) | CI captures read-sampling only; tight interval around a confidently wrong lineage | Partly — see §4 |
| **`resid` uninterpretable** | Medium-High | Only QC scalar is unnormalised, not comparable across samples or barcode versions | No — MDL code length is in bits |
| **Deletions absent from the model** | Medium-High | Lineage-defining deletions carry no information; iVar indel rows silently dropped | Capability gap to close |
| **Software robustness** | Medium | Exit-0 plausible-wrong output in several commands (§5) | No |
| **Tests and CI** | Medium-High | Solver test is a noiseless tautology; shipped feather barely under test | No — if we build the calibration harness |

## 2. The solver

`solve_demixing_problem` (`freyja/sample_deconv.py:182-247`) is nine lines of model. With `B` the binary barcode matrix (3,992 lineages × 6,551 sites, verified strictly 0/1), `f_i` the observed `ALT_FREQ` at site *i*, `d_i` its depth from the separate mpileup depth file, and

```
w_i = log2(d_i + 1) / max_k log2(d_k + 1)
```

Freyja solves

```
min_x  SUM_i  w_i * | (B^T x)_i - f_i |      s.t.  SUM_j x_j = 1,  x >= 0
```

That is a linear program — a depth-weighted least-absolute-deviation regression on the simplex. It is the MLE only under i.i.d. Laplace errors with scale proportional to 1/w_i. It is not a counting model: the observable is the precomputed frequency (`:92`), and `ALT_DP` is selected at `:78` and never referenced again. A grep over `freyja/*.py` finds no occurrence of binomial, beta-binomial, dispersion or likelihood anywhere in the demix path; `rng.binomial` appears only inside the separate bootstrap (`:270-272`).

### The sparsity weight: there isn't one

This is the single most-corrected item in the review, and worth stating flatly because it contradicts the common assumption. **By default Freyja applies no regularisation at all.** The cost at `:193` is a pure data fit; `--adapt` defaults to `0.0` (`_cli.py:130-132`) and the adaptive-lasso branch at `:216-236` never executes. The lineage set is whatever survives a hard magnitude cut:

```
sample_deconv.py:240-241   sol[sol < eps] = 0; nzInds = np.nonzero(sol)[0]
_cli.py:109-111            --eps  default 1e-3, exposed, user-tunable
```

Note the mathematics that makes this not merely a missing feature: under `sum(x)==1, x>=0` the quantity `||x||_1` is **identically 1 on the entire feasible set**, so an unweighted L1 penalty on `x` adds a constant and cannot induce sparsity. There is no hardcoded sparsity weight to copy or improve on.

When `--adapt > 0` is opted into, sparsity comes only from the reciprocal reweighting `solFlip = [1./sol[j] for j in solNz]` (`:220`), and the penalty weight is `rnorm0 * adapt` where `rnorm0` is *the sample's own achieved first-solve residual* (`:215`) — so sparsity pressure is proportional to how badly the sample fit, and under `--autoadapt` (`adapt` = a median error frequency from `get_error_rate`, `:60-67`) the weight mixes allele-frequency units with L1-residual units with nothing relating the two. Lineage counts then become confounded with coverage and run chemistry across a time series. This is opt-in, so it is a medium-severity trap rather than a default-path defect — but it is a clean anti-pattern.

Two further defects inside `get_error_rate`: (a) `df_depths0` is filtered at `:62` and **then never used**, so the error model is entirely depth-free — a 1-read site at `ALT_FREQ=1.0` counts the same as a 50,000-read site, and the dead filter is the clearest evidence no count-based model was fitted; (b) the median is conditioned on `ALT_FREQ > 0`, i.e. taken over sites where an error was *observed*, so it estimates the median of the detected-error distribution, not a per-base error rate — and its value is set by whatever reporting threshold the upstream caller used (`freyja variants` passes `ivar variants -t 0.0`, so every single-alt-read site is reported; a user's `-t 0.01` TSV gives a median an order of magnitude larger). If no non-barcode site has `ALT_FREQ > 0` the median is NaN, and the guard at `:215` is `if adapt > 0.` where `NaN > 0.` is **False** — so `--autoadapt` silently becomes a no-op with no message.

In wastewater the non-barcode minor-allele spectrum is not error: it contains real unmodelled lineage and within-host variation. Anything calling that quantity an "error rate" will over-penalise and delete true low-abundance lineages.

### What the objective costs

| Property | Freyja's position | Cost |
| --- | --- | --- |
| Per-site variance | None. Depth enters only as `w_i` | 1 alt read of 2 and 5,000 of 10,000 enter `b` as the identical observation 0.5 |
| Depth weighting | `log2(d+1)`, normalised to the sample's peak-depth site | Depth 1 → w=0.060 vs depth 1e5 → w=1.0 (16.6x); sqrt-precision weighting would give 316x, so a 1-read site is over-weighted ~19x |
| Overdispersion | Structurally inexpressible | `resid` cannot distinguish "noisy sample" from "wrong lineage set" |
| Model selection | None; `--eps` magnitude cut | Lowering `--eps` monotonically adds lineages with no statistic saying whether they are supported |
| Novel/unexplained mass | No slack variable, no "other" column | Unexplained signal redistributed over nearest barcodes at confident abundance |
| Post-cut normalisation | None (`:243` writes `sol[nzInds]` as-is) | Reported abundances sum to 1 minus an unreported thresholded mass |
| Solver status | Never checked | `optimal_inaccurate` is indistinguishable from converged in the TSV |
| Identifiability | No rank, `cond()`, `svd` or `np.linalg` call anywhere | Degenerate optimal faces reported as a point estimate |

Verified weight values from the actual formula with max depth 100,000: depth 1 → 0.0602 (sqrt-correct: 0.0032), 10 → 0.2083 (0.0100), 100 → 0.4009 (0.0316), 1,000 → 0.6001 (0.1000), 10,000 → 0.8000 (0.3162), 100,000 → 1.0000.

On the depth weight, the refuters are right that pure `sqrt(d)` is also wrong — under overdispersion phi the effective weight saturates at `d -> 1/phi` rather than growing without bound. The impulse behind `log2` (deep sites must not infinitely dominate) is correct; flattening the weight by hand is the wrong way to honour it. A Beta-Binomial reaches the same destination by modelling instead of by fiat.

### Two narrower solver facts worth knowing

**There is no fallback solve.** The task brief's premise is wrong: the second `prob.solve` at `:227-228` sits inside `if adapt > 0.` and only runs under the opt-in penalty. One objective, one solve, on the default path. Credit where due — Freyja does not silently swap estimators mid-run. The actual gap is status handling: grep for `status`, `OPTIMAL`, `infeasible`, `is None` over `sample_deconv.py` returns nothing, and the only guard (`:210-213`, repeated `:229-232`) relabels every `cp.error.SolverError` as "insufficient sequencing depth", which misdiagnoses conditioning and NaN failures. cvxpy does not raise `SolverError` for `optimal_inaccurate` — it populates `x.value` and the code proceeds with no flag reaching the output. The problem is always feasible and bounded, so the infeasible-crash scenario is largely theoretical.

**The `/np.max(dep)` normalisation at `:187` is a single global scalar**, so it does not change `argmin x` — it only rescales the reported residual. One refuter correctly killed the claim that `--adapt` changes the residual *functional* via the column subset at `:221`; it is the same L1 residual evaluated at a different optimum. And `dep = dep/np.max(dep)` has no zero guard, so an all-zero barcode-site depth vector yields all-NaN weights via 0/0 (verified numerically: `[0.,0.,0.]` → `[nan nan nan]`) that reach cvxpy at `:209` — narrow, since it needs *every* barcode site at zero depth, but that is the whole-library-failure case.

## 3. Barcode provenance and reproducibility

**A published Freyja abundance estimate cannot be reproduced from its output file.** That is the finding; everything below is the mechanism.

### The chain, and where it leaks

```
[UShER protobuf]  URL held in a GitHub repo secret (TREELINK/ZIPNAME)
       |          update_barcodes.yml:54-60  -- not a pinnable ref, not recorded in the commit
       v
matUtils extract -C lineagePaths.txt        updates.py:132,142
       |
       v
convert_to_barcodes(df['from_tree_root'])   convert_paths2barcodes.py:20-52
       |          root-to-node path per lineage; no recombinant handling anywhere
       |          drop_duplicates(keep='last') at :8, silent, own comment admits the hazard
       v
assert df_barcodes.isin([0,1]).all()        convert_paths2barcodes.py:122-124
       |          <-- THE ONLY CORRECTNESS CHECK IN THE WHOLE BUILD PATH
       v
usher_barcodes.feather  --> git add; git commit; git push origin main   :66-77
       |          gate: did the feather change at all. No test. No PR. No reviewer.
       v
freyja update  -->  floating main/latest URL  -->  user's local data dir
       |
       v
demix output TSV: ['summarized','lineages','abundances','resid','coverage']  _cli.py:278-279
                  no barcode date, no hash, no tree id, no lineage count
```

### Nightly auto-push: CONFIRMED

Read directly from the checkout. `schedule: - cron: '0 0 * * *'` with `permissions: contents: write`, and the commit step gated on exactly one condition:

```bash
if [[ $(git status --porcelain -- freyja/data/usher_barcodes.feather | wc -c) -ne 0 ]]; then
  echo "$(date +"%m_%d_%Y-%H-%M")" > freyja/data/last_barcode_update.txt
  git add ... usher_barcodes.feather lineages.yml lineage_mutations.json curated_lineages.json
  git commit -m "updating barcodes and metadata"
  git push origin main
```

No `pytest`, no `make test`, no diff-size bound, no check that the lineage count did not collapse, no reproduction of a known mixture, no PR. **Correction applied:** it is a plain `git push`, not a force-push, and the commits are in git history — so the change is auditable after the fact, just not gated. The commit message records only a timestamp; the tree identity is never recorded anywhere.

One further wrinkle a refuter raised and I think is right: this push uses the default `GITHUB_TOKEN`, and GitHub does not trigger new workflow runs from such pushes. So the main CI workflow most likely never runs on the bot's commit at all — which is worse than "tested after the fact". That is an inference from documented GitHub behaviour, not from run history.

### Provenance is unobtainable from a result

A version string *does* exist — `freyja/data/last_barcode_update.txt` reads `11_21_2026-06-05` in this checkout — and `print_barcode_version` reads it (`_cli.py:22,38-39,62`). But that function is attached as an **eager `--version` callback** (`_cli.py:102-103`) whose every branch ends in `ctx.exit()`. So `freyja demix --version` prints the version and exits *without demixing*; a real demix run never touches the file. Grep confirms `last_barcode_update` appears only in `updates.py:80-82,107` and `_cli.py:39,50,62` — never on any result-writing path.

The trap is worth naming precisely: **having a version string available is worthless if it is only reachable from a code path that terminates before analysis.**

Compounding, in descending confidence:

- `@click.version_option('2.0.7')` (`_cli.py:17`) hardcodes the software version as a literal; `setup.py:21` says `version="2025-09"`; `git describe` says `v2.0.7-31-gc45dc57`; `docs/conf.py:13` says `v1.5.1`. Four disagreeing strings. `CHANGELOG.rst` records a past fix for exactly this class of drift.
- All 14 non-SARS pathogens in `pathogen_config.yml` point at mutable `refs/heads/main/<PATH>/latest/barcode.csv`. Zero use a tag, commit or checksum.
- For those pathogens the recorded "version" is a YYYY-MM-DD directory name scraped from the GitHub API (`updates.py:97-102`) with `datetime.now()` as the fallback when the unauthenticated call fails or returns nothing. Unauthenticated GitHub API is rate-limited at 60/hour, so a batch of `freyja update` calls or any network hiccup silently records the *download* date as the barcode version.
- The barcode URL is parsed by hardcoded path index (`updates.py:88-94`: `org = parts[3]`, `branch = parts[7]`). It holds for all 14 shipped entries; an off-shape custom URL raises `IndexError` rather than silently stamping.

**What is pinnable, in fairness:** `--barcodes <file>` pins an exact file, SARS-CoV-2 barcodes ship inside the package rather than being re-fetched per run, and barcodes change only when the user runs `freyja update`. So the honest severity is medium-high — reproducibility is achievable by operator discipline and is not enforced or recorded anywhere. "Unreproducible" is right for an archived TSV found in the wild; "impossible to pin" would be wrong.

The documentation states the consequence itself (`docs/src/usage/demix.rst`, closing NOTE): *"the outputs of freyja demix will change as barcodes are updated"*. For a surveillance time series this is worse than a wrong number: historical points silently shift basis, so trend comparisons across months are invalid.

### Recombinants: the barcode representation, CORRECTED

This is the finding where a refuter's objection substantially changed the claim, and it matters because the original version is the kind of thing that would be embarrassing to cite in a write-up.

**Original claim:** X* recombinants get root-to-node tree paths, so a recombinant's barcode is whichever parental backbone UShER placed it under, and donor-parent alleles are absent.

**What is actually true:** `convert_to_barcodes` does use only `from_tree_root` (`convert_paths2barcodes.py:20-52`), and there is no recombinant special-casing anywhere in the build chain (grep for `recombinant` hits only `utils.py:1048-1139`, collapse-naming logic). 485 of 3,992 lineages are X* recombinants. But a matUtils root-to-node path is the *cumulative* mutation set reproducing the node's full genotype — not a record of which parent it sat under. The shipped matrix bears this out: XBB carries 85 barcode mutations, 78 shared with BJ.1 and 72 with BM.1.1.1, so **both parental contributions are encoded**. XBB.1.5 shares all 85 of XBB's and adds 3. Nothing in the barcode derives from the backbone choice, so it does not change between rebuilds.

**What survives, and is still design-load-bearing:** the mosaic *structure* and breakpoints are lost; a recombinant's column is highly collinear with its parents' columns; and because demix works on marginal per-site frequencies with no read-level phasing, a true recombinant and a co-infection by its two parents are not separable even in principle. That is an identifiability limit of the observation model, not a barcode-construction defect — and it is the argument for our cis/trans phasing. Measured on the shipped matrix, 99 of the distance-<=1 pairs put a recombinant against a non-recombinant (XAY.1.1.1/GL.3, XBB.1.28.1/FW.2, XBB.1.5.73/GN.4, XBB.1.5.55/HP.1, all at distance 1), and 107 X* lineages have a neighbour <=1 allele away. For segmented flu the analogue is reassortment, which Freyja's flat single-barcode flu entries cannot express at all.

One real UShER caveat does remain: a recombinant with several breakpoint classes, or a poorly placed sequence, yields a single-sequence-derived genotype.

### The two shipped reference files already disagree

Of the 3,992 lineages in `usher_barcodes.csv`, exactly one (`KR.2`) is absent from the 6,015 entries in `lineages.yml` — two files committed together by the same nightly job. `lineages.yml` comes from a *different* external repo (`updates.py:163-168`), so skew is structural, not a one-off, and recurs whenever UShER is ahead of the designation list. The `--noncl` filter that is meant to prevent it (`_cli.py:347-357`, `:441-451`) applies only to the local/custom build paths, not to the downloaded feather that virtually all users consume. The consequence is S6 in §5.

## 4. Uncertainty

**Can a narrow Freyja CI be confidently wrong? Yes, and the mechanism is structural rather than incidental.** `freyja boot` resamples only the observed data. `df_barcodes` is passed into `bootstrap_parallel` unmodified (`sample_deconv.py:333-340`) and handed straight to the solver (`:293-299`); it is never perturbed, resampled or version-varied. The constraint set is still `[cp.sum(x) == 1, x >= 0]` (`:194`), with no residual column. So if the true lineage is absent from the barcode set — a novel recombinant, a lineage designated after the build, a locally circulating variant — `sum(x)==1` reassigns its mass to the nearest barcode and **every replicate makes the same assignment**, producing a tight interval around a confidently wrong lineage. Barcode-version churn, the largest real source of lineage-call variation, contributes exactly zero interval width.

### What the bootstrap does and does not capture

| Source of uncertainty | In the interval? | Where |
| --- | --- | --- |
| Read-sampling noise at observed intermediate-frequency sites | Yes | `rng.binomial`/`rng.multinomial`, `:270-282` |
| Per-site depth reallocation | Yes, but with the wrong dependence structure | `rng.multinomial(samplesDefining[jj], fracDepths_adj)`, `:262-263` |
| Total depth | No — the draw is degenerate | `:315,325`, below |
| Overdispersion (PCR duplication, amplicon efficiency drift) | **No** | no `overdisp`/`betabinom` anywhere |
| Read-level linkage along an amplicon | **No** — sites redrawn independently | per-position loop `:266` |
| Sites at `p-hat = 0` or `1` | **No** — zero variance by construction | `rng.binomial(d, 0.0)` → 0 always |
| Zero-depth / dropped-out sites | **No** — zeroed in every replicate, weight 0 | `:273-274`, `:186-187` |
| Barcode-set misspecification / missing lineage | **No** | `df_barcodes` never resampled |
| Barcode version churn | **No** | ditto |
| Solver non-uniqueness among tied lineages | Only incidentally | re-solve on perturbed data |

### Four specific defects inside the resampling

**1. One-sided at the boundaries.** `mix` reaching `perform_bootstrap` has already been reindexed onto the full barcode column set with `fillna(0.)` (`reindex_dfs`, `:140`), so every barcode site with no iVar/VCF row is `p-hat = 0` exactly, and `rng.binomial(d, 0.0)` returns 0 in all replicates. Symmetrically a fixed site at `p-hat = 1` returns `d` in all replicates. A low-abundance lineage whose defining sites all read 0 gets an interval of `[0, 0]` — reported as a precise zero rather than "below detection". The sequencing-error floor is invisible: `p-hat = 0` has zero variance even at depth 5. Refuters correctly noted residual variation still enters via shared sites and depth resampling, so this is a one-sided underestimate, not literally zero width everywhere — medium severity, and inherent to any plug-in parametric bootstrap.

**2. The total-depth draw is dead code.** `perform_bootstrap` computes `fracDepths = depths_/totalDepth`, then `fracDefining = min(fracDepths.sum(), 1.0)`, then `samplesDefining = rng.binomial(totalDepth, fracDefining, numBootstraps)` (`:308-325`). Since `fracDepths` is a vector divided by its own sum, `fracDepths.sum()` is 1.0 and the binomial has p = 1.0 — verified numerically on a realistic 6,551-site depth vector: five draws of `binomial(982901, 1.0)` all returned 982901. The draw added after issues #320/#321 consumes RNG state and nothing else. Each replicate then re-splits a *fixed* grand total across sites by multinomial, which imposes negative between-site correlation (one amplicon drawing more forces others to draw fewer) and gives per-site variance ~d rather than the amplicon-driven variance actually observed. That is the inverse of reality, where per-amplicon depth varies by orders of magnitude and the total is the fungible quantity.

**3. `freyja boot` computes `adapt` then throws it away.** `_cli.py:685-692` unpacks `mix, depths_, cov, adapt = build_mix_and_depth_arrays(...)`; the call at `:694-698` passes 12 positional arguments ending at `solver`, so `adapt` never reaches `perform_bootstrap`, whose signature defaults `adapt=0.` (`:304-306`). `boot` accepts `--autoadapt` (`:636-639`) but has no `--adapt`/`--a_eps` at all, while `demix` has both and passes them (`:130-134`, `:247-256`). A user running `demix --autoadapt` then `boot --autoadapt` gets intervals from the plain-L1 estimator around a point estimate from the reweighted-L1 estimator. Both flags are off by default, so this is medium severity and affects opt-in users only — but a CLI silently accepting an estimator flag it then ignores is the clean version of the lesson. (`cov` is also dropped here; a comment at `:683` says that is intentional, so not a defect.)

**4. Threshold without renormalisation, then zero-fill before quantiles.** Each replicate ends with `sol[sol < eps] = 0` and returns the survivors unrenormalised (`:240-243`); `perform_bootstrap` stacks replicates with `join='outer'` and `fillna(0)` (`:341-342`); the CLI reports quantiles `[0.025, 0.05, 0.25, 0.5, 0.75, 0.95, 0.975]`. So a lineage selected in 90% of replicates has its 10% of non-selections recorded as abundance 0, and its 2.5% quantile is 0 — the lower bound is 0 for anything not selected in >=97.5% of replicates, while the upper bound is untouched. The genuinely informative statistic, the **fraction of replicates in which a lineage was selected at all**, is never written; only `--rawboots` lets a user recover it.

### Related: no failure isolation, and a dead-ends problem

`bootstrap_parallel` has no try/except, and both solve sites raise `ValueError` on failure (`:206-209`, `:230-233`), so a single degenerate replicate aborts the entire `Parallel` map and discards all completed replicates, with a message blaming sequencing depth. Each worker also re-runs `reindex_dfs` and forms `A = np.array((df_barcodes*dep).T)` on the full ~3,992 x 6,551 matrix (~209 MB as float64), so per-worker memory is several hundred MB. Refuters correctly flagged the original's "~0.6 GB x n_jobs and routine aborts" as unmeasured — joblib likely memmaps the input, and zero-depth sites give a feasible LP.

### Downstream: the intervals are a dead end

`demix` writes point estimates plus one unnormalised scalar and **no uncertainty field** (`_cli.py:278-279`). `boot`'s two CSVs are read by no other Freyja command — `aggregate`, `plot` and `dash` all consume demix TSVs via `agg()` (`utils.py:25-30`). The one exception, which the original finding missed and a refuter supplied: `relgrowthrate` *does* report a bootstrap 95% interval (`utils.py:186-196`), but it resamples the *time series of demix point estimates*, so it carries no per-sample read-sampling uncertainty. Where intervals do exist they are per-lineage marginal quantiles with no joint coverage, so the common operation of summing lower bounds across a sublineage set ("total JN.1*") is invalid.

### Calibration is never validated

The only statistical bootstrap test (`tests/test_deconv.py:71-98`) builds a noiseless mixture algebraically from two barcode rows, runs `numBootstraps = 3`, and asserts the *median* within `delta=0.1` of 0.4 — a 25% relative tolerance on a quantity estimated from three replicates. `tests/test_cli.py:122-127` runs `freyja boot --nb 10` and asserts a file exists. No test anywhere checks that a nominal 95% interval covers truth 95% of the time, checks interval *width*, or checks that the interval widens as depth falls. `docs/src/usage/boot.rst` documents only the output mechanics, with no statement of what is resampled and no interpretation caveat. Whether actual coverage is below nominal is a reasonable inference from the four defects above, not something the suite establishes — and that is precisely the point: the test design could not have caught any of them.

### One thing Freyja gets right here

`perform_bootstrap` seeds with `seed = bootseed` and `bootstrap_parallel` with `seed = bootseed+jj` via explicit `rng.bit_generator.state` assignment (`:252-257`, `:320-324`), `--bootseed` is a real CLI option, and results are collected as an ordered list indexed by `jj` (`:333-345`) so output is **independent of worker scheduling**. Given a seed, the whole `boot` run is reproducible. Two smells: replicate 0 shares the outer generator's seed exactly, and replicate seeds are consecutive integers (spread by NumPy's `SeedSequence`, so not a practical correlation risk). Worth copying the discipline, improving the seeding with `SeedSequence().spawn(n)`. The contrast with `relgrowthrate`'s unseeded global `np.random` (`utils.py:166`, no seed option in the CLI) shows how fast this discipline is lost when it is not enforced by convention.

## 5. Software defects

Ordered by severity after refutation. The codebase's signature failure mode is worth naming once, because it recurs: **converting "I could not determine this value" into "this value is zero"** — the most dangerous reduction available in mixture deconvolution, because zero is itself a strong claim.

**[S1]**
### An empty variant file yields "100% lineage B, resid 0.0", exit 0

`High` `Silent plausible-wrong output`

```
sample_deconv.py:106-108   read_snv_frequencies_ivar = read_csv then return. No empty/row-count check.
sample_deconv.py:91-92     keptInds = set(muts) & set(df.index)  -> empty Series
sample_deconv.py:140       mix.reindex(df_barcodes.columns).fillna(0.)  -> b is all-zero
sample_deconv.py:190-195   cost collapses to sum_j x_j * colsum(A_j); minimised by fewest weighted mutations
```

Measured on the shipped matrix (`usher_barcodes.csv`, 3,992 rows): **exactly one all-zero row, lineage `B`** — verified by direct row-sum over the CSV (max row sum 127; 14 rows with 1 mutation). So `x_B = 1` at cost 0, and `:238` reports `resid 0.0`, the best possible fit. `B` is not filtered out: `reindex_dfs:136-137` only drops indices starting with a digit, and `--confirmedonly` only drops `proposed`/`misc`.

A sample whose iVar step silently produced no rows (wrong `--refname`, zero-depth library, truncated TSV) is reported as a pure ancestral-B sample with the lowest possible residual — so the usual QC signal points the *wrong way*. More generally the all-zero `B` row is a free zero-cost sink for whatever mass the barcodes cannot explain, reported as ancestral-B prevalence rather than as unexplained.

**Refuter narrowing applied:** it needs a header-only file plus a valid depth file; a 0-byte file, a missing depth file (`KeyError` at `:92-93`) and all-zero depth (`0/0` NaN at `:187`) all fail loudly instead. For a genuinely reference-like sample, B is the correct answer.

**[S2]**
### `freyja plot --lineages` erases lineages as sample count grows

`High` `Reporting output is a function of batch size`

`utils.py:383` computes the intended mean-abundance criterion `keepers`, uses it **only** as the gate `if len(keepers) < len(counter_summary):`, and then never references it again. The action actually taken (`:391`) is per-sample:

```python
if linDictModCopy[rInd] < (thresh * agg_d0.shape[0]):
    linDictMod['Other'] += linDictMod[rInd]; del linDictMod[rInd]
```

`linDictModCopy[rInd]` is a per-sample abundance in (0,1]; `thresh * agg_d0.shape[0]` is `thresh` (default 0.01, `_cli.py:787`) times the **number of samples**. At 10 samples the cutoff is 0.1; at 50 it is 0.5; at >=101 samples it exceeds any achievable abundance and every lineage in every sample folds into "Other". A 120-sample aggregate renders as a solid 100% "Other" bar, exit 0, no warning. The same samples split into two 60-sample files render differently again.

Two refuter precisions: the fold only runs when at least one lineage is below `thresh` prevalence (common for real aggregates), and at exactly 100 samples a sample that is 100% one lineage survives the strict `<`. Affects `plot`, the time plot, `dash` and `--writegrouped`; demix estimates themselves are unaffected.

**[S3]**
### `freyja ampliconstat` cannot detect amplicon dropout

`High` `The QC gate for the thing that drives identifiability collapse`

```
utils.py:1586   total_coverage = region_depths['depth'].sum()
utils.py:1592   status = "amplified" if total_coverage >= min_coverage else "not_amplified"
_cli.py:1155    --min_depth default 5, help: "Minimum coverage depth to define amplicon dropout"
```

`--min_depth` is compared against the **sum** of per-base depths over the amplicon, not a per-base or mean depth. A 400 bp amplicon at 1x gives `total_coverage = 400`, so `400 >= 5` and the amplicon reports "amplified" with `mean_depth 1.0`. The effective per-base threshold is `min_depth/length` ≈ 0.0125x, so dropout is flagged only at essentially zero reads: **a dropout QC gate built on this command is inert.**

Separately, `utils.py:1555` requires a 7th primer-sequence column (`amplicons['end_right'] += amplicons['primer_sequence_right'].str.len()`), and `validate_primer_bed`'s column-5 string check lands on `strand` so it passes a 6-column BED (the common distribution form). **Refuters split on what happens next:** the original claimed every amplicon silently reports dropped-out; two refuters got an `AttributeError` (`.str` on an all-NaN float column) instead. **I state the 6-column case as a loud crash with a poor message, not a silent wrong answer.** One refuter also noted the 7-column path adds the right primer's sequence length to a coordinate that is already the primer's end — a separate, smaller defect.

This matters because amplicon dropout is the dominant driver of barcode-identifiability collapse, so dropout detection is a load-bearing input to any honest degeneracy warning.

**[S4]**
### `extract` and `filter` hardcode reference index 0

`Medium-High` `Single-contig assumption below the CLI surface`

`read_analysis_tools.py:94` and `:265`, identically: `refname = samfile.get_reference_name(0)`. All subsequent work is restricted to that one contig (`:107-108`, `:270`, `:339`). Neither command exposes `--refname` (`_cli.py:1016-1049`); only `freyja variants` has one, and there it becomes `samtools mpileup -r {refname}` — pick one reference, not reconcile eight. `grep -n segment freyja/*.py` returns nothing.

On an 8-segment influenza BAM, `freyja filter` writes an output BAM containing only reads from whichever segment is first in the header, exit 0, no warning.

**Refuter narrowing:** these tools are SARS-CoV-2-oriented (filter's default `max_site` is 29903), the mutation query format has no contig field, and the original's "off by roughly 7/8" is approximate — the output is also windowed by `[min_site, max_site]` minus excluded read names. So: a design limitation of single-contig tools, documented nowhere, rather than a regression.

**[S5]**
### `relgrowthrate` reuses a stale fit when a replicate fails

`Medium (downgraded from high by all three refuters)`

```python
utils.py:170-182
    try:  fitBoot, covarBoot = curve_fit(...)
    except RuntimeError:  print('WARNING: Optimal parameters not found: ...')
    bootSims.append([logistic_growth(i, *fitBoot) for i in days])   # <- outside the except
    coef_ests.append(fitBoot[1])
```

No `continue`. On a failed replicate `fitBoot` still holds the previous replicate's parameters (possibly from the previous *lineage*), so that replicate is counted twice; if replicate 0 fails, `fitBoot` is unbound and the command dies with `UnboundLocalError` after printing only the warning. The reported "Bootstrap 95% interval" (`:194-196`) is therefore built from duplicated replicates.

**Corrections:** the `Estimated Advantage` point estimate is *unaffected* — it comes from the separate full-data fit (`fit[1]`, `:189`). A two-parameter bounded logistic rarely fails to converge, so the bias is probably small. The RNG is also unseeded (`:166`, the only `np.random` use in `utils.py`) with no CLI seed option, so interval bounds vary run to run — Monte Carlo noise of order 1/sqrt(1000), not a wrong answer. One refuter noted `bootSims` is computed and never used: dead code. A third design-level point stands on its own: resampling (day, abundance) pairs i.i.d. treats each day's demixed abundance as exact, so demix uncertainty is never propagated and the time-series structure is ignored.

**[S6]**
### `get_mrca_label` prints a diagnostic then crashes on an unbound variable

`Medium` `Misleading error, narrow trigger`

`utils.py:1051` builds `pango_aliases = [lineage_data[lin]['alias'] for lin in lineages]` inside a `try`; the `except KeyError` prints *"Lineage hierarchy file is likely behind the selected barcode file..."* and then **neither returns nor re-raises**. Execution falls through to `:1063` onward, where `pango_aliases` was never bound — so a clear `KeyError` becomes an `UnboundLocalError` several lines later, behind a message pointing at the wrong thing.

Reachable because the two shipped files already disagree (`KR.2`, §3), but only via `collapse_barcodes` when `--depthcutoff != 0` merges the skewed lineage into an identical-barcode group. Default `--depthcutoff` is 0, and the `utils.py:1334` caller pre-filters to known lineages. Low-medium in practice; the anti-pattern is the point — an `except` that only prints must still return or raise.

**[S7]**
### `read_lineage_file` ignores its `pathogen` argument

`Medium` `The segmented-flu path`

`utils.py:218-233`: `if pathogen == 'SARS-CoV-2': open(.../data/lineages.yml)` / `else: open(.../data/lineages.yml)` — **both branches open the identical file**, so the parameter is dead. `demix` papers over it by resolving `data/{altname}_lineages.yml` itself (`_cli.py:203-219`) and calling `validate_lineage_parents`; `boot` does neither (`:676-683` passes `lineageyml` straight through). So `freyja boot --depthcutoff N --pathogen H5Nx` (or H1N1/H3N2/FLU-B-VIC — none has a `lineageyml` key in `pathogen_config.yml`) looks up influenza names in the SARS-CoV-2 hierarchy, every lookup misses, and S6 fires.

Workaround: pass `--lineageyml` explicitly, which `read_lineage_file` does honour. The transferable rule: a pathogen/segment parameter that is accepted but unused is worse than one that is absent, because the caller believes it is configured.

**[S8]**
### VCF frequency regex is unanchored and exponent-blind

`Medium (downgraded from high — VCF path only)`

```python
sample_deconv.py:123   df["ALT_FREQ"] = df["INFO"].str.extract(rf"{freq_col}=([0-9]*\.?[0-9]+)")
```

With `--freqcol` default `AF`, verified empirically: `DP=100;AAF=0.03;AF=0.90` extracts **0.03** (matched inside AAF); `DP=10;MAF=0.01;AF=0.77` extracts **0.01**; `DP=9;AF=1e-3` extracts **1** — a 0.1% minor allele read as 100%. The only error path (`:124-128`) raises solely `if df["ALT_FREQ"].isnull().all()`, so any *partial* failure survives as NaN and is then converted to a hard 0.0 by `fillna(0.)` at `:140`: "frequency unparseable" becomes "allele absent".

Refuters downgraded to medium: this is the VCF path only (the iVar TSV path at `:77-79` is unaffected), and it needs an INFO key ending in the freq-col name *preceding* it (MAF, AAF, RAF, the gnomAD `AF_*` family) or a caller emitting exponent notation — LoFreq and similar typically do neither. Gzipped VCFs are unsupported anywhere: `read_snv_frequencies_vcf` uses plain `open()` at `:112`, and the format dispatch is `fn.lower().endswith('vcf')` at `:73`, so a `.vcf.gz` is misrouted to the iVar reader.

**[S9]**
### Segment-blind depth lookup crashes on multi-segment input

`Medium` `Loud in one invocation, silent in another`

```
sample_deconv.py:81     df_depth = read_csv(depthFn, sep='\t', header=None, index_col=1)[[3]]   # POS only; col 0 = REGION unused
sample_deconv.py:94-95  depths = {kI: df_depth.loc[int(re.findall(r'\d+', kI)[0]), 3].astype(float) ...}
sample_deconv.py:88-89  mutName = REF + POS + ALT; drop_duplicates(subset='mutName')   # keeps the FIRST
```

Verified: with duplicate POS labels, `d.loc[1,3]` returns a **Series**, the resulting `pd.Series` is dtype `object`, and `np.log2(depths+1)` at `:186` raises `TypeError: loop of ufunc does not support argument 0 of type Series which has no callable log2 method`. So a genuine multi-segment depth file crashes with a message naming a numpy ufunc and giving no hint that segments are the cause.

With `--refname` the run succeeds but silently analyses one segment while reporting a genome-wide coverage scalar (`:102`) and a whole-pathogen abundance. If segments are concatenated into one coordinate space, cross-segment key collisions discard real observations, keeping whichever row was read first (verified: 0.9 retained, 0.1 dropped).

Refuters are right that the documented workflow is one run per segment, which makes this medium rather than high — but note the pattern: position-only keys fail **silently** (collision) in one invocation and **loudly** (TypeError) in another. See §6 L10 for why this is design-decisive for us.

**[S10]**
### Smaller confirmed items

| Item | Cite | Consequence |
| --- | --- | --- |
| `aggregate` builds paths by string concatenation and ingests every file in the directory | `_cli.py:726-731`, `utils.py:25-29` | `demix --depthcutoff` writes `*_collapsed_lineages.yml` beside its output (`utils.py:1248-1253`); `aggregate results/` with no `--ext` reads it as a demix result, adding junk rows that surface later as an `AttributeError` in `prepSummaryDict`. A path without a trailing slash fails loudly. |
| Samples keyed on the variants-file **basename** | `sample_deconv.py:93` → `_cli.py:280` → `utils.py:29` | The one-directory-per-sample `variants.tsv` layout collapses every sample to one key. Only a printed WARNING (`utils.py:271-274`); downstream `.loc[sampLabel]` returns a frame, so plots/growth rates break or mix up rows. `get_abundance` raises only for duplicates in the *metadata* index (`:625-628`), not the aggregate; `makePlot_time` has no duplicate check at all. |
| `freyja variants` is an unquoted f-string under `shell=True` with no `pipefail` | `_cli.py:565-581` | Paths with spaces, parens, `$`, `;` or globs mis-split. `sys.exit(completed.returncode)` reports only iVar's status, so a samtools failure upstream can be masked. Contrast `covariants` at `:1085-1101`, which correctly builds an argv list. |
| `extract`/`filter` return −1 on a malformed query file; the CLI discards it | `read_analysis_tools.py:77-80`, `:250-253`; `_cli.py:1031`, `:1049` | Exit 0 with no output. `extract`'s guard is a bare `except Exception`, swallowing genuine errors under a message blaming the file format. A query file that parses but matches no shape reaches `min(all_sites)` at `:98` → uncaught `ValueError`. (The missing-index path probably does *not* exit 0 — pysam raises at `fetch`, outside the try.) |
| Read pairing strips the last character whenever `name[-2] == '.'` | `read_analysis_tools.py:18-21`, `:30-33` | Distinct fragments (`SRR123.7`) collapse under one key and are yielded as mates; `IndexError` on a 1-char name. Separately, a third record sharing a qname (supplementary/secondary) is silently dropped and the first two paired regardless of mate status — that part is independent of the dot heuristic and is the more serious half. |
| Coverage column means two things | `sample_deconv.py:102` (`>= covcut`) vs `utils.py:1460` (`> covcut`) | At default `--covcut 10` a 10x site counts as covered genome-wide and uncovered in an ROI. Both denominators count depth rows present, not interval length, so a sparse depth file inflates coverage. Feeds the `--mincov 60` gate in plot/dash/relgrowthrate, so a sample's inclusion in a time series depends on which definition was in force. |
| `get_abundance` writes two debug CSVs into the CWD | `utils.py:630`, `:662` | `agg_df.csv` and `df_ab_lin_raw.csv` overwritten with no flag or path param, on the `dash` and `relgrowthrate` paths. `make_dashboard` also uses `div-plot.html` in the CWD as scratch (`:1009`, read back at `:1019`) — that one a real race for concurrent runs. Both CSVs are in `.gitignore`, so known scratch. |
| Collapsed-class `(n)` labels are position-dependent | `utils.py:1240-1250` | `BA.2.75-like(1)` can denote different lineage sets across barcode versions or coverage profiles; membership lives in a side yml the demix TSV never references. Only under non-default `--depthcutoff`. The unsuffixed first label is equally unstable. |
| `check_amplicon_coverage` compares against row 0's chromosome | `utils.py:1570-1576` | Raises `ValueError` whenever any amplicon's chromosome differs from the depth file's first row — so a multi-segment BED aborts, even though the chromosome-aware filter at `:1578-1581` immediately below would have handled it. Error message reads like a user naming error. |
| `parse_gff` matches only an exact `gene` feature with `Name=` | `read_analysis_tools.py:498-510` | A CDS-only GFF, or one using `ID=`/`gene=`/`locus_tag=`, yields `{}` with no error, and `get-lineage-def --annot` prints every mutation in bare nucleotide form, exit 0 — indistinguishable from a lineage genuinely defined only by synonymous mutations. `:548` also drops stop-gaining mutations into the same `None` bucket. Display-only; narrowed to low/medium. The sharper adjacent defect a refuter found: gene *spans* are used instead of CDS exons, so spliced flu products (M1/M2, NS1/NEP) would translate wrongly. |
| No dependency version constraints at all | `setup.py:36-41` | Not one bound, while `utils.py:1217-1219` needs pandas >= 2.2 for `include_groups=False` (and the handler there catches only `ValueError`). Docs-only packages (sphinx, sphinx_rtd_theme) are hard runtime requirements, including a `git+https` third-party sphinx-click fork, so the published package cannot be installed without git and network access to that fork. |
| `--covcut` is cosmetic | `sample_deconv.py:70,100,102`; `_cli.py:119-121` | Documented as "calculate percent of sites with n or greater reads" and it does exactly that — it never touches `mix`, `depths` or `A`. The only real site filter is `--depthcutoff`, default **0**, gated behind `if depthcutoff != 0:` (`_cli.py:201`). So out of the box there is no minimum-depth gate at all, and the `--depthcutoff` path that would exclude sites is also the only path that detects barcode ties: the default configuration is simultaneously the least filtered and the least degeneracy-aware. |
| Depth file parsed by positional column with no validation | `sample_deconv.py:81`; `_cli.py:202`, `:671` | Hard-codes the 4-column layout from Freyja's own `cut -f1-4` mpileup tee. A standard 3-column `samtools depth` file raises a bare `KeyError` naming integer column 3. The iVar reader is three lines and accepts `depthFn` and `muts` parameters it never uses — advertising validation that was never implemented. Self-announcing crash, low severity; most defensible item in its dimension. |

### Tests and CI

The suite is large enough to look reassuring while being structurally unable to fail for a scientifically interesting reason.

**The solver's only accuracy test is a tautology.** `tests/test_deconv.py:48-69` builds `mix = 0.4*df_barcodes.loc['B.1.1.7'] + 0.6*df_barcodes.loc['B.1.427']` — `b` is an exact convex combination of two columns of `A`, residual zero at the truth. The depth weight therefore **cancels identically**: `W(Ax-b) = 0` for *any* positive `W`, so the assertions pass under log2, sqrt, no weighting, or arbitrarily wrong weighting. Every site is present, so the `fillna(0.)` paths at `:140,146` are never exercised and no column of `A` is ever zeroed. `adapt=0` in both tests, so the entire `:216-236` branch is unexercised; no test compares CLARABEL against ECOS or OSQP; no test asserts anything about `resid` (it is bound as `error` at `:61` and discarded).

**CLI tests discard exit codes.** All 14 `os.system(...)` calls in `tests/test_cli.py` ignore the return value, and most assert only file existence. `test_version` asserts nothing. `test_demix_with_vcf:41-43` asserts `test.demixed.tsv` — the *same filename* `test_demix` wrote at `:22` — so it passes even if the VCF demix aborts, in CI as well as locally (test_demix runs first alphabetically). The unused helper `_parse_version` at `:12-13` leaves the hardcoded version string untested. No `conftest.py`, no pytest config, bare `py.test` in the Makefile, nothing cleans artifacts between runs. `test_demix` does assert `coverage > 90`, lineages A/AY.48 present, and `assertAlmostEqual(sum(abundances), 1.0)` — the last being guaranteed by the solver's own `cp.sum(x)==1` constraint, so tautological.

**The shipped barcode artifact is barely under test.** `git log -1` gives `usher_barcodes.csv` = `7b4c78b 2024-06-07` and `usher_barcodes.feather` = `c45dc57 2026-11-21` — a 17-month divergence, verified. Every barcode-touching unit test loads the stale CSV (`test_deconv.py:18-19,49-50,73-74`; `test_barcoding.py:46-47`; `test_utils.py:156-157`); production and `--barcodes`'s default load the feather (`utils.py:83-85`, `_cli.py:479`); the nightly workflow commits only the feather. **Refuter correction applied:** the feather *is* smoke-tested end-to-end by `test_cli.py:21-38` (demix with no `--barcodes`), so "never under test" is too strong — but no test checks its schema, lineage naming or size, and the CSV-based unit tests never see it. `freyja barcode-build` has no test coverage at all: grep across `freyja/tests/` and the Makefile returns nothing; `test_barcoding.py` only unit-tests the pure helpers.

**No test exercises any non-SARS-CoV-2 pathogen.** The only pathogen assertion is `test_cli.py:30`. The non-SARS branch of `load_barcodes` (`utils.py:87-97`, which returns the sentinel `False` on IOError) and the `isinstance(df_barcodes, bool)` `sys.exit` guard (`_cli.py:189-191`) are never entered. `test_collapse_barcodes`'s assertions are `assertLess(collapsed[0], original[0])` — only that collapsing removed *something*, not that it removed the right rows or preserved abundance mass.

**Golden-output tests pin recorded numbers**, e.g. `99.86929930000001` in `test_utils.py:12-69`, asserted with `assert_frame_equal`. Defensible as a refactor harness; insufficient alone, because if the aggregation math was wrong when recorded, the test now enforces the error, and a legitimate statistical fix is indistinguishable in a diff from papering over a regression. One refuter found something better while checking this: the shipped golden `rel_growth_rates.csv` has point estimates inconsistent with their own CIs (estimate is `exp(SI*r)-1` while the CI is `SI*r`, so AY.48 shows 125.3% against [65.87%, 103.38%]) — and no test checks that.

**The `indexSimplified` line is copied into the tests rather than tested.** `_cli.py:198-199` (and `:668-669`, `:1245-1246`, `:1374-1375` — four sites, not two) does `df_barcodes.loc[[dfi.split('_')[0] for dfi in df_barcodes.index], :]` — a label *lookup*, which would duplicate bare rows and raise `KeyError` on an `X_suffix` with no bare `X`. `test_utils.py:158-160` reproduces the same two lines in `setUp` instead of asserting anything about them, so the suite propagates the defect into its own fixture construction. All 3,992 labels in the fixture CSV contain zero underscores, so it is an identity map there and the hard case is unreachable in CI. Latent, not demonstrated live — whether the daily feather carries underscore labels is unverified. That duplicates *do* reach the solver in the boot path is confirmed by the existence of the post-hoc merge at `sample_deconv.py:349-363`, which exists only to clean up after repeated lineage names.

**One CI config, fully unpinned.** `python-package-conda.yml:9,22`: one `ubuntu-latest` / Python 3.10 job, no matrix over Python, OS or solver. `ci/conda_requirements.txt` is 24 entries with zero constraints, including `cvxpy`, `numpy`, `pandas`, `scipy`, `ivar`, `samtools`, `usher`, installed with `--no-deps` — so the tested environment is not the one `pip install freyja` produces. Tests hardcode CLARABEL (`test_deconv.py:60,89`), so the ECOS and OSQP branches never execute in CI. The lint job runs flake8 only. Coverage is neither measured nor gated (`test-cov` exists in the Makefile at `:21-23`; no workflow invokes it) despite coveralls being installed.

## 6. Design lessons for a replacement

This is the specification section. Each lesson: what Freyja does, why it is inadequate, what to do instead, and — the part worth reading first — **whether our design already covers it.** Three do not, and one makes a tradeoff that is worse in a specific direction.

### Where our design does NOT cover it — read these first

**L1. Identifiability is not fixed by model selection.**

Freyja performs no rank, condition-number or tie check anywhere (`matrix_rank`, `cond(`, `svd`, `np.linalg` → zero grep hits). Its only degeneracy machinery is `collapse_barcodes` (`utils.py:1203-1265`), which finds exact ties via `groupby(df_barcodes.columns.tolist())` (`:1217`) and runs **only when `--depthcutoff != 0`** (`_cli.py:201`), default 0 — so at the default, no tie detection of any kind runs, and even when it does it merges only *exact* ties after dropping low-coverage sites. A pair differing by one allele at a covered-but-low-depth site stays split with no warning.

Measured on the shipped matrix by Hamming distance via the Gram matrix: 1,004 of 3,992 lineages (25.2%) have a nearest neighbour <=1 allele away, 2,154 (54.0%) <=2, 2,814 (70.5%) <=3, median nearest-neighbour distance 2. 24 rows define <=2 mutations total; 1 defines none. (One independent re-measurement on a 400-row sample got 23.5%; another's script did not finish. Treat 25% as the figure and 23–30% as the range.)

At full coverage all 3,992 rows are distinct, so the problem is *nominally* identifiable — but the margin is one or two mutations for most lineages, which is less than routine amplicon dropout. **This is a property of UShER-derived barcodes, not of Freyja's solver: we inherit it the instant we use them.**

And here is the part to internalise: **MDL does not fix this.** A two-part code length will happily pick one member of a tied class, because both members have the same code length and the data cannot pay for distinguishing them. What we need in addition:

- Compute, per sample and against the **actually-covered** site set, the equivalence classes of barcodes indistinguishable at the achieved depth.
- Report mass at **class** level with constituent members listed, and refuse to report a split within a class.
- Emit this on *every* run, not only when a depth cutoff is passed — Freyja's gating of its only tie check behind a non-default flag is the mistake to avoid.
- Report *which* barcode-informative sites were usable, per lineage and per segment. A genome-wide coverage percentage hides the difference between losing the spike amplicons and losing scattered intergenic positions.
- For segmented flu, do the per-segment version: a fully dropped segment is exactly the condition under which that segment's abundance vector is unidentifiable. Cross-segment agreement is also an external check on a within-segment degeneracy that Freyja has no way to see.

Refuters correctly narrowed the mechanism: the objective is flat between two lineages only when the one distinguishing site is *uncovered or zero-weighted*. Where that site is covered, the L1 term does separate them in proportion to depth. So the right claim is "low-information split, sensitive to dropout at one site, with no diagnostic" — not "arbitrary at good coverage". The missing diagnostic is the defect.

**L2. Our Beta-Binomial is a stronger assumption and will be wrong in a different direction.**

This is the place to be fair rather than triumphalist. What Freyja's L1 **buys** is real: the problem is convex, so the optimum is global and reproducible given the inputs; it solves 3,992 unknowns in seconds; and L1 loss is genuinely robust to the heavy-tailed, *misspecified* errors that dominate real wastewater — mapping artifacts, primer bleed-through, contamination. A Beta-Binomial has a thinner tail and **will chase those outliers harder than L1 does.**

Our likelihood buys calibrated intervals, principled selection and correct precision weighting; it does not buy robustness, and on a sample with a handful of grossly misspecified sites it will be *worse*. Specification consequence: keep the likelihood as primary, carry a robust loss (or a per-site mixture/contamination component) as a declared fallback, and compare the two on real samples rather than assuming the likelihood wins. Build that comparison into the harness, not into a footnote.

**L3. Our novel-residual-mass column must not absorb dropout as novel sequence.**

The residual column is our strongest divergence from Freyja (L5 below), but it creates a failure mode Freyja cannot have: unexplained mass and uncovered sites both look like "the known barcodes do not account for this". If ingestion materialises absent sites as zeros (Freyja's `:140`), the residual column will eat dropout and report it as novel haplotype — confidently, with a number attached, which is worse than Freyja's silence. The coverage mask in L7 is therefore a *precondition* for L5, not an independent item.

**L4. An all-zero / reference-identical design row is an unlabelled sink.**

Freyja ships exactly one (`B`, verified). Any replacement that keeps a reference-identical row in the design matrix will silently relabel novel or unexplained haplotype mass as that lineage — and with a reported abundance, not a residual. Either exclude it or make it the *explicitly labelled* reference/unassigned column. Worth checking our own matrix construction for this specific row.

### Covered by our design — confirmations, with the sharp version of each

| # | What Freyja does | Why inadequate | What to do instead | Our design |
| --- | --- | --- | --- | --- |
| **L5** | `sum(x)==1` over known lineages only; no slack, no "other" column (`:194`); post-cut mass silently dropped (`:240-243`) | Novel lineage, recombinant or barcode gap is projected onto nearest barcodes at confident abundance; only hint is an uninterpretable `resid`. Reported abundances sum to 1 minus an unreported quantity | Keep `sum(x)==1` over **{known lineages + novel mass}**; either renormalise after any cut or emit the discarded mass explicitly | Explicit residual-haplotype column — **subject to L3** |
| **L6** | Observable is precomputed `ALT_FREQ`; `ALT_DP` read and discarded (`:78`→`:92`); `TOTAL_DP` and `PASS` appear nowhere in `freyja/*.py` | 1-of-2 and 5,000-of-10,000 enter `b` identically; overdispersion unestimable; cannot see iVar's SNV-vs-indel `TOTAL_DP` inconsistency even in principle, and no p-value or count-based check is possible. The frequency's denominator is iVar's post-filter `TOTAL_DP` while the weight's is mpileup column 4 — not the same quantity | Ingest **counts** (k, n) per site. A ratio cannot be upgraded back into a count. Define n yourself from the pileup rather than trusting any caller's depth column, given that iVar's own depth gates disagree about what depth means | Beta-Binomial on counts. (Ignoring `PASS` is *defensible* — the companion audit found it uninformative at fixed non-reference sites) |
| **L7** | Missing barcode site → `fillna(0.)` (`:140`), indistinguishable from an observed 0% | Dropout read as positive evidence of absence. **Partial** dropout is the real hazard: depth 0 gets weight 0 and is correctly excluded, but a depth-3 site enters `b` at ~12% weight as quantitative evidence of absence | **Missingness as a first-class state, not a value.** Zero trials → no likelihood term. Carry an explicit covered/not-covered mask per site per segment through to the likelihood. The bug lives in ingestion, not the solver | Beta-Binomial gives this free — *only if ingestion never materialises absent sites* |
| **L8** | `--eps` magnitude cut; L1 penalty vacuous on the simplex; opt-in penalty weight = achieved residual x a frequency quantile | Lineage count is a tuning knob confounded with sample quality; `--eps` down manufactures lineages, up hides real ones. `--eps` is also silently overloaded as the per-replicate threshold inside the bootstrap (`:297`) | Select the support by comparing description lengths. **Penalise support size (L0-flavoured), never `\|\|x\|\|_1` under a sum-to-one constraint.** Never let penalty strength be a function of the achieved residual. Do not overload one threshold for reporting and replicates | Two-part MDL code length |
| **L9** | `resid` = unnormalised weighted L1 sum (`:238`), scaled by site count (barcode-release dependent) and by the peak-depth normalisation (`:187`) | The only QC scalar cannot be thresholded or trended; a novel-lineage sample and a better-covered sample can report the same value. Also computed *before* the eps cut, so it does not describe the reported abundances | Emit a fit statistic that is per-site-normalised or in an absolute unit (bits, or a calibrated tail probability), so one threshold means the same thing next month. Compute it on one well-defined object regardless of code path | MDL code length is in bits, comparable by construction |
| **L10** | Position-only keys everywhere: `mutName = REF+POS+ALT` (`:88`), depth `index_col=1` (`:81`), one genome-wide coverage scalar (`:102`); `grep segment` → nothing | Reassortment means 70% clade A on HA and 30% on PB2, which no single abundance vector can express. `--refname` selects one segment; nothing reconciles eight. And for flu, `--depthcutoff` (the only tie-detection path) is unavailable without a user-supplied `--lineageyml` | **Typed keys: (segment, pos, ref, alt) tuples, never concatenated strings.** Per-segment coverage reporting — one genome-wide scalar hides a fully dropped segment behind seven good ones. Treat cross-segment disagreement as the reassortment **signal**, not error to average away. Segment-awareness cannot be retrofitted onto a single-contig core; it has to be in the mutation key and the coverage model from the start | Per-segment demix + concordance step |
| **L11** | Marginal site frequencies only; no read linkage reaches the solver | A recombinant and a co-infection by its two parents are not separable even in principle — the frequency vector can be compatible with both | Make phasing evidence a **first-class input to the abundance model**, not a side command. Pair reads on BAM flags (`is_read1`/`is_read2`, excluding secondary and supplementary), never on name heuristics, and reject loudly any qname with more than two primary records | cis/trans read-level phasing. See the architecture note below |
| **L12** | Bootstrap holds `df_barcodes` fixed; resamples at `p-hat`, so `p-hat` in {0,1} has zero variance; no overdispersion, no amplicon grouping; total-depth draw degenerate | Tight interval around a confidently wrong lineage; CIs undercover on overdispersed amplicon data | Resample at **read-count** level with a prior/dispersion floor so `p-hat=0` at depth 10 != at depth 10,000. Estimate dispersion per run from barcode-**invariant** sites, depth-weighted, and never conditioned on the error being detected (`get_error_rate`'s two mistakes). Resample at amplicon or phased-read-group granularity. Either condition on observed depth and *say so in the output*, or model per-amplicon depth as independent overdispersed counts — not as a fixed-total multinomial. Quantify barcode-set uncertainty explicitly | Per-run overdispersion from invariant sites. **Barcode-version uncertainty is not in our design — add it** |
| **L13** | Uncertainty computed by a cheaper estimator than the point estimate (`boot` drops `adapt`, `_cli.py:685-698`); `demix` has no uncertainty field; `boot` output read by nothing | Published interval need not contain or be centred near the published abundance | Uncertainty must come from the **same** code path as the point estimate: re-run MDL selection and the fit inside each replicate, or derive it analytically from that objective. Uncertainty is a column of the primary output, on the same row as the abundance, flowing through aggregation and plotting. Decompose it so a reader can see which part is read-sampling, which identifiability, which residual mass. Isolate and count replicate failures ("n of N converged"); share the design matrix read-only rather than pickling per worker | Design requirement — state it explicitly |
| **L14** | Each replicate thresholds at `eps` and non-selections are zero-filled before quantiles (`:341-342`) | Conflates "not selected" with "abundance zero"; lower bound is 0 for anything not selected in >=97.5% of replicates | **Separate selection from magnitude**: report per-lineage selection frequency (an MDL decision per replicate) *and*, conditional on selection, magnitude with an interval. Never let thresholding silently delete mass — route it to the residual column | MDL gives the selection decision; the two-number reporting is the addition |
| **L15** | Barcode build: secret unpinned tree URL, single binary assertion, `git push origin main` gated on "file changed" | A bad upstream tree becomes the global scientific reference within 24 h; nothing would notice a halved lineage set or a systematically shifted allele set | Pin by content hash and immutable ref. **Gate publication** on re-demixing a frozen set of known synthetic mixtures and known wastewater samples, plus bounds on lineage-count and allele-count deltas between consecutive builds, plus a reviewed promotion step. Validate the barcode artifact and the designation hierarchy **as a unit, published atomically**, with a build-time assertion that the two label sets agree exactly (Freyja's `KR.2`) | Pinned designations fix the input half; **the output-side regression gate is ours to build** |
| **L16** | Demix output records no barcode provenance; version reachable only from a path that exits first | An archived estimate cannot be tied to its inputs; a surveillance step change cannot be attributed to biology vs a rebuild | Stamp **every result row** with barcode content hash, designation release tag, UShER tree id, software commit (from package metadata, not a literal). Derive provenance from the **artifact**, never from a separate metadata query that can fail open — a date fetched from a service that may be unavailable is not a version, and falling back to `now()` converts a known-unknown into a false record. Give each merged class a content-derived identity (a hash of its member set), not a position-dependent `(n)` suffix in a side file | Highest-priority, cheapest item |
| **L17** | Barcodes substitution-only: all 6,551 columns match `^[ACGTN-]\d+[ACGTN-]$`, ALT chars exactly {T:3067, C:1271, A:1131, G:1082}. iVar indel rows become `A21618+AC` and are dropped by the set intersection at `:91`, silently | Lineage-defining deletions (ORF1a 3675-3677, S 69-70, S 144) carry no information; evidence present in the input is discarded with no count or warning | Barcode representation must express an indel as a typed marker — which L10's typed key makes mandatory anyway. **Any marker present in barcode space but unmatchable in the input must be reported as such**, never silently intersected away | Capability gap to close. Flu NA/NS indels matter too |
| **L18** | No validation that variants file, depth file, reference and pathogen barcode space are mutually consistent; no overlap-count check | With zero overlap, `b` = 0 and the solver returns the lowest-norm lineage at ~100% — a confident pure-lineage call | **Refuse to solve rather than solve a degenerate problem**: assert non-empty overlap with a minimum site count, verify REF bases against the declared reference, carry reference id + primer scheme + barcode version as required contract fields. Dispatch input format on sniffed content, not an extension substring. Per segment for flu, where reference mismatch is routine | MDL helps structurally (zero informative sites → no lineage justifiable) **only if ingestion does not hand it fabricated zeros** |
| **L19** | `--covcut` (default 10) filters nothing — it only changes the reported coverage number; the real filter `--depthcutoff` defaults to 0 | A parameter named like a filter that does not filter is worse than a missing one. Out of the box there is no minimum-depth gate at all | Gate on minimum trials per site **by default** and report the gate in the output record. A parameter named like a filter must either filter or be renamed. Conservative default for a surveillance tool | Beta-Binomial makes a 1-trial site near-weightless, which is the principled version — but still gate and report |
| **L20** | Solver status never checked; no pre-solve finiteness guard; failures blanket-labelled "insufficient sequencing depth" | `optimal_inaccurate` indistinguishable from converged, at a tolerance near `--eps` | Assert a terminal status, assert the solution is not None, **record status and achieved tolerance in the output row**, refuse to report abundances from a non-converged fit. Validate finite inputs and a minimum informative-site count per segment, failing with a typed reason code rather than letting it reach the optimizer. If the objective admits non-unique optima, detect and report that instead of printing one arbitrary vertex | Minimum bar for our solver wrapper |
| **L21** | Test suite: noiseless self-consistent mixture, `assertAlmostEqual`, exit codes discarded, stale fixture artifact | A mixture simulated *from* the model and recovered *by* the model validates nothing about statistical behaviour. It is the one case where every neglected uncertainty source is genuinely zero. A test that re-implements the code under test cannot detect that code's bug | First-class adversarial fixtures: **(i)** overdispersed depth, **(ii)** amplicon dropout, **(iii)** a held-out true lineage absent from the barcodes (correct answer = large residual mass, known abundances not confidently wrong), **(iv)** a tied-barcode pair (correct answer = a merged class, not a point estimate), **(v)** per-segment dropout for flu, **(vi)** cross-solver and cross-seed invariance. Assert **empirical coverage of the nominal interval** in each regime. Test the exact serialized artifact the runtime loads, by the same loader, with a checksum assertion. Use `subprocess` with `check=True` and per-test `tmp_path`. Keep golden tests, but add at least one whose expectation is derived independently. Publishing the coverage table is most of the scientific argument for the replacement | The calibration harness is non-negotiable and does not exist yet |

### One architectural note worth more than its row

Freyja's `assign_covariants_to_lineages` (`utils.py:1268-1348`) already does two things the demix path does not: it restricts barcodes to each cluster's **own covered span** (`span = np.where((col_pos >= start) & (col_pos <= end))[0]`, `:1314`) before matching, and it labels a tie with the MRCA rather than picking one. `sum_cluster_abundances` (`:1351-1364`) surfaces `unassigned_freq` explicitly.

**That is the behaviour to generalise — not the L1-plus-threshold demix path.** Span-restricted matching is strictly better than demix's own treatment of uncovered sites, and it is the right idea for our per-sample covered-site identifiability classes in L1.

The lesson is architectural rather than algorithmic: Freyja has the right ingredients sitting in a side command whose output cannot correct the headline estimate, so users read `demix` and never see it. Caveats from refuters: the covariants path ignores novel and non-SNV mutations, so it cannot separate a novel residual haplotype from a known lineage, and by default unassigned mass is folded into "Other" and renormalised. Steal the two ideas, not the implementation.

## 7. Where Freyja is right

A replacement that ignores why these choices were made will rediscover the reasons painfully. Named concretely, with what we should keep.

**Convexity, and what it actually buys.** `min ||Ax-b||_1` s.t. `sum(x)=1, x>=0` is a linear program. The optimum is **global** — no local minima, no initialisation, no restarts, no "did it converge to the right basin" question ever. 3,992 unknowns solves in seconds on a login node. Our Beta-Binomial + MDL stack has none of these properties for free: a non-convex likelihood with a combinatorial support search is where runtime and reproducibility problems come from, and it is worth deciding early whether we hold convexity for the *fit given a support* and spend the non-convexity only on the support search. That is the structure that preserves most of what Freyja has.

**L1 robustness is a real virtue, not a shortcut.** Already argued in L2 and worth repeating here because it is the thing most likely to be dismissed: on real wastewater, the error distribution is heavy-tailed and *misspecified*, and L1 degrades gracefully where a likelihood with a thin tail chases outliers. Freyja chose robustness over efficiency. That is a defensible tradeoff on this data, and the honest framing of our improvement is "calibrated and selectable, at the cost of robustness we must recover another way".

**One objective, one solve, user-visible options.** Freyja does *not* silently swap estimators mid-run. The second solve exists only behind an explicit `--adapt`/`--autoadapt` flag. The solver is exposed (`--solver`), and CLARABEL's thread count is explicitly limited (`--max-solver-threads`, `sample_deconv.py:197-206`) rather than left to grab the node. Keep all of that. (Caveat: `max_threads` is silently ignored for ECOS and OSQP.)

**The bootstrap is seeded and scheduling-independent.** `--bootseed` is a real option; replicates are seeded per-replicate via explicit bit-generator state; results are collected by replicate index so output does not depend on worker scheduling (`:252-257`, `:333-345`). Given a seed, `boot` is reproducible. Copy the discipline; improve the seeding to `SeedSequence().spawn(n)`.

**`assign_covariants_to_lineages` is the best code in the repo** (§6, architectural note): span-restricted barcode matching, minimum-mismatch retention, MRCA labelling for ties it cannot resolve, and `unassigned_freq` reported as its own number. Two behaviours our main path should have by default, already written down somewhere in Freyja.

**`covariants` is built correctly.** `_cli.py:1085-1101` builds an argv list and calls `subprocess.run` with no shell — the right form, and the counter-example that shows `freyja variants`'s f-string was a choice rather than ignorance.

**Depth-0 sites are handled correctly, and the upstream framing of #264 is wrong.** Worth stating because we might otherwise cite a mechanism that is not in the code. `log2(0+1) = 0`, so `A_i = barcode_i * 0` and `b_i = f_i * 0` are both identically zero and the term contributes `|0-0| = 0` regardless of `x`. **Zeroing the row *is* exclusion in an L1 residual** — the opposite of "false evidence of absence". `freyja variants` even generates the depth stream with `samtools mpileup -aa` (`_cli.py:565,569`) so zero-coverage positions are present as explicit 0 rows rather than vanishing. What is missing is only the *accounting* for the exclusion: coverage is reported as a single genome-wide scalar (`sample_deconv.py:102`), so a sample that lost the spike amplicons and one that lost scattered intergenic positions report identically. **Correct the write-up before citing #264 as a motivating defect.**

**The bootstrap depth clamp is a legitimate patch.** `fracDefining = min(fracDepths.sum(), 1.0)` (`:315`) was added after issues #320/#321 and does absorb float overshoot. That the resulting binomial is degenerate (§4) is a separate matter; the clamp itself is fine.

**The authors documented their own limitation.** `sample_deconv.py:79-80`: *"only works for substitutions, but that's what we get from usher tree"*, and `utils.py:1307` similarly. The deletion blindness in L17 is a stated scope limit inherited from the barcode source, not a hidden bug — the defect is the absence of a dropped-marker diagnostic, not the limitation itself.

**Golden-output regression tests are worth keeping**, alongside at least one test whose expectation is derived independently (closed form or construction truth). Freyja has the first and not the second; the answer is to add the second, not to discard the first.

## 8. Not confirmed — checked and dismissed

Raised during review, then killed or materially narrowed by refuters. Recorded so you know each was examined rather than missed.

- **A fallback solve exists in the demix path.**
False — this was the task brief's own premise. The second `prob.solve` (`:227-228`) is inside `if adapt > 0.`; one solve on the default path.

- **Recombinant barcodes lose their donor parent's alleles / depend on UShER's backbone placement.**
Wrong mechanism. A root-to-node path is the cumulative genotype: XBB carries 78 mutations shared with BJ.1 and 72 with BM.1.1.1. What survives is loss of mosaic structure and parent-recombinant collinearity.

- **`--adapt` changes the residual functional via the column subset at `:221`.**
Incorrect. Same L1 residual, different optimum.

- **The depth normalisation makes `resid` scale with absolute coverage (~2x).**
Mechanism wrong — a uniform-depth sample gets weight 1 at any depth. The unnormalised-sum and barcode-release-dependent site count are the real confounders.

- **Zero-depth sites assert false evidence of absence (upstream #264's framing).**
Backwards: weight 0 *is* exclusion. The defect is the missing accounting, not the encoding.

- **Barcode-matrix non-uniqueness makes solvers report different lineage sets; OSQP's default tolerance equals `--eps`.**
Unverified. Freyja passes no tolerance and cvxpy likely sets tighter defaults. The reproducibility gap (unpinned cvxpy, no solver stamp, default changed in 1.5.1) is real; the specific solver-divergence claim is not demonstrated.

- **Near-tied lineages produce an arbitrary split at good coverage, with winners flipping run to run.**
Narrowed: flat only when the one distinguishing site is uncovered or zero-weighted. Where covered, the term separates them in proportion to depth. The missing *diagnostic* is the finding.

- **`--eps` lowering manufactures lineages because interior-point solvers spread mass over degenerate faces.**
Plausible, unproven. L1/LP solutions are vertex-seeking, which limits spreading. The threshold-not-inference point stands on its own.

- **Upstream #280 (primer trimming changed `resid` ~10x) is caused by the `get_error_rate` / unnormalised-resid mechanism.**
Causal link unverified; #280 was not fetched. The `resid` non-comparability is established from the code alone.

- **Issue status claims generally.**
#331 was listed as open in the task brief; one reviewer reported it **closed as completed** (opened 2026-11-19). GitHub was not fetched for this review. Treat every issue number here — #264, #277, #280, #281, #306, #320, #321, #324, #331, PR #332 — as **unverified**, and re-check before citing any in a write-up. Every substantive claim above rests on the checkout.

- **An empty variants file gives an *arbitrary* lineage at 100% with `resid` exactly 0.0.**
Narrowed: deterministic, not arbitrary — it is the minimum-weighted-norm lineage, which on the shipped matrix is the all-zero row `B`. A missing or empty depth file raises `KeyError`; all-zero depth gives NaN. The confident-B result needs a header-only variants file plus a valid depth file.

- **A wrong `--pathogen` or mismatched reference yields a confident 100% call with `resid` 0.0.**
Same narrowing: the result is the basal/lightest-barcode lineage with a *nonzero* residual (`||Ax||_1`), and a mismatched depth file usually crashes first (`KeyError`, or NaN from 0/0).

- **`freyja ampliconstat` silently reports 100% dropout on a 6-column BED.**
Two of three refuters got an `AttributeError` crash instead. Stated as a loud failure. The sum-vs-per-base threshold defect is unaffected and stands.

- **`filter`'s missing coordinate advance after a matched deletion causes wrong keep/exclude decisions.**
Killed by an objection I accept. The read is already in `reads_considered` at first match, and the second pass excludes by name regardless of how many times it appears. Latent code-quality defect only: duplicate list appends and an O(n) `in` check at `:342`.

- **`relgrowthrate`'s stale-fit reuse biases the point estimate.**
No — `Estimated Advantage` comes from the separate full-data fit. The interval only.

- **The `indexSimplified` label-lookup line silently discards sublineage barcodes today.**
Latent, not live. Zero of 3,992 fixture labels contain underscores; a `strings` grep suggests the feather does not either (pyarrow unavailable, so not a full parse). Conditional on the live barcode set. Four call sites, not two.

- **Bootstrap memory is ~0.6 GB x n_jobs and a degenerate replicate routinely aborts the run.**
Both unmeasured. Joblib likely memmaps the input, and zero-depth sites give a feasible LP, so the abort trigger is rarer than claimed. The absent failure isolation is real.

- **The barcode `KeyError` path is reachable from the dashboard/summary naming path.**
No — `utils.py:1334` pre-filters to lineages present in `lineage_data`. Only the `--depthcutoff` collapse path reaches it.

- **`parse_gff`'s empty gene table is high severity.**
Narrowed to low/medium: it affects only the `get-lineage-def --annot` display, not any quantitative output, and the bundled SARS-CoV-2 GFF works. The better adjacent defect: gene spans instead of CDS exons, so spliced flu products would translate wrongly.

- **`check_amplicon_coverage` raises on any multi-reference depth file.**
Narrowed: it raises only when the BED names a chromosome other than the depth file's first row.

- **Read-pairing's dot heuristic broadly corrupts cis/trans calls.**
Narrowed: it needs a name ending in a dot plus a *single* digit (so at most 9 collisions per prefix); multi-digit and Illumina colon-style names are unaffected. The silent third-record drop is genuine and independent of the heuristic.

- **The shipped feather is never under test.**
Too strong — `test_cli.py:21-38` smoke-tests it end-to-end via the default `--barcodes` path. No test checks its schema, naming or size.

- **The nightly bot's push triggers CI, so the barcode is tested after the fact.**
Probably wrong, and worse than claimed: a `GITHUB_TOKEN` push does not trigger workflow runs, so CI most likely never runs on the bot commit at all. Inferred from documented GitHub behaviour, not from run history.

- **The `test_calc_rel_growth_rates` golden test depends on the exact RNG draw sequence.**
No — it compares only the deterministic, rounded `Estimated Advantage` column and excludes the bootstrapped interval.

- **Untested code paths caused upstream #277/#281/#306 to recur across releases.**
Unverifiable causal claim, dropped. The zero coverage of non-SARS paths is established; the inference about why issues recur is not.

- **`demix` emits no uncertainty anywhere in the pipeline.**
Narrowed: `relgrowthrate` does report a bootstrap 95% interval (`utils.py:186-196`). It resamples demix point estimates by day, so it carries no read-sampling uncertainty — but the original's "nothing downstream has an interval" was wrong.

- **`covcut`'s cosmetic nature is a medium-severity trap.**
Downgraded to low-medium by all three refuters: the `log2` weight does attenuate 1-read sites to ~6%, and depth-0 sites get exactly zero weight, so the effect is bounded and soft rather than unbounded.

---

All citations verified by direct read of `andersen-lab/Freyja` at `c45dc57`. Nothing in that tree was edited, built or executed; cvxpy was not installed and the test suite was not run. Line numbers were re-checked against the file and differ from the candidate findings by ±1–3 lines in places; the numbers here are the verified ones. Severity ratings are post-refutation and differ from the original candidate set where noted. Where refuters disagreed with each other, the disagreement is stated rather than resolved silently.
