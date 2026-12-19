# mpra_pipeline

One analysis pipeline for every MPRA run in this project, replacing the
three parallel script lineages that had accumulated: MPRA-1's pandas
scripts, MPRA-3's numbered `00`–`07` sequence, and the HDACi/SUMOi drug-run
figure scripts.

The code is run-agnostic. Everything specific to an experiment — paths,
sample layout, depth floors, and the statistical questions themselves —
lives in a TOML config. Adding a question to a run means adding a
`[[contrasts]]` block, not editing the pipeline.

**[START_HERE.md](START_HERE.md) is the place to start** — setup from
nothing, then the three commands you repeat per run.

This file is the other half: why the pipeline does what it does. What
was measured, which decisions it drove, and what was rejected.

The analysis comes in two halves, deliberately:

**Part 1 is invariant.** Reads in, QC and counts out, no decisions. Two
runs put through it are directly comparable.
`notebooks/01_qc_and_counts.py`

**Part 2 is where you decide things.** Label the constructs, build groups,
compare whatever you like. Every choice is recorded, and the test follows
from the data you selected rather than from habit.
`notebooks/02_compare.py`

Both notebooks call this package instead of carrying their own copy of any
statistic, so a number you get by clicking equals the number the command
line produces. `tests/test_notebooks.py` asserts it.

```
mpra init MPRA_4                             # name a new experiment
bash scripts/run_sherlock.sh MPRA_4          # count on the cluster
marimo edit notebooks/01_qc_and_counts.py    # QC and counts
marimo edit notebooks/02_compare.py          # label and compare
```

The cluster half is a Snakemake workflow and is **stdlib-only** -- no
pandas, no numpy, no plots -- for reasons recorded in
[START_HERE.md](START_HERE.md) and enforced by `tests/test_cluster_imports.py`.
Local analysis still runs from the command line too:

```
mpra --config <experiment.toml> --steps all
```

---

## Stages

| step | input | output | module |
|---|---|---|---|
| `count` | R1 FASTQ | per-barcode counts, read stats, sampled quality | `mpra/counting.py` |
| `bundle` | counts | `<run>_bundle.zip`, the handoff downstream | `mpra/bundle.py` |
| `qc` | counts, activity | 7 QC tables, 3 figure panels | `mpra/qc.py` |
| `activity` | counts | per-barcode, per-biorep log2(RNA/DNA) | `mpra/activity.py` |
| `stats` | activity | every declared contrast, both FDR scopes | `mpra/contrasts.py`, `mpra/synergy.py` |
| `figures` | everything | QC and result panels, PNG + PDF | `mpra/figures.py` |
| `report` | everything | one markdown summary | `mpra/report.py` |

Steps run in dependency order whatever order you list them in, and each
reads what the previous one wrote, so any step can be rerun alone.
`count` is excluded from the default because it needs FASTQs; everything
else runs in seconds.

Counting runs libraries in parallel: **148M reads in 80 seconds on four
cores**, so a full MPRA-3 run is minutes, not something to schedule around.

```
mpra_pipeline/
  main.py                    run from a clone without installing
  pyproject.toml             installable as `mpra-pipeline`
  START_HERE.md              setup and the per-run loop
  mpra/
    config.py                TOML loading, defaults, validation
    io.py                    reference tables, count files, xlsx reader
    _tsv.py, _toml.py        stdlib table and config readers (no pandas)
    counting.py              FASTQ -> counts, orientation probe, read quality
    aggregate.py             merge counts, apply the QC gate, write the report
    bundle.py                the ~20 KB run bundle: write, verify, unpack
    scaffold.py              `mpra init` -- create an experiment
    locate.py                find bundles on whichever mount Oak is on
    activity.py              pooling, CPM, A, R, quality flags
    qc.py                    seven quality checks
    stats.py                 tests, intervals, FDR, variance components
    compare.py               ad-hoc comparisons and the test advisor
    contrasts.py             declarative contrast engine
    synergy.py               additive and multiplicative combination models
    crossrun.py              shared-control comparison between two runs
    mpranalyze.py            optional MPRAnalyze cross-check (needs R)
    figures.py, style.py     panels and shared styling
    report.py, cli.py        markdown report, command-line driver
  notebooks/
    01_qc_and_counts.py      marimo, Part 1
    02_compare.py            marimo, Part 2
  workflow/
    Snakefile                the cluster half: reads in, bundle out
    rules/demux.smk          BCL -> FASTQ, with SampleSheet and
                             undetermined-fraction gates
    rules/count.smk          one counting job per library, then the QC gate
  profiles/sherlock/         SLURM settings for the engreitz partition
  scripts/
    env_sherlock.sh          modules + venv, in the order that works
    inspect_run.sh           read-only recon before anything expensive
    run_sherlock.sh          the launcher; resolves $SCRATCH
  templates/experiment.toml  what `mpra init` copies
  R/mpranalyze_runner.R      the R side of the optional cross-check
  config/                    legacy per-run TOMLs (mpra1, mpra3)
  tests/
    test_cluster_imports.py  the cluster core must stay stdlib-only
    test_stats.py            the statistics
    test_notebooks.py        notebooks vs the command line
    verify_against_legacy.py concordance with mpra3_analysis
```

---

## Methodological decisions

Each was a point where the legacy scripts disagreed with each other. The
resolutions below are driven by this project's own data, and every one is a
config key you can change.

### Technical replicate pooling — not actually a conflict

`03_activity.py` summed raw counts; `compute_activity.py` averaged them.
These give identical CPM, because the mean divides numerator and
denominator by the same k. The scripts never disagreed. What *would* matter
is averaging log-ratios across technical replicates, which nothing does.

The justification written into both docstrings — "technical replicate
depths differ by more than 2x" — is also not true of this data. Measured
depth ratios within an (assay, biorep):

| run | DNA | RNA |
|---|---|---|
| MPRA-3 | 1.12x, 1.41x | 1.28x, 1.16x |
| MPRA-1 | 1.15x, 1.10x | 1.32x, 1.08x |

The pipeline sums. `activity.pool_technical_replicates`.

### Pseudocount — a zero-guard, not a normalisation

Median pooled gDNA is 29,879 counts in MPRA-3 and 59,281 in MPRA-1; a
typical barcode's CPM is around 3,000. Adding 1 moves it by 0.03%. It
matters only where a count is zero, and those barcodes are flagged by the
depth floors anyway. `activity.pseudocount`.

### Depth floors flag, they do not drop

Pooled depth is sharply bimodal in both runs: a handful of near-dead
barcodes, then a 5th percentile in the thousands. Any floor between those
two points selects the same barcodes, so the number is not delicate — but
it should be read off the distribution, which `qc/pooled_depth.tsv`
prints, rather than assumed.

The floor that matters is on **RNA**, which no legacy script had.
pXSC209's barcodes carry pooled DNA counts of 1,000–3,000 and pooled RNA
counts of 1, 4 and 10. They clear every DNA floor, produce activity values
near −8 log2, and account for most of MPRA-3's residual kurtosis.

Flagged barcodes keep a `quality` and `quality_reason` column rather than
disappearing; `stats.quality_filter` decides what enters the statistics.
`qc.min_dna_count`, `qc.min_rna_count`.

### Confidence intervals use the t critical value

At n=5 the 1.96 normal approximation understates the interval by 42%; at
n=10, by 15%. Every MPRA-1-lineage script used 1.96. `stats.ci_method`.

### The default test is a permutation test

The within-construct residual — each barcode's activity minus the mean of
its own plasmid within its own biorep, which is exactly what a
construct-vs-reference t-test treats as normal noise — is not normal:

| | MPRA-3 | MPRA-1 |
|---|---|---|
| n | 473 | 289 |
| SD (log2) | 0.209 | 0.094 |
| skew | −1.24 | +0.59 |
| excess kurtosis | **26.1** | **9.9** |
| Shapiro–Wilk p | 6.5e-25 | 2.4e-25 |

Filtering does not fix it. An RNA floor of 1,000 removes the dead barcodes
and leaves excess kurtosis at 9.6 and 8.9.

The reason is in the next section: the spread is not sampling noise, so
there is no filter that makes it behave like noise. A permutation test
assumes only exchangeability under the null, which survives this.

Welch's t and Mann–Whitney are computed alongside (`stats.also_report`).
On the 39-candidate screen all three agree — Spearman rho = 0.95, the same
30 pass BH — and showing that agreement is more convincing than asserting
that one test is correct.

Mann–Whitney is not the default because its p-value floors at 1.8e-4 at
n=10 vs 10, too coarse to rank the strongest hits against each other.

**Exact enumeration.** At these sample sizes the permutation null can be
enumerated rather than sampled, so the p-values are exact:

| test | distinct rearrangements at n=10 | smallest attainable p |
|---|---|---|
| two-sample permutation | C(20,10) = 184,756 | 1.1e-5 |
| one-sample / paired sign-flip | 2¹⁰ = 1,024 | 2.0e-3 |
| Mann–Whitney | — | 1.8e-4 |

The sign-flip floor is worth remembering: a one-sample result reported at
p = 0.002 with n = 10 means "as extreme as this design allows", not
"p = 0.002 exactly". The parametric p beside it indicates how far past the
floor the effect actually sits.

### Multiple testing: BH, reported at two scopes

All tests in a screen share one reference group, so they are positively
dependent — the condition under which BH controls FDR. On the
39-candidate screen BH calls 30 and Bonferroni 19–22; Bonferroni is the
wrong instrument for a screen. Both `q_family` and `q_global` are always
written; `stats.fdr_scope` only selects which the call rule reads.

### Unit of replication: barcode-level, with guards and disclosure

Five barcodes times two bioreps gives 10 observations, but barcodes within
a flask are not independent draws. Measured on this data, the intraclass
correlation — the share of variance attributable to the biological
replicate — is 0.052, giving a Kish effective n of 8.3 against a nominal
10. The pseudo-replication penalty is real but small, because almost all
the variance sits between barcodes rather than between flasks.

Since the between-barcode spread is the dominant and reproducible error
term, the barcodes are the unit being generalised over, and collapsing to
n=2 would discard the error term that matters. Every result row carries
`icc_biorep`, `n_effective` and `true_biological_n` so the nominal n is
never read without its context.

Two guards sit on top of the p-value:

- **biological replicate sign agreement** — an effect appearing in only
  one flask is not called whatever its p-value
  (`stats.require_biorep_sign_agreement`).
- **effect floor** — the effect must reach a stated fraction of a named
  positive control's own effect, so statistically clean but trivial
  differences are not called.

---

## Two findings that came out of building this

### Barcode offsets are reproducible, so the within-construct spread is signal

Removing each plasmid's mean and correlating barcode deviations between
biological replicates gives **r = 0.91 (MPRA-3)** and **r = 0.93
(MPRA-1)**. If the spread were sampling noise that correlation would be
near zero. Each barcode carries a fixed offset that reproduces across
flasks. pXSC277 is the clearest case:

```
pXSC277-bc2    BR1 -1.656    BR2 -1.464     strongly repressive, both flasks
pXSC277-bc5    BR1 +0.191    BR2 +0.132     inactive, both flasks
```

A 1.6 log2 spread within one "identical" plasmid, replicating exactly.
Either the barcode modulates transcript stability, or those five plasmids
are not identical. This is now a standard QC output
(`qc_03_barcode_effect`, `qc/barcode_reproducibility.tsv`) with
`qc.barcode_heterogeneity_log2_range` flagging constructs that spread.

### MPRA-3's silencer positive controls inverted

The spiked controls, as R against their own promoter's noTFBS baseline:

| control | MPRA-1 | MPRA-3 |
|---|---|---|
| PPIF ePPIF | +1.884 | +2.474 |
| pFTH1 ePPIF | +1.958 | +2.711 |
| PPIF silencer | −0.301 | **+0.462** |
| pFTH1 silencer | −0.432 | **+0.372** |

Both enhancer controls reproduce and strengthen; both silencer controls
change sign. MPRA-3 has no working repression reference.

This matters for the legacy screen, because its effect floor was
`0.5 x` the positive control's effect. With that effect at +0.372, the
rule became `R <= +0.186` — which admits nearly every candidate instead of
filtering any. The 21 calls in `silencer_calls.tsv` rest on the q-value and
replicate agreement alone; the floor contributed nothing.

The pipeline detects the inversion, says so, and withholds calls by
default. `tests/verify_against_legacy.py` reproduces the legacy count
exactly once the floor is set aside:

```
legacy is_silencer:       21 of 38
meets alpha alone:        30
+ correct direction:      21
+ biorep sign agreement:  21
this pipeline called:      0 of 39   (effect floor blocked: control inverted)
```

Set `on_inverted = "ignore"` in the contrast's `effect_floor` to score on
q-value and replicate agreement alone — the same 21, honestly labelled.

Whether those 21 are real is now a question about the experiment, not the
code. `python -m mpra.crossrun <a>/experiment.toml <b>/experiment.toml` writes
the full comparison.

---

## Choosing the test, and what "n" means

Part 2 picks the test from the data you selected and shows the reasoning
(`mpra/compare.py`). Three things drive it.

**Pairing.** Two groups are paired only when the same physical observation
appears in both — the same barcode in the same flask, as in drug versus
vehicle. Different plasmids carry different barcodes, so a candidate
against a reference has nothing to pair on however equal the group sizes
look. This is detected rather than assumed.

**What counts as one observation.** This is the largest lever on the
answer, so it is a visible choice rather than a default buried in code.
The same comparison, pXSC249 against the pFTH1 baseline:

| one observation is | n per side | p | comment |
|---|---|---|---|
| barcode × biorep | 10 | 1.1e-5 | most power; barcodes in a flask are not independent |
| barcode, averaged over bioreps | 5 | 7.9e-3 | keeps the barcode spread, drops replicate noise |
| biological replicate | 2 | 0.33 | the only fully independent unit, and nearly powerless |

The effect size is identical across all three — only the precision claim
changes. The notebook reports the intraclass correlation and the resulting
effective n next to whichever you pick, so the pseudo-replication is
stated rather than hidden.

**Resolution floor.** Every test here is exactly enumerated at these
sample sizes, so its smallest attainable p is a property of the design:
1.1e-5 for a two-sample comparison at n=10 vs 10, 2.0e-3 for a sign-flip
test at n=10. A result at the floor means "as extreme as this design
permits", not an exact probability, and the notebook says so.

---

## MPRAnalyze

Available as an optional cross-check (`mpra/mpranalyze.py`, toggled in
Part 2), not as the default engine. It needs R with the Bioconductor
package; everything else works without it.

MPRAnalyze fits a gamma-Poisson model to the DNA and RNA counts directly,
with the DNA estimate entering the RNA model as an offset carrying its own
uncertainty rather than being divided out as a point estimate. That is a
real improvement over a ratio in principle. Three things argue against
making it primary here:

1. **Its barcode assumption is false for this data.** The vignette puts
   barcode in the DNA design only, because the model assumes a construct's
   barcodes are interchangeable replicates sharing one transcription rate,
   and warns that modelling barcode on the RNA side produces per-barcode
   rates and inflates comparative results. Here the per-barcode offset
   reproduces between biological replicates at r = 0.91–0.93 and survives
   subtracting DNA abundance, so it is a fixed effect with no term in the
   model — it would be absorbed into the dispersion parameter as if it
   were noise, which understates uncertainty.
2. **Its advantage needs more barcodes than this design has.** The gain
   comes from barcode multiplicity, demonstrated at 90–100 barcodes. At
   4–5 barcodes with deep counts the paper's own benchmark reports the
   model-based estimate performing no better than ratio estimates.
3. **Rectangular matrices fight the flag-don't-drop policy.** Flagged
   barcodes have to be zero-filled; the bridge reports how many cells that
   affected rather than doing it silently.

Where it is genuinely better is **treatment versus vehicle**, because its
control-based correction removes a systemic shift between arms that
library-size normalisation leaves behind. That case is detected
automatically: the bridge uses the comparative framework only when the two
sides are the same sequences under different conditions, and falls back to
quantification over the union when they are different constructs — where a
condition factor would produce a matrix that is half structural zeros and
a "differential" test with nothing to difference.

One caveat worth keeping in mind: MPRAnalyze defines its null from the
negative controls, so MPRA-3's inverted silencer controls would corrupt
that null rather than trip a guard the way the permutation pipeline's
`on_inverted` policy does.

Reference: Ashuach et al., *Genome Biology* 2019,
[doi:10.1186/s13059-019-1787-z](https://doi.org/10.1186/s13059-019-1787-z),
retrieved via PubMed.

---

## The QC gate

Counting that extracts nothing does not raise an error — it returns zeros,
which look like a biological result. So the run stops here rather than
three figures later. Thresholds live in `[gates]` in the experiment config:

| check | default | what it catches |
|---|---|---|
| `min_frac_barcode_extracted` | 0.80 | the anchor is not where the config says |
| `min_match_rate` | 0.80 | wrong whitelist, wrong strand, wrong library |
| `max_frac_polyg_of_extracted` | 0.05 | NextSeq dark cycles read as G, not N |
| `min_frac_barcodes_detected` | 0.90 | pool or transduction dropout |
| `min_total_reads` | 100,000 | a library that barely sequenced |

plus a check that all libraries agree on barcode orientation — if half the
run reads the opposite strand, the counts are not comparable and averaging
them would be meaningless.

Verified both ways on real data: MPRA-3 passes with 97–98% match rates,
and a deliberately reverse-complemented whitelist fails with match rates
of 9.8% and publishes nothing.

### Orientation

Read1 may carry the barcode or its reverse complement depending on where
the custom primer sits, and getting it wrong returns zeros rather than an
error. A previous run of this assay searched for an anchor on the opposite
strand and extracted nothing from ~70M reads across 31 libraries.

So orientation is probed on the first 200,000 reads of every library and
reported as `orientation_used`, `frac_hit_fwd` and `frac_hit_rc` in
`qc_summary.tsv`. The probe is deliberately anchor-free — requiring the
anchor would be circular, since a read on the other strand carries a
different constant sequence. The anchor is then checked separately in both
orientations, and a library that matches a whitelist but carries neither
anchor is counted without the anchor filter, with `anchor_found` false,
rather than the anchor silently rejecting every read.

Tested: with the whitelist reverse-complemented, `orientation = "auto"`
recovers the run completely (97% match, every library `rc`), and pinning
`orientation = "fwd"` makes the gate fail loudly.

---

---

## Why no pandas on the cluster

Your HDACi workflow's env file already records the reason:

> *"NOT pandas/numpy: the Snakefile and all workflow/scripts are
> stdlib-only"* — because *"on an HPC login node pip will happily try to
> compile numpy from source and fail."*

That decision is now enforced rather than remembered.
`tests/test_cluster_imports.py` imports each cluster module in a fresh
interpreter and fails if pandas, numpy, scipy, matplotlib or altair show
up in `sys.modules`:

```
mpra._tsv  mpra.config  mpra.counting  mpra.aggregate  mpra.bundle   <- stdlib only
mpra.io  mpra.activity  mpra.qc  mpra.stats  mpra.compare  ...       <- pandas fine
```

The second group only ever runs on a laptop or in molab. The same
reasoning drove the other cluster choices, all taken from your own notes:

- **`use-conda: false`.** Passing `--use-conda` without a conda binary on
  PATH is a hard error. Tools come from Lmod modules plus a pip venv.
- **No Snakemake SLURM executor plugin.** It requires `numpy>=2.4.5`, and
  every numpy from 2.3 onward ships cp312 wheels tagged `manylinux_2_27`
  or newer, which Sherlock's glibc predates — so pip falls back to the
  source tarball and the system assembler rejects `endbr64`. The stdlib-only
  rule was being defeated by the orchestrator itself. Instead one sbatch
  job runs Snakemake with `--cores`, which for a 43-second workload is
  faster anyway. `snakemake-executor-plugin-cluster-generic` is the escape
  hatch if per-rule submission is ever wanted; it has no numpy dependency.
- **`slurm_partition: engreitz`.** The lab's own 9 nodes, not preemptible.
  `normal` has been observed with zero idle nodes and ~54,000 cores
  queued, leaving jobs in PENDING indefinitely. Fall back to `owners` if
  engreitz is saturated — more nodes, preemptible, which `retries: 2`
  absorbs. Check with `sh_part`.
- **Resources sized close to the real need.** Over-requesting is not free;
  SLURM makes you queue for cores you never use.
- **`.snakemake/` lives in scratch**, not the repo and not Oak, so a
  killed run never leaves a stale lock in a shared directory.

---

---

## Reproducibility

`MPRA_3_bundle.zip` is the unit. It holds the counts, the per-library QC,
the read-quality arrays, the reference tables, the QC report and the exact
config, and its manifest records the pipeline's git commit and a SHA-256
of every member. `open_bundle()` verifies those checksums on load. Given a
figure and its bundle you can always answer which code and which settings
produced it.

`provenance/PUBLISHED.txt` records who published, when, from which scratch
directory, the git commit and how many files were uncommitted at the time.

Verified: the Snakemake workflow reproduces the previously validated MPRA-3
counts **byte-for-byte across all 13 libraries**, and the activity computed
from its bundle matches the command-line pipeline.

---

---

## Verification

```
python tests/test_cluster_imports.py       # no pandas on the cluster
python tests/test_stats.py                 # unit tests on the statistics
python tests/test_notebooks.py             # notebooks vs the command line
python tests/verify_against_legacy.py      # concordance with mpra3_analysis
```

The Snakemake workflow reproduces the previously validated MPRA-3 counts
**byte-for-byte across all 13 libraries**, and the QC gate was verified in
both directions: it passes the real run at 97-98% match rates and fails a
deliberately reverse-complemented whitelist at 9.8%, publishing nothing.

`test_notebooks.py` is what keeps the two halves honest. It runs both
notebooks end to end as scripts, checks that the bundle path reproduces
the CLI's activity table, and checks that an ad-hoc comparison in Part 2
reproduces the declared contrast for the same pair — currently to
**0.00e+00** on both effect size and p-value across all 39 candidates.

Against the scripts this replaces, on MPRA-3:

- `A_full` reproduces the legacy values exactly (max difference 0.0 across
  473 rows)
- DNA-side depth flagging matches the legacy exclusions exactly (17 rows)
- Welch p reproduces the legacy Welch p (max difference 4.9e-7)
- effect sizes match the legacy R exactly
- permutation and Welch rank the candidates the same (Spearman rho = 0.951)
- three additional rows are flagged by the new RNA floor
- the call-count difference is entirely the inverted effect floor,
  itemised above

The unit tests check the exact permutation enumeration against an
independent brute force, BH against a worked example, the delta-method
propagation in the synergy module, and the design-effect arithmetic.

---

## Adding a run

[START_HERE.md](START_HERE.md) has the operational version. This is what goes into the config itself.

1. Write `config/<run>.toml`. Copy the nearest existing one; only `run_id`,
   `[paths]` and the contrasts have to change.
2. Provide three reference tables:
   - `barcodes.tsv` — `barcode_id`, `plasmid_id`, `barcode_seq`, optional
     `source` and `native_barcode_id` (the id this barcode carries in its
     own run's count files, if different)
   - `plasmid_annotation.tsv` — `plasmid_id`, `promoter`, `cre`, `role`
   - `samples.tsv` — `sample_id`, `assay` (DNA/RNA), `biorep`, `techrep`,
     `counts_file`, optional `treatment` and `fastq_r1_glob`
3. Declare the questions as `[[contrasts]]`.

A `treatment` column is all a drug-arm run needs: pooling, reference
matching and contrast selection all carry it through, so a
vehicle-versus-treated comparison is a `kind = "paired"` contrast with
`pair_on = ["barcode_id", "biorep"]`.

### Contrast kinds

| kind | use | pairing |
|---|---|---|
| `two_sample` | each group against a common reference set | none — different barcodes on different plasmids |
| `paired` | matched comparison, e.g. drug vs vehicle | `pair_on`, default `["barcode_id", "biorep"]` |
| `one_sample` | each group against a fixed value, normally R vs 0 | — |
| `anova` | all groups at once, optional pairwise follow-up | — |

Combination effects are not two-group comparisons and are declared as
`[[synergy]]` blocks instead, which report the observed value against both
an additive and a multiplicative null.

---

## What was dropped, and why

| script | status |
|---|---|
| `matcha_count.py` | superseded by `counting.py`; `shawn_compat` mode reproduces it at r > 0.9999 per library, without needing the `matcha` package |
| `merge_counts.py` | replaced by the annotation join in `io.barcode_table` |
| `compute_activity.py` | superseded by `activity.py`; identical formula, see the pooling note |
| `compute_activity_{normalized,fold_change,percent_change}.py` | three scripts, one idea — now a scale choice at plotting time. `compute_activity_percent_change.py` also normalised an unmelted column, inconsistent with its two siblings |
| `plot_replicate_correlations.py` | computed Pearson r on raw counts while plotting log axes; `qc.techrep_correlation` does both on log2 CPM |
| `06_plots.py` | superseded by `07_hdaci_style_plots.py`, then by `figures.py` |
| `21_may_run_poster.py` | superseded by `22_poster_panels.py`, whose Welch/paired selection rule is carried forward |
| `enhancer_synergy.py` | carried into `synergy.py` with both models kept; its `classify()` compared a float against a function and never ran |
| `_dump_xlsx.py` | kept verbatim as `io.read_shared_strings` and friends |

Two schema bugs are fixed rather than carried over: `pEF` — a promoter on
4 plasmids — was absent from every annotation file, so any analysis
touching it silently selected nothing; and `23_biorep_by_promoter.py`
joined on an integer `plasmid` column against a `pXSC###` `plasmid_id`,
a join that never matched.

The old scripts are untouched in `../mpra3_analysis/scripts/`, and this
pipeline writes to its own `results/`, so both can be run and compared.

## Requirements

Python 3.11+ (for `tomllib`; `tomli` covers older), pandas, numpy, scipy,
matplotlib. The notebooks add marimo and altair, declared in their own
PEP 723 headers so they install themselves in a sandbox or in molab.

```bash
pip install -e .                       # the package, from a clone
pip install -e '.[notebook]'           # plus marimo
pip install git+https://github.com/ashna7n/mpra-pipeline   # without cloning
```

Optional: R with Bioconductor's MPRAnalyze, only for the cross-check in
Part 2. Everything else works without it.
