# Start here

Everything from nothing to a figure. Assumes you have not set anything up
and there is nothing on Oak yet.

There are four stages, and you only ever repeat the last three:

```
  ONCE          set up GitHub, Sherlock, your Mac
  PER RUN  1.   name the experiment            (one command)
           2.   count on the cluster           (one command)
           3.   open the notebooks             (Oak is mounted; nothing to copy)
```

---

# Part 0 — once, ever

## 0.1 Push this to GitHub

The code is on your Mac at `~/Claude/projects/MPRA_Projects/mpra_pipeline`
and is already a git repository with everything committed. It needs to be
on GitHub so Sherlock and molab can both get it.

Make an empty repo called `mpra-pipeline` on github.com. Do not tick
"Add a README" or "Add .gitignore" — this already has both. Leave the
licence dropdown on **None** for now; see the note at the end of this
file. Then:

```bash
cd ~/Claude/projects/MPRA_Projects/mpra_pipeline
git branch -M main
git remote add origin https://github.com/<your-username>/mpra-pipeline.git
git push -u origin main
```

If your GitHub username is not `ashna7n`, change it in two places:
`pyproject.toml` (the `[project.urls]` block) and the header of each file
in `notebooks/`.

**Public or private?** Private is the reversible choice: you can open it
with one click later, whereas making a public repo private does not undo
anything already cloned or indexed. The only thing public buys you is
molab — the notebooks install this package from a public git URL, and a
private repo would need a token. Everything else, including both
notebooks, works the same either way. Start private if you are unsure.

No data goes in either way: `.gitignore` already excludes FASTQ, counts,
bundles and results.

## 0.2 Set up Sherlock

Once the GitHub repo exists:

```bash
ssh <your-sunetid>@login.sherlock.stanford.edu

mkdir -p /oak/stanford/groups/engreitz/Users/$USER/MPRA
cd /oak/stanford/groups/engreitz/Users/$USER/MPRA
git clone https://github.com/<your-username>/mpra-pipeline.git Main_Scripts
cd Main_Scripts
source scripts/env_sherlock.sh
```

Before it exists, copy from your Mac instead:

```bash
bash scripts/sync_to_sherlock.sh         # shows what would change
bash scripts/sync_to_sherlock.sh --go    # copies
```

It mirrors the code and excludes `Experiments/`, results, scratch and
`.git`, so nothing the pipeline produced on Oak can be overwritten. Use
the same two commands whenever the code changes; once the repo is up,
`git push` here and `git pull` there replaces it.

That last line loads the Python module, makes `~/.venvs/mpra` the first
time, installs Snakemake into it, and then prints a table of what it
found. You want to see a version number next to `python`, `snakemake` and
`sbatch`. `bcl-convert` only matters if you demultiplex.

Run `source scripts/env_sherlock.sh` in any new Sherlock shell. It is
quick after the first time.

It is deliberately **not** conda. The cluster half of this pipeline uses
nothing but the Python standard library, so it needs no scientific stack —
which is what used to break, because pip on a login node tries to build
numpy from source and fails.

## 0.3 Mount Oak on your Mac

Finder → Cmd-K → your group's Oak `smb://` address. You need to be on the
Stanford VPN. Log in as `<sunetid>@stanford.edu`.

## 0.4 Set up your Mac

**Use pixi.** You already have it — it is what runs `mpra3_analysis` — and
it avoids both of the things that bite here.

```bash
cd ~/Claude/projects/MPRA_Projects/mpra_pipeline
pixi install
```

That reads `pyproject.toml`, fetches its own Python 3.12, installs
everything including marimo, and installs this package in editable mode so
your edits take effect without reinstalling. Then:

```bash
pixi run nb1      # Part 1: QC and counts
pixi run nb2      # Part 2: labelling and comparisons
pixi run find     # which bundles it can see
pixi shell        # a shell with `mpra`, `marimo` and `python` on PATH
```

<details>
<summary>Why not <code>pip install -e</code>?</summary>

Two reasons, both of which will stop you.

**`pip` is not a command on macOS.** There is `pip3`, or more reliably
`python3 -m pip`. Plain `pip` gives `bash: command not found`.

**Your `python3` may be too old.** This package needs 3.11 or newer
(`tomllib`, and Snakemake 8 on the cluster side). macOS ships whatever
Xcode's command line tools provide, which on many machines is 3.9. pip
then refuses outright:

```
ERROR: Package 'mpra-pipeline' requires a different Python: 3.9.6 not in '>=3.11'
```

Pixi sidesteps both: it reads `requires-python` and installs a matching
interpreter in the project folder, touching nothing system-wide.

If you would rather not use pixi, check first and then install:

```bash
python3 --version                       # must be 3.11 or newer
python3 -m pip install -e '.[notebook]'
```

</details>

Then tell it where Oak landed. Check what the mount is called in Finder,
then:

```bash
echo 'export MPRA_ROOT=/Volumes/<mount>/Users/<sunetid>/MPRA' >> ~/.zshrc
source ~/.zshrc
mpra find
```

`mpra find` lists every bundle it can see. Right now it will find nothing,
which is correct — you have not run anything. If it later says it cannot
find a bundle you know exists, `mpra find` prints every directory it
looked in.

---

# Part 1 — name the experiment

```bash
cd ~/Claude/projects/MPRA_Projects/mpra_pipeline     # or Main_Scripts on Sherlock
mpra init MPRA_4 --bcl /oak/stanford/groups/engreitz/Projects/SequencingRuns/<run>
```

Leave `--bcl` off if you already have per-sample FASTQ, and set
`fastq_dir` in the config instead.

This makes one folder:

```
Experiments/MPRA_4/
  experiment.toml      <- the only file you edit
  inputs/              what you supply
    barcodes.tsv            barcode_id, plasmid_id, barcode_seq
    samples.tsv             sample_id, assay, biorep, techrep, counts_file
    plasmid_annotation.tsv  plasmid_id, promoter, cre, role
  outputs/             everything the pipeline makes
```

The three tables are created with the right headers and no rows. Fill them
in. Then open `experiment.toml` and set:

- `description` — one sentence; it travels with every result
- the `[run]` block — where the reads are
- `[counting]` — the barcode length, offset and anchor for your design

Everything else has a default that is explained in a comment above it.

**The experiment folder is the unit.** Nothing about MPRA_4 lives anywhere
else, and nothing you put in `inputs/` is ever written to by the pipeline.

## Look before you run

```bash
bash scripts/inspect_run.sh MPRA_4
```

Read-only. It tells you whether the run directory holds BCLs or FASTQ, the
real cycle structure, whether your barcodes are unique and how close
together they are, and whether the poly-G filter would eat a real barcode.
Two minutes here saves an afternoon.

---

# Part 2 — count, on Sherlock

```bash
cd /oak/stanford/groups/engreitz/Users/$USER/MPRA/Main_Scripts
source scripts/env_sherlock.sh

bash scripts/run_sherlock.sh MPRA_4 --dry-run   # the plan, runs nothing
bash scripts/run_sherlock.sh MPRA_4 qc          # count, then stop at the QC gate
```

Read `Experiments/MPRA_4/outputs/qc/qc_report.txt`. It is a plain table:
reads, extraction rate, match rate, poly-G, barcodes seen, orientation,
mean quality — with the thresholds and a verdict. Nothing on the cluster
draws a plot; every figure comes later, interactively.

If it says PASS:

```bash
bash scripts/run_sherlock.sh MPRA_4             # the rest, then publish
```

This submits **one** SLURM job that runs the whole workflow with
`--cores 16`; the counting rules run as parallel processes inside it. For
scale, 148M reads across 13 libraries takes 43 seconds on four cores, so
submitting one job per rule would spend longer queueing than computing.

Resources for that job default to 16 cores, 32 GB and 4 hours, and are
overridable: `MPRA_CPUS=32 MPRA_TIME=12:00:00 bash scripts/run_sherlock.sh
MPRA_4`. Demultiplexing from BCL is the long pole; give it more time if
you do it.

`--dry-run`, `--unlock` and `--local` all run in your current shell rather
than submitting, since waiting in a queue to read a plan helps nobody.

Large files stay on `$SCRATCH` and are purged after about 90 days. Oak
keeps only the small permanent things, which is what ends up in
`Experiments/MPRA_4/outputs/`:

```
outputs/
  MPRA_4_bundle.zip      <- ~20 KB, what the notebooks read
  counts/counts_barcode.tsv
  qc/qc_summary.tsv, qc_report.txt, run_inspection.txt
  provenance/PUBLISHED.txt, experiment.toml
  analysis/              <- filled later, by you
```

### If the QC gate fails

It stops and publishes nothing, so there is no half-finished result to
clean up. The message names the library, the check, the value and the
threshold. The gate exists because counting that extracts nothing does not
raise an error — it returns zeros, which look like a biological result.

Most common cause: the barcode is not where `[counting]` says. The report
shows `orientation_used` per library, and `frac_hit_fwd` against
`frac_hit_rc`, so a flipped library is a number rather than an empty
column.

---

# Part 3 — analyse, on your Mac

Oak is mounted, so the bundle is already there. Nothing to copy.

```bash
cd ~/Claude/projects/MPRA_Projects/mpra_pipeline
pixi run nb1
```

It will print a URL and then sit there:

```
   ➜  URL: http://localhost:2718?access_token=...
```

That is marimo running, not marimo hung. **Open the URL in your browser**
— the notebook lives there, and the terminal stays occupied serving it
until you press Ctrl-C.

You may also see *"This notebook has inlined package dependencies.
Consider installing uv…"*. Ignore it. Pixi has already installed
everything; that message is marimo noticing the dependency header and
offering to build a throwaway environment you do not need.

**Notebook 1 is fixed.** Reads in, QC and counts out, no decisions to
make, so two experiments put through it are directly comparable. Read
quality, depth, jackpotting, replicate correlations, an outlier explorer
you can drag a box on, and the activity table.

When that looks right:

```bash
marimo edit notebooks/02_compare.py
```

**Notebook 2 is where you decide things.** Label the constructs in an
editable table that saves back to a TSV, build groups, and compare
whatever you like. The test follows from the data you selected and the
reasoning is shown every time. Collect comparisons into a set and they get
corrected together.

Both notebooks find the bundle themselves through the Oak mount.

---

# That is the whole loop

For the next run: `mpra init MPRA_5`, fill in the tables, run
`run_sherlock.sh`, open the notebooks. Parts 0.1–0.4 never repeat.

---

# What is in this repository

Only the pipeline. No data, no results — those live on Oak.

```
mpra-pipeline/
  START_HERE.md       this file
  README.md           why the pipeline does what it does: the statistical
                      decisions, what was measured, what was rejected
  mpra/               the package
  workflow/           Snakemake: the cluster half
  profiles/sherlock/  SLURM settings
  scripts/            env_sherlock.sh, inspect_run.sh, run_sherlock.sh
  templates/          what `mpra init` copies
  notebooks/          the two marimo notebooks
  examples/           MPRA-1 and MPRA-3, as worked references only
  tests/              four suites
  R/                  the optional MPRAnalyze cross-check
```

`examples/` is reference material, not something to edit. It holds the two
configs for the runs that already existed, and shows how each kind of
contrast is declared. For a new experiment use `mpra init`, never a copy
of these.

---

# Commands, all of them

| command | what it does |
|---|---|
| `mpra init <NAME>` | create an experiment folder |
| `mpra list` | experiments found |
| `mpra find` | bundles found, and where it looked (`pixi run find`) |
| `bash scripts/sync_to_sherlock.sh --go` | copy the code to Sherlock (until GitHub exists) |
| `bash scripts/inspect_run.sh <NAME>` | read-only recon before running |
| `bash scripts/run_sherlock.sh <NAME> --dry-run` | the plan |
| `bash scripts/run_sherlock.sh <NAME> qc` | count, stop at the QC gate |
| `bash scripts/run_sherlock.sh <NAME>` | everything, then publish |
| `bash scripts/run_sherlock.sh <NAME> --local` | run here instead of via SLURM |
| `bash scripts/run_sherlock.sh <NAME> --unlock` | after a killed run |
| `pixi run nb1` | QC and counts (or `marimo edit notebooks/01_qc_and_counts.py`) |
| `pixi run nb2` | labelling and comparisons |
| `pixi shell` | a shell with `mpra` and `marimo` on PATH |
| `mpra --config <experiment.toml> --steps all` | the whole analysis without notebooks |
| `python tests/test_stats.py` | and the other three suites in `tests/` |

---

# When something goes wrong

**`pip: command not found`** (on your Mac) — there is no `pip` on macOS.
Use `pixi install`, or `python3 -m pip` if you prefer.

**`requires a different Python: 3.9.x not in '>=3.11'`** — your system
Python is too old. `pixi install` fetches its own 3.12 and ignores it.

**`snakemake: command not found`** (on Sherlock) —
`source scripts/env_sherlock.sh`.

**marimo prints a URL and seems to hang** — it is serving the notebook.
Open the URL. Ctrl-C when you are done.

**numpy tries to compile on Sherlock and fails on `endbr64`** — this
should no longer happen. If it does, something pulled in
`snakemake-executor-plugin-slurm`, which requires `numpy>=2.4.5`, and no
numpy that new has a wheel for Sherlock's glibc. Install with
`pip install --only-binary numpy,pandas,scipy "snakemake>=8"`, which fails
fast instead of compiling for ten minutes.

**`SLURM_JOBID: unbound variable` after sourcing a script** — was a bug in
`env_sherlock.sh`, which used to `set -u` and leave it set in your shell.
Fixed. If you hit it in another shell, `set +u` clears it.

**`Directory cannot be locked`** — a previous run was killed:
`bash scripts/run_sherlock.sh <NAME> --unlock`.

**The QC gate failed** — read `outputs/qc/qc_report.txt`. Nothing was
published.

**`neither bcl-convert nor bcl2fastq on PATH`** —
`ml spider bcl-convert`, then add the module to `scripts/env_sherlock.sh`.

**The notebook finds no bundle** — `mpra find` prints every directory it
searched. Check the VPN and the Oak mount, and set `MPRA_ROOT` if the
mount is somewhere unexpected.

**Jobs sit in PENDING** — `sh_part` shows partition occupancy. The profile
uses `engreitz`, the lab's own nodes. If those are full, switch
`slurm_partition` in `profiles/sherlock/config.yaml` to `owners`: many
more nodes, but preemptible, which the profile's `retries: 2` absorbs.

**Numbers changed between runs of the same data** — they should not. Every
test is exactly enumerated at these sample sizes, so results are
deterministic. If they moved, the config changed; the bundle's manifest
records the one it was built with, along with the git commit.

---

# Where things live, in one picture

```
GitHub                 the code. Sherlock and molab both clone it.

Sherlock $SCRATCH      staged run directory, FASTQ, per-library counts.
                       Large, purged after ~90 days, never backed up.
                       Everything here can be rebuilt.

Oak  MPRA/
     Main_Scripts/     the clone you run from on the cluster
     Experiments/
       MPRA_4/
         experiment.toml
         inputs/       what you supplied
         outputs/      counts, QC, provenance, and the bundle

Your Mac               Oak mounted in Finder, so outputs/ is just a folder.
                       The notebooks read the bundle straight from it.
```

One rule holds the whole thing together: **the bundle is enough**. It
carries the counts, the QC, the reference tables, the config, the git
commit and a checksum of every member. Given a figure and its bundle you
can always say which code and which settings produced it.

---

# One thing still undecided: the licence

The repo has no `LICENSE` file, and that is deliberate for now.

Without one, default copyright applies: nobody has permission to copy,
modify or redistribute the code, even if the repo is public. That is the
right default while you think about it, and it is why the GitHub licence
dropdown should stay on **None**.

When you do decide, two things are worth knowing. A licence *grants*
permission rather than restricting it — if the goal is that others not use
the work, the lever is keeping the repo private, not the licence text. And
at Stanford the choice is not purely yours: the University generally owns
copyright in software created by its staff and students, such work is
licensed through the Office of Technology Licensing, and University-owned
code should carry `Copyright © 2026 The Board of Trustees of The Leland
Stanford Junior University` rather than a personal name. OTL does not
prefer one open-source licence over another. Sponsored-project funding can
constrain the choice further.

In practice labs put analysis code on GitHub under MIT or BSD-3 as a
matter of course. Ask Jesse what the lab does; that is the answer that
matters, and none of this is legal advice.

`pyproject.toml` currently declares `license = { text = "MIT" }` with no
file to back it. Resolve that when you decide — either add the matching
LICENSE file or drop the line.
