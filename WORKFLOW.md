# The workflow, start to finish

Two commands per sequencing run. Everything important lands on Oak before
you touch it, so there is nothing to remember to upload.

```
            Sherlock                    your laptop              molab
            ────────                    ───────────              ─────
 BCL ──┐
       ├─► 01_demux.sbatch ─► FASTQ
       │          │
       │          ▼
       └─► 02_count.sbatch ─► counts ─► 03_bundle.zip ──┬─► pull.sh ─► notebooks
                                             (18 KB)    │
                                                        └─► drag into sidebar
```

---

## Once, to set up

**On Sherlock**

```bash
cd ~
git clone https://github.com/ashna7n/mpra-pipeline.git
cd mpra-pipeline
```

Check the four settings at the top of `sherlock/config.sh` — Oak root,
pipeline directory, conda environment, SLURM partition. They have sensible
defaults for your account; `sh_part` tells you which partitions you can use.

**On your laptop**

```bash
git clone https://github.com/ashna7n/mpra-pipeline.git
cd mpra-pipeline
pip install -e .
echo 'export SHERLOCK_USER=ashna7n' >> ~/.zshrc
```

**On molab** — paste the GitHub URL of a notebook into the new-notebook
dropdown. molab keeps GitHub as the source of truth, so anything you push
shows up there without re-adding it.

---

## Per run

### 1. Write a run config

Copy the nearest existing one in `config/` and change `run_id`, `[paths]`
and the contrasts. This is the only file that knows anything about the
experiment.

### 2. On Sherlock, one command

```bash
cd ~/mpra-pipeline && git pull
./sherlock/run.sh mpra4 config/mpra4.toml /oak/.../SequencingRuns/<run>
```

Leave the last argument off if the FASTQ already exist; it skips
demultiplexing and goes straight to counting.

This creates the run folder on Oak, demultiplexes, counts, runs FastQC,
and writes the bundle:

```
/oak/stanford/groups/engreitz/Users/ashna7n/MPRA/mpra4/
  01_fastq/        demultiplexed reads        (large, stays here)
  02_counts/       per-library counts + stats
  03_bundle.zip    <- the only file you move
  04_results/      fastqc/ and anything the pipeline writes here
  logs/            one file per SLURM job
  MANIFEST.json    git commit, config, checksums, timestamps
```

It stops rather than continuing if the SampleSheet has duplicate indices or
mixed index lengths, if more than 20% of reads land in Undetermined, or if
any library matches less than 80% of its reads to the whitelist. Each of
those is a silent-garbage failure mode, so they fail loudly instead.

Watch it with `squeue -u $USER`. Counting 148M reads took 80 seconds on
four cores, so on a 16-core allocation the whole thing is a few minutes
plus demultiplexing.

### 3. On your laptop, one command

```bash
scripts/pull.sh mpra4
```

Brings `03_bundle.zip` and `MANIFEST.json` into `runs/mpra4/`. One SSH
connection is reused for every transfer, so Duo asks once. Add
`--with-results` to fetch the FastQC reports too.

### 4. Open the notebooks

```bash
marimo edit notebooks/01_qc_and_counts.py
```

It finds `runs/mpra4/03_bundle.zip` by itself. When you are happy with the
QC, open `notebooks/02_compare.py` and start labelling and comparing.

To work in molab instead, open the notebook there and drag the same
`03_bundle.zip` into the sidebar. Uploaded files persist between sessions,
so this is once per run, not once per sitting.

---

## What lives where, and why

| | where | why |
|---|---|---|
| raw reads, FASTQ | Oak only | large, and nothing downstream needs them |
| counts, read QC | Oak, and inside the bundle | small, and regenerating them costs a cluster job |
| the bundle | Oak, pulled to your laptop | 18 KB, regenerates every downstream analysis |
| figures, tables | your laptop, pushed nowhere | outputs, remade in seconds from the bundle |
| code | GitHub | so molab, Sherlock and your laptop all run the same thing |
| labels you assign | `runs/<run>/labels.tsv` | your decisions, versioned with the run not the code |

The bundle is the reproducibility unit. Its `MANIFEST.json` records the
pipeline's git commit, the exact config, and a SHA-256 of every member, and
`open_bundle()` verifies those checksums on load. Given a figure and its
bundle, you can always answer which code and which settings produced it.

---

## Running the same thing three places

The notebooks carry a PEP 723 header declaring their own dependencies,
including this package from GitHub:

```python
# /// script
# dependencies = [
#     "marimo", "altair>=5.4", "pandas>=2.0", ...,
#     "mpra-pipeline @ git+https://github.com/ashna7n/mpra-pipeline@main",
# ]
# ///
```

So one notebook file works in all three places without carrying a second
copy of any statistic:

- **locally from a clone** — the notebook finds the package next to itself,
  no install needed
- **locally in a sandbox** — `marimo edit --sandbox notebooks/02_compare.py`
  builds an isolated environment from that header
- **in molab** — the header is what molab's package manager reads

A number in a notebook and a number from `mpra --config ... --steps stats`
come from the same function. `tests/test_notebooks.py` asserts it: the
interactive comparison path reproduces the declared contrasts to 0.00e+00.

---

## Privacy

molab notebooks are public but undiscoverable — anyone with the URL can
view them, and that is what makes sharing work. Counts and log2 activity
on an unlisted URL is a deliberate choice, recorded here so it is not a
surprise later. Raw reads never leave Oak.

For anything you would rather not put there, run the identical notebook
locally with `marimo edit`; nothing leaves your machine.

---

## If something goes wrong

**The Sherlock job failed.** `logs/` in the run folder has one file per
job. Both gates print what they found before exiting.

**`pull.sh` found nothing.** The job has not finished, or wrote elsewhere:
`ssh ashna7n@login.sherlock.stanford.edu 'ls -l /oak/.../MPRA/<run>'`.

**The notebook cannot find the package.** From a clone it searches upward
for `mpra/`; outside one, `pip install -e .` or let the PEP 723 header
install it.

**A bundle fails to open.** `open_bundle()` verifies checksums and names
the member that does not match — normally a truncated transfer. Pull again.

**Numbers moved between runs of the same data.** They should not. Every
test is exactly enumerated at these sample sizes, so results are
deterministic. If they did move, the config changed; `MANIFEST.json` holds
the one the bundle was made with.
