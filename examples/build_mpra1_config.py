#!/usr/bin/env python3
"""Generate MPRA-1's barcode whitelist, plasmid annotation and samplesheet.

MPRA-1's reference tables only ever existed as a primer-ordering
spreadsheet, which is why the legacy analysis scripts hardcoded promoter and
CRE assignments and why `pEF` -- a promoter present in 4 plasmids -- was
missing from every annotation file the newer pipeline wrote. This builds all
three tables from the primer CSV so that nothing is hardcoded downstream.

    python config/build_mpra1_config.py

Writes into config/mpra1/.
"""

from __future__ import annotations

import csv
from pathlib import Path

HERE = Path(__file__).parent
PRIMERS = (HERE / ".." / ".." / "MPRA_1" / "Shawn_analysis_v2" / "config"
           / "2026-01-30 MPRA_BC_primers.csv").resolve()
OUT = HERE / "mpra1_tables"

# plasmid N in MPRA-1's barcode sheet corresponds to pXSC(179+N) in the
# plasmid maps. Verified in 00_build_config.py against PLASMID_MAPS_MPRA-1/.
PXSC_OFFSET = 179

# Plasmid 14 (pXSC193) was excluded from MPRA-1's own annotation as UNKNOWN.
# It is kept in the whitelist so its reads are counted rather than silently
# falling into the unmatched pile, but marked so no contrast selects it.
EXCLUDED_PLASMIDS = {14}

# The 7 plasmids spiked into MPRA-3 as cross-run controls.
SPIKED_INTO_MPRA3 = {1, 5, 15, 23, 24, 27, 30}


def main() -> None:
    if not PRIMERS.exists():
        raise SystemExit(f"Primer sheet not found: {PRIMERS}")
    OUT.mkdir(parents=True, exist_ok=True)
    rows = list(csv.DictReader(open(PRIMERS)))

    barcodes, seen_plasmid = [], {}
    for r in rows:
        num = int(r["plasmid #"])
        pxsc = f"pXSC{num + PXSC_OFFSET}"
        barcodes.append({
            "barcode_id": f"{pxsc}-bc{r['bc #']}",
            "source": "mpra1",
            "plasmid_id": pxsc,
            "barcode_seq": r["Barcode"],
            "barcode_seq_alt": "",
            # The count files produced for this run are keyed by MPRA-1's own
            # "N-bcM" identifier; recording it here lets the loader remap.
            "native_barcode_id": r["Complete index"],
        })
        seen_plasmid.setdefault(num, (r["promoter"], r["CRE"]))

    with open(OUT / "barcodes.tsv", "w", newline="") as fh:
        w = csv.DictWriter(fh, delimiter="\t", fieldnames=list(barcodes[0]))
        w.writeheader()
        w.writerows(barcodes)

    plasmids = []
    for num in sorted(seen_plasmid):
        promoter, cre = seen_plasmid[num]
        if num in EXCLUDED_PLASMIDS:
            role = "excluded"
        elif cre == "noTFBS":
            role = "baseline"
        else:
            role = "element"
        plasmids.append({
            "plasmid_id": f"pXSC{num + PXSC_OFFSET}", "source": "mpra1",
            "promoter": promoter, "cre": cre, "role": role,
            # A separate flag rather than a role value: being shared with
            # MPRA-3 is orthogonal to being a baseline or an element.
            "spiked_into_mpra3": str(num in SPIKED_INTO_MPRA3).lower(),
            "n_barcodes": sum(1 for b in barcodes
                              if b["plasmid_id"] == f"pXSC{num + PXSC_OFFSET}"),
            "mpra1_plasmid_num": num,
            "orientation": "reverse" if cre.endswith("_rc") else "forward",
            "cre_base": cre[:-3] if cre.endswith("_rc") else cre,
        })

    with open(OUT / "plasmid_annotation.tsv", "w", newline="") as fh:
        w = csv.DictWriter(fh, delimiter="\t", fieldnames=list(plasmids[0]))
        w.writeheader()
        w.writerows(plasmids)

    samples = []
    for assay in ("DNA", "RNA"):
        for biorep in (1, 2):
            for techrep in (1, 2, 3):
                sid = f"{assay}-BR{biorep}-Rep{techrep}"
                samples.append({
                    "run_id": "mpra1", "sample_id": sid, "assay": assay,
                    "biorep": biorep, "techrep": techrep, "treatment": "",
                    "fastq_r1_glob": f"{sid}_S*_R1_001.fastq.gz",
                    "counts_file": f"{sid}_counts.csv",
                })
    with open(OUT / "samples.tsv", "w", newline="") as fh:
        w = csv.DictWriter(fh, delimiter="\t", fieldnames=list(samples[0]))
        w.writeheader()
        w.writerows(samples)

    present = set(seen_plasmid)
    missing_spikes = SPIKED_INTO_MPRA3 - present
    if missing_spikes:
        print(f"  note: spiked plasmid number(s) {sorted(missing_spikes)} are "
              f"not in the primer sheet")
    promoters = sorted({p["promoter"] for p in plasmids})
    print(f"Wrote {OUT}/barcodes.tsv            {len(barcodes)} barcodes")
    print(f"Wrote {OUT}/plasmid_annotation.tsv  {len(plasmids)} plasmids")
    print(f"Wrote {OUT}/samples.tsv             {len(samples)} libraries")
    print(f"  promoters: {promoters}")
    print(f"  (pEF was absent from every previous annotation file)")
    assert "pEF" in promoters, "pEF missing -- the gap this script exists to close"
    assert len(barcodes) == 145, f"expected 145 barcodes, got {len(barcodes)}"


if __name__ == "__main__":
    main()
