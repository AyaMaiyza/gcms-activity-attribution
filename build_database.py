#!/usr/bin/env python3
"""Add an organism to the MIC reference database, from ChEMBL.

The shipped database covers Staphylococcus aureus. Run this on your own machine
to add others; it appends to data/mic_reference.csv.gz in the same format, and
the app picks the new organism up from the sidebar with no other change.

    python build_database.py --organism "Escherichia coli" --tax-id 562
    python build_database.py --organism "Candida albicans" --tax-id 5476 --strain-contains 90028

Common NCBI taxonomy ids:

    Staphylococcus aureus     1280      Escherichia coli          562
    Pseudomonas aeruginosa     287      Klebsiella pneumoniae     573
    Bacillus subtilis         1423      Enterococcus faecalis    1351
    Streptococcus pyogenes    1314      Candida albicans         5476
    Acinetobacter baumannii    470      Mycobacterium tuberculosis 1773

Notes
-----
A single organism can hold 100,000+ activity records, so this pages through the
API and takes minutes to tens of minutes. It checkpoints after every page, so it
can be interrupted and restarted. Values in nM are converted to ug/mL using the
molecular weight, which needs RDKit; records whose units are neither nM nor
ug/mL are skipped and counted.

Restricting to one strain (--strain-contains) is usually worth it. MIC values
for the same compound differ by orders of magnitude between laboratories, and
mixing strains inherits all of that spread.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import json
import os
import sys
import time
import urllib.error
import urllib.parse
import urllib.request
from pathlib import Path

API = "https://www.ebi.ac.uk/chembl/api/data/activity.json"
DATA = Path(__file__).parent / "data"
OUT = DATA / "mic_reference.csv.gz"
HEADER = ["smiles", "name", "rel", "mic_ug_ml", "strain", "doc", "journal", "year", "organism"]


def fetch(url: str, tries: int = 10, pause: float = 2.0):
    """ChEMBL returns 500 under load often enough that retrying matters."""
    for attempt in range(tries):
        try:
            with urllib.request.urlopen(url, timeout=120) as r:
                return json.loads(r.read())
        except urllib.error.HTTPError as e:
            if e.code in (403, 404):
                raise SystemExit(f"\nChEMBL refused this request ({e.code}). "
                                 f"If you are behind a proxy that allowlists hosts, "
                                 f"www.ebi.ac.uk has to be reachable.\n{url}")
            wait = min(pause * (attempt + 1), 60)
            print(f"    HTTP {e.code}, retrying in {wait:.0f}s "
                  f"({attempt + 1}/{tries})", flush=True)
            time.sleep(wait)
        except Exception as e:
            wait = min(pause * (attempt + 1), 60)
            print(f"    {type(e).__name__}, retrying in {wait:.0f}s "
                  f"({attempt + 1}/{tries})", flush=True)
            time.sleep(wait)
    return None


def molwt():
    try:
        from rdkit import Chem, RDLogger
        from rdkit.Chem import Descriptors
        RDLogger.DisableLog("rdApp.*")

        def f(smiles):
            m = Chem.MolFromSmiles(smiles)
            return Descriptors.MolWt(m) if m is not None else None
        return f
    except ImportError:
        print("RDKit is not installed, so records reported in nM cannot be converted\n"
              "to ug/mL and will be skipped. pip install rdkit to keep them.")
        return lambda smiles: None


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--organism", required=True, help='label to store, e.g. "Escherichia coli"')
    ap.add_argument("--tax-id", required=True, type=int, help="NCBI taxonomy id")
    ap.add_argument("--strain-contains", default=None,
                    help="keep only assays whose strain or description contains this "
                         "(e.g. 25923). Strongly recommended.")
    ap.add_argument("--page-size", type=int, default=1000)
    ap.add_argument("--max-records", type=int, default=0, help="0 = no limit")
    ap.add_argument("--replace", action="store_true",
                    help="drop any rows this organism already has before adding")
    args = ap.parse_args()

    DATA.mkdir(exist_ok=True)
    ckpt = DATA / f".crawl_{args.tax_id}.json"
    state = json.loads(ckpt.read_text()) if ckpt.exists() else {"offset": 0, "rows": []}
    if state["offset"]:
        print(f"resuming at offset {state['offset']} with {len(state['rows'])} rows held")

    mw = molwt()
    skipped_units: dict[str, int] = {}
    q = {"standard_type": "MIC", "target_tax_id": args.tax_id, "limit": args.page_size}
    total = None

    while True:
        q["offset"] = state["offset"]
        url = API + "?" + urllib.parse.urlencode(q)
        page = fetch(url)
        if page is None:
            print("giving up on this page; progress is checkpointed, rerun to continue")
            return 1
        if total is None:
            total = page["page_meta"]["total_count"]
            print(f"{args.organism}: {total} MIC records in ChEMBL")
        acts = page.get("activities", [])
        if not acts:
            break

        for a in acts:
            smi = a.get("canonical_smiles")
            val = a.get("standard_value")
            if not smi or val is None:
                continue
            strain = str(a.get("assay_assay_strain") or "")
            desc = str(a.get("assay_description") or "")
            if args.strain_contains and args.strain_contains not in (strain + " " + desc):
                continue
            units = str(a.get("standard_units") or "")
            if units in ("ug.mL-1", "ug/mL"):
                ug = float(val)
            elif units == "nM":
                m = mw(smi)
                if m is None:
                    skipped_units["nM (no RDKit)"] = skipped_units.get("nM (no RDKit)", 0) + 1
                    continue
                ug = float(val) * m * 1e-6
            else:
                skipped_units[units or "(none)"] = skipped_units.get(units or "(none)", 0) + 1
                continue
            if ug <= 0:
                continue
            state["rows"].append([
                smi, str(a.get("molecule_pref_name") or ""),
                str(a.get("standard_relation") or "="), round(ug, 4),
                strain or "unspecified", str(a.get("document_chembl_id") or ""),
                str(a.get("document_journal") or ""),
                int(a.get("document_year") or 0), args.organism])

        state["offset"] += args.page_size
        ckpt.write_text(json.dumps(state))
        print(f"  {min(state['offset'], total)}/{total} scanned, "
              f"{len(state['rows'])} kept", flush=True)
        if state["offset"] >= total:
            break
        if args.max_records and len(state["rows"]) >= args.max_records:
            print("reached --max-records")
            break

    rows = state["rows"]
    if not rows:
        print("\nNothing kept. If you used --strain-contains, try without it, or check "
              "the strain string actually appears in ChEMBL's assay descriptions.")
        return 1

    existing = []
    if OUT.exists():
        with gzip.open(OUT, "rt") as f:
            r = csv.reader(f)
            next(r, None)
            existing = [x for x in r
                        if not (args.replace and len(x) > 8 and x[8] == args.organism)]
    before = len(existing)
    merged = {tuple(map(str, x)) for x in existing} | {tuple(map(str, x)) for x in rows}

    with gzip.open(OUT, "wt", newline="") as f:
        w = csv.writer(f)
        w.writerow(HEADER)
        for x in sorted(merged):
            w.writerow(x)

    ckpt.unlink(missing_ok=True)
    print(f"\n{args.organism}: {len(rows)} records kept, "
          f"{len({x[0] for x in rows})} distinct structures")
    if skipped_units:
        print("skipped for units:", skipped_units)
    print(f"{OUT}: {before} rows -> {len(merged)} rows, "
          f"{os.path.getsize(OUT) / 1e6:.2f} MB")
    print("\nRestart the app; the organism appears in the sidebar.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
