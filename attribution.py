"""Core logic for extract activity attribution. No Streamlit, no RDKit.

Separated from the UI so it can be tested on its own: run `python test_attribution.py`.

The question: for a crude extract with a measured antibacterial endpoint and a
GC-MS peak list, how much of the observed inhibition can the identified
compounds actually account for under concentration additivity?
"""

from __future__ import annotations

import json
import math
import re
from dataclasses import dataclass, asdict
from pathlib import Path

DATA_DIR = Path(__file__).parent / "data"


# ----------------------------------------------------------------------------
# Structure descriptors from a SMILES string.
# Verified to reproduce the reference implementation exactly on 87 structures
# (the whole built-in literature set plus the worked example).
# ----------------------------------------------------------------------------

def descriptors(smiles: str) -> dict | None:
    s = str(smiles).strip()
    if len(s) < 2:
        return None
    ring = bool(re.search(r"[0-9]|c|\[|N|S|P|F|Cl|Br|I|\+|\-|\.", s))
    n_c = len(re.findall(r"C(?!l)", s))
    n_o = s.count("O")
    cis = len(re.findall(r"(?=/C=C\\)", s))
    trans = len(re.findall(r"(?=/C=C/)", s))
    n_db = cis + trans + len(re.findall(r"C=C(?![\\/])", s))
    branched = 1 if re.search(r"C\(C\)", s) else 0
    n_ester = len(re.findall(r"C\(=O\)O", s)) + len(re.findall(r"OC\(=O\)", s))
    glycerol = bool(re.search(r"OCC\(O\)CO|OCC\(CO", s))

    head_group, acyl = "other", n_c
    if re.search(r"C\(=O\)N|NC\(=O\)", s):
        head_group = "amide"
    elif n_ester >= 2 and n_o >= 5 and glycerol:
        head_group, acyl = "diglyceride", (n_c - 3) // 2
    elif "C(=O)OCC(O)CO" in s or re.search(r"^OCC\(O\)COC\(=O\)", s):
        head_group, acyl = "monoglyceride", n_c - 3
    elif re.search(r"C\(=O\)OCC$", s) or re.match(r"^CCOC\(=O\)", s):
        head_group, acyl = "ethyl ester", n_c - 2
    elif re.search(r"C\(=O\)OC$", s) or re.match(r"^COC\(=O\)", s):
        head_group, acyl = "methyl ester", n_c - 1
    elif re.match(r"^CC\(=O\)OC", s):
        head_group, acyl = "alcohol acetate", n_c - 2
    elif re.search(r"C\(=O\)O$", s) or re.match(r"^OC=O", s):
        head_group = "free acid"
    elif "C(=O)" not in s and re.search(r"CO$|^OCC", s):
        head_group = "fatty alcohol"
    elif "C=O" in s and "C(=O)" not in s:
        head_group = "aldehyde"
    elif re.search(r"C\(=O\)C", s):
        head_group = "ketone"

    return {
        "head_group": head_group,
        "chain_length": float(acyl),
        "n_double_bonds": float(n_db),
        "n_cis": float(cis),
        "n_trans": float(trans),
        "branched": branched,
        "n_oxygen": float(n_o),
        "ring_or_hetero": ring,
        "chain_dev_from_12": abs(acyl - 12.0),
        "is_polyol_ester": 1 if "glyceride" in head_group else 0,
        "is_monohydric_ester": 1 if head_group in
            ("methyl ester", "ethyl ester", "alcohol acetate") else 0,
    }


def structure_key(smiles: str) -> str:
    """Lookup key: stereochemistry ignored, so a compound matches with or
    without stereo marks."""
    return re.sub(r"[/\\@]", "", str(smiles))


# ----------------------------------------------------------------------------
# The classifier, and the gate that makes it refuse rather than guess.
# ----------------------------------------------------------------------------

class Model:
    def __init__(self, path: Path | None = None):
        p = path or (DATA_DIR / "model.json")
        self.m = json.loads(Path(p).read_text())

    def refusal_reasons(self, d: dict) -> list[str]:
        """Empty list means the model may answer for this structure."""
        m, why = self.m, []
        if d["ring_or_hetero"]:
            why.append("contains a ring or a non-C/H/O atom")
        hg = d["head_group"]
        if hg in m["refuse_head_groups"]:
            why.append(f"{hg}: {m['refuse_head_groups'][hg]}")
        elif hg not in m["represented_head_groups"]:
            why.append(f'head group "{hg}" not represented in training')
        else:
            grp = m["support_group"][hg]
            n = m["group_support"][grp]
            if n < m["min_support"]:
                why.append(f"{grp} has only {n} training records")
        for f in m["box_features"]:
            lo, hi = m["ad_low"][f], m["ad_high"][f]
            if d[f] < lo or d[f] > hi:
                why.append(f"{f.replace('_', ' ')} {d[f]:g} outside training range {lo:g}-{hi:g}")
        return why

    def probability_active(self, d: dict) -> float:
        m = self.m
        z = m["intercept"]
        for i, f in enumerate(m["features"]):
            z += m["coef"][i] * ((d[f] - m["mean"][i]) / m["scale"][i])
        return 1.0 / (1.0 + math.exp(-z))

    @property
    def inactive_bound(self) -> float:
        return float(self.m["inactive_bound"])

    @property
    def validation(self) -> dict:
        return self.m["validation"]


def load_literature(path: Path | None = None) -> dict:
    p = path or (DATA_DIR / "literature.json")
    return json.loads(Path(p).read_text())


# ----------------------------------------------------------------------------
# Attribution
# ----------------------------------------------------------------------------

@dataclass
class PeakResult:
    name: str
    area_percent: float
    head_group: str
    conc_at_endpoint: float          # ug/mL
    own_mic: float | None            # ug/mL
    own_mic_text: str
    basis: str                       # literature | model | model_active | none
    note: str
    fic: float | None


@dataclass
class Attribution:
    sum_fic: float
    percent_explained: float
    synergy_needed: float | None
    area_literature: float
    area_model: float
    area_unattributable: float
    area_total: float
    endpoint: float
    endpoint_is_bound: bool
    candidates: list[str]
    peaks: list[PeakResult]

    def as_dict(self) -> dict:
        d = asdict(self)
        d["peaks"] = [asdict(p) for p in self.peaks]
        return d


def attribute(peaks, endpoint_ug_ml: float, model: Model, literature: dict,
              endpoint_is_bound: bool = True) -> Attribution:
    """peaks: iterable of (name, area_percent, smiles). smiles may be empty."""
    out, cand = [], []
    a_lit = a_mdl = a_non = a_tot = 0.0

    for name, area, smiles in peaks:
        area = float(area)
        a_tot += area
        conc = endpoint_ug_ml * area / 100.0
        d = descriptors(smiles) if smiles else None

        if d is None:
            out.append(PeakResult(name, area, "-", conc, None, "-", "none",
                                  "no structure supplied", None))
            a_non += area
            continue

        hit = literature.get(structure_key(smiles))
        if hit:
            low = hit["lowest"]
            note = f"{low['src']} | {low['strain']}"
            if hit["n_records"] > 1:
                note += f" | {hit['n_records']} records, {hit['spread']}x spread"
            out.append(PeakResult(name, area, d["head_group"], conc, low["mic"],
                                  ("" if low["rel"] == "=" else low["rel"] + " ") + str(low["mic"]),
                                  "literature", note, conc / low["mic"]))
            a_lit += area
            continue

        why = model.refusal_reasons(d)
        if why:
            out.append(PeakResult(name, area, d["head_group"], conc, None, "-",
                                  "none", "outside the model's domain: " + why[0], None))
            a_non += area
            continue

        p = model.probability_active(d)
        if p < 0.5:
            bound = model.inactive_bound
            out.append(PeakResult(
                name, area, d["head_group"], conc, bound, f">= {bound:g}", "model",
                f"classified inactive (p={p:.2f}); assigned the training set's inactive bound",
                conc / bound))
            a_mdl += area
        else:
            out.append(PeakResult(
                name, area, d["head_group"], conc, None, "-", "model_active",
                f"classified ACTIVE (p={p:.2f}) - no concentration available, so it adds no FIC",
                None))
            a_non += area
            cand.append(name)

    s = sum(p.fic for p in out if p.fic is not None)
    return Attribution(
        sum_fic=s,
        percent_explained=100.0 * s,
        synergy_needed=(1.0 / s) if s > 0 else None,
        area_literature=a_lit, area_model=a_mdl,
        area_unattributable=a_non, area_total=a_tot,
        endpoint=endpoint_ug_ml, endpoint_is_bound=endpoint_is_bound,
        candidates=cand, peaks=out,
    )


def parse_peak_table(text: str):
    """One peak per line: name, area %, SMILES. Tabs or commas.
    Returns (peaks, skipped_line_numbers)."""
    peaks, bad = [], []
    for i, line in enumerate(text.splitlines(), start=1):
        t = line.strip()
        if not t:
            continue
        fields = [x.strip() for x in (t.split("\t") if "\t" in t else t.split(","))]
        if len(fields) < 2:
            bad.append(i)
            continue
        if len(fields) >= 3:
            smiles = fields[-1]
            area_raw = fields[-2]
            name = ", ".join(fields[:-2])
        else:
            smiles, area_raw, name = "", fields[1], fields[0]
        try:
            area = float(area_raw)
        except ValueError:
            bad.append(i)
            continue
        peaks.append((name or f"peak {i}", area, smiles))
    return peaks, bad
