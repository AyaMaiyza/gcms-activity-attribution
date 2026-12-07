"""Core logic for extract activity attribution. No Streamlit.

Separated from the UI so it can be tested on its own: run `python test_attribution.py`.

Two questions, one calculation:

  "Can the identified compounds account for the measured activity?"   (attribution)
  "Which compound should I isolate first?"                            (priority)

Both come from the same quantity: the concentration of each compound present at
the extract's endpoint, divided by the concentration that compound needs on its
own. Under Loewe additivity a mixture that just inhibits growth satisfies
sum(FIC) = 1.
"""

from __future__ import annotations

import gzip
import json
import math
import re
import urllib.parse
import urllib.request
from dataclasses import dataclass, asdict, field
from pathlib import Path

DATA_DIR = Path(__file__).parent / "data"


# ---------------------------------------------------------------------------
# Structures
# ---------------------------------------------------------------------------

def structure_key(smiles: str) -> str:
    """Lookup key with stereochemistry ignored, so a compound matches whether or
    not stereo marks were supplied."""
    return re.sub(r"[/\\@]", "", str(smiles))


def descriptors(smiles: str) -> dict | None:
    """Head group and chain descriptors from a SMILES string, without a
    cheminformatics library. Verified against a reference implementation on 87
    structures; see test_attribution.py."""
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


# ---------------------------------------------------------------------------
# What the reference data supports, by chemical class
# ---------------------------------------------------------------------------
# Measured per class with a standard model on the shipped database, by
# class_support.py. This is a property of the DATABASE, not a confidence in
# this app's lipid classifier, which has its own validation figures: it answers
# whether the published record can support read-across in a given chemistry at
# all. Some classes sit at chance, and a user is entitled to know that before
# reading an estimate for a compound in one of them.


def chemical_class(smiles: str) -> str | None:
    """Rings, aromaticity and heteroatoms. Same definition as class_support.py.

    RDKit is imported here rather than at module scope, as everywhere else in
    this file: the app runs without it, with similarity search switched off.
    """
    if not smiles:
        return None
    try:
        from rdkit import Chem, RDLogger
        from rdkit.Chem import rdMolDescriptors
        RDLogger.DisableLog("rdApp.*")
    except Exception:
        return None
    m = Chem.MolFromSmiles(smiles)
    if m is None:
        return None
    ar = rdMolDescriptors.CalcNumAromaticRings(m)
    rings = rdMolDescriptors.CalcNumRings(m)
    het = {a.GetSymbol() for a in m.GetAtoms()} - {"C", "H"}
    if rings == 0:
        return "acyclic/lipid" if het <= {"O"} else "acyclic/heteroatom"
    if ar == 0:
        return f"alicyclic/{min(rings, 3)}ring"
    core = "N" if "N" in het else ("S" if "S" in het else
                                   ("O" if "O" in het else "none"))
    return f"aromatic/{min(ar, 3)}ar/{core}"


def load_class_support(organism: str | None = None,
                       path: Path | None = None) -> dict:
    """The per-class table for one organism.

    The file holds one entry per organism, because the app offers eight and a
    table measured on S. aureus shown under E. coli would be the wrong number
    under the right label. Returns {} when that organism was not measured --
    the caller shows nothing rather than something borrowed.
    """
    p = path or (DATA_DIR / "class_support.json")
    try:
        blob = json.loads(Path(p).read_text())
    except Exception:
        return {}
    by_org = blob.get("by_organism")
    if by_org is None:                      # single-organism file, older format
        return blob if (organism is None
                        or blob.get("organism") == organism) else {}
    if organism is None:
        return next(iter(by_org.values()), {})
    return by_org.get(organism, {})


# Resolving a compound: name, SMILES, or both
# ---------------------------------------------------------------------------

PUBCHEM = ("https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/{}"
           "/property/SMILES,ConnectivitySMILES,MolecularFormula,MolecularWeight/JSON")


def load_name_cache(path: Path | None = None) -> dict:
    p = path or (DATA_DIR / "name_cache.json")
    try:
        return json.loads(Path(p).read_text())
    except Exception:
        return {}


def resolve_name(name: str, cache: dict, allow_network: bool = True,
                 timeout: float = 12.0) -> tuple[str, str]:
    """name -> (smiles, how). `how` is one of: cache, pubchem, unresolved.

    The cache is consulted first so the app works with no network at all."""
    key = str(name).strip().lower()
    if not key:
        return "", "unresolved"
    hit = cache.get(key)
    if hit and hit.get("smiles"):
        return hit["smiles"], "cache"
    if not allow_network:
        return "", "unresolved"
    try:
        url = PUBCHEM.format(urllib.parse.quote(str(name).strip()))
        with urllib.request.urlopen(url, timeout=timeout) as r:
            pr = json.loads(r.read())["PropertyTable"]["Properties"][0]
        smi = pr.get("SMILES") or pr.get("ConnectivitySMILES") or ""
        if smi:
            cache[key] = {"cid": pr.get("CID"), "smiles": smi,
                          "flat": pr.get("ConnectivitySMILES", ""),
                          "formula": pr.get("MolecularFormula", ""),
                          "mw": float(pr.get("MolecularWeight") or 0)}
            return smi, "pubchem"
    except Exception:
        pass
    return "", "unresolved"


# ---------------------------------------------------------------------------
# The MIC reference database
# ---------------------------------------------------------------------------

@dataclass
class Record:
    mic: float
    rel: str
    strain: str
    doc: str
    journal: str
    year: int
    name: str

    def citation(self) -> str:
        bits = [b for b in (self.journal, str(self.year) if self.year else "") if b]
        ref = " ".join(bits) if bits else "no journal recorded"
        return f"ChEMBL {self.doc} ({ref})"


class Database:
    """MIC records keyed by structure, for one or more organisms.

    `organism=None` loads every record, which is what the app does once to list
    the organisms; passing one keeps only its records, which is what the lookup
    and the similarity index use."""

    def __init__(self, path: Path | None = None, organism: str | None = None):
        p = path or (DATA_DIR / "mic_reference.csv.gz")
        self.by_key: dict[str, list[Record]] = {}
        self.keys: list[str] = []
        self.smiles_of: dict[str, str] = {}
        self.organisms: dict[str, int] = {}
        import csv
        opener = gzip.open if str(p).endswith(".gz") else open
        with opener(p, "rt", newline="") as f:
            reader = csv.reader(f)
            header = next(reader)
            idx = {name: i for i, name in enumerate(header)}
            for row in reader:
                org = row[idx["organism"]]
                self.organisms[org] = self.organisms.get(org, 0) + 1
                if organism and org != organism:
                    continue
                smi = row[idx["smiles"]]
                try:
                    mic = float(row[idx["mic_ug_ml"]])
                except ValueError:
                    continue
                k = structure_key(smi)
                self.by_key.setdefault(k, []).append(Record(
                    mic=mic, rel=row[idx["rel"]] or "=", strain=row[idx["strain"]],
                    doc=row[idx["doc"]], journal=row[idx["journal"]],
                    year=int(row[idx["year"]] or 0), name=row[idx["name"]]))
                self.smiles_of.setdefault(k, smi)
        self.keys = list(self.by_key)

    def __len__(self) -> int:
        return len(self.by_key)

    @property
    def n_records(self) -> int:
        return sum(len(v) for v in self.by_key.values())

    @property
    def n_documents(self) -> int:
        return len({r.doc for v in self.by_key.values() for r in v})

    def lookup(self, smiles: str) -> list[Record] | None:
        return self.by_key.get(structure_key(smiles))

    @staticmethod
    def summarise(recs: list[Record]) -> dict:
        """The lowest value is used: it is the most favourable to the compound,
        which keeps an exclusion one-sided. The spread is reported because the
        same compound is often measured orders of magnitude apart."""
        lo = min(recs, key=lambda r: r.mic)
        hi = max(r.mic for r in recs)
        return {"mic": lo.mic, "rel": lo.rel, "strain": lo.strain,
                "citation": lo.citation(), "n_records": len(recs),
                "spread": round(hi / lo.mic, 1) if lo.mic > 0 else None,
                "citations": sorted({r.citation() for r in recs})}


# ---------------------------------------------------------------------------
# Similarity search (optional: needs RDKit)
# ---------------------------------------------------------------------------

class Similarity:
    """Nearest-neighbour search over the database. Atom-pair fingerprints, because
    binary circular fingerprints cannot separate a homologous series: ECFP4 gives
    Tanimoto 1.000 for every saturated fatty acid from C7 to C20, while chain
    length is the dominant determinant of potency in that class.
    See descriptor_failure.py."""

    available = False

    def __init__(self, db: Database, cache_dir: Path | None = None):
        self.db = db
        self.fps = []
        self.keys = []
        self.groups = []
        try:
            from rdkit import Chem, RDLogger
            from rdkit.Chem import rdFingerprintGenerator
            RDLogger.DisableLog("rdApp.*")
            self._Chem = Chem
            self._gen = rdFingerprintGenerator.GetAtomPairGenerator(fpSize=2048)
        except ImportError:
            self.available = False
            return

        # Building the index over tens of thousands of structures takes tens of
        # seconds, which is too long to make someone wait for on every restart,
        # so it is cached beside the data and keyed to the database's contents.
        cache = self._cache_path(db, cache_dir)
        if cache is not None and cache.exists():
            try:
                self._load_cache(cache)
                self.available = True
                return
            except Exception:
                pass                      # a stale or truncated cache: rebuild

        from rdkit.DataStructs import cDataStructs  # noqa: F401  (needed by FromBinary)
        for k in db.keys:
            smi = db.smiles_of[k]
            m = self._Chem.MolFromSmiles(smi)
            if m is None:
                continue
            self.fps.append(self._gen.GetCountFingerprint(m))
            self.keys.append(k)
            d = descriptors(smi)
            self.groups.append(d["head_group"] if d else "other")
        self.available = True
        if cache is not None:
            try:
                self._save_cache(cache)
            except Exception:
                pass                      # a read-only directory is not an error

    @staticmethod
    def _cache_path(db: Database, cache_dir: Path | None) -> Path | None:
        import hashlib
        h = hashlib.sha256()
        h.update(str(len(db.keys)).encode())
        for k in db.keys[:200]:
            h.update(k.encode())
        d = Path(cache_dir) if cache_dir else DATA_DIR
        return d / f".fp_{h.hexdigest()[:16]}.pkl"

    def _save_cache(self, path: Path) -> None:
        import pickle
        with open(path, "wb") as f:
            pickle.dump({"keys": self.keys, "groups": self.groups,
                         "fps": [fp.ToBinary() for fp in self.fps]}, f, protocol=4)

    def _load_cache(self, path: Path) -> None:
        import pickle
        from rdkit.DataStructs.cDataStructs import UIntSparseIntVect
        with open(path, "rb") as f:
            d = pickle.load(f)
        fps = [UIntSparseIntVect(b) for b in d["fps"]]
        if len(fps) != len(d["keys"]):
            raise ValueError("cache is inconsistent")
        self.fps, self.keys, self.groups = fps, d["keys"], d["groups"]

    def nearest(self, smiles: str, same_head_group: bool = True) -> tuple[str, float] | None:
        """Nearest measured structure, by default restricted to the same head group.

        Without that restriction the search picks chemically wrong analogues: a
        fatty acid is the nearest neighbour of its own methyl ester at Tanimoto
        0.72, yet the free acid inhibits around 100 ug/mL where the ester is
        inactive above 4000. Head group matters nearly as much as chain length,
        and a distance-based fingerprint does not capture it."""
        if not self.available:
            return None
        from rdkit import DataStructs
        m = self._Chem.MolFromSmiles(str(smiles))
        if m is None:
            return None
        d = descriptors(smiles)
        want = d["head_group"] if d else None
        q = self._gen.GetCountFingerprint(m)
        sims = DataStructs.BulkTanimotoSimilarity(q, self.fps)
        pool = range(len(sims))
        if same_head_group and want:
            pool = [i for i in pool if self.groups[i] == want]
            if not pool:
                return None
        i = max(pool, key=sims.__getitem__)
        return self.keys[i], float(sims[i])


# ---------------------------------------------------------------------------
# The classifier, and the gate that makes it refuse rather than guess
# ---------------------------------------------------------------------------

class Model:
    def __init__(self, path: Path | None = None):
        self.m = json.loads(Path(path or (DATA_DIR / "model.json")).read_text())

    def refusal_reasons(self, d: dict) -> list[str]:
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
                why.append(f"{f.replace('_',' ')} {d[f]:g} outside training range {lo:g}-{hi:g}")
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


# ---------------------------------------------------------------------------
# Attribution
# ---------------------------------------------------------------------------

@dataclass
class PeakResult:
    name: str
    fraction_percent: float
    smiles: str
    resolved_by: str                 # given | cache | pubchem | unresolved
    head_group: str
    conc_at_endpoint: float
    own_mic: float | None
    own_mic_text: str
    basis: str                       # literature | similar | model | model_active | none
    note: str
    fic: float | None
    shortfall: float | None          # how many times more potent it would have to be
    citations: list[str] = field(default_factory=list)


@dataclass
class Attribution:
    sum_fic: float
    percent_explained: float
    synergy_needed: float | None
    area_literature: float
    area_similar: float
    area_model: float
    area_unattributable: float
    area_total: float
    endpoint: float
    endpoint_is_bound: bool
    input_is_mass: bool
    candidates: list[str]
    peaks: list[PeakResult]

    @property
    def priority(self) -> list[PeakResult]:
        """Isolation priority, per peak: closest to accounting for the activity
        first. Same arithmetic as the attribution, read the other way round."""
        have = [p for p in self.peaks if p.shortfall is not None]
        rest = [p for p in self.peaks if p.shortfall is None]
        return sorted(have, key=lambda p: p.shortfall) + \
            sorted(rest, key=lambda p: -p.fraction_percent)

    @property
    def priority_by_compound(self) -> list[PeakResult]:
        """Isolation priority with peaks of the same structure combined.

        A chromatogram often splits one compound across several peaks (isomers,
        or the same name at three retention times). For deciding what to isolate,
        the fractions add: what matters is how much of that compound the extract
        holds in total, not how many peaks it was spread over."""
        groups: dict[str, list[PeakResult]] = {}
        singles: list[PeakResult] = []
        for p in self.peaks:
            if p.smiles:
                groups.setdefault(structure_key(p.smiles), []).append(p)
            else:
                singles.append(p)
        merged: list[PeakResult] = []
        for members in groups.values():
            if len(members) == 1:
                merged.append(members[0])
                continue
            first = members[0]
            frac = sum(m.fraction_percent for m in members)
            conc = sum(m.conc_at_endpoint for m in members)
            fic = sum(m.fic for m in members if m.fic is not None) or None
            names = sorted({m.name for m in members})
            merged.append(PeakResult(
                name=names[0] if len(names) == 1 else " / ".join(names),
                fraction_percent=frac, smiles=first.smiles,
                resolved_by=first.resolved_by, head_group=first.head_group,
                conc_at_endpoint=conc, own_mic=first.own_mic,
                own_mic_text=first.own_mic_text, basis=first.basis,
                note=f"{len(members)} peaks of the same structure combined · {first.note}",
                fic=fic,
                shortfall=(first.own_mic / conc) if (first.own_mic and conc > 0) else None,
                citations=first.citations))
        have = [p for p in merged if p.shortfall is not None]
        rest = [p for p in merged if p.shortfall is None] + singles
        return sorted(have, key=lambda p: p.shortfall) + \
            sorted(rest, key=lambda p: -p.fraction_percent)

    def as_dict(self) -> dict:
        d = asdict(self)
        d["peaks"] = [asdict(p) for p in self.peaks]
        return d


def attribute(peaks, endpoint_ug_ml: float, model: Model, db: Database,
              sim: Similarity | None = None, name_cache: dict | None = None,
              allow_network: bool = True, endpoint_is_bound: bool = True,
              input_is_mass: bool = False, sim_threshold: float = 0.65,
              abstain_band: float = 0.15) -> Attribution:
    """peaks: iterable of (name, fraction_percent, smiles). Either may be blank:
    a name is resolved to a structure, a structure needs no name."""
    cache = name_cache if name_cache is not None else {}
    out, cand = [], []
    a_lit = a_sim = a_mdl = a_non = a_tot = 0.0

    for name, frac, smiles in peaks:
        frac = float(frac)
        a_tot += frac
        conc = endpoint_ug_ml * frac / 100.0
        smiles = str(smiles or "").strip()
        how = "given" if smiles else "unresolved"
        if not smiles and name:
            smiles, how = resolve_name(name, cache, allow_network)

        def add(**kw):
            base = dict(name=name or "(unnamed)", fraction_percent=frac, smiles=smiles,
                        resolved_by=how, head_group="-", conc_at_endpoint=conc,
                        own_mic=None, own_mic_text="-", basis="none", note="",
                        fic=None, shortfall=None, citations=[])
            base.update(kw)
            out.append(PeakResult(**base))

        d = descriptors(smiles) if smiles else None
        if d is None:
            add(note="no structure: give a SMILES, or a name PubChem recognises")
            a_non += frac
            continue

        recs = db.lookup(smiles)
        if recs:
            s = Database.summarise(recs)
            note = f"{s['citation']} · {s['strain']}"
            if s["n_records"] > 1:
                note += f" · {s['n_records']} records, {s['spread']}x spread"
            add(head_group=d["head_group"], own_mic=s["mic"],
                own_mic_text=("" if s["rel"] == "=" else s["rel"] + " ") + f"{s['mic']:g}",
                basis="literature", note=note, fic=conc / s["mic"],
                shortfall=s["mic"] / conc if conc > 0 else None,
                citations=s["citations"])
            a_lit += frac
            continue

        near = sim.nearest(smiles) if sim is not None else None
        if near and near[1] >= sim_threshold:
            k, t = near
            s = Database.summarise(db.by_key[k])
            add(head_group=d["head_group"], own_mic=s["mic"],
                own_mic_text=f"~{s['mic']:g}", basis="similar",
                note=(f"nearest measured analogue of the same head group, Tanimoto {t:.2f} "
                      f"— an estimate, not a "
                      f"measurement of this compound · {s['citation']}"),
                fic=conc / s["mic"], shortfall=s["mic"] / conc if conc > 0 else None,
                citations=s["citations"])
            a_sim += frac
            continue

        why = model.refusal_reasons(d)
        if why:
            extra = f"; nearest measured analogue only Tanimoto {near[1]:.2f}" if near else ""
            add(head_group=d["head_group"],
                note="outside the model's domain: " + why[0] + extra)
            a_non += frac
            continue

        p = model.probability_active(d)
        if abs(p - 0.5) <= abstain_band:
            # The classifier is measured, not assumed, to be unreliable here. On
            # 12,742 structures with leave-publication-out folds: answering
            # everything gives balanced accuracy 0.62, abstaining inside
            # |p-0.5| <= 0.15 keeps 83% and gives 0.64, and <= 0.25 keeps 71%
            # and gives 0.65. An abstention is still worth more than a guess,
            # by a smaller margin than first reported: an earlier pipeline gave
            # 0.79 at 43% coverage and did not reproduce.
            add(head_group=d["head_group"], basis="model_unsure",
                note=f"too close to call (p={p:.2f}, inside the ±{abstain_band:g} "
                     f"abstention band) — no verdict offered")
            a_non += frac
            continue
        if p < 0.5:
            b = model.inactive_bound
            add(head_group=d["head_group"], own_mic=b, own_mic_text=f">= {b:g}",
                basis="model",
                note=f"classified inactive (p={p:.2f}); assigned the training set's inactive bound",
                fic=conc / b, shortfall=b / conc if conc > 0 else None)
            a_mdl += frac
        else:
            add(head_group=d["head_group"], basis="model_active",
                note=f"classified ACTIVE (p={p:.2f}) — a class, not a concentration, so it adds no FIC")
            a_non += frac
            cand.append(name or smiles)

    s = sum(p.fic for p in out if p.fic is not None)
    return Attribution(
        sum_fic=s, percent_explained=100.0 * s,
        synergy_needed=(1.0 / s) if s > 0 else None,
        area_literature=a_lit, area_similar=a_sim, area_model=a_mdl,
        area_unattributable=a_non, area_total=a_tot,
        endpoint=endpoint_ug_ml, endpoint_is_bound=endpoint_is_bound,
        input_is_mass=input_is_mass, candidates=cand, peaks=out)


def parse_peak_table(text: str):
    """One peak per line. Accepts, tab- or comma-separated:
         name, fraction, SMILES
         name, fraction                 (structure resolved from the name)
         SMILES, fraction               (no name)
    Returns (peaks, skipped_line_numbers)."""
    peaks, bad = [], []
    for i, line in enumerate(text.splitlines(), start=1):
        t = line.strip()
        if not t or t.lower().startswith(("compound,", "compound\t", "name,", "name\t")):
            continue
        fields = [x.strip() for x in (t.split("\t") if "\t" in t else t.split(","))]
        nums = [j for j, f in enumerate(fields) if _is_num(f)]
        if not nums:
            bad.append(i)
            continue
        j = nums[-1]
        frac = float(fields[j])
        rest = fields[:j] + fields[j + 1:]
        smiles = next((f for f in rest if _looks_like_smiles(f)), "")
        name = ", ".join(f for f in rest if f != smiles).strip(", ")
        if not name and not smiles:
            bad.append(i)
            continue
        peaks.append((name, frac, smiles))
    return peaks, bad


def _is_num(s: str) -> bool:
    try:
        float(s)
        return True
    except ValueError:
        return False


def _looks_like_smiles(s: str) -> bool:
    """A SMILES has no spaces and uses SMILES-only punctuation, or is an all-caps
    organic string. Chemical names with hyphens and digits must not match."""
    if not s or " " in s:
        return False
    if re.search(r"[=#@\[\]\\/]|\(=", s):
        return True
    return bool(re.fullmatch(r"[CNOSPFIBrcnospl()0-9+\-]{3,}", s)) and \
        bool(re.search(r"[A-Z]", s)) and not re.search(r"[a-z]{3,}", s)
