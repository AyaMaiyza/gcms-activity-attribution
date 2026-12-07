#!/usr/bin/env python3
"""Measure, per chemical class, what the reference database can support.

Writes data/class_support.json, which the app reads to tell a user how much
measured data stands behind their own compounds' chemistry.

What this is NOT: a confidence in the app's lipid classifier. That model is
trained on 57 curated amphiphilic-lipid records and has its own validation
figures. This measures something more basic -- given the reference database,
how well can ANY standard model do on each class of chemistry? A class where a
standard model sits at chance is a class where the published record does not
support read-across, whatever model is used.

Protocol, identical to the benchmark the project's other results come from:
ECFP4 count fingerprints into logistic regression, labels at 32 ug/mL,
GroupKFold by publication so no publication's compounds fall on both sides,
out-of-fold predictions pooled and then split by class.

The app offers eight organisms, so the default measures all of them: a table
measured on one organism and displayed for another would be the wrong number
under the right label.

    python class_support.py                              # every organism
    python class_support.py --organism "Escherichia coli"
"""
import argparse
import csv
import gzip
import json
import os
from collections import Counter, defaultdict

import numpy as np

CUTOFF = 32.0
MIN_TO_SCORE = 50
DATA = "data/mic_reference.csv.gz"

LABELS = {
    "acyclic/lipid": "acyclic, C/H/O only - fatty acids, esters, alcohols, isoprenoids",
    "acyclic/heteroatom": "acyclic with N, S or halogen",
    "alicyclic/1ring": "one non-aromatic ring",
    "alicyclic/2ring": "two non-aromatic rings",
    "alicyclic/3ring": "three or more non-aromatic rings - steroids, terpenoids",
    "aromatic/1ar/N": "one aromatic ring, contains nitrogen",
    "aromatic/2ar/N": "two aromatic rings, contains nitrogen",
    "aromatic/3ar/N": "three or more aromatic rings, contains nitrogen",
    "aromatic/1ar/O": "one aromatic ring, oxygen but no nitrogen - simple phenolics",
    "aromatic/2ar/O": "two aromatic rings, oxygen but no nitrogen - flavonoids, coumarins",
    "aromatic/3ar/O": "three or more aromatic rings, oxygen but no nitrogen",
    "aromatic/1ar/S": "one aromatic ring, sulfur",
    "aromatic/2ar/S": "two aromatic rings, sulfur",
    "aromatic/3ar/S": "three or more aromatic rings, sulfur",
    "aromatic/1ar/none": "aromatic hydrocarbon",
    "unparsed": "structure could not be parsed",
}


def chemical_class(mol):
    """A coarse class: rings, aromaticity and heteroatoms.

    Deliberately coarse. Murcko scaffolds would put most structures in a class
    of one, and every compound would read as unsupported by construction.
    """
    from rdkit.Chem import rdMolDescriptors
    if mol is None:
        return "unparsed"
    ar = rdMolDescriptors.CalcNumAromaticRings(mol)
    rings = rdMolDescriptors.CalcNumRings(mol)
    het = {a.GetSymbol() for a in mol.GetAtoms()} - {"C", "H"}
    if rings == 0:
        return "acyclic/lipid" if het <= {"O"} else "acyclic/heteroatom"
    if ar == 0:
        return f"alicyclic/{min(rings, 3)}ring"
    core = "N" if "N" in het else ("S" if "S" in het else
                                   ("O" if "O" in het else "none"))
    return f"aromatic/{min(ar, 3)}ar/{core}"


def organisms_in_database():
    c = Counter()
    with gzip.open(DATA, "rt", newline="") as f:
        r = csv.reader(f)
        ix = {n: i for i, n in enumerate(next(r))}
        for row in r:
            c[row[ix["organism"]]] += 1
    return [o for o, _ in c.most_common()]


def measure(organism, folds):
    """The per-class table for one organism, or None if it is too small."""
    from rdkit import Chem, RDLogger
    from rdkit.Chem import rdFingerprintGenerator
    from scipy import sparse as sp
    from sklearn.linear_model import LogisticRegression
    from sklearn.metrics import balanced_accuracy_score, roc_auc_score
    from sklearn.model_selection import GroupKFold
    RDLogger.DisableLog("rdApp.*")

    recs, docs = defaultdict(list), defaultdict(list)
    with gzip.open(DATA, "rt", newline="") as f:
        r = csv.reader(f)
        ix = {n: i for i, n in enumerate(next(r))}
        for row in r:
            if row[ix["organism"]] != organism:
                continue
            try:
                v = float(row[ix["mic_ug_ml"]])
            except ValueError:
                continue
            rel = row[ix["rel"]]
            lab = (0 if v >= CUTOFF else None) if rel in (">", ">=") \
                else (1 if v <= CUTOFF else 0)
            if lab is None:
                continue
            recs[row[ix["smiles"]]].append(lab)
            docs[row[ix["smiles"]]].append(row[ix["doc"]])

    smiles, y, grp = [], [], []
    for smi, labs in recs.items():
        c = Counter(labs)
        if len(c) == 2 and c[0] == c[1]:
            continue
        smiles.append(smi)
        y.append(c.most_common(1)[0][0])
        grp.append(sorted(docs[smi])[0])
    y, grp = np.asarray(y), np.asarray(grp)

    if len(smiles) < 200 or len(set(grp)) < folds or len(set(y)) < 2:
        print(f"  only {len(smiles)} structures / {len(set(grp))} publications "
              f"- too small to measure")
        return None
    print(f"  {len(smiles)} structures, {y.mean():.3f} active, "
          f"{len(set(grp))} publications")

    gen = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
    indptr, idx, val, klass = [0], [], [], []
    for smi in smiles:
        m = Chem.MolFromSmiles(smi)
        klass.append(chemical_class(m))
        if m is not None:
            for k, v in gen.GetCountFingerprint(m).GetNonzeroElements().items():
                idx.append(k)
                val.append(float(v))
        indptr.append(len(idx))
    X = sp.csr_matrix((val, idx, indptr), shape=(len(smiles), 2048),
                      dtype=np.float64)
    klass = np.asarray(klass)

    p = np.zeros(len(y))
    for tr, te in GroupKFold(n_splits=folds).split(np.arange(len(y)), y, grp):
        p[te] = LogisticRegression(max_iter=4000).fit(
            X[tr], y[tr]).predict_proba(X[te])[:, 1]

    overall = {"n": int(len(y)), "auroc": round(float(roc_auc_score(y, p)), 3),
               "bal_acc": round(float(balanced_accuracy_score(
                   y, (p >= 0.5).astype(int))), 3)}
    print(f"  overall AUROC {overall['auroc']}, bal.acc {overall['bal_acc']}")

    classes = {}
    for k in sorted(set(klass)):
        sel = klass == k
        n = int(sel.sum())
        row = {"n": n, "fraction_of_database": round(n / len(y), 5),
               "active_fraction": round(float(y[sel].mean()), 3),
               "description": LABELS.get(k, "")}
        if n >= MIN_TO_SCORE and len(set(y[sel])) > 1:
            row["auroc"] = round(float(roc_auc_score(y[sel], p[sel])), 3)
            row["bal_acc"] = round(float(balanced_accuracy_score(
                y[sel], (p[sel] >= 0.5).astype(int))), 3)
        else:
            row["auroc"] = row["bal_acc"] = None
            row["note"] = f"fewer than {MIN_TO_SCORE} structures - not scorable"
        classes[k] = row

    scorable = [c for c in classes.values() if c["auroc"] is not None]
    if scorable:
        worst = min(scorable, key=lambda c: c["auroc"])
        best = max(scorable, key=lambda c: c["auroc"])
        print(f"  classes span AUROC {worst['auroc']} (n={worst['n']}) "
              f"to {best['auroc']} (n={best['n']})")
    return {"organism": organism, "cutoff_ug_ml": CUTOFF, "folds": folds,
            "protocol": "ECFP4 count -> logistic regression, GroupKFold by "
                        "publication, out-of-fold predictions split by class",
            "min_to_score": MIN_TO_SCORE, "overall": overall, "classes": classes}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--organism", default="all",
                    help="one organism, or 'all' (the default) for every "
                         "organism in the database")
    ap.add_argument("--folds", type=int, default=5)
    ap.add_argument("--out", default="data/class_support.json")
    a = ap.parse_args()

    targets = organisms_in_database() if a.organism == "all" else [a.organism]
    every = {}
    for org in targets:
        print(f"\n=== {org} ===")
        res = measure(org, a.folds)
        if res:
            every[org] = res

    os.makedirs(os.path.dirname(a.out), exist_ok=True)
    with open(a.out, "w") as f:
        json.dump({"by_organism": every}, f, indent=1)
    print(f"\nwritten: {a.out}  ({len(every)} organisms)")


if __name__ == "__main__":
    main()
