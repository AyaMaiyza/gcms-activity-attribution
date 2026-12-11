"""Self-test. Run `python test_attribution.py` before trusting a result."""

import os
import sys

# Some environments run with PYTHONSAFEPATH set, which keeps the script's own
# directory off sys.path, so importing the module beside this file would fail.
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from attribution import (Database, Model, Similarity, attribute, descriptors,
                         load_name_cache, parse_peak_table, resolve_name,
                         structure_key)

REFERENCE = [
    # smiles, head group, acyl chain, cis, trans, branched, oxygens
    ("CCCCCCCCCCCCCCCC(=O)O", "free acid", 16, 0, 0, 0, 2),
    ("CCCCCCCC/C=C\\CCCCCCCC(=O)O", "free acid", 18, 1, 0, 0, 2),
    ("C/C=C/C=C/C(=O)O", "free acid", 6, 0, 2, 0, 2),
    ("CCCCCCCCCCCC(=O)OCC(O)CO", "monoglyceride", 12, 0, 0, 0, 4),
    ("CCCCCCCCCCCCCCCC(=O)OCC(O)COC(=O)CCCCCCCCCCCCCCC", "diglyceride", 16, 0, 0, 0, 5),
    ("COC(=O)CCCCCCCCCCCCCCC", "methyl ester", 16, 0, 0, 0, 2),
    ("CCOC(=O)CCCCCCCCCCCCCCC", "ethyl ester", 16, 0, 0, 0, 2),
    ("CC(=O)OCCCCCCCCCCCC", "alcohol acetate", 12, 0, 0, 0, 2),
    ("CCCCCCCCCCCCO", "fatty alcohol", 12, 0, 0, 0, 1),
    ("CC(C)CCCC(C)CCCC(C)CCCC(C)=CCO", "fatty alcohol", 20, 0, 0, 1, 1),
    ("NC(=O)CCCCCCCCCCC/C=C\\CCCCCCCC", "amide", 22, 1, 0, 0, 1),
    ("CC(=O)CCCC(C)CCCC(C)CCCC(C)C", "ketone", 18, 0, 0, 1, 1),
]

MUST_REFUSE = [
    ("COC(=O)CCCCCCCCCCC(C)C", "branched"),
    ("CC(C)CCCC(C)CCCC(C)CCCC(C)=CCO", "branched (phytol)"),
    ("CC(=O)CCCC(C)CCCC(C)CCCC(C)C", "ketone, no training records"),
    ("CCCCCCCCCCCCCCCC(=O)OCC(O)COC(=O)CCCCCCCCCCCCCCC", "diglyceride"),
    ("NC(=O)CCCCCCCCCCC/C=C\\CCCCCCCC", "amide"),
    ("CCCCCCCCCCCCO", "fatty alcohol, 2 records"),
]
MUST_ANSWER = ["CCCCCCCCCCCCCCCC(=O)O", "COC(=O)CCCCCCCCCCCCCCC",
               "CCCCCCCCCCCC(=O)OCC(O)CO"]

# name, fraction, smiles — the three accepted shapes plus awkward cases
PARSE_CASES = [
    ("palmitic acid, 11.16, CCCCCCCCCCCCCCCC(=O)O", "palmitic acid", 11.16, True),
    ("phytol, 15.64", "phytol", 15.64, False),
    ("CCCCCCCCCCCCO, 3.2", "", 3.2, True),
    ("2,6,10-trimethyltetradecane\t1.01\tCC(C)CCCC(C)CCCC(C)CCCC",
     "2,6,10-trimethyltetradecane", 1.01, True),
    ("unidentified peak, 4.05", "unidentified peak", 4.05, False),
]


def main() -> int:
    fails = []

    for smi, hg, acyl, cis, trans, br, n_o in REFERENCE:
        d = descriptors(smi)
        got = (d["head_group"], d["chain_length"], d["n_cis"], d["n_trans"],
               d["branched"], d["n_oxygen"])
        want = (hg, float(acyl), float(cis), float(trans), br, float(n_o))
        if got != want:
            fails.append(f"descriptors {smi}\n      got  {got}\n      want {want}")
    print(f"1. descriptors            {len(REFERENCE)} structures")

    model = Model()
    for smi, why in MUST_REFUSE:
        if not model.refusal_reasons(descriptors(smi)):
            fails.append(f"should have been refused ({why}): {smi}")
    for smi in MUST_ANSWER:
        r = model.refusal_reasons(descriptors(smi))
        if r:
            fails.append(f"should have been answered: {smi} -> {r}")
    print(f"2. refusal gate           {len(MUST_REFUSE)} refused, "
          f"{len(MUST_ANSWER)} answered")

    for line, want_name, want_frac, want_smiles in PARSE_CASES:
        peaks, bad = parse_peak_table(line)
        if bad or len(peaks) != 1:
            fails.append(f"parse failed: {line!r} -> {peaks} skipped={bad}")
            continue
        name, frac, smi = peaks[0]
        if name != want_name or abs(frac - want_frac) > 1e-9 or bool(smi) != want_smiles:
            fails.append(f"parse {line!r}\n      got  ({name!r}, {frac}, {smi!r})\n"
                         f"      want ({want_name!r}, {want_frac}, smiles={want_smiles})")
    print(f"3. input parsing          {len(PARSE_CASES)} cases "
          f"(name+SMILES, name only, SMILES only, tabs, commas in a name)")

    cache = load_name_cache()
    if len(cache) < 100:
        fails.append(f"name cache looks too small: {len(cache)} entries")
    for nm, expect in [("palmitic acid", "CCCCCCCCCCCCCCCC(=O)O"),
                       ("Phytol", None), ("1-dodecanol", "CCCCCCCCCCCCO")]:
        smi, how = resolve_name(nm, cache, allow_network=False)
        if how != "cache":
            fails.append(f"offline name lookup failed for {nm!r} -> {how}")
        elif expect and structure_key(smi) != structure_key(expect):
            fails.append(f"{nm!r} resolved to {smi}, expected {expect}")
    if resolve_name("not a real compound xyzzy", cache, allow_network=False)[1] != "unresolved":
        fails.append("a nonsense name should be unresolved offline")
    print(f"4. name resolution        {len(cache)} cached compounds, offline, "
          f"case-insensitive")

    db = Database()
    if len(db) < 10000:
        fails.append(f"database too small: {len(db)} structures")
    pa = db.lookup("CCCCCCCCCCCCCCCC(=O)O")
    if not pa:
        fails.append("palmitic acid missing from the database")
    else:
        s = Database.summarise(pa)
        if not s["citation"].startswith("ChEMBL"):
            fails.append(f"citation not formed: {s['citation']}")
    if structure_key("CCCCCCCC/C=C\\CCCCCCCC(=O)O") not in db.by_key:
        fails.append("stereo-insensitive lookup failed for oleic acid")
    print(f"5. database               {len(db):,} structures, {db.n_records:,} records, "
          f"{db.n_documents:,} publications, citations formed")

    sim = Similarity(db)
    if sim.available:
        near = sim.nearest("CCCCCCCCCCCCCCC(=O)O")   # pentadecanoic acid
        if near is None or near[1] < 0.5:
            fails.append(f"similarity search gave nothing useful: {near}")
        print(f"6. similarity search      on, nearest to pentadecanoic acid: "
              f"Tanimoto {near[1]:.2f}")
    else:
        print("6. similarity search      skipped (rdkit not installed)")

    rows = open("data/example_sargassum_methanol.csv").read().splitlines()[1:]
    peaks, bad = parse_peak_table("\n".join(rows))
    if bad:
        fails.append(f"example rows skipped: {bad}")
    a = attribute(peaks, 25_000.0, model, db, sim=None, name_cache=cache,
                  allow_network=False, endpoint_is_bound=True)
    for p in a.peaks:
        if p.fic is not None and p.shortfall is not None:
            if abs(p.shortfall - 1.0 / p.fic) > 1e-6:
                fails.append(f"shortfall is not 1/FIC for {p.name}")
                break
    ranked = [p for p in a.priority if p.shortfall is not None]
    if ranked != sorted(ranked, key=lambda p: p.shortfall):
        fails.append("priority is not sorted by shortfall")
    print(f"7. worked example         SumFIC {a.sum_fic:.3f}, "
          f"{len(ranked)} compounds ranked, shortfall = 1/FIC throughout")
    if ranked:
        b = ranked[0]
        print(f"   closest candidate      {b.name} — "
              + (f"over its own MIC by {b.fic:,.1f}x" if b.fic and b.fic >= 1
                 else f"short by {b.shortfall:,.1f}x"))

    # Each worked example in the app claims a particular outcome in its "what to
    # look for" caption. If a change to the model or the database makes an
    # example say something else, the caption becomes a lie, and nothing else
    # would catch it. Checked with similarity off, which is the reproducible
    # setting; the thresholds are loose enough to be about direction, not value.
    cases = [
        ("example_sargassum_methanol.csv", 25_000.0, "explained",   None),
        ("example_fatty_acid_profile.csv",   25.0, "unexplained", None),
        ("example_fatty_acid_profile.csv", 1000.0, "explained",    None),
        ("example_potent_constituent.csv",  100.0, "explained",    None),
        ("example_unidentified_only.csv",    25.0, "nothing",      None),
        ("example_novel_structure.csv",     100.0, "unexplained",  "model_unsure"),
    ]
    for fname, ep, want, want_basis in cases:
        rows = open(f"data/{fname}").read().splitlines()[1:]
        pk, bad = parse_peak_table("\n".join(rows))
        if bad:
            fails.append(f"{fname}: rows skipped {bad}")
            continue
        r = attribute(pk, ep, model, db, sim=None, name_cache=cache,
                      allow_network=False, endpoint_is_bound=True)
        if want == "explained" and r.sum_fic < 1.0:
            fails.append(f"{fname} @ {ep:g}: expected the composition to account "
                         f"for the endpoint, SumFIC {r.sum_fic:.3f}")
        if want == "unexplained" and r.sum_fic >= 1.0:
            fails.append(f"{fname} @ {ep:g}: expected a shortfall, "
                         f"SumFIC {r.sum_fic:.3f}")
        if want == "nothing" and (r.sum_fic != 0.0 or r.area_unattributable < 99.9):
            fails.append(f"{fname} @ {ep:g}: expected nothing attributable, "
                         f"SumFIC {r.sum_fic:.3f}, "
                         f"{r.area_unattributable:.1f}% unattributable")
        if want_basis and want_basis not in {p.basis for p in r.peaks}:
            fails.append(f"{fname} @ {ep:g}: expected a {want_basis} peak, "
                         f"got {sorted({p.basis for p in r.peaks})}")
    print(f"8. worked examples        {len(cases)} examples, each still giving the "
          f"outcome its caption claims")

    print()
    if fails:
        print(f"FAILED ({len(fails)})")
        for f in fails:
            print("  -", f)
        return 1
    print("All checks passed.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
