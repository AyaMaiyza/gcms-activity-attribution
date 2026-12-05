"""Self-test. Run `python test_attribution.py` before trusting a result.

Checks three things:
  1. the descriptors reproduce the reference values on every built-in structure
  2. the refusal gate fires on the structures it is supposed to refuse
  3. the worked example reproduces its published numbers
"""

import sys

from attribution import (Model, attribute, descriptors, load_literature,
                         parse_peak_table, structure_key)

REFERENCE = [
    # smiles, head_group, acyl chain, cis, trans, branched, n_oxygen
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
    ("COC(=O)CCCCCCCCCCC(C)C", "branched"),            # methyl 12-methyltridecanoate
    ("CC(C)CCCC(C)CCCC(C)CCCC(C)=CCO", "branched"),    # phytol
    ("CC(=O)CCCC(C)CCCC(C)CCCC(C)C", "ketone"),        # no training records
    ("CCCCCCCCCCCCCCCC(=O)OCC(O)COC(=O)CCCCCCCCCCCCCCC", "diglyceride"),
    ("NC(=O)CCCCCCCCCCC/C=C\\CCCCCCCC", "amide"),
    ("CCCCCCCCCCCCO", "fatty alcohol"),
]

MUST_ANSWER = [
    "CCCCCCCCCCCCCCCC(=O)O",            # palmitic acid, free acid
    "COC(=O)CCCCCCCCCCCCCCC",           # methyl palmitate, monohydric ester
    "CCCCCCCCCCCC(=O)OCC(O)CO",         # monolaurin, monoglyceride
]

# Published for the worked example, at an endpoint of <= 25 ug/mL.
EXPECTED = {"sum_fic": 0.288, "area_literature": 43.43,
            "area_model": 33.60, "area_unattributable": 22.95}


def main() -> int:
    fails = []

    for smi, hg, acyl, cis, trans, br, n_o in REFERENCE:
        d = descriptors(smi)
        got = (d["head_group"], d["chain_length"], d["n_cis"],
               d["n_trans"], d["branched"], d["n_oxygen"])
        want = (hg, float(acyl), float(cis), float(trans), br, float(n_o))
        if got != want:
            fails.append(f"descriptors {smi}\n      got  {got}\n      want {want}")
    print(f"1. descriptors            {len(REFERENCE)} structures")

    model = Model()
    for smi, expect in MUST_REFUSE:
        why = model.refusal_reasons(descriptors(smi))
        if not why:
            fails.append(f"should have been refused ({expect}): {smi}")
    for smi in MUST_ANSWER:
        why = model.refusal_reasons(descriptors(smi))
        if why:
            fails.append(f"should have been answered: {smi} -> {why}")
    print(f"2. refusal gate           {len(MUST_REFUSE)} refused, {len(MUST_ANSWER)} answered")

    lit = load_literature()
    rows = open("data/example_sargassum_methanol.csv").read().splitlines()[1:]
    peaks, bad = parse_peak_table("\n".join(rows))
    if bad:
        fails.append(f"example rows skipped: {bad}")
    a = attribute(peaks, 25.0, model, lit, endpoint_is_bound=True)
    for k, want in EXPECTED.items():
        got = getattr(a, k)
        if abs(got - want) > 0.02:
            fails.append(f"worked example {k}: got {got:.3f}, expected {want}")
    print(f"3. worked example         SumFIC {a.sum_fic:.3f}"
          f"  ({a.percent_explained:.1f}% explained,"
          f" {a.synergy_needed:.1f}x synergy needed)")
    print(f"   coverage               literature {a.area_literature:.2f}%"
          f"  model {a.area_model:.2f}%  unattributable {a.area_unattributable:.2f}%")

    # Structure lookup must ignore stereochemistry.
    if structure_key("CCCCCCCC/C=C\\CCCCCCCC(=O)O") not in lit:
        fails.append("stereo-insensitive lookup failed for oleic acid")

    print()
    if fails:
        print(f"FAILED  ({len(fails)})")
        for f in fails:
            print("  -", f)
        return 1
    print("All checks passed.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
