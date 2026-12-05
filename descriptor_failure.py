#!/usr/bin/env python3
"""Why this app uses atom-pair fingerprints and not ECFP.

Reproduces, in a few seconds, the reason the usual descriptors of molecular
machine learning cannot be used for lipid antibacterials:

  binary circular fingerprints assign Tanimoto 1.000 to an entire homologous
  series, while chain length is the dominant determinant of potency in it.

    python descriptor_failure.py

Needs rdkit, scikit-learn and scipy.
"""

from __future__ import annotations

import sys

# 1-alkanols against Staphylococcus aureus FDA209P.
# One laboratory, one method, one strain: Inoue Y et al., Biol Pharm Bull 2007.
ALKANOLS = [(8, 256), (9, 64), (10, 32), (11, 16), (12, 8), (13, 4),
            (14, 4), (15, 4), (16, 256), (17, 512), (18, 512)]


def main() -> int:
    try:
        from rdkit import Chem, DataStructs, RDLogger
        from rdkit.Chem import MACCSkeys, rdFingerprintGenerator
    except ImportError:
        print("rdkit is required: pip install rdkit")
        return 1
    RDLogger.DisableLog("rdApp.*")

    mol = {n: Chem.MolFromSmiles("C" * n + "O") for n, _ in ALKANOLS}
    acid = {n: Chem.MolFromSmiles("C" * (n - 1) + "C(=O)O") for n in range(7, 21)}

    g2 = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
    g3 = rdFingerprintGenerator.GetMorganGenerator(radius=3, fpSize=2048)
    g4 = rdFingerprintGenerator.GetMorganGenerator(radius=4, fpSize=4096)
    rk = rdFingerprintGenerator.GetRDKitFPGenerator(fpSize=2048)
    ap = rdFingerprintGenerator.GetAtomPairGenerator(fpSize=2048)
    tt = rdFingerprintGenerator.GetTopologicalTorsionGenerator(fpSize=2048)

    DESCRIPTORS = [
        ("ECFP4 binary (the standard)", lambda m: g2.GetFingerprint(m)),
        ("ECFP6 binary", lambda m: g3.GetFingerprint(m)),
        ("ECFP8 binary, 4096 bits", lambda m: g4.GetFingerprint(m)),
        ("RDKit path fingerprint", lambda m: rk.GetFingerprint(m)),
        ("topological torsion", lambda m: tt.GetFingerprint(m)),
        ("MACCS keys", lambda m: MACCSkeys.GenMACCSKeys(m)),
        ("ECFP4 count-based", lambda m: g2.GetCountFingerprint(m)),
        ("atom-pair count-based", lambda m: ap.GetCountFingerprint(m)),
    ]

    print(__doc__.strip().splitlines()[0])
    print("\n1-alkanols vs S. aureus FDA209P (Inoue 2007, one laboratory):")
    print("   C      " + "  ".join(f"{n:>4d}" for n, _ in ALKANOLS))
    print("   MIC    " + "  ".join(f"{m:>4d}" for _, m in ALKANOLS) + "   µg/mL")
    print("\n1-tridecanol (C13) inhibits at 4 µg/mL; 1-octadecanol (C18) not at")
    print("512. That is a >128-fold difference, measured side by side.")

    print("\n--- Tanimoto similarity between pairs of those alkanols ---")
    pairs = [(13, 18), (12, 18), (13, 16), (10, 18)]
    print(f"{'descriptor':32s} " + "  ".join(f"C{a}/C{b}" for a, b in pairs))
    for name, f in DESCRIPTORS:
        sims = [DataStructs.TanimotoSimilarity(f(mol[a]), f(mol[b])) for a, b in pairs]
        print(f"{name:32s} " + "  ".join(f"{s:6.3f}" for s in sims))

    print("\n--- distinct feature vectors among the 11 alkanols ---")
    for name, f in DESCRIPTORS:
        n = len({tuple(f(mol[k]).ToList()) if hasattr(f(mol[k]), "ToList")
                 else tuple(sorted(f(mol[k]).GetNonzeroElements().items()))
                 for k, _ in ALKANOLS})
        flag = "   <-- every molecule is the same point" if n == 1 else ""
        print(f"{name:32s} {n:3d} / 11{flag}")

    print("\n--- and across saturated fatty acids C7 to C20, vs lauric acid ---")
    ecfp = [DataStructs.TanimotoSimilarity(g2.GetFingerprint(acid[12]),
                                           g2.GetFingerprint(acid[n]))
            for n in range(7, 21)]
    print(f"ECFP4 binary: min {min(ecfp):.3f}, max {max(ecfp):.3f} over "
          f"{len(ecfp)} homologues")
    if min(ecfp) == 1.0:
        print("Every one of them is identical to lauric acid in this descriptor.")

    print("\n--- can each descriptor learn the series? leave-one-out ridge ---")
    try:
        import numpy as np
        from scipy.stats import spearmanr
        from sklearn.linear_model import Ridge
        from sklearn.model_selection import LeaveOneOut
    except ImportError:
        print("scikit-learn and scipy needed for this part; skipped.")
        return 0

    y = np.log10([m for _, m in ALKANOLS])

    def matrix(f):
        X = np.zeros((len(ALKANOLS), 4096))
        for i, (k, _) in enumerate(ALKANOLS):
            fp = f(mol[k])
            if hasattr(fp, "GetNonzeroElements"):
                for b, c in fp.GetNonzeroElements().items():
                    X[i, b % 4096] = c
            else:
                for b in fp.GetOnBits():
                    X[i, b % 4096] = 1
        return X

    tested = [("ECFP4 binary", lambda m: g2.GetFingerprint(m)),
              ("ECFP4 count-based", lambda m: g2.GetCountFingerprint(m)),
              ("atom-pair count-based", lambda m: ap.GetCountFingerprint(m))]
    print(f"{'descriptor':32s} {'distinct':>9s} {'Spearman':>10s} {'MAE log10':>11s}")
    for name, f in tested:
        X = matrix(f)
        distinct = len({tuple(r) for r in X})
        pred = np.zeros(len(y))
        for tr, te in LeaveOneOut().split(X):
            pred[te] = Ridge(alpha=1.0).fit(X[tr], y[tr]).predict(X[te])
        rho = spearmanr(pred, y).statistic
        txt = f"{rho:10.3f}" if distinct > 1 else f"{'n/a':>10s}"
        print(f"{name:32s} {distinct:6d}/11 {txt} {np.mean(np.abs(pred - y)):11.3f}")

    print("""
With one distinct point, every prediction is the mean of the others, so a
correlation computed on them is an artefact of the resampling and not a property
of the descriptor: it is reported as n/a above. Count-based ECFP does separate
the molecules but does not learn the trend from eleven samples in 2048 columns.
Atom-pair encodes the distances, and does.

Two consequences for anyone building such a model:

  1. Do not use a binary circular fingerprint for aliphatic homologous series.
     No model can recover what the descriptor has already discarded.

  2. An aggregate benchmark will not tell you this. Over eight organisms, nine
     descriptors and five models with leave-publication-out cross-validation,
     all nine descriptors fall within 0.046 AUROC of one another and the
     per-organism winner is unstable: six different descriptors win across the
     eight. In three of them the best descriptor by that metric is one that
     collapses series entirely. The metric is blind to the degeneracy, not
     biased toward it -- an earlier guess that it would actively prefer a
     degenerate descriptor was tested and refuted. Count the distinct feature
     vectors instead; it costs nothing. See BENCHMARK_RESULTS.md.
""")
    return 0


if __name__ == "__main__":
    sys.exit(main())
