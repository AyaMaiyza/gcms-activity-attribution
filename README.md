# Extract Activity Attribution

How much of a crude extract's antibacterial activity can its GC-MS-identified
compounds actually account for?

Natural-product papers routinely attribute an extract's activity to its most
abundant GC-MS peak without checking the arithmetic. This app checks it. Given
the extract's measured endpoint and its peak list, it works out the
concentration of each compound at that endpoint, compares it with that
compound's own inhibitory concentration, and sums the fractions.

## The calculation

At the extract's endpoint `C_ext`, compound *i* is present at

```
C_i = C_ext × area_i / 100
```

Its fractional inhibitory concentration is `FIC_i = C_i / MIC_i`. Under Loewe
additivity a mixture that just inhibits growth satisfies `ΣFIC = 1`. So `ΣFIC`
over the identified compounds is the fraction of the required inhibition they
can account for, and `1 / ΣFIC` is the synergy that would have to exist to close
the gap.

The calculation is deliberately **one-sided**. Peak area is treated as mass, the
lowest reported MIC is used for every compound, and compounds with no value
contribute nothing. Every one of those choices inflates `ΣFIC`. A value well
below 1 is therefore a robust exclusion; a value near or above 1 is **not**
evidence that the identified compounds are responsible.

## Where each MIC comes from

1. **Literature lookup** — 65 structures with a measured MIC against
   *Staphylococcus aureus*, matched by structure with stereochemistry ignored.
2. **A classifier**, for compounds with no measured value. It gives a *class*,
   never a number.
3. **Nothing** — the compound's area counts toward the unattributable fraction,
   and the app says why.

## The classifier, and why it refuses

Logistic regression on five lipid descriptors, trained on 57 amphiphilic lipid
records at a 128 µg/mL cutoff.

| validation | AUROC | accuracy | sensitivity | specificity |
|---|---|---|---|---|
| head group represented in training (5-fold) | 0.906 | 0.860 | 0.938 | 0.829 |
| head group held out of training | 0.585 | 0.754 | 0.188 | 0.976 |

The second row is the whole reason for the refusal gate: outside the chemical
classes it was trained on, the classifier is close to chance. So it answers only
for three descriptor classes, and reports its training support for each:

| class | records | active |
|---|---|---|
| free acid | 30 | 4 |
| monoglyceride | 18 | 12 |
| monohydric ester (methyl, ethyl, acetate) | 6 | 0 |

It refuses everything else and states the reason. Among the refusals:

- **any methyl-branched compound** — the training set contains none, so every
  acyclic isoprenoid (phytol, farnesol, their ketones) is refused;
- **diglycerides** — one training record, inactive, while the descriptor that
  marks a polyol ester cannot tell a diglyceride from a monoglyceride, so the
  model would carry the monoglycerides' activity over to a class that
  contradicts it;
- anything with a ring or a non-C/H/O atom.

**No MIC in µg/mL is predicted for a new structure.** Across six independent
laboratories that failed badly (R² ≈ 0.04 on log MIC, because the same compound
is reported up to 15× apart between laboratories), so it is not offered.

## Run it

```bash
git clone https://github.com/<you>/<repo>.git
cd <repo>
pip install -r requirements.txt
streamlit run app.py
```

To deploy free: push to GitHub, then at
[share.streamlit.io](https://share.streamlit.io) point a new app at your repo
with `app.py` as the entry point.

## Check it before trusting it

```bash
python test_attribution.py
```

Verifies the descriptors against reference values, that the refusal gate fires
where it should, and that the worked example reproduces its published numbers
(ΣFIC 0.288; coverage 43.43% literature, 33.60% model, 22.95% unattributable).

## Worked example

`data/example_sargassum_methanol.csv` — methanol extract of *Sargassum* sp.,
one GC-MS run, 30 peaks, 99.98% of chromatogram area, endpoint ≤ 25 µg/mL
against *S. aureus* ATCC 25923. Result: **ΣFIC 0.288** — the identified
compounds account for 28.8% of the inhibition required, so closing the gap
needs 3.5× synergy or an active principle in the unattributed 23%.

## Input format

One peak per line: compound name, peak area %, SMILES — tabs or commas. Leave
the SMILES blank for an unassigned peak; its area still counts toward the
unattributable fraction. CSV upload expects the columns `compound`,
`area_percent`, `smiles`.

## Limits to report alongside any result

- Peak area is not mass without per-compound response calibration.
- A spectral-library match is not an identification.
- Additivity may not hold; membrane-active lipids can act together.
- Literature MICs come from different laboratories and can differ by orders of
  magnitude. Where several records exist, the spread is shown.
- An agar-diffusion endpoint is not a broth MIC — treat it as a bound.

## Files

| file | what it is |
|---|---|
| `app.py` | Streamlit interface |
| `attribution.py` | descriptors, classifier, refusal gate, FIC arithmetic — no Streamlit, no RDKit |
| `test_attribution.py` | self-test |
| `data/model.json` | coefficients, applicability-domain bounds, training support, validation figures |
| `data/literature.json` | the literature MIC set, keyed by structure |
| `data/example_sargassum_methanol.csv` | the worked example |

## Test cases

`data/test_cases.md` holds three pastable cases with their expected numbers —
additivity reached, shortfall, and nothing attributable — so the deployed app can
be checked end to end.
