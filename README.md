# Extract Activity Attribution

**Which compound in an extract can account for its antibacterial activity — and
which should you isolate first?**

Natural-product papers routinely credit an extract's activity to its most
abundant GC-MS peak without checking the arithmetic. This checks it. Give it the
extract's measured endpoint and its composition; it works out how much of each
compound is present at that endpoint, compares that with the concentration the
compound needs on its own, and ranks the candidates.

```bash
pip install -r requirements.txt
streamlit run app.py
```

## What it tells you

**Isolation priority.** For each compound, the **shortfall**: the factor by which
its potency would have to exceed every reported value for it to be the active
principle on its own.

> *Sargassum* methanol extract, active at ≤ 25 µg/mL against *S. aureus*
> ATCC 25923:
>
> | compound | fraction | present at endpoint | its own MIC | shortfall |
> |---|---|---|---|---|
> | phytol (3 peaks) | 27.06% | 6.77 µg/mL | 31 | **4.6×** |
> | oleic acid | 5.21% | 1.30 | 32 | 24.6× |
> | palmitic acid | 11.16% | 2.79 | > 103 | 36.8× |
> | methyl palmitate | 8.34% | 2.09 | ≥ 4000 | 1,918× |
>
> Nothing is within 2×. Phytol is the only compound worth isolating, and its
> reported MIC is itself disputed (31 vs > 512 µg/mL in two papers).

**Whether additivity closes.** `ΣFIC` over the identified compounds, and the
synergy that would have to exist to close the gap. Read it as a bound: it is a
sum, so one disputed value can dominate it. The per-compound shortfalls are the
robust reading — each survives a large error in its own inputs.

Everything is one-sided in favour of the identified compounds: the **lowest**
reported MIC is used, peak area is treated as mass unless you say it is
calibrated, and compounds with no value contribute nothing. A large shortfall is
therefore a sound exclusion; a small one is a lead, not a conclusion.

## Input

One compound per line, tab- or comma-separated. Any of these work:

```
palmitic acid, 11.16, CCCCCCCCCCCCCCCC(=O)O     name + fraction + SMILES
phytol, 15.64                                   name only, structure looked up
CCCCCCCCCCCCO, 3.2                              SMILES only
unidentified peak, 4.05                         no structure: counts as unattributed
```

Names are resolved against a 197-compound cache of GC-MS regulars, then PubChem.
Turn PubChem off in the sidebar to work entirely offline. CSV upload accepts
columns `compound`/`name`, `area_percent`/`mass_percent`/`fraction`, and
optionally `smiles`.

Peaks of the same structure are combined by default — a chromatogram often
splits one compound across several retention times, and for deciding what to
isolate the fractions add.

## Where each MIC comes from

In order, and always labelled:

1. **Measured for that compound** — 27,819 structures with MIC values across
   eight organisms, from 2,122 publications via ChEMBL, plus a curated lipid set.
2. **Estimated from the nearest measured analogue of the same head group** —
   atom-pair Tanimoto above a threshold you set. Flagged as an estimate, never as
   a measurement.

   On choosing that threshold: measured over this database, unrelated compounds
   sit at atom-pair Tanimoto 0.12 (median) and 0.28 (95th percentile), so below
   about 0.3 you are accepting noise. The 0.4 conventionally used for read-across
   comes from ECFP-based work; ECFP4 0.40 falls at the same percentile of
   nearest-neighbour similarity as atom-pair 0.43, so 0.4-0.45 here is that same
   convention. MIC is a noisier endpoint than IC50 -- repeated measurements of one
   compound differ by about 2x at the median -- so a looser threshold buys less
   here than it would for IC50.
3. **A class verdict from a classifier** — a class, not a concentration.
4. **Nothing** — the fraction counts as unattributable and the app says why.

Where several records exist for one compound, the spread between them is shown.
It is often large: the median spread between repeated measurements of one
compound is about 2x, and 3.8x for *E. coli*.

### Organisms

The shipped database covers eight: *S. aureus*, *E. coli*, *P. aeruginosa*,
*E. faecalis*, *B. subtilis*, *C. albicans*, *K. pneumoniae* and *S. pyogenes*,
each restricted to one type strain. Add another from ChEMBL:

```bash
python build_database.py --organism "Escherichia coli" --tax-id 562 --strain-contains 25922
```

It pages the API, checkpoints after each page so it can be interrupted, and
appends in the same format. Restart the app and the organism appears in the
sidebar. Restricting to one strain is worth it: mixing strains inherits all of
their between-laboratory spread.

## The classifier, and when it refuses

Logistic regression on five lipid descriptors, trained on 57 amphiphilic lipid
records at a 128 µg/mL cutoff.

| validation | AUROC | accuracy | sensitivity | specificity |
|---|---|---|---|---|
| chemical class represented in training (5-fold) | 0.906 | 0.860 | 0.938 | 0.829 |
| chemical class held out of training | 0.585 | 0.754 | 0.188 | 0.976 |

The second row is the whole reason for the refusal gate: held out of its class,
the classifier is close to chance. So it answers only for classes with enough
support — free acid (30 records), monoglyceride (18), monohydric ester (6) — and
states a reason for every refusal. Among them: **any methyl-branched compound**,
because the training set contains none, so every acyclic isoprenoid is refused;
**diglycerides**, because the one training record is inactive while the
descriptor cannot tell them from monoglycerides.

**No MIC in µg/mL is predicted for a new structure.** Across six independent
laboratories that failed badly (R² ≈ 0.04 on log MIC — the same compound is
reported up to 15× apart between them), so it is not offered.

## Why atom-pair fingerprints and not ECFP

```bash
python descriptor_failure.py
```

**ECFP4 assigns Tanimoto 1.000 to every saturated fatty acid from C7 to C20, and
to every 1-alkanol from C6 to C20.** They are one point in its feature space.
Yet 1-tridecanol inhibits *S. aureus* at 4 µg/mL and 1-octadecanol not at all
above 512 — a >128-fold difference measured in one laboratory on one strain. The
same degeneracy holds for ECFP6, ECFP8, RDKit path, MACCS and topological
torsion. No model can recover what the descriptor has already discarded.

| descriptor | distinct points among 11 alkanols | learns the series |
|---|---|---|
| ECFP4 / ECFP6 / ECFP8 binary | 1 / 11 | impossible |
| RDKit path, MACCS | 1 / 11 | impossible |
| ECFP4 count-based | 11 / 11 | no (ρ = −0.64) |
| **atom-pair count-based** | 11 / 11 | **yes (ρ = +0.93)** |

This was then tested properly — eight organisms, nine descriptors, five models,
leave-publication-out — and the full result is in
[BENCHMARK_RESULTS.md](BENCHMARK_RESULTS.md). Two things came out of it.

The degeneracy generalises: **three widely used descriptor families** (ECFP
binary, RDKit path, MACCS) collapse three of four reference series to one point.

But the hypothesis that an aggregate benchmark would *prefer* a degenerate
descriptor was **refuted**: the aggregate selected ECFP4 count, which collapses
nothing. What is true is weaker and about detection, not bias — the metric is
blind to the problem. All nine descriptors fall within 0.046 AUROC of each other,
the per-organism winner is unstable (six different winners across eight
organisms), and **in three of the eight the best descriptor by the standard
metric is one that collapses series entirely**.

So atom-pair is used here on narrow grounds, honestly stated: it is *not* the
best by aggregate AUROC — fourth of nine, 0.007 behind ECFP4 count — but it
separates every reference series and is the only descriptor that ranks them in
the right direction. For read-across among lipids that matters more than 0.007
on a mostly-aromatic benchmark.

## Check it before trusting it

```bash
python test_attribution.py
```

Verifies the descriptors against reference values, that the refusal gate fires
where it should, that all three input shapes parse, that offline name resolution
works, that the database loads with citations, that similarity search runs, and
that the worked example reproduces ΣFIC 0.288 with shortfall = 1/FIC throughout.

`data/test_cases.md` holds three pastable cases with expected numbers.

## Limits to report alongside any result

- **Peak area is not mass** without per-compound response calibration.
- **A spectral-library match is not an identification.** Confirm with authentic
  standards or retention indices before naming a compound in print.
- **Additivity may not hold.** Membrane-active lipids can act together.
- **Reference MICs come from many laboratories** and can differ by orders of
  magnitude. The lowest is used, which keeps exclusions one-sided.
- **An analogue estimate is not a measurement** of the compound you entered.
- **An agar-diffusion endpoint is not a broth MIC** — treat it as a bound.

## Files

| file | what it is |
|---|---|
| `app.py` | Streamlit interface |
| `attribution.py` | structures, database, similarity, classifier, arithmetic — no Streamlit |
| `test_attribution.py` | self-test |
| `descriptor_failure.py` | reproduces the fingerprint result above |
| `build_database.py` | add an organism from ChEMBL |
| `data/mic_reference.csv.gz` | 76,611 MIC records, 27,819 structures, 2,122 publications, 8 organisms |
| `data/name_cache.json` | 197 GC-MS regulars, name → structure, for offline use |
| `data/model.json` | coefficients, domain bounds, training support, validation figures |
| `data/example_sargassum_methanol.csv` | the worked example |
| `data/test_cases.md` | pastable cases with expected numbers |

Reference MIC data is from [ChEMBL](https://www.ebi.ac.uk/chembl/) (CC BY-SA
3.0); names are resolved against [PubChem](https://pubchem.ncbi.nlm.nih.gov/).
