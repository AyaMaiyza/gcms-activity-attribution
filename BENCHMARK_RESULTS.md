# Descriptor benchmark: results

Eight organisms, nine descriptors, five models, leave-publication-out
cross-validation. Run with `HPC_MIC_DESCBENCH_V1` on a Slurm array; all eight
tasks completed. Reproduce with `descriptor_failure.py` for the degeneracy part,
or the full package for the rest.

The benchmark was built to test one hypothesis. **It refuted it.** What follows
is stated in that order, because the refutation is the more useful result.

## The hypothesis that failed

> An aggregate benchmark systematically selects a descriptor that fails on a
> minority chemotype, because that chemotype is too small to move the metric.

The aggregate selected **ECFP4 count** (mean AUROC 0.7409), which collapses none
of the reference series. ECFP4 binary came second at 0.7348. So the metric did
not prefer a degenerate descriptor, and the hypothesis as framed is not
supported.

## What held, and is stronger than before

Binary fingerprints cannot represent a homologous series. This needs no model
and no activity data — it is a count of distinct feature vectors.

| descriptor | series collapsed | 1-alkanols C8–C18 | monoglycerides C8–C18 | methyl esters C8–C18 | fatty acids C6–C20 |
|---|---|---|---|---|---|
| ECFP4 binary | **3 / 4** | 1 / 11 | 1 / 11 | 1 / 11 | 2 / 15 |
| MACCS keys | **3 / 4** | 1 / 11 | 1 / 11 | 1 / 11 | 2 / 15 |
| RDKit path binary | **3 / 4** | 1 / 11 | 1 / 11 | 1 / 11 | 3 / 15 |
| ECFP6 binary | 1 / 4 | 1 / 11 | 2 / 11 | 2 / 11 | 4 / 15 |
| ECFP4 count | 0 / 4 | 11 / 11 | 11 / 11 | 11 / 11 | 15 / 15 |
| ECFP6 count | 0 / 4 | 11 / 11 | 11 / 11 | 11 / 11 | 15 / 15 |
| topological torsion count | 0 / 4 | 11 / 11 | 11 / 11 | 11 / 11 | 15 / 15 |
| atom pair count | 0 / 4 | 11 / 11 | 11 / 11 | 11 / 11 | 15 / 15 |
| physicochemical | 0 / 4 | 11 / 11 | 11 / 11 | 11 / 11 | 15 / 15 |

Three widely used descriptor families map an eleven-member series onto a single
point. The 1-alkanols in that series span 4 to >512 µg/mL against *S. aureus*
measured in one laboratory — a >128-fold range across molecules these
descriptors cannot distinguish at all. No model can recover what the descriptor
has discarded.

## What replaced the hypothesis

The metric is not biased against the minority chemotype. It is **blind to the
problem entirely**.

All nine descriptors fall between mean AUROC 0.6952 and 0.7409 — a range of
0.046, with the top five inside 0.011. And the per-organism winner is not
stable: six different descriptors win across eight organisms.

| organism | structures | best descriptor | best model | AUROC |
|---|---|---|---|---|
| *Streptococcus pyogenes* | 543 | RDKit path binary | logistic | 0.8501 |
| *Escherichia coli* | 16,035 | ECFP6 count | random forest | 0.7768 |
| *Enterococcus faecalis* | 5,642 | ECFP4 count | random forest | 0.7616 |
| *Klebsiella pneumoniae* | 1,739 | atom pair count | random forest | 0.7452 |
| *Pseudomonas aeruginosa* | 10,273 | atom pair count | random forest | 0.7426 |
| *Staphylococcus aureus* | 12,686 | ECFP4 count | random forest | 0.7354 |
| *Bacillus subtilis* | 3,134 | RDKit path binary | random forest | 0.7155 |
| *Candida albicans* | 1,524 | ECFP4 binary | naive bayes | 0.6998 |

**In three of the eight organisms the best-performing descriptor by the standard
metric is one that collapses homologous series entirely** — RDKit path binary
twice, ECFP4 binary once. Benchmarking on one organism is the norm in this
literature, and on this evidence it offers no protection against choosing a
descriptor that cannot see the structural variable that matters for a whole
compound class.

So the defensible claim is narrower than the one tested, and it is about
detection rather than bias:

> Aggregate predictive metrics do not detect descriptor degeneracy. A descriptor
> that cannot distinguish the members of a homologous series scores no worse on
> them than one that can. The failure must be tested for directly, by counting
> distinct feature vectors, which costs nothing.

## A result we are not leaning on

Among descriptors that do separate the series, only atom-pair ranks them in the
right direction.

| descriptor | series separated | mean Spearman |
|---|---|---|
| atom pair count | 2 / 2 | **+0.41** |
| ECFP6 count | 2 / 2 | −0.45 |
| ECFP4 count | 2 / 2 | −0.50 |
| topological torsion count | 2 / 2 | −0.64 |
| physicochemical | 2 / 2 | −0.89 |
| ECFP4 / ECFP6 / RDKit path binary, MACCS | 0 / 2 | not computed |

Two reasons not to build on this:

- **Only two series exist to test**, of nine and ten members. The eight
  organisms' ChEMBL records contain no others — see below.
- The negative values are probably **non-monotonicity, not descriptor failure**.
  Potency in these series peaks around C12–C13 and falls away on both sides, so a
  linear model on any length-correlated feature gets the long end backwards. The
  physicochemical set, which contains molecular weight, is worst at −0.89, which
  is what that explanation predicts.

The four degenerate descriptors are reported as "not computed" rather than with
a number. A correlation over tied predictions is an artefact: each
leave-one-out prediction is near the mean of the others, which is
anti-correlated with the held-out value by construction. ECFP4 binary scores
about −0.95 that way, and quoting it would be wrong.

## Why the series test has so little data

Across the eight organisms — 51,576 structures, 2,122 publications — acyclic
lipids number **117**, and homologous series **two**. Both series are in
*S. aureus*, and both come from records curated by hand from the primary
literature, not from ChEMBL.

| organism | structures | aromatic | acyclic lipid | other | series |
|---|---|---|---|---|---|
| *Escherichia coli* | 16,035 | 14,427 | 16 | 1,592 | 0 |
| *Staphylococcus aureus* | 12,686 | 11,394 | 59 | 1,233 | 2 |
| *Pseudomonas aeruginosa* | 10,273 | 9,289 | 16 | 968 | 0 |
| *Enterococcus faecalis* | 5,642 | 5,051 | 9 | 582 | 0 |
| *Bacillus subtilis* | 3,134 | 2,606 | 6 | 522 | 0 |
| *Klebsiella pneumoniae* | 1,739 | 1,405 | 1 | 333 | 0 |
| *Candida albicans* | 1,524 | 1,408 | 9 | 107 | 0 |
| *Streptococcus pyogenes* | 543 | 522 | 1 | 20 | 0 |

This is why per-chemotype performance could not be compared: a subgroup needs at
least fifteen structures to be scored, and only *S. aureus* reaches it, only
because of the curated records.

The scarcity is a result in its own right. The gap is not in one organism's
data; it is in the published record, for an entire compound class, across every
organism checked.

## What this means for the tool

The app uses atom-pair for similarity search. That choice stands, on narrower
grounds than first claimed: atom-pair is **not** the best descriptor by
aggregate AUROC — it ranks fourth of nine, 0.007 behind ECFP4 count — but it
separates every reference series and is the only descriptor that ranks them in
the right direction. For read-across among lipids and homologous series, which
is what the tool does, that matters more than 0.007 of AUROC on a
mostly-aromatic benchmark.

## Five attempts to raise the ceiling, and the one that worked

The eight-organism benchmark leaves the classifier at balanced accuracy 0.65
when it must answer for every structure. Five routes to improve that were tried
on the *S. aureus* set (12,350 structures, leave-publication-out GroupKFold
throughout, so no publication's compounds appear in both train and test).

**What the data permits.** Before trying anything, the label-noise ceiling was
measured directly: over 263,186 pairs of independent MIC records for the same
structure, 11.17% disagree about the active/inactive call at the 32 µg/mL
cutoff. For a two-way label that gives a per-record error rate of p = 5.94% and
a ceiling of 1 − p = **0.941**. Split by provenance, the disagreement is 5.28%
within one publication (ceiling 0.973) and 11.56% between publications
(ceiling 0.938). So the gap from 0.65 to ~0.94 is real headroom, not noise.
An earlier claim in this project that 0.74 was the data ceiling was wrong and is
withdrawn.

| Attempt | Result | Verdict |
|---|---|---|
| Auxiliary records from the other seven organisms as a cross-organism activity profile | 0.718 / 0.714 / 0.776 vs 0.726 / 0.723 / 0.782 without them | worse by 0.007 |
| Regression on log MIC, then thresholded | 0.713 vs 0.726; Spearman 0.447, MAE 0.69 log units (4.9×) | no better |
| Nine descriptors × five models | best 0.726; see Table 3 | already exhausted |
| More organisms, more records | 76,611 records changed nothing | no effect |
| **Abstaining where the model is unsure** | see below | **the only lever** |

Compounds near the cutoff are what the model gets wrong: excluding structures
whose MIC sits within 2× of 32 µg/mL raises AUROC from 0.726 to 0.758, within
4× to 0.779, within 8× to **0.825**. And the model's own confidence tracks that
proximity — mean |p − 0.5| is 0.135 for structures near the cutoff against
0.177 for those far from it. So the model can be asked to decline.

| Abstention band | Structures kept | AUROC | Balanced accuracy |
|---|---|---|---|
| none (answer everything) | 100% | 0.726 | 0.652 |
| \|p − 0.5\| ≤ 0.10 | 58% | 0.795 | 0.750 |
| \|p − 0.5\| ≤ 0.15 | 43% | 0.825 | 0.785 |
| \|p − 0.5\| ≤ 0.20 | 30% | 0.859 | 0.820 |
| \|p − 0.5\| ≤ 0.25 | 21% | 0.887 | 0.838 |

The app's default is ±0.15, adjustable in the sidebar. Coverage is traded for
reliability deliberately: a compound the model declines to classify is reported
as "too close to call", which a user can act on, where a coin-flip labelled
"inactive" is worse than silence.
