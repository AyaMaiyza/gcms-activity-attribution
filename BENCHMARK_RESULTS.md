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

## Two more attempts: fused descriptors, and conformal prediction

Both were run after the five above, on the same *S. aureus* set with
publication-disjoint splits. The absolute numbers in this section come from a
simpler pipeline than the one that produced 0.726 (five folds, unregularised
logistic regression, no per-fold tuning), so only the comparisons *within* each
table are meaningful.

### Fusing descriptors does not help — it hurts

Every earlier test put one descriptor against the model at a time. Concatenating
them was untried, so it was tried.

| Representation | AUROC | Balanced accuracy |
|---|---|---|
| atom-pair only | 0.645 | 0.602 |
| **ECFP4 count only** | **0.665** | **0.620** |
| atom-pair + ECFP4 | 0.651 | 0.607 |
| atom-pair + ECFP4 + 10 physicochemical descriptors | 0.650 | 0.608 |

ECFP4 alone beats the concatenation of both fingerprints by 0.014, and adding
molecular weight, logP, TPSA, rotatable bonds, H-bond donors and acceptors, ring
counts, fraction sp3 and heavy-atom count moves nothing (0.651 → 0.650). The
fingerprints already encode those properties, so the extra columns are
redundant, and doubling the feature count spreads the same regularisation budget
over twice the parameters. Fusion is the sixth lever to fail.

### Conformal prediction: a guarantee that holds, and a caveat

Class-conditional (Mondrian) inductive conformal prediction was fitted with the
training publications split 75/25 into fitting and calibration sets, so no
publication is shared between fitting, calibration and test.

| Target error | Decisive | Abstains | Empirical coverage | Error among decisive | Bal. acc. among decisive |
|---|---|---|---|---|---|
| 0.05 | 18.3% | 81.7% | 95.4% | 25.4% | 0.720 |
| 0.10 | 34.1% | 65.9% | 89.9% | 29.5% | 0.688 |
| 0.20 | 60.7% | 39.3% | 80.2% | 32.6% | 0.667 |

**The guarantee holds empirically** — 95.4 / 89.9 / 80.2% against targets of
95 / 90 / 80% — even though grouping by publication breaks the exchangeability
that the theory assumes. That it survives the group split is a result in itself.

At matched coverage, conformal's decisive subset is slightly more accurate than
the fixed confidence band on identical probabilities: 0.720 vs 0.698 at 18.3%
kept, 0.688 vs 0.676 at 34.1%, 0.667 vs 0.653 at 60.7%. Modest, consistent, and
it comes with a dial in the units a user cares about.

**What the guarantee covers, and what it does not.** It guarantees that the true
label lies *inside the prediction set* at the target rate. It does **not**
guarantee that a decisive call is right at that rate. At a target error of 0.05
the coverage is 95.4% while the error among decisive calls is 25.4% — the
coverage is met mostly by the 81.7% of structures that receive the set
{active, inactive}, which contains the truth by construction. Reporting this as
"a guaranteed 5% error rate" would be wrong.

### Why the app keeps the fixed band anyway

Conformal is the better framework, and the app still does not use it, for a
reason that is about this data rather than the method. Calibrating the app's own
head-group model would mean calibrating on its ~65 curated records: valid at any
n, but with quantiles so coarse that the number would look rigorous and mean
little. Handing the decision to the ECFP4 classifier instead — which does have
12,742 structures to calibrate on — would hand lipid calls to the model this
same benchmark shows cannot separate homologous lipid series (Table 1). Neither
trade is worth a guarantee.

So the band stays, and conformal is recorded here as the method of choice for
anyone working on a compound class with enough measured data to calibrate it.

## Correction: the 0.785 abstention figure did not reproduce

The abstention table above was measured in one pipeline. Re-measuring it in a
second, independent harness — 12,742 structures instead of 12,350, its own
GroupKFold splits on publication, the same 32 µg/mL cutoff and the same
censored-record handling — did not reproduce it.

Four representations were run through that harness on identical folds:

| representation | pretrained | AUROC | balanced accuracy |
|---|---|---|---|
| ECFP4 count → MLP(512,128) | no | 0.683 | 0.630 |
| ECFP4 count → logistic regression | no | 0.665 | 0.620 |
| ChemBERTa-77M-MLM, fine-tuned | **yes** | 0.653 | 0.609 |
| character SMILES transformer, from scratch | no | 0.625 | 0.588 |

With abstention, the descriptor baseline reaches 0.638 at 83% coverage and
0.649 at 71%; ChemBERTa reaches 0.648 at 65% and 0.678 at 45%. At the closest
matched coverage — 65% against 71% — the two are **0.648 and 0.649**, a
difference of 0.001.

So the 0.785 claimed above for the descriptor model at 43% coverage is not
supported by the second harness, where the same kind of model tops out at
0.649. It is withdrawn: it should not be cited, and the app's sidebar no longer
quotes it. Whether it was correct within its own pipeline is unresolved, and
settling that would require re-running that pipeline from scratch.

**What survives the correction, and is stronger than what it replaces.** A
pretrained chemical language model trained on 77 million molecules, a count
fingerprint with a linear model, the same fingerprint with a neural network,
and a transformer trained from scratch all land between 0.588 and 0.630
answering every compound, and between 0.631 and 0.678 with abstention. Four
representations that share almost nothing agreeing to within a few hundredths
locates the limit in the **data**, not in how molecules are encoded. Against a
label-noise ceiling of 0.941, measured over 263,186 independent duplicate
measurements, that is the result: the published MIC record — scattered across
laboratories, strains and methods — does not support a sharper classifier than
this on represented chemical classes.

Abstention remains worth having. It is a smaller gain than first reported, and
it is honest about which compounds the model cannot judge.
