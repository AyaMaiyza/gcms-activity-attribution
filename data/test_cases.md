# Test cases

Paste each block into the app, set the endpoint as given, and check the numbers
against the expected result. Use the `=` relation for all three. All values are
µg/mL.

These exercise the three branches the app can take: additivity reached,
shortfall, and nothing attributable.

---

## A — one compound, checkable with a calculator

**Endpoint: 25, relation `=`**

```
monolaurin	100	CCCCCCCCCCCC(=O)OCC(O)CO
```

| expected | value |
|---|---|
| ΣFIC | **3.121** |
| arithmetic | monolaurin is 100% of the extract, so at 25 µg/mL of extract it is present at 25 µg/mL. Its lowest reported MIC is 8.01 µg/mL. 25 / 8.01 = 3.121 |
| verdict | additivity reached (green) |
| coverage | 100% literature |

If this one is right, the lookup and the arithmetic are both working.

---

## B — mixed lipid extract

**Endpoint: 64, relation `=`**

```
monolaurin	22.0	CCCCCCCCCCCC(=O)OCC(O)CO
monocaprin	13.5	CCCCCCCCCC(=O)OCC(O)CO
capric acid	18.0	CCCCCCCCCC(=O)O
palmitic acid	21.5	CCCCCCCCCCCCCCCC(=O)O
methyl palmitate	15.0	COC(=O)CCCCCCCCCCCCCCC
unidentified peak	10.0	
```

| expected | value |
|---|---|
| ΣFIC | **2.210** |
| coverage | 75.0% literature, 15.0% model, 10.0% unattributable |
| verdict | additivity reached |

Per compound, in order of contribution:

| compound | basis | MIC used | FIC |
|---|---|---|---|
| monolaurin | literature | 8.01 | 1.7578 |
| monocaprin | literature | 32.03 | 0.2697 |
| palmitic acid | literature | ≥ 102.57 | 0.1342 |
| capric acid | literature | 250.15 | 0.0461 |
| methyl palmitate | model (inactive) | ≥ 4000 | 0.0024 |
| unidentified peak | none | — | — |

This is the case where the model earns its place: methyl palmitate has no
measured value, is inside the domain, and is classified inactive — so its 15% of
area is accounted for rather than dumped into the unattributable column. The
blank SMILES on the last line is deliberate: an unassigned peak still counts
toward unattributable area.

---

## C — essential-oil profile, everything refused

**Endpoint: 50, relation `=`**

```
squalene	31.0	CC(C)=CCC/C(C)=C/CC/C(C)=C/CC/C=C(C)/CC/C=C(C)/CCC=C(C)C
nerolidol	24.5	C=CC(O)(C)CC/C=C(C)/CCC=C(C)C
hexahydrofarnesyl acetone	19.0	CC(=O)CCCC(C)CCCC(C)CCCC(C)C
2,6,10-trimethyltetradecane	15.5	CC(C)CCCC(C)CCCC(C)CCCC
beta-caryophyllene	10.0	CC1=CCCC(=C)C2CC(C)(C)C2CC1
```

| expected | value |
|---|---|
| ΣFIC | **0.000** |
| coverage | 100% unattributable |
| verdict | nothing could be attributed |

Every compound is refused, each with its own reason:

| compound | reason given |
|---|---|
| hexahydrofarnesyl acetone | `ketone: no training records` |
| beta-caryophyllene | `contains a ring or a non-C/H/O atom` |
| squalene, nerolidol, 2,6,10-trimethyltetradecane | `head group not recognised` |

This is the behaviour that matters. A tool that returned a number for an
essential oil made of acyclic isoprenoids would be inventing it: there is almost
no MIC data for C15–C20 acyclic isoprenoids against *Staphylococcus aureus* —
a search of 13,202 distinct structures measured on ATCC 25923 returns four, all
C10. The app says so instead of guessing.

---

## D — a compound the model should refuse to judge

**Endpoint: 25, relation `=`**

```
monolaurin	30.0	CCCCCCCCCCCC(=O)OCC(O)CO
linolenic acid	40.0	CCC/C=C\C/C=C\C/C=C\CCCCCCCC(=O)O
unidentified peak	30.0	
```

| expected | value |
|---|---|
| ΣFIC | **0.936** |
| coverage | 30.0% literature, 70.0% unattributable |
| linolenic acid | 🤷 `model: too close to call` (p = 0.51) |

Linolenic acid has no MIC record for *S. aureus* in the database, so the
classifier is asked, and it returns p = 0.51 — a coin flip. With the abstention
band at its default of ±0.15 the app says so. Set the band to 0 in the sidebar
and the same compound comes back as "classified ACTIVE (p=0.51)", which is the
same coin flip wearing a verdict. ΣFIC is identical either way, because an
active classification contributes no FIC; what changes is what the user is told
to do next — go and measure it, rather than believe it.

This is the branch to check after any change to the model or the band.

---

## Note on the input format

Names containing commas need **tab**-separated input, not commas — otherwise
`2,6,10-trimethyltetradecane` is read as three fields and rejoined as
`2, 6, 10-trimethyltetradecane`. The result is unaffected, only the displayed
name. The blocks above are tab-separated.
