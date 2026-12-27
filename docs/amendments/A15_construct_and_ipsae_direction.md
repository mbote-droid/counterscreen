# Amendment A15: ipSAE direction and screening construct

| Item | Entry |
|---|---|
| Status | Registered on commit |
| Date | 27 December 2026 |
| Applies to | `PREREGISTRATION.md` (appended as amendment A15), `SETUP.md` §2.5 |
| Results existing at registration | GPU measurements from cells 11 to 14 in `benchmarks/gpu_benchmark.md`. No free pMHC comparison has been made. No design has been scored. No hypothesis (RH1 to RH3, RA1) has been run. |

Language: plain English. Each term is defined at first use.

---

## 1. Why this amendment exists

Two choices were left open and each one changes every later number:

1. ipSAE is asymmetric. It gives one value for each direction between two chains, and the two values can differ by up to 1.8 times. The cause was not tested. Choosing a direction after seeing results would be a free parameter.
2. The screening construct drops beta-2 microglobulin (β2m). In ESMFold2 the peptide at residues 5 to 7 sits 1.5 to 4.2 Å from the TCR-bound crystal in 9 of 10 folds of the platform-only construct. Residue 6 is the residue that differs between target and decoy. Both reference crystals (7OW5, 7OW6) contain a TCR, so the displaced position may be a real free pMHC shape and not an error. This is untested.

Both rules are fixed here, before the data that could bend them exists.

---

## 2. Rule 1: ipSAE direction

For a complex of chain set A and chain set B, two values exist: A to B and B to A.

| Item | Rule |
|---|---|
| Primary score | `ipSAE_max`: the larger of the two directions, computed per prediction, before any margin is formed |
| Margin | M = ipSAE_max(target) − ipSAE_max(decoy), same model and seed |
| Also reported | The margin for each single direction. A sign disagreement between the two directions is reported, not used to choose between them |
| Where it applies | RH1, RH3 and RA1, unless a hypothesis states otherwise. For RH3 the ipSAE side of the comparison uses `ipSAE_max` |
| Change | Not allowed after any hypothesis has run |

Reason for the maximum: it is the summary the author of ipSAE reports. It has no free choice in it.

Known limit: in the pMHC measurements, peptide to MHC sat at 0.92 to 0.94 and moved little between seeds. If one direction sits near its ceiling, the maximum follows it. This is why both directions are always reported.

Known limit: the pMHC numbers do not show how the directions behave for a binder complex. That is untested.

---

## 3. Rule 2: screening construct

Reference structures for the test are the free pMHC entries 7OW3 (wild-type peptide) and 7OW4 (G12D peptide). They contain no TCR and hold four copies of the complex each.

A comparison cell folds the same ten platform-only constructs as cell 14 (seeds 101 to 105, both peptides). Folds are reproducible across sessions in deterministic mode, so a re-fold equals the first fold. Each prediction is fitted on the platform backbone and compared with every crystal copy of the same peptide.

Definitions:

| Term | Definition |
|---|---|
| Deviation | CA distance for each peptide residue after fitting on the platform |
| Displaced | Any of residues 5 to 7 is more than 2.0 Å from the closest crystal copy |
| Copy spread | The largest deviation between any two crystal copies at residues 5 to 7 |

Checks before the rule is read:

- If the copy spread is above 2.0 Å, the displaced threshold is not meaningful and the outcome is **unresolved**.
- All ten folds must finish.

Outcomes, in order:

| Case | Condition | Decision |
|---|---|---|
| 1 | Displaced in at most 2 of 10 folds against the free crystals | The displacement is a TCR-bound shape, not an error. Platform-only is kept |
| 2 | Displaced in at least 8 of 10 folds against the free crystals | The model is wrong at residue 6 in the free state too. A paired comparison of platform-only against platform + β2m is run against the free crystals. β2m is adopted if it is displaced in at most 2 of 10 folds. Otherwise platform-only is kept and the error is stated as a limit of the study |
| 3 | Anything else | Unresolved. Platform-only is kept and the limit is stated |

Finalists are re-scored on the complete three-chain complex, as already stated in `SETUP.md` §2.5.

The numbers 2.0 Å, 2 of 10 and 8 of 10 were chosen before the data. They are round values, not derived. With ten folds the displaced count moves in steps of one, so these thresholds are coarse.

The decision is recorded in `SETUP.md` §2.5 as a measured fact with its numbers, after the comparison has run.

---

## 4. What this amendment does not change

- The hypotheses, win rules and shuffled-label check in A14.
- The gates and thresholds in §3 of `PREREGISTRATION.md`.
- The PAE orientation (rows aligned), which was confirmed on 7OW5 in cell 11 and on all ten cell 14 folds.
