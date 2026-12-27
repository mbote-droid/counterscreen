# Amendment A16: peptide residues missing in the free pMHC crystals

| Item | Entry |
|---|---|
| Status | Registered on commit |
| Date | 27 December 2026 |
| Applies to | `PREREGISTRATION.md` (appended as amendment A16). Replaces the counting and thresholds in §3 of amendment A15 for the free pMHC comparison. Everything else in A15 stands |
| Results existing at registration | The composition of the reference crystals (below). Cell 15 stopped before folding. No prediction has been compared with a free crystal |

Language: plain English. Each term is defined at first use.

---

## 1. Why this amendment exists

Amendment A15 assumed that peptide residues 5 to 7 are recorded in the free pMHC crystals. Reading the crystal files showed they are not. A residue is "recorded" when the file holds coordinates for it.

| Crystal | Copy (peptide chain) | Peptide residues recorded |
|---|---|---|
| 7OW4 (G12D) | C, F, I, L | Residues 5 and 6 are missing in all four copies |
| 7OW3 (wild type) | C | All ten |
| 7OW3 (wild type) | L | All ten |
| 7OW3 (wild type) | F | Residues 5 to 7 missing |
| 7OW3 (wild type) | I | Residues 4 to 7 missing |

The 7OW4 file lists 1,532 modeled residues of 1,544 deposited. The parser count over its twelve chains is 1,532.

A15 counted displaced folds out of ten. For the G12D folds there is no reference at residue 6, so that count cannot be made as written.

This amendment is written after the composition of the reference crystals was seen and before any prediction was compared with them.

---

## 2. Rules

| Item | Rule |
|---|---|
| Usable copy | A crystal copy whose peptide residues 5, 6 and 7 all have CA coordinates |
| G12D arm | 7OW4 has no usable copy. The arm is reported as **not testable**. Its folds are still run and their deviations are printed for the residues that are recorded. They are not counted |
| Wild-type arm | The usable copies of 7OW3 are used. If fewer than two are usable, the outcome is case 3 |
| Closest copy, displaced | As in A15: the closest usable copy decides, and a fold is displaced if the largest CA deviation over residues 5 to 7 is above 2.0 Å |
| Counting | The five wild-type folds only |
| Case 1 | At most 1 of 5 displaced. The displacement is a TCR-bound shape, not an error. Platform-only is kept |
| Case 2 | At least 4 of 5 displaced. The model is wrong at residue 6 in the free state too. Platform-only is compared with platform + β2m next |
| Case 3 | Anything else. Platform-only is kept and the limit is stated |
| Also case 3 | The spread between usable copies is above 2.0 Å, or a wild-type fold did not finish |

The thresholds are A15's two of ten and eight of ten scaled to five folds (20% and 80%). They are not tuned.

---

## 3. Reported, not part of the rule

- The peptide residues recorded in every copy.
- The B-factor and occupancy of each peptide residue, next to the platform mean for the same copy.

These are printed as numbers. A high B-factor is a hint of movement. It is not proof, and no wording will call the peptide "mobile" on that basis.

---

## 4. Limits

- The decision rests on the wild-type peptide and on two crystal copies. It reaches G12D only indirectly. In cell 14 both peptides were displaced in the same way (9 of 10 folds).
- Missing coordinates mean the file records no position. They do not show why. The residues could be mobile, in several poses or at low occupancy.
- With five folds the displaced count moves in steps of one.

---

## 5. What this amendment does not change

- The ipSAE rule in A15.
- The hypotheses and win rules in A14.
- The wording rule: "no coordinates recorded", never "flexible", unless a measurement supports it.
