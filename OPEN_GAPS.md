# OPEN_GAPS.md — known gaps, caveats and unverified items

One row per gap that is known and not closed. Each row says why it matters and
what closes it. A gap leaves this list in one of three ways: it is fixed, it is
moved to a task with an owner, or it is left open on purpose with the reason
written here. Nothing is removed without a line in `CHANGELOG.md`.

Status words: **open** (no work yet), **planned** (work is scheduled),
**partial** (some checks done), **accepted** (left open on purpose).

## Evidence and references

| Gap | Why it matters | Status and next step |
|---|---|---|
| Training-data overlap of ESMFold2 with 7OW3 to 7OW6 is not recorded | Close agreement with a crystal can be recall, not prediction | open. Record per model in the contamination table |
| ipSAE agrees with the authors' script on Boltz output only (9 predictions). ESMFold2 output and the three-chain case are unchecked, and our code was written after reading that script, so it is not an independent re-implementation | A silent error in the main score would pass every internal test | in progress. Step V1 of `VERIFICATION_PLAN.md`; check script written, waiting for the cell 11 files |
| The ipSAE direction difference (up to 1.8 times) has no tested cause | The rule takes the larger direction; the cause could bias the margin | open. Test on the control panel after it is built |
| Systematic literature comparison with similar projects is not done | Results are not yet placed against published numbers | planned. Step V5 of `VERIFICATION_PLAN.md` |
| The Zhu et al. paper is read at abstract level only | It may hold direct data on the 10-mer peptide middle | planned. Step V5 of `VERIFICATION_PLAN.md`; notes in `REFERENCES.md` |
| pTMEnergy Eqs. 7 and 8 are not yet read by the author | The RH3 score definition rests on them | planned. Step V5 of `VERIFICATION_PLAN.md` |

## Construct comparison (cell 15)

| Gap | Why it matters | Status and next step |
|---|---|---|
| The G12D arm is not testable (7OW4 has no coordinates for residues 5 and 6) | The construct decision rests on wild type alone | accepted for now. Density maps and molecular dynamics are parked to the write-up stage |
| The free-state reference is not one shape. 7OW3 agrees within 2.0 A; 8K4T, 8K4V, 8K50, 9WVE and 9WVF are 2.9 to 6.8 A from the same folds | The case 1 call may depend on which free crystal is used | planned. Step V4 of `VERIFICATION_PLAN.md` |
| Report-only structures have no crystal-against-crystal control | A pairing or fit problem cannot be separated from real differences | planned. Step V4 of `VERIFICATION_PLAN.md` |
| Copy spread 1.94 A against a limit of 2.0 A; against the other usable copy 2 of 5 folds are displaced | The call is close to the rule's edge | accepted. Recorded with the result |
| Cell 14 "does not depend" sat exactly at its limit of 0.2 | The call is at the edge of the rule | accepted. Recorded with the result |
| Residue 7 of the G12D folds is 2.8 to 3.7 A from 7OW4; wild type is 0.2 to 0.7 A from 7OW3 | The specificity margin may use a misplaced G12D peptide | open. Not part of any rule; revisit when the second model runs |

## Method and statistics

| Gap | Why it matters | Status and next step |
|---|---|---|
| Mutation check covers only the margin, noise-gate and ipSAE code, with mutants chosen by the assistant that wrote it | A defect nobody thought of, or one outside this code, is not tested | open. Extend with the statistics code (V3); different-family review under A14 section 7 |
| Statistics code is not written (bootstrap, Holm, leave-one-target-out, Bayesian model) | RH1 to RH3 and RA1 cannot be run | planned |
| The power simulation of A14 section 9 uses an assumed baseline (AUROC 0.65, score correlation 0.5) and is not re-derived on real data | A hypothesis that cannot fail at this size is not testable | planned. Step V3 of `VERIFICATION_PLAN.md` |
| Labelled control panel is incomplete (four single-residue controls, labelled pairs, licences); class balance unknown | Skewed labels change which metrics are valid | planned |
| No positive or negative control for the margin score itself | A score with no known-answer test can look right and be wrong | planned. Step V2 of `VERIFICATION_PLAN.md` |
| Second model for RH2 not run (Protenix untried; Boltz adapter untested on real output) | RH2 cannot be answered with one model | planned |
| A full-scale paired run with the TCR present (about 110 minutes for 3 seeds and 2 peptides) is not done | It would show whether dropping the TCR changes the result | accepted for now. Optional; parked to the write-up stage |
| Seeds measure model noise, not independent samples | Intervals from five seeds understate real uncertainty | accepted. Stated wherever seeds are used |

## Process

| Gap | Why it matters | Status and next step |
|---|---|---|
| Code, tests and checks were written by one assistant | Shared blind spots; a test can share the error it tests. A14 section 7 requires review by a different model family or a human | planned. Reviewer pass in `VERIFICATION_PLAN.md` |
| Earlier cells (12 to 14) were not re-checked with the audit controls added in cell 15 | They use the same geometry code | planned. Step V4 of `VERIFICATION_PLAN.md` |
| Parked ideas (A14 section 10): GFN2-xTB physics scoring and quantum-inspired QUBO sequence search | Each could add a scoring signal or a better search, but each needs a separate amendment and any result is post hoc | accepted. Review when the work registered in A14 is complete |
| The study guide covers cells 0 to 7 only; cells 8 to 15 are not in it | A reader cannot follow the current build from the guide | planned. Update in neutral format after the second-model cells |
| Deterministic mode is not yet a documented adapter rule | A new model could break reproducibility unnoticed | planned |
| Cell 10 print order; image digest (P-09); licence choice | Housekeeping that affects reproducibility and reuse | planned |
