# Amendment A14: Research hypotheses and evaluation rules

| Item | Entry |
|---|---|
| Status | Registered on commit |
| Date | 29 November 2026 |
| Applies to | `PREREGISTRATION.md` (appended as amendment A14) |
| Approval | Accepted by the project owner, 29 November 2026, with all parameters in §9 as proposed |
| Results existing at registration | None. Stage −1 has not run. No design has been scored. No model output exists. |

Language: plain English. Each term is defined at first use.

---

## 0. Naming

The hypotheses H1, H2 and H3 in §1 of `PREREGISTRATION.md` are unchanged. The hypotheses in this amendment are named separately to avoid a clash.

| Name | Question |
|---|---|
| RH1 | Does the paired margin beat the raw confidence score? |
| RH2 | Does disagreement between folding models flag wrong answers? |
| RH3 | Does an energy-style score beat ipSAE as the margin's input? |
| RA1 | Which combination of features predicts best? (an analysis, not a hypothesis) |

---

## 1. Rationale

Wet-lab testing of the project's own designs is unavailable. The Anthropic × Adaptyv challenge closed on 8 November 2026. The study therefore asks a question that public laboratory results can answer: **do in silico scores predict real specificity?**

Two published observations motivate the question:
- Folding-model confidence scores are reported to produce many false positives and to perform poorly on single-residue (point) mutations. The project's central task is a single-residue difference (G12D against wild type).
- Other groups steer designs with a "desired minus undesired" score similar to the project's margin. No comparison against laboratory results was found.

---

## 2. Rules shared by all hypotheses

These rules are fixed at registration so that no hypothesis sets its own rules later.

### 2.1 Terms

| Term | Meaning |
|---|---|
| Margin | The score for the target minus the score for the decoy, from the same model and the same seeds. A seed is one random starting point for a model. |
| ipSAE | A confidence score for how well two chains fit together at their interface. |
| AUROC | How well a score separates two groups. 0.5 is a coin flip. 1.0 is perfect. |
| ΔAUROC | The new method's AUROC minus the baseline's AUROC. |
| Confidence interval (CI) | The error bars. A 95% CI that excludes zero means the result is unlikely to be luck. |
| Baseline | The simple method a new method must beat. |

### 2.2 Data

| Set | Content | Use |
|---|---|---|
| Main set | The evaluation set defined in §5b: binder–variant pairs in which a binder was tested against a mutant and its wild type | All hypotheses |
| Side set | Two public datasets recording which designs bound in a laboratory: a 3,766-binder meta-analysis dataset and a 1,440-design dataset covering 16 targets | Binding only. These contain no mutant/wild-type pairs and are never reported as evidence of specificity. |

Each source's licence and terms are recorded in `DATA.md`, and its status is set to confirmed, before the source is used.

### 2.3 Labelled example

One example is one binder tested against a variant and its wild type. The label is 1 if the source reports binding to the intended variant and no binding to the other. Otherwise the label is 0.

Where a source gives only K_D values, a ratio cutoff for that source is written into the source table before any scoring.

### 2.4 Baselines

- Primary: the raw target-only ipSAE from the same model. This is the filter most pipelines use today.
- Reference baselines, reported to show the data is not easy for a trivial reason: a random score, and binder length.

### 2.5 Splits and leakage

- Leave-one-target-out. A target never appears in both training and test data.
- Binders are clustered by sequence similarity. A cluster never spans training and test data. Cutoff: 30% sequence identity (§9).
- An automatic test stops the run if leakage is detected.

### 2.6 Sample size

| Quantity | Value |
|---|---|
| Registered floor | 40 pairs, at least 4 targets, at least 5 pairs per target (§5b) |
| Target | 160 pairs or more |
| Number used | All pairs obtainable from the confirmed sources named in §2.2, recorded in §5b under "Assembled set actually obtained" |

The number of pairs is whatever the confirmed sources yield. It is fixed when collection ends, before any scoring, and is not adjusted afterwards. The §2.7 tier that applies is the one matching that number.

### 2.7 Criterion for a win

A hypothesis is recorded as a win only if both conditions hold:
1. ΔAUROC is at least the size given below, and
2. the 95% CI, from a cluster bootstrap by target with 2,000 replicates (as in §7), excludes zero.

The required size depends on the number of pairs, because small samples cannot detect small effects. The detection rates below come from a simulation with two scores, a baseline AUROC of 0.65, a correlation of 0.5 between the scores, balanced classes and 300 repeats.

| Pairs (n) | Detection rate at ΔAUROC 0.05 | at 0.10 | at 0.15 |
|---|---|---|---|
| 40 | 9% | 21% | 43% |
| 80 | 11% | 31% | 70% |
| 160 | 18% | 65% | 96% |
| 320 | 39% | 91% | 100% |

| Pairs (n) | Permitted conclusion |
|---|---|
| Below 40 | No AUROC reported (§5b) |
| 40 to 79 | ΔAUROC and its CI reported. No win or loss declared, because power is below 45% even for a large effect. |
| 80 to 159 | A win requires ΔAUROC of at least 0.15 |
| 160 or more | A win requires ΔAUROC of at least 0.10 |

The simulation assumptions are not measured values. When real data is assembled, the power analysis registered in §7 is repeated with the real values. Any resulting change to this table is made as an amendment before scoring.

### 2.8 Multiple tests

Three hypotheses are tested. P-values are adjusted by the Holm method, and a win must hold after adjustment.

### 2.9 Shuffled-label check

Before any real result is reported, the full pipeline is run 1,000 times on data with randomly shuffled labels. A shuffled run that yields a win is a false positive.

If more than 5% of shuffled runs yield a win, the pipeline is treated as leaky and no result is reported. The false-win rate is reported with its interval.

---

## 3. RH1: paired margin against raw score

**Question.** Does the margin (target score minus wild-type score) separate specific binders from non-specific ones better than the raw target score?

**Reasoning.** A raw score indicates that something binds. The margin indicates that the mutant is bound more than the wild type. Specificity is the second property.

**Test.** AUROC of the margin compared with AUROC of the primary baseline, under §2.

**Win.** The §2.7 criterion is met.

**Loss.** The criterion is not met. Reported as: the margin did not improve on the raw score on this data.

**Consequence of a loss.** The project's central idea is unsupported on public data. This is reported as a finding.

---

## 4. RH2: model disagreement as a warning

**Question.** Are designs on which folding models disagree more likely to be wrong?

**Definition.**
- At least two different folding models are run on each pair. Boltz-2 is required. The second model is chosen from those that install and run in the Day-1 check.
- Each model's margins are converted to ranks so the models share a scale.
- Disagreement is the spread of those ranks across models.

**Test.** The 20% of examples with the highest disagreement are removed and the 80% with the lowest are kept. Precision is compared before and after. Precision is the share of designs called specific that truly are. The full curve of precision against the share kept is also reported.

**Win.** The precision gain at 80% kept meets the §2.7 size rule and its CI excludes zero.

**Condition.** If only one model can be run, RH2 is not tested and this is reported. No substitute analysis is used.

---

## 5. RH3: energy-style score as the margin's input

**Question.** Does a margin built from pTMEnergy beat a margin built from ipSAE?

**pTMEnergy.** A score derived from a model's full predicted-error distributions. It estimates how likely the predicted complex is, rather than how confident the model reports being.

**Test.** The margin is computed with each score. Their AUROCs are compared on the main set under §2.

**Win.** The §2.7 criterion is met against the ipSAE margin, not against the raw baseline.

**Dependency.** pTMEnergy requires error distributions, which some models do not output. The Day-1 check records what each model outputs. If the required output is unavailable, RH3 is dropped and reported. No substitute is used.

---

## 6. RA1: feature combinations

**Question.** Among a small fixed list of features, which combination predicts best, and by how much?

**Features (fixed at registration; none added later):**
1. ipSAE margin against the wild type (M_mut)
2. ipSAE margin against the peptide-free decoy (M_pep)
3. pTMEnergy margin (if RH3 is available)
4. Model-disagreement score (if RH2 is available)
5. Peptide-contact fraction (the quantity behind gate G3)

**Method.** One Bayesian logistic regression containing all available features. A regularising prior shrinks weak features toward zero, which limits fitting to noise. A random intercept per target allows for differences between targets. Multiple models are not fitted and compared, because selecting a winner among many invites false winners.

**Reported.**
- For each feature, the probability that it matters (posterior inclusion probability)
- Leave-one-target-out predictive performance of the combined model

**Win.** The combined model beats the best single feature under §2.7.

**Fallback.** If the data cannot support the regression, the model ladder in §7 applies. If every rung fails, descriptive statistics only.

---

## 7. Safeguards

These checks make wrong results visible. They do not guarantee correct ones.

| Safeguard | Failure it detects |
|---|---|
| This amendment is committed before any scoring | Changing the plan after seeing results |
| Test targets are never used to choose features, thresholds or settings | Tuning to test data |
| Shuffled-label runs (§2.9) | A pipeline that finds wins in noise |
| Planted traps: a deliberately leaky split and a deliberately wrong formula | Checks that do not check |
| A planted effect of known size and a planted null | A pipeline unable to see a real effect, or one that sees an effect that is absent |
| Independent re-implementation of the key metric from the written specification alone, with numerical comparison | A bug shared by two implementations |
| Review by a different AI model family or by a human | Blind spots shared within one model family |
| Sequence-similarity splits | Near-copies leaking between training and test data |
| Training-overlap check | A model that has already seen the test structures |

---

## 8. Limits of the study

- It cannot show that the project's own designs work in a laboratory.
- It cannot support any statement about specificity from the side set, only about binding.
- With few labelled pairs, only RH1 is expected to reach a decisive result. RH2, RH3 and RA1 may conclude as "reported with intervals, no win or loss declared".
- The data comes from public targets, not only KRAS. A win shows the margin helps on those targets. It does not show the margin helps on KRAS G12D.
- KRAS challenge results, once published, are used only if they include wild-type or off-target measurements. Otherwise they test binding only.

---

## 9. Registered parameters

| # | Parameter | Proposed value | Basis |
|---|---|---|---|
| 1 | Sequence-similarity cutoff for clustering | 30% identity | Registered value; not derived from data |
| 2 | Share of examples kept in RH2 | 80% | Registered value; not derived from data |
| 3 | Shuffled-label runs and false-win limit | 1,000 runs; 5% | Registered value; not derived from data |
| 4 | Minimum effect by sample size | 0.15 for 80 to 159 pairs; 0.10 for 160 or more | Simulation with assumed baseline AUROC 0.65 and score correlation 0.5; to be re-derived on real data before scoring |
| 5 | Multiple-test adjustment | Holm over three hypotheses | Standard method |

---

## 10. Parked ideas (not registered)

| Idea | Reason parked |
|---|---|
| GFN2-xTB physics scoring | Reported error for charged systems (about 10 kcal/mol) exceeds the effect to be detected (about 1.4 kcal/mol per tenfold change in binding strength) |
| Quantum-inspired QUBO sequence search | Affects the search for sequences, not the quality of designs |

Either idea, if pursued, requires a separate amendment, and any result is labelled post hoc. Review point: when the work registered here is complete.

---

## 11. Supporting work

### 11.1 Proof of concept

The proof of concept is the Stage −1 run, judged by the rule already registered in §2 of `PREREGISTRATION.md`. No separate rule is introduced here.

Stage −1 uses the whole control panel. A single control is not sufficient: the 7OW6 receptor binds both the mutant and the wild-type complex (`FINDINGS.md` F-6), so it supports engagement but is weak evidence of discrimination.

Sequence of work:
1. Setup checks: installation, interface-confidence output of each model, throughput, noise floor. These do not score any design.
2. Commit of this amendment and the file changes in §12.
3. Stage −1 scoring.

### 11.2 Technical documentation

| Item | Status | Action |
|---|---|---|
| Architecture, method, decisions, write-up | Present (`DESIGN.md`, `PROTOCOL.md`, `DECISIONS.md`, `METHODS.md`) | None |
| Setup and run guide | `SETUP.md` was removed while 28 references to it remained | Restored and the references repaired in pull request #12 |
| Kaggle run guide | Partly present (`scripts/kaggle/README.md`) | Updated for the Python 3.12 environment in pull request #13 |
| Per-package function reference | Absent | Deferred |

### 11.3 Change log

A `CHANGELOG.md` is added in the keep-a-changelog format, listing changes by version, in pull request #12. The entry for this amendment is added once that pull request is merged. `BUILD_JOURNAL.md` continues to record defects and is not replaced.

### 11.4 Source verification

Before any source is used, the following are checked and recorded in `DATA.md`:
- origin, licence and terms of use;
- publication date, and whether the work has been retracted or corrected;
- for every number quoted from the literature, agreement with the original source;
- whether the structures or sequences to be scored appear in a folding model's training data.

A source that fails a check is not ingested. A number that cannot be traced to its original source is marked unverified.

### 11.5 Red-team review

A review attempts to defeat the evaluation, not the designs. It covers:
- leaking labels into features;
- gaming the metric through the choice of threshold, split or target;
- producing a false win under the §2.9 shuffled-label check;
- inconsistencies between the registered rules and the code.

Findings are recorded in `campaigns/kras-g12d-pmhc/ADVERSARIAL_LOG.md`. The review is carried out by an agent that has not seen the pre-registration's conclusions, and the same checks are offered to an outside reviewer (§7).

---

## 12. Files changed with this amendment

| File | Change |
|---|---|
| `PREREGISTRATION.md` | New row A14 in the amendments table, referring to this document |
| `METHODS.md` | A short section describing RH1 to RH3 and RA1 |
| `REQUIREMENTS.md` | New requirements for the shuffled-label check, the leakage check and source verification, status pending |
| `DECISIONS.md` | One entry recording why the win criterion depends on sample size |
| `DATA.md` | One row per new data source, status unconfirmed until licences are reviewed; the §11.4 checks added to the ingestion rule |
| `CHANGELOG.md`, `SETUP.md`, `scripts/kaggle/README.md` | Changed in pull requests #12 and #13, not in this one |
