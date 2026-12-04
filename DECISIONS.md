# DECISIONS.md — how each method was chosen, and what was discarded

A companion to `FINDINGS.md`, which records what measurement changed, and
`AGENT_ERRORS.md`, which records what went wrong. This file records **why one
method was chosen over the alternatives that were available**, with the
evidence that narrowed the field at each step.

## How to read this file

Method selection here behaves like a folding funnel, and the analogy is
load-bearing rather than decorative.

A wide ensemble of candidate approaches enters at the top. Cheap, coarse
constraints — competition rules, published failure rates, arithmetic — remove
most of them for a few pence of effort, exactly as local secondary-structure
propensity collapses most of an unfolded chain's conformational space before
any tertiary contact forms. Only then is it worth spending expensive,
specialised measurement on the survivors, because those techniques cost
structures, GPU hours or days of reading, and applying them to the full
initial ensemble would exhaust the budget on candidates a one-line argument
could have killed.

The order is therefore not arbitrary and not laziness. It is the same reason
gate G0 runs before co-folding (`DESIGN.md` §8b): the cheap filter is cheap
*and* it removes the most candidates, so running it first is strictly
dominant. Reversing the order does not merely waste effort, it changes what
you can afford to evaluate at all.

Three failure modes of that process are tracked explicitly, because they are
the ones that actually occurred:

| Funnel pathology | What it is here | Example |
|---|---|---|
| **Kinetic trap** | A choice that looks correct, and is correct, for the wrong reason — so it breaks silently when a neighbouring assumption moves | D-2 · the control's rank |
| **Degenerate native states** | Two defensible methods that the specification supports equally, where picking by taste would be unregistered researcher freedom | D-5 · which pooled SD, resolved by amendment A9 on the asymmetry of their failure modes rather than by preference |
| **Chaperone** | An external check that prevents a trap rather than detecting it afterwards | D-6 · types, tests, CI, and the reader |

Each decision below states: the question, the candidate set, the coarse
filter, the specialised narrowing, the iterations it took, and how the choice
is validated. Numbers are given with their source.

---

## D-1 · The objective function: rank on the margin, not on confidence

**Question.** What quantity should the pipeline optimise?

**Candidate set (4).** (a) Confidence against the target alone; (b) predicted
affinity; (c) a weighted composite of confidence, affinity and interface
terms; (d) the specificity margin, `M = C(T+) − C(decoy)`.

**Coarse filter — competition arithmetic, minutes.** The challenge ranks
lexicographically: mutation specificity, then peptide dependence, then
affinity (`PROTOCOL.md` §3.5). Criteria 1 and 2 decide the outcome; criterion 3
only breaks ties among designs that already cleared them. Options (a) and (b)
optimise criterion 3 directly and criteria 1–2 only incidentally. **A
micromolar binder that discriminates beats a nanomolar binder that does not.**
Two of four eliminated on reading the rules.

**Coarse filter — published predictor performance, one afternoon.** Option (c)
needs weights. [R14] reports that averaging ten co-folding predictors was not
measurably better than one (+0.028, CI −0.031 to +0.081), and that a trained
model over all scores was *worse* than their plain average (−0.034, CI −0.063
to −0.004). A composite therefore buys nothing measurable while introducing
free parameters. Any weight chosen after seeing the score distributions is a
post-hoc decision wearing a formula.

**Specialised narrowing.** Option (d) survived, but the margin needs a noise
floor or it ranks prediction variance. Three refinements, each from a specific
source:

1. `M > 2 × pooled SD`, with pooled SD measured **across seeds within one
   design**. `DESIGN.md` §4 warns that pooling across designs inverts the
   gate, because between-design variance is the signal being ranked. The
   implementation makes the wrong quantity inexpressible: a `CounterScreen`
   holds one design.
2. Margins pair by **seed identity**, not list position. The same seed runs
   against every target, so subtracting matched seeds removes the
   seed-to-seed component the gate measures against.
3. No weighted composite exists in the code, and there is no argument through
   which one could be supplied — a test asserts the signature carries nothing
   weight-shaped.

**Iterations: 4.** v0.2 ranked on confidence with a hard imported threshold;
v0.3 removed the threshold; v0.4 rewrote the rule as parameter-free
derivations; the current implementation added seed pairing.

**Validation.** Antisymmetry `M(A,B) = −M(B,A)` and gate monotonicity are
property-tested over generated inputs. Three of the seven level-1 mutants
registered in `PROTOCOL.md` §12.4b attack this decision — sign inversion,
pooled-SD scope, D1/D2 swap — and each has a test that kills it.

**Residual risk.** The margin is only as good as the metric `C`. If no model
emits a usable interface-confidence metric, this objective has no input at all
(`SETUP.md` §5), and the fallback is physics-primary, itself requiring its own
control-panel validation.

---

## D-2 · Which discrimination mechanism to spend designs on

This is the decision the structural measurements overturned, and it is the
clearest funnel in the project.

**Question.** A 10-residue peptide differs from its wild type at one position.
Through what physical mechanism should a binder read that difference?

**Candidate set (3), from `PROTOCOL.md` §4.** M1 direct electrostatic readout of
the Asp6 carboxylate; M2 composite readout of the altered local surface; M3
conformational selection on the peptide backbone.

**Coarse filter — do not pick one.** With n = 20 submissions and a base rate
near 27% [R14], no arm yields enough hits to compare. Rather than choose, the
campaign allocates across all three and labels the comparison exploratory in
every output. The coarse filter here *widened* the funnel deliberately, which
is the correct move when the prior is weak and the measurement is cheap.

**Initial allocation and its basis.** M1 = 9, M2 = 5, M3 = 4. M1 took nearly
half on the strength of [R9], which reported that discrimination on this
neoantigen proceeded through a salt bridge to the mutant aspartate.

**Specialised narrowing — three measurements on the deposited structures.**
These were not run first, because each requires prepared targets, and target
preparation requires the structures, the chain assignments and the disulfide
assertions to be correct. Measuring before that would have measured
preparation errors.

*Measurement 1 — is the handle there?* (`FINDINGS.md` F-5)

| Oxygen | Coordinating partners (≤3.6 Å) | SASA |
|---|---|---|
| OD1 | Arg114 NH1 3.04 Å, NH2 3.34 Å | 6.4 Å² |
| OD2 | Arg114 NH2 2.95 Å, Gln70 NE2 3.08 Å, OE1 3.58 Å | 0.0 Å² |

Arg114 is **bidentate across both oxygens**. M1 was defined as contacting "the
carboxylate oxygens not taken by Arg114" — an empty set. Asp6 is ~85% buried
against a fully exposed aspartate's ~100–120 Å².

*Measurement 2 — how does the one known discriminator do it?* (F-6) The same
engineered TCR appears in 7OW6 (G12D) and 7OW5 (wild type), making a
controlled pair. Superposing on the HLA α1/α2 platform (179 CA, RMSD 0.276 Å):

- Closest TCR atom to an Asp6 carboxylate oxygen: **7.51 Å**. It never touches
  the discriminating group.
- 18 of its 29 peptide contacts land on position 7; peptide-contact fraction
  **0.213**.
- The substitution displaces peptide CA position 6 by **0.96 Å**, propagating
  0.78, 0.51 and 0.64 Å to positions 7–9, while positions 1–5 stay within
  0.26 Å.

Position 6 carries the chemistry and is buried. Positions 7–9 carry **no
sequence difference at all** but are the accessible ones (73.3, 45.1, 17.1 Å²)
**and they move when position 6 changes**. Discrimination is available
indirectly, by reading geometry at the accessible positions — which is M3.

*Measurement 3 — deriving the hotspots.* (F-7) Computing M1's hotspot scheme
from the structure, rather than writing residue numbers by hand, returned a
single hotspot. The redefinition in A8 had offered two routes, the second
being displacement of Gln70; but Gln70 coordinates OD2, whose SASA is zero, so
that route is unreachable from solvent. **M1 reduces to one target: the 6.4 Å²
face of OD1.**

**Iterations: 3**, each strictly narrowing, each cheap once the previous step
existed.

**Outcome.** Amendment A7 inverted the allocation to M1 = 4, M2 = 5, M3 = 9.
A8 redefined M1. M2 was left at 5 deliberately: the evidence is weaker in
*both* directions, since the TCR ignores the Asp6–Arg114–Gln70 network M2
targets, so neither promotion nor demotion is supported.

**The kinetic trap this decision exposed.** The affinity-only control's
submission rank was computed as `len(picked[M1]) + 1`. With M1 at nine slots
that yields rank 10, which is what `PROTOCOL.md` §11 asks for. It was right by
arithmetic, not by intent. When A7 moved M1 to four, the control would
silently have moved to rank 5 — defeating the stated reason for the placement,
that it be tested if only part of the list is selected. A registered test
caught it. The general form: **a value that is correct for an incidental
reason is indistinguishable from one that is correct for the right reason,
until a neighbouring assumption moves.**

**Residual risk, stated.** All three measurements are on the
receptor-stabilised conformation; F-1 shows the apo state has no coordinates
at positions 5–6 at all. A 0.96 Å displacement is perhaps three to four times
coordinate error, across different crystals. And the TCR binds *both*
complexes, so "how it binds" is better evidenced than "how it discriminates".

---

## D-3 · Where the wild-type decoy comes from

**Question.** D1 must be HLA-A\*11:01 + β2m + `VVVGAGGVGK`. Three sources
exist.

**Candidate set (3).** (a) Mutate T+ in silico, Asp6→Gly, and repack; (b) 7OW5,
wild-type pMHC with TCR, TCR stripped; (c) 7OW3, wild-type 10-mer with no TCR.

**Coarse filter.** (a) eliminated by `SETUP.md` §2.2: an in-silico mutation
biases the comparison toward our own repacking rather than toward
crystallographic reality. The margin would partly measure the repacking
algorithm.

**Specialised narrowing.** (c) is superficially the tidiest — it is already
TCR-free, so no stripping is needed. It was rejected on a confound. T+ derives
from a receptor-bound structure; a D1 drawn from an apo structure would differ
in **conformational state as well as in sequence**, and `M_mut` would partly
measure receptor-induced ordering rather than the substitution. Both arms must
be prepared identically.

The HLA platform of 7OW5 superposes onto 7OW6 at **0.276 Å over 179 CA**,
confirming the scaffolds are effectively identical and that the peptide
difference is the signal.

**Validation.** A test asserts D1's backbone differs from T+ across the whole
groove rather than only near position 6 — the signature of independently
solved coordinates, which an in-silico mutant would fail.

---

## D-4 · Thresholds as derivation rules, not values

**Question.** How should a threshold that must be calibrated from data be
registered before that data exists?

**Candidate set (3).** (a) Import a published cutoff; (b) register `[FILL]` and
decide later; (c) register a parameter-free derivation rule.

**Coarse filter — provenance of the published number.** The frequently quoted
ipSAE cutoff of **0.61** comes from a meta-analysis of 3,766 binders [R2] in
which the best metric was **AF3 ipSAE_min**, reported as *average precision*
rather than AUROC, with the authors noting possible bias from designs
pre-selected by AF2 ipAE. It is the right number for a different model, a
different metric and a different selection process. Option (a) eliminated; its
appearance in v0.2 is recorded as the project's canonical specification error.

**Specialised narrowing.** Option (b) fails on its own terms:
`PREREGISTRATION.md` §3 argues that registering a threshold as `[FILL]` means
choosing it after seeing the data, "which is exactly where a pre-registration
most needs to bind". Option (c) selected. G2 is "the confidence value
maximising F1 on the Stage −1 panel"; G3 is "the 10th percentile of the
peptide-contact fraction achieved by the positive panel"; G5 is the 90th
percentile of the panel's largest apolar patch. The rule is fixed now; the
number it produces is whatever it produces.

**The chaperone.** G2 has **no configuration field at all**, because its
operating point is a result rather than a setting. Writing `g2_confidence:
0.61` into a config file therefore fails as an unknown key. The typo guard
required by `build_rules.pdf` §2.5 makes re-importing the v0.2 error
structurally impossible, which is stronger than documenting it.

**Iterations: 2.** v0.2 imported; v0.3 removed the import; v0.4 replaced it
with rules. Amendment A5 then found §2 still carried four free `[N]`
placeholders in the rule that gates the entire neural arm, and made it
parameter-free too.

---

## D-5 · The primary estimator, and a degeneracy still unresolved

**Question.** How to estimate whether specificity margins separate
discriminators from non-discriminators, given data clustered by target with
few observations each?

**Candidate set (3).** (a) Per-target bootstrap; (b) a single pooled logistic
regression ignoring clustering; (c) a hierarchical partial-pooling model.

**Coarse filter — published instability.** [R14] reports that **4 of 14**
per-target AUROC intervals include chance, EGFR being 0.669 with CI
0.466–0.857. Option (a) therefore produces per-target estimates too unstable
to aggregate. Option (b) discards the clustering entirely and overstates
precision.

**Specialised narrowing.** Option (c) selected: `binds ~ margin + (1 + margin
| target)`, with partial pooling shrinking unstable per-target estimates
toward the population mean.

**Then the arithmetic was checked, and the chosen method did not survive
contact with the registered floor.** `PREREGISTRATION.md` §5b admits as few as
**4 targets**. A random intercept *and* slope requires estimating a 2×2
covariance — two variances and a correlation — from four clusters. It will
commonly return a singular fit or fail to converge, and a singular fit
reported as the primary analysis is worse than a simpler model honestly
chosen.

**Resolution (amendment A3): a registered ladder with a switch rule**, so the
descent is fixed in advance rather than at the keyboard once the fit
misbehaves:

| Rung | Model | Descend when |
|---|---|---|
| 1 | `binds ~ margin + (1 + margin \| target)` | — |
| 2 | `binds ~ margin + (1 \| target)` | rung 1 fails to converge, is singular, or puts a random-effect correlation at ±1 |
| 3 | `binds ~ margin`, target-clustered robust SE | rung 2 fails to converge or its intercept variance sits at the zero boundary |

The rung used is reported in every output, and descending is itself a result.

**The degeneracy, and how it was resolved.** The specification defines
`pooled SD` **twice** and the definitions are not equivalent. `PROTOCOL.md`
§7.1 and `DESIGN.md` §4 define it per design, across that design's seeds.
`PROTOCOL.md` §10 and `PREREGISTRATION.md` §5 describe a campaign-level noise
floor measured once from five identical Day-1 runs. The same symbol sets
**G4's denominator** and **the ranking tie tolerance**, and the two readings
give different gate verdicts and different rankings.

For two days this was carried as a genuine degenerate state — two conformations
the specification supports equally well — and the implementation took the
tolerance as an explicit argument so that no answer was imposed by taste. That
is not a resting place: a gate with an unsettled denominator cannot be run, and
settling it at the keyboard once the first scores were on screen is precisely
the researcher freedom the pre-registration exists to remove. **Amendment A9
closes it, and neither reading won.**

The decisive observation is that the two readings fail in *different*
directions, so the choice is not between a right one and a wrong one.

| Reading | How it is estimated | How it fails |
|---|---|---|
| Within-design pooled seed SD | 4 degrees of freedom per arm, from this design's seeds | Volatile, and it sits in the **denominator** of a ratio test. Across a few hundred designs, the ones whose seeds happened to agree get a small denominator and pass on luck |
| Campaign noise floor | 5 identical repeat runs, one input, one well-estimated number | Blind to design-specific noise. A conformationally loose design really is noisier than a rigid one, and this floor cannot see it |

The first failure mode is not hypothetical and not new. It is the reason
moderated variance estimators exist in differential-expression testing: a
per-feature variance on a handful of replicates, used as the denominator of a
t-like statistic across thousands of features, systematically promotes the
features whose variance was *underestimated* [R28]. The analogue here is
exact — the design is the feature, the seed is the replicate, G4 is the
statistic — and the consequence is that the designs most likely to clear G4
would be the ones the model happened to be quiet about, not the ones that
discriminate.

**The resolution: G4 divides by `max(within-design pooled SD, campaign floor)`.**

Three properties recommend it over either reading alone, and over the
alternatives considered:

1. **It is weaker than neither reading.** A design that fails under either
   definition still fails. So the resolution cannot have been chosen to let
   anything through, which is the only question that matters for a rule
   settled this late.
2. **It is parameter-free.** A shrinkage estimator — the statistically
   fashionable answer, and the better one with hundreds of designs in hand —
   needs a shrinkage weight, and a weight registered after the degeneracy was
   noticed is a new free parameter under a registered gate. A hard floor is
   the non-parametric limit of the same idea.
3. **Its errors run the right way.** The floor converts some false accepts
   into false rejects. A false reject costs one design out of several hundred;
   a false accept costs one of twenty submitted slots and, downstream, a
   wet-lab measurement. `PROTOCOL.md` §3.5 makes that asymmetry the whole
   point of the project.

**The tie tolerance takes the campaign floor alone**, and here one reading is
simply wrong rather than merely weaker. The tolerance compares *two different
designs*. A per-design SD makes that comparison **asymmetric**: design A can
sit inside B's tolerance while B sits outside A's, so whether two designs tie
depends on which one is read first, and the grouping depends on input order. A
pre-registered rank that is not reproducible is not registered. One campaign
number keeps the tolerance a property of the measurement rather than of
whichever designs happen to be in the input.

**Where the resolution is enforced rather than described.**
`counterscreen.core.noise.NoiseFloor` requires all four of metric, SD, repeat
count and a provenance source — no defaults, so a campaign cannot gate on a
floor nobody measured; it refuses a floor below the registered five repeats and
refuses an SD of zero, since a stochastic co-folding model with no spread
across repeats means the measurement failed, not that the model is exact. The
floor is a **required** argument of `Margin.exceeds_noise`, so the weaker
reading cannot be selected by leaving an argument out, and the metric is
checked, so an ipSAE margin cannot be judged against a pLDDT floor.
`rank_arm` and `tie_groups` take the floor itself and derive the tolerance from
it, so there is no float in the signature for a design's own SD to be passed as.
`tie_tolerance()` takes no argument at all, which is what keeps the 0.5 out of
configuration. `tests/unit/test_noise.py` holds the two designs this is all
for: one whose five seeds agree to six decimal places and passes the
per-design reading on a near-zero denominator, and one genuinely noisy design
that the campaign floor alone would have waved through.

---

## D-6 · Chaperones: what prevents traps rather than detecting them

**Question.** Given that most errors in this build were *not* caught by tests,
what class of guard actually works?

**The evidence.** `AGENT_ERRORS.md` classifies seven errors by detection route.
**Only 3 of 7 were caught by anything automatic.** Two were caught only by a
person reading carefully; three by the assistant re-reading its own output,
which is the weakest route because it fires only when the agent happens to
look — and in one case fired *after* the output had already reached the user.

**What that implies.** Adding tests after the fact detects errors. Making
errors inexpressible prevents them. Six guards in this build are of the
second kind:

| Guard | Error class made impossible |
|---|---|
| `REU` and `KcalPerMol` as distinct types with **no conversion** | Quoting a Rosetta score as an affinity — the v0.2 "REU-equivalent" error |
| G2 has **no config field** | Re-importing a literature threshold (D-4) |
| `CounterScreen` holds **one design** | Pooling SD across designs (D-1) |
| `fold()` refuses a design not stamped G0-passed | Spending a GPU-hour on an invalid structure |
| `NoiseFloor` is a **required** argument of `exceeds_noise`, and `rank_arm` takes no float | Judging a margin against the weaker of two readings of `pooled SD` by omission (D-5, amendment A9) |
| Registered constants are keys, with **no exclusion** for a stated confidence level | Prose stating a confidence level the interval was not computed at (`FINDINGS.md` F-4) |

Each converts a documented rule into one the code cannot break. That is the
distinction `PROTOCOL.md` §12.3b asks for between caught-by-automation and
caught-by-review, applied forward rather than backward.

**The failure mode of a guard that works — found late, and worth the most.**
The six guards above make an error class inexpressible, and the numeric claim
checker of `DESIGN.md` §9b does the same for values typed into prose. It
works. What it does not cover is everything a document asserts *about itself*:
the order of its rows, a count of them, an identifier, a table's coverage of
its own file. A complete census of those found **4 of 5 wrong**, three days
after the values in the same documents had been machine-resolved
(`FINDINGS.md` F-10).

The guard did not fail. Its success defined a class of fact as handled, and
the facts just outside that class inherited the confidence without inheriting
the guard. The question that found them is not *does this check pass* but
**what does a passing check not cover**, which belongs in the method at the
same place as asking what a positive control would fail to detect. Three
documents now have their self-descriptions asserted rather than typed:
`tests/contract/test_funnel_documents.py`, `test_requirements_document.py`
and `test_findings_document.py`.

**A caveat against over-reading the type guard.** It did not work on the first
attempt. mypy rejected `REU + KcalPerMol` statically while the runtime method
duck-typed the mixture and added the numbers silently. The guard became real
only when a test exercised it. **A constraint that holds only in the type
checker is not a constraint on the running program** — recorded as E-3.

---

## D-7 · The win criterion depends on the number of pairs

**Question.** What improvement in AUROC should count as a real win for the specificity margin over the raw confidence score, given that the number of labelled pairs is not yet known?

**Candidate set.** A single fixed threshold of 0.10. A single fixed threshold of 0.15. No threshold, with the interval reported alone. A threshold that depends on the number of pairs.

**Coarse filter.** A simulation with two correlated scores, a baseline AUROC of 0.65, a correlation of 0.5 between the scores, balanced classes and 300 repeats. At 40 pairs, an improvement of 0.10 is detected with its confidence interval excluding zero in about 21% of repeats, and 0.15 in about 43%. At 160 pairs the figures are about 65% and 96%. A fixed threshold at the registered floor of 40 pairs would therefore almost always return "no win", whether or not the improvement exists.

**Specialised narrowing.** A threshold that depends on the number of pairs: no win or loss below 80 pairs, 0.15 from 80 to 159, 0.10 from 160. The tiers follow the simulated detection rates.

**Iterations.** The first draft used 0.10 at every size. The simulation showed it could not be met at the floor, so it was replaced.

**Validation.** The simulation assumptions are not measured. The power analysis registered in `PREREGISTRATION.md` §7 is repeated on real data before scoring, and any change is an amendment made before scoring. The rule is registered in amendment A14 §2.7.

---

## D-8 · How to get pTMEnergy out of Boltz

**Question.** Boltz 2.2.1 does not write pTMEnergy, and it does not write the raw PAE logits that pTMEnergy is built from. How is RH3 (amendment A14) to be run?

**Candidate set.** Drop RH3, as A14 allows when the inputs are unavailable. Edit Boltz's installed source to save the logits. Wrap two Boltz methods from outside, without editing Boltz, and save the logits beside the normal outputs.

**Coarse filter.** Boltz computes `pae_logits` in its confidence module and discards them before writing (cell 4 output, 3 Dec). Editing installed source makes the run depend on a modified copy of someone else's package and is hard to review. Dropping RH3 gives up a hypothesis that needed only extra output.

**Specialised narrowing.** The wrapper in `scripts/kaggle/cell5_ptmenergy.py` wraps `Boltz2.forward` and `BoltzWriter.write_on_batch_end`, then runs Boltz's own command line. It saves one extra file per model and changes no score Boltz writes. It refuses to run on any Boltz version other than 2.2.1. pTMEnergy is computed from the saved logits by `counterscreen.score.ptm_energy`, which follows Nori et al. 2025, Eq. 8.

**Iterations.** None yet.

**Validation.** Cell 5 checks three things on every run before a value is recorded: the logits have shape (residues, residues, 64) with the chains in order; their expected error equals the PAE file Boltz wrote; and an ipTM recomputed from them is within 0.02 of the ipTM Boltz wrote. If any fails, no pTMEnergy is recorded. pTMEnergy depends on the scale of the logits, so it is only compared within one model, as a margin.

---

## What this file deliberately does not claim

Every decision above is a **method-selection** decision, supported by
published failure rates, competition rules, or measurements on deposited
structures. None is supported by results from this pipeline, because the
pipeline has produced none: no design has been generated, no model has been
run, Stage −1 has not executed.

The structural measurements (F-5, F-6, F-7) are observations on crystal
structures solved by others, reproduced here with stated methods and caveats.
They constrain which mechanism is worth spending designs on. They do **not**
show that any binder will work, and `PROTOCOL.md` §20 governs every statement
made from them: a computational screen licenses no claim about binding.
