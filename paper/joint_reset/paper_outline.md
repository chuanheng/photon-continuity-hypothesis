# How much history can survive an optical reset? Bounds from paired calibration records

Working outline for a technical note · 16 December 2026 · No experimental data or priority claim

[Figure set and reproducibility record](README.md) · [Sources](literature_review.md) · [Comparison plan](novelty_matrix.md) · [Worked example](research_questions.md)

[M3.3 derivation and calibration audit](m33_zh.md)

## Abstract draft

Optical reset tests can mistake correlations between state preparation and analyzer drift for residual information about a past input. We study a lossless two-mode readout with a shared polar angle and bounded azimuthal phase. We apply the expectation bound of [Weber et al. (2022)](https://doi.org/10.1103/PhysRevResearch.4.033217) to auxiliary qubits and show attainability under specified optical moment constraints. A uniform bound over the continuous phase interval is attained by a mixture of its endpoints. In a specified synthetic example, allowing these correlations raises the worst-case probability difference from 0.004116 to 0.004905. Two preparations with identical sign-conditioned calibration states and identical phase histograms give different readout contrasts. A further history-dependent polar shift of 0.08 degrees on either side of a common reference permits a contrast above 0.005. In a separate stress test with relaxed population constraints, unknown resampling of phase labels permits identical logged calibration states at true contrasts of 0.004689 and 0.005104. The ambiguity persists with unlimited repetitions of the same calibration. This motivates independent validation of phase labels. It supplies no experimental evidence of photon identity.

## 1. Motivation and scope

Describe the sequence of writing, absorption, reset, fresh probe and readout. Explain why an ordinary material excitation can carry information. Separate three questions: detection of history dependence, exclusion of a specified class of memories, and identification of a carrier. Use A1–A4. Introduce photon continuity as motivation only.

## 2. What the calibration observes

Define histories, the set of allowed interventions and the event probability per initiated trial. Specify how the laboratory records no clicks, multiple clicks, missing records and failures. Distinguish the calibration distribution from the target distribution. Draw the causal path from the past setting to a common environment and from this environment to both preparation and readout. Require a separate argument for any conditional independence. Discuss B1–B4.

**Figures 1–2.** The proposed routing sequence and the parity counterexample specify what the audit observes.

## 3. A sharp bound for a fluctuating phase magnitude

Use the [proof and scope conditions](m31_zh.md) and [internal review](referee_m31_zh.md). Start with one shared polar angle. Give the auxiliary-state reduction to Theorem 1, Eq. (9), the independent support argument and the matching endpoint mixture. Show why the aggregate signed calibration records fail to identify correlations with phase magnitude. Separate the sufficient tolerance of 0.0179 degrees under variable phase magnitude from the larger tolerance under a shared magnitude. Both illustrations set other errors to zero.

**Figures 3–5.** The coherent leakage curve motivates the sharp bounds. The phase envelopes and the matched calibration example distinguish the assumptions about angle variation.

## 4. Bounding a specified event from independent records

Present the monitor misclassification and transport assumptions separately from sampling uncertainty. Compare the reduction to a classical register and the compatible quantum state formulation with C1–C3. Derive any extensions for phase fluctuations and hidden modes before making device claims. State when a common causal process must replace separate state optimizations.

**Table 1 planned.** Compare marginal records, paired records, and paired records with validated transfer at equal trial costs. For each row, list the observed variables, unobservable assumptions, attainable lower bound on the worst case and certified upper bound.

## 5. Computational checks and prospective experiment

Compare the analytical bound with the independent cone programs on 2, 5 and 17 phase points. Report the binary linear programs in an appendix. Report the matched-count simulations and the exact ambiguity interval from M3.3 separately. Distinguish an error model with a known resampling probability from one with only an upper bound on mismatches. Match data access when comparing algorithms. Freeze the independent controls, wrong-pair injections, phase scans and blocked validation procedure before unblinding. Use an independent error allocation for the main test. Do not report a power calculation for an unspecified instrument.

**Figure 6.** Signed solver residuals for three grids compare the continuous result with cone programs. All grids contain the two support points of the witness.

## 6. Interpretation and publication decision

A violation challenges the calibrated ordinary model together with its transfer assumptions. A null result constrains only a prespecified candidate predicting a minimum signal. Explain why photon identity remains unresolved. Keep the technical-note scope. The current benchmark provides no evidence for algorithmic superiority. An external test should establish what event-level truth the instrument can actually record.

## Appendices to complete

- Operational definitions, measurement disturbance, calibration transfer and simultaneous coverage.
- Matching ordinary countermodels, convergence diagnostics, solver inputs and independent reproduction.
- Device-specific registration, data dictionary and external review record when available.
