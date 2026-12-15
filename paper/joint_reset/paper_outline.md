# How much history can survive an optical reset? Bounds from paired calibration records

Working outline for a methods paper · 15 December 2026 · No experimental data or priority claim

[Sources](literature_review.md) · [Comparison plan](novelty_matrix.md) · [Worked example](research_questions.md)

## Abstract draft

An optical readout after absorption and reset may depend on the input history through correlations between residual material states and measurement settings. We ask what an independent calibration can certify about a specified binary event. In a two-mode model, both histories yield identical marginal distributions of the state and the analyzer setting. The maximum event contrast is the sine of the analyzer misalignment angle times the allowed difference in mismatch probabilities. A linear program reproduces this bound in 32 deterministic checks. We identify the independent monitoring and transfer assumptions needed to use such a constraint in a test. The calculation concerns a restricted ordinary mechanism. It provides no experimental evidence for persistent photon identity.

## 1. Motivation and scope

Describe the sequence of writing, absorption, reset, fresh probe and readout. Explain why an ordinary material excitation can carry information. Separate three questions: detection of history dependence, exclusion of a specified class of memories, and identification of a carrier. Use A1–A4. Introduce photon continuity as motivation only.

## 2. What the calibration observes

Define histories, the set of allowed interventions and the event probability per initiated trial. Specify how the laboratory records no clicks, multiple clicks, missing records and failures. Distinguish the calibration distribution from the target distribution. Draw the causal path from the past setting to a common environment and from this environment to both preparation and readout. Require a separate argument for any conditional independence. Discuss B1–B4.

## 3. Same marginals, different optical contrasts

Present the two-mode model and proof in the [worked example](research_questions.md). Give the extremal coupling explicitly. Contrast equal marginal drift, equal joint distributions, and setting-dependent drift amplitude. Discuss correlated state preparation and measurement errors in D1–D4.

**Figure 1 planned.** Show two joint probability tables with identical row and column sums and opposite pairings. Place the corresponding event probabilities beside each table. Label the example as synthetic.

## 4. Bounding a specified event from independent records

Present the monitor misclassification and transport assumptions separately from sampling uncertainty. Compare the reduction to a classical register and the compatible quantum state formulation with C1–C3. Derive any extensions for phase fluctuations and hidden modes before making device claims. State when a common causal process must replace separate state optimizations.

**Table 1 planned.** Compare marginal records, paired records, and paired records with validated transfer at equal trial costs. For each row, list the observed variables, unobservable assumptions, attainable lower bound on the worst case and certified upper bound.

## 5. Computational checks and prospective experiment

Report the deterministic linear programs separately from future stochastic coverage tests. Match data access when comparing algorithms. Freeze the independent controls, wrong-pair injections, phase scans and blocked validation procedure before unblinding. Use an independent error allocation for the main test. Do not report a power calculation for an unspecified instrument.

**Figure 2 planned.** Plot the analytic contrast envelope against angular misalignment and overlay the optimization results. Use a separate panel for correlated amplitude variation where the fixed-angle formula fails.

## 6. Interpretation and publication decision

A violation challenges the calibrated ordinary model together with its transfer assumptions. A null result constrains only a prespecified candidate predicting a minimum signal. Explain why photon identity remains unresolved. If a standard compatible-state optimization reproduces all results with identical resources, frame the work as an application note unless a separate experimental or theoretical advance survives review.

## Appendices to complete

- Operational definitions, measurement disturbance, calibration transfer and simultaneous coverage.
- Matching ordinary countermodels, convergence diagnostics, solver inputs and independent reproduction.
- Device-specific registration, data dictionary and external review record when available.
