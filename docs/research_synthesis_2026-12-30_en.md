# Photon Continuity Hypothesis: Research Synthesis and Next-Stage Roadmap

**Date:** 30 December 2026
**Basis:** Public contents of the repository `chuanheng/photon-continuity-hypothesis` up to commit `c081800` (29 December 2026, milestone M42, v16.48–v16.57), including `research_state.json`, `docs/research_handover.md`, `docs/research_roadmap.md`, and the M41/M42 batch reports.
**Note:** This is an independent status assessment, not peer review. The underlying project has not been peer reviewed, and its core hypothesis has no experimental support.

---

## Summary and overall assessment

Since the repository was created on 11 November 2026, the project has iterated over roughly seven weeks to v16.57 across 42 milestone batches, accumulating more than 3,300 files. Its focus has systematically shifted from the original idea — photon survival and gradual energy loss in matter — to **identifiability and experimental-audit methodology**: whether a hypothetical "permanent photon identity" signal could be distinguished from ordinary mechanisms once environmental memory, detector noise, correlated drift, calibration uncertainty and postselection are allowed.

The overall assessment has two layers:

1. **Methodology: substantial progress.** The project has built strict evidence grading, ordinary-mechanism counterexample construction, finite-sample bounds, calibration-transfer analysis and reproducible checkpoints. These results have independent value for auditing and designing quantum-optics experiments.
2. **The hypothesis itself: no positive evidence, and strong versions are materially constrained.** The repository's own state file marks the hypothesis `unverified`, its empirical status as non-empirical until a new coupling is supplied, and recommends pausing identity claims and continuing methods work only. Every batch so far reaches the same conclusion: ordinary mechanisms reproduce the candidate signals exactly, and no identity-specific nonzero prediction has been derived.

The central question at this stage is therefore not how many more analysis rounds to run, but **whether the hypothesis still has a testable path, and what deadline and criteria should govern that decision**.

---

## 1. What the hypothesis actually claims

The original hypothesis list (`docs/hypotheses_zh.md`, H1–H7) and the "Direction A" postulates (`docs/direction_a_postulates_zh.md`, A1–A3) compress into three logically independent commitments:

| Layer | Claim | Key difficulty |
|---|---|---|
| A1 Persistence | Every incident photon retains a nonzero-energy successor state after any interaction with matter | Must handle complete-absorption channels (photoelectric absorption, pair production, etc.), not only scattering channels |
| A2 Gradual energy loss | Energy decreases stepwise over finitely many interactions but stays positive; forward propagation at c | Fixed-loss mechanisms exhaust in finitely many steps; needs microscopic dynamics, not positivity of a sequence |
| A3 Identity continuity | The successor state is *the same* photon, not merely another outgoing photon | In fundamental tension with the indistinguishability of identical photons in quantum field theory; if identity affects no observable, it is an untestable ontological label |

H5–H6 (a background of low-energy photons and its spectrum) still have no independent evidence. H7 (how phase, polarization and information are retained) was undefined; M42 gave its strong version a falsifiable form (below).

The project has been unusually disciplined in its framing: it states explicitly that Beer–Lambert attenuation does not prove single-photon gradual energy loss, that the cosmic microwave background is not evidence for the hypothesis, and that the toy-model parameters λ and α are unmeasured. These boundary statements underpin the credibility of everything that follows.

---

## 2. Three stages of progress

### Stage 1: Formulation and toy models (around v0.1–v0.9)

- Distinguished exponential attenuation from Poisson gradual-loss as different observables; an exponential shape is not evidence of survival.
- Built comparison frameworks: NIST-coefficient standard baseline, photoelectric-absorption energy bookkeeping, forward-target kinematics.
- Direction A named the three hardest open problems: identity definition, dynamical closure, falsifiability. All subsequent work essentially attacks these three.

### Stage 2: Identifiability batches (v1 to roughly v13)

At a cadence of ten independent problems per batch, the project systematically asked whether candidate signals could be reproduced by ordinary mechanisms: absorption–re-emission identity, Hong–Ou–Mandel interference, dephasing, process tomography, gauge redundancy, superselection rules, detector calibration, finite-sample power. The state file records many scoped counterexamples, excluding over-strong claims of the form "this observation requires permanent identity". The output of this stage is **a progressively tightening map of indistinguishability**, not evidence for the hypothesis.

### Stage 3: Joint reset and experimental audit (M10–M42, v13.28–v16.57)

Work focused on one operational scenario — whether light read back after material storage/reset carries "historical identity" information — and hardened the audit chain layer by layer:

- **M24** Recomputed public three-path raw data; permanent identity alone implies no nonzero minimum effect.
- **M25–M30** Four-arm interventions, imperfect reset, common failures, real-vs-sham readout differences, crossover probes: ordinary two-channel and crosstalk models reproduce target means exactly.
- **M31–M37** Monitor blind modes, randomized routing with history-dependent leakage, two-copy swap measurements, mixed-state bounds, ZZ readout certification: sample-cost estimates (optimized from ~293× to an ideal budget of ~7.23×), all synthetic, with no measured certificates.
- **M38–M40** Blind phase interventions, five-outcome audit (separating no-click, vacuum and missing logs), randomized port-permutation calibration: synthetic-calibration TV retention lower bound ≈ 0.625, tolerating 37% recorded no-clicks. Closest to real hardware, still without a measured device certificate.
- **M41** Back to conservation laws: for a fixed-mass, initially stationary isolated target, no positive energy remains for a forward residual photon at the exact two-body absorption line; even blue-detuned, with a single strictly forward transverse residual photon and no other angular-momentum channel, target Δm = ±1 remains forbidden. The hardest theoretical constraint on A1/A2 so far (for the restricted final state).
- **M42** Strengthened H7 into "a third system can independently read out a polarization record": if prediction accuracy is at least 95%, the quantum CHSH bound for the same event population is 2.18174. Central values from published storage data give a conditional bound of 88.21%, but errors and coincidence selection do not support formal exclusion. An ordinary environment reproduces the example exactly.

---

## 3. Which versions are excluded or constrained, and which remain open

Combining the M42 branch table with the state file:

| Branch | Current status |
|---|---|
| Pure identity label (changes no measurable probabilities) | Operationally equivalent to no label; untestable, should be downgraded to an ontological stance rather than a physical claim |
| Forward residual photon from an isolated target (restricted final state) | In theoretical conflict with four-momentum and axial angular-momentum conservation (M41); this strong version is essentially excluded |
| Minimum residual-energy version (independently sourced f₀ > 0) | Open: no theoretical source for f₀ yet, and no exclusive data |
| Readable polarization-record version (p ≥ p₀) | Refutable by design (M42 CHSH criterion); published data insufficient to formally reject the 95% example |
| Same-carrier return (the read-back photon is the original carrier) | Open: the three-party bound does not apply; lacks a readable identity operator or propagation constraint, and must answer how a carrier receding at light speed relates causally to local read-back |

**One core question remains open:** can an identity-specific coupling of nonzero strength be derived from independent dynamics (rather than post-hoc fitting), shown to satisfy bosonic exchange symmetry, gauge invariance, Lorentz covariance, locality/microcausality, energy–momentum conservation and no-signalling, with a joint-probability set at strictly positive operational distance from the complete ordinary family (ordinary optical field + matter + auxiliary degrees of freedom)? The four restart conditions in the state file revolve around exactly this.

---

## 4. Methodological assets (valid even if the hypothesis fails)

1. **Evidence-grading discipline:** every claim labelled as mathematical identity/conditional theorem, synthetic simulation, theoretical prediction or real experiment, with its operation set and parameter range; completion status recorded separately from scientific verdict.
2. **Ordinary mechanisms first:** strongest ordinary counterexamples (environmental memory, drift, crosstalk, postselection, label leakage) are actively constructed; when exact refitting cannot be excluded, the result is marked undecided or structurally equivalent.
3. **Reproducibility engineering:** per-batch reports, models, notebooks executed from scratch, tests and verification JSON; the state file records base SHAs and the first unfinished version, supporting resumability.
4. **Transferable audit tools:** five-outcome calibration, port permutation, blind phase intervention and finite-sample budgeting are directly relevant to systematic-error audits of real quantum-storage / single-photon experiments.

The value of these assets is currently diluted by repository scale: navigation across 3,300+ files and 2,100+ Markdown documents is costly for external readers, and the root README long lagged the actual progress (updated 30 December 2026).

---

## 5. Main risks

1. **Diminishing returns:** the last dozen-plus batches repeatedly harden different facets of one conclusion (indistinguishability). Version numbers grow faster than the scientific question shrinks.
2. **Synthetic closed loop:** all quantitative conclusions come from synthetic data and recomputation of published summary values; no real optical experiment, no independent calibration, no external peer review. Internal adversarial review, however strict, stays within one cognitive frame.
3. **Hypothesis elasticity:** whenever a strong version is constrained, retreat to a weaker one (pure label, same-carrier return) is available. Without a pre-declared "retreat this far counts as abandoning the hypothesis" rule, the project slides toward unfalsifiability.
4. **Opportunity cost:** the methodological results could stand alone or serve real experimental audits, but bound to the hypothesis narrative they have low external visibility.

---

## 6. Roadmap

### Phase 0: Freeze and synthesize (1–2 weeks, highest priority)

- Pause new batches; distill M1–M42 into a 10–15 page synthesis: claims, excluded strong versions, the indistinguishability map, the open core, restart conditions. (This document is the first step.)
- Keep the README aligned with reality and provide a "30-minute path" index for external readers.
- Acceptance: a quantum-optics reader can state within half an hour what is excluded, what is open, and what the next criterion is.

### Phase 1: The life-or-death question (hard deadline: 6 weeks or two batches)

Attack one question only: **derive a nonzero identity coupling from independent dynamics, or prove it impossible.**

- The roadmap's v16.58 direction (distinguishability of a pure identity label vs an exchangeable ordinary auxiliary field) is exactly this; its verdict criterion must be explicit: an independently sourced parameter lower bound f₀/p₀, or an equivalence proof.
- Pre-declare the retreat rule: if no coupling is derived by the deadline, A3 is formally downgraded to an operationally equivalent ontological label, A1/A2 remain open questions constrained by conservation laws, and the project moves to Phase 4.
- Acceptance: a theorem or construction checkable by outsiders, not another batch of synthetic numerics.

### Phase 2: External criticism (start in parallel with Phase 1)

- Post the synthesis to a preprint server or quantum-optics community, and invite 2–3 researchers in quantum storage / single-photon experiments to attack it; record criticisms and responses publicly in the repository.
- Acceptance: at least one round of substantive external technical criticism, answered point by point. Without external eyes, all internal "verification passed" claims should be discounted.

### Phase 3: Experimental branch (only if Phase 1 yields a nonzero prediction)

- Starting from M40's five-outcome calibration and M42's CHSH criterion, cost a real platform: sample sizes (note M38's ~58.6 million slots), calibration-certificate sources, drift control, preregistration.
- Answer "who can do it, at what cost, and which branch would it exclude" before investing.
- Any experimental claim must correspond to real data and independent calibration; synthetic budgets must not be presented as feasibility proofs.

### Phase 4: Pivot or close (default if Phase 1 fails)

- Publish the methodological assets standalone: an identifiability and calibration-audit framework for quantum-optics experiments, centred on M28–M40, with the hypothesis as motivation only.
- Move the repository to maintenance mode: keep the state file and restart conditions, stop batch iteration; resume only if a new coupling or external experimental data meets the restart conditions.

### Decision gates

| Point | Question | Pass | Fail |
|---|---|---|---|
| End of Phase 0 | Does the synthesis state exclusions / open items / criteria clearly? | Enter Phase 1 | Keep compressing; no new batches |
| Phase 1 deadline | Independently sourced nonzero coupling lower bound derived? | Phase 3 costing | Downgrade A3; move to Phase 4 |
| Phase 2 | Substantive external criticism obtained? | Revise criteria per criticism | Discount confidence in all internal conclusions |
| Phase 3 | Experimental cost and exclusivity established? | Preregister; seek a partner lab | Stay theoretical/methodological |

---

## Conclusion

This project has studied *why permanent photon identity is hard to test* with unusual thoroughness, and accumulated real methodological assets along the way. Its next increment of value lies not in proving untestability further, but in **giving the hypothesis a decidable life-or-death question, a deadline, and a pre-declared retreat rule** — whether the outcome is a new coupling, a formal downgrade, or a pivot to experimental-audit methodology, any of these is closer to resolving the scientific question than open-ended batch iteration.
