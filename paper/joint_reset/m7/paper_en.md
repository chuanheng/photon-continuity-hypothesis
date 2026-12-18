# Can a source tag survive optical storage?

## A test with time bins and an entangling gate

**Summary.** A perfectly readable spectator tag makes the two output assignments of a retrieved photon and a second photon distinguishable. With a separable reference, the polarization fidelity to a Bell state can then reach at most 0.50. Reported central values in an experiment with an atomic memory range from 0.796 to 0.838. A weaker promise of 80% response and 90% conditional accuracy allows up to 0.84. We derive a reference-dependent bound, identify what information would distinguish the two claims, and give examples of temporal and detection selection. The analysis uses published summaries. We have no event-level certification of the experimental assumptions.

## 1　Which claim is at risk?

Consider a known key linking each source to a tag transported as an independent internal degree of freedom. A fair secret switch exchanges the two inputs or leaves them alone. A reader of the tags, with no switch flag, answers with probability at least $q$ and is correct given an answer with probability at least $p\ge1/2$. Write $\tau$ for the tag state and $S_L$ for its exchange. Then

$$
|z|=|\mathrm{Tr}(\tau S_L)|\le c=1-q+2q\sqrt{p(1-p)} .
$$

Purify the input and insert the reader effects into the overlap of the two purifications. The absolute value is bounded by the sum of geometric means of paired outcome probabilities. Abstentions contribute at most $1-q$. The two guesses together contribute at most $2q\sqrt{p(1-p)}$ by Cauchy–Schwarz, consistent with fixed-inconclusive discrimination [1]. As shown in M6, a uniform positive advantage and minimum response rate over every common transcript prefix under each true assignment, indefinitely on the same pair, force $z=0$.

We require the bound in each relevant stratum and a tag that the downstream optics neither read nor erase. This is narrower than a promise concerning all accessible modes together. The claim does not follow from persistence alone. A silent identifier, an external lab record and a tag readable only on discarded trials are outside its scope.

<!-- page -->

## 2　Opposite contrasts in a stored wave packet

Su et al. [2] used a phase step on a retrieved photon with orthogonal polarization as a distinguishable reference. Their description of Fig. 3(b,d) gives approximately 30% of reference coincidences in the same temporal half and 170% in opposite halves. Bins are 32 ns wide and detections within 25 ns of the step on either side were omitted. We treat the two descriptions as representative ratios on a common scale. We have no precise integrated counts for this comparison.

For route amplitudes $a,b$ in each class, the sum of the two intensities bounds $2|ab|$. With a distinguishable reference and all remaining transmission, background and normalization effects bounded through positive effective gains $g_i$, the ratios obey $r_i=g_i(1+x_i)$, $|x_i|\le c$. Set $R=r_{\mathrm{diff}}/r_{\mathrm{same}}$ and bound $g_{\mathrm{diff}}/g_{\mathrm{same}}\le\Gamma$. For $c<1$,

$$
R\le\Gamma(1+c)/(1-c),\qquad
c\ge\max(0,(R-\Gamma)/(R+\Gamma)).
$$

A common gain cancels. With $R=17/3$ and $\Gamma=1$, the data description requires $c\ge0.70$. A perfect spectator tag requires a relative gain of 5.667. At $c=0.68$, only 1.07937 is required. Same and opposite gains 0.93750 and 1.01190 with opposite contrasts of magnitude 0.68 suffice. Changing the two approximate ratios to 0.32 and 1.68 brings the required gain ratio down to one. This is a sensitivity exercise with no assigned probabilities.

**Why a spectator matters.** The time-bin inputs $(|E\rangle+|L\rangle)/\sqrt{2}$ and $(|E\rangle-|L\rangle)/\sqrt{2}$ are orthogonal. Their source order can be read perfectly. Give their remaining ordinary modes squared overlap 0.70. Subtracting and squaring the two routing amplitudes yields exactly 0.30 and 1.70 with an integrated ratio of one. Time projection can erase information in a coherent temporal code. A tag carried independently of the time manipulation survives this projection.

Davidson et al. [3] report a synchronized visibility of 76% with a quoted uncertainty of two percentage points. Their supplement S5 accepts either assignment in shifted 3.5 ns windows. The 91% intensity-profile overlap in S6 alone cannot bound phase, unobserved modes or switching bias. We do not pool the experiments.

<!-- page -->

## 3　An operator inequality for a matched reference

Consider two occupied input modes, one photon in each, with one photon selected at each output of a linear network. In the spirit of detector-level analyses [5], write $A,B$ for the two assignment amplitudes including polarization, reflection phases and any coherent environment. The independently carried tag is traced out. With a matched reference that removes only the interference term, the unnormalized operators are

$$
\sigma=AA^\dagger+BB^\dagger+zAB^\dagger+z^*BA^\dagger,
\qquad \sigma_0=AA^\dagger+BB^\dagger .
$$

An actual swap has real expectation, but a complex overlap is also allowed here. Conditional on history, one may mix across detuning, drift, material memory and source preparations. Both diagonal terms must match. Other photons, tag-selective operations and ancillary entangling mechanisms require explicit treatment.

**Proof.** On any vector $v$ the absolute cross term is at most $2c|v^\dagger A||v^\dagger B|$. Thus

$$
(1-c)\sigma_0\le\sigma\le(1+c)\sigma_0 .
$$

Order survives summation, partial trace and common completely positive filters. A bound on an average before filtering cannot replace a common stratum bound. For instance, admitting only an unmarked quarter permits full interference on the selected subpopulation.

For the target Bell projector $P$, write $F=\mathrm{Tr}(P\sigma)/\mathrm{Tr}(\sigma)$ and similarly $F_0$ for the reference. Both denominators must be positive. Apply the upper bound to $P$ and the lower bound to $I-P$. For $c<1$ this yields

$$
F\le U(c,F_0)=\frac{(1+c)F_0}{1-c+2cF_0}.
$$

With separable reference polarization, $F_0\le1/2$ by the maximal product overlap of a Bell state and convexity. Hence $F\le(1+c)/2$. Equal amplitudes on $|HH\rangle$ and $|VV\rangle$, $z=c$, and the positive Bell superposition attain equality. Entangled inputs or entanglement transferred from a common memory invalidate the separable-reference shortcut. The operator result itself does not require separability.

<!-- page -->

## 4　A quantitative check against published data

Nakav et al. [4] synchronized photons with warm atomic vapor and used a controlled-NOT gate based on partially polarizing beam splitters. We transcribe the public v1 manuscript, pp. 2–3. A 1 ns integration window admits 56% of the photons according to the authors. Each output uses a maximum-likelihood reconstruction from 144 coincidence measurements in 36 settings. Parentheses are as reported, without simultaneous coverage assumed here.

| Target | Fidelity | Minimum $c$, separable reference | Ideal gate |
|---|---:|---:|---:|
| $\Psi^-$ | 0.822(5) | 0.644 | 0.8654 |
| $\Psi^+$ | 0.838(3) | 0.676 | 0.8789 |
| $\Phi^-$ | 0.796(2) | 0.592 | 0.8426 |
| $\Phi^+$ | 0.838(7) | 0.676 | 0.8789 |

**Separable reference.** Even the lowest central value exceeds the perfect-tag ceiling by 0.296. If a fraction $\epsilon$ of accepted trials is unrestricted and upward reconstruction and sampling error is bounded by $\Delta$, the claim requires $F_{\mathrm{report}}\le(1-\epsilon)U+\epsilon+\Delta$. With $\Delta=0.02$ a perfect tag would require at least 55.2% unrestricted events at the lowest value. These budgets lack experimental certification. For $c=0.68$ the ceiling is 0.84, above every central value.

**Ideal gate.** Put $D=(H+V)/\sqrt{2}$ and $A_-=(H-V)/\sqrt{2}$. The two routes for input $|DH\rangle$ are $|DH\rangle/3$ and $-|VA_-\rangle/3$. The success probability is $(2-z)/9$ and the joint probability for $\Phi^+$ is $(1+z)/18$. Thus $F_0=1/4$ and $U=(1+c)/(4-2c)$, recovering Eq. (5) of [4] in the ideal limit. This gives 0.6364 at $c=0.68$. The apparatus has reported imperfections, so substituting this ideal ceiling directly would overstate the exclusion.

**What to measure.** At $c=0.68$, explaining 0.796 requires a matched reference fidelity of at least 0.42635 in the absence of other errors. Certifying $F_0\le0.30$ would lower the ceiling to 0.69231. Even allowing 10% unrestricted events and 0.02 upward error would leave a central margin of 0.05292. This identifies a calibration target only.

<!-- page -->

## 5　An explicit selection counterexample

For three Pauli bases, draw a shared uniform axis $j$ and a random sign. Emit product eigenstates along that axis with equal signs for X and Z, opposite signs for Y. Each product has fidelity 0.5 to $\Phi^+$. Unobserved modes carry the axis. Each arm detects locally with unit probability along the encoded axis and probability $d$ otherwise.

Conditional on coincidence, equal settings have correlations $\pm1/(1+2d^2)$, unequal settings have zero correlation, and each marginal is unbiased. Put $v=(4F-1)/3$ and $d=\sqrt{(1/v-1)/2}$. All conditional probabilities of the nine Pauli pairs reproduce a mixture of the target state and white noise. At $F=0.838$ the required $d$ is 0.37115. Equal and unequal settings have coincidence probabilities 0.42517 and 0.29335, a difference visible in unnormalized records.

This example challenges an inference from conditional fidelity alone. It does not fit the full experimental count table, truth tables or the separate CHSH measurement of 2.23(9) for $\Phi^+$. Excluding this example still leaves other forms of mode selection, background, crosstalk, multipair emission and drift to check.

## 6　A prospective all-gate observable

Freeze one input $DH$ and target $\Phi^+$. On each eligible herald choose T or the matched reference D by a fresh fair coin. Choose a common X, Y or Z axis uniformly and independently. The reference should erase routing coherence with an extra distinguishing degree of freedom, preserving both diagonal responses. Rotating the logical polarization itself would change the gate. Acceptance must reduce to a common basis-independent filter followed by ideal measurement, up to a certified bias.

Pass on equal signs for X and Z and opposite signs for Y. Score a pass as 1, a failing coincidence as $-1/2$, and absent coincidences as zero. By $4P=I+XX-YY+ZZ$, the mean is the joint target probability $J$. Multiply the score by 2 on T or $-2(1+c)$ on D to get $Z_k$. The operator bound implies $J_T\le(1+c)J_D$, with no division by setting-specific success frequencies.

<!-- page -->

## 7　Fixed endpoint and scope of the evidence

Take $c=0.68$, $N=4\,000\,000$ pre-eligible gates and a proposed bias allowance $\delta=0.0002$ per herald. Calibration must support the average predictable score bound along the realized histories. Reject only if

$$
\sum_{k=1}^N\log[1+0.009(Z_k-\delta)]>\log 200 .
$$

All factors are positive. Divide each by its own conditional mean given the past. The normalized product has expectation one. On paths satisfying the mean budget the denominator product is at most one by the arithmetic–geometric mean inequality. Markov's inequality bounds the joint event of a crossing and a valid budget by 0.005. Allocate 0.005 more to simultaneous calibration failure. This permits memory at the specified endpoint [6]. It does not control an error rate conditional on selecting successful calibrations.

**Synthetic checks.** For the ideal gate, common two-photon collection 9%, overlap 0.90 and a fully distinguishable reference, 19,743 of 20,000 simulations crossed with seed 150701. At overlap 0.68 none crossed. A discarded pilot with two million gates and coefficient 0.08 never crossed even for the alternative. The design has been tuned on simulations and has not been preregistered for experimental use.

**Conclusion.** Published summaries challenge a conserved orthogonal spectator subject to explicit optical and sampling assumptions. A persistent identity that never affects accessible quantities remains undecided. Matched reference data and setting-specific denominators take priority over more simulated samples. We claim no new experimental exclusion.

## Sources and prior methods

1. E. Bagan et al. Fixed-inconclusive discrimination. [Phys. Rev. A 86, 040303(R) (2012)](https://doi.org/10.1103/PhysRevA.86.040303).
2. K. Su et al. Fig. 3 and caption. [Chin. Phys. Lett. 38, 094202 (2021)](https://doi.org/10.1088/0256-307X/38/9/094202).
3. O. Davidson et al. [Phys. Rev. Lett. 131, 033601 (2023)](https://doi.org/10.1103/PhysRevLett.131.033601). [Supplement S5–S6](https://arxiv.org/pdf/2302.09508).
4. H. Nakav et al. [Phys. Rev. Lett. 135, 260806 (2025)](https://doi.org/10.1103/c318-t2vn). [Numerical source v1](https://arxiv.org/pdf/2505.03960v1).
5. M. C. Tichy et al. Detection and entanglement. [Fortschr. Phys. 61, 225 (2013)](https://doi.org/10.1002/prop.201200079).
6. I. Waudby-Smith & A. Ramdas. Bounded means. [J. R. Stat. Soc. B 86, 1–27 (2024)](https://doi.org/10.1093/jrsssb/qkad009).
