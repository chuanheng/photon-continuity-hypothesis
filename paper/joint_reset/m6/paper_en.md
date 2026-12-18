# What can a persistent photon identity predict?

## A conditional exclusion test after optical storage

**Abstract.** Can the same photon survive absorption and retrieval? The answer depends on what the word “same” commits us to observing. A conserved external record need not imprint a minimum signal on retrieved light. In contrast, a source identifier carried in the degrees of freedom exchanged in a two-photon interference test constrains that interference. We bound how often a reader may answer and how accurate its answers can be, including successive queries to the same pair. A reader providing a uniform advantage after every shared response history, with nonvanishing response rate and unlimited depth, requires zero swap expectation. We specify a finite-count test, examine two published memory experiments and construct ordinary optical counterexamples. No new experimental exclusion is claimed.

## 1　Three different commitments

An excitation enters a memory, the monitored optical mode empties, and a retrieval pulse later prepares an outgoing excitation. The experiment selects one retrieved photon and another photon from a second source. A hidden coin decides whether the two input ports are exchanged. Can a reader assign the two sources to the photons? The reader must have no record of the exchange itself. Source identification is only a necessary consequence of a reliably readable unique identifier with a known source key. Identifying a source does not establish individual continuity.

1. **Persistence alone.** There exists a record $L$ that is unchanged between writing and retrieval. No instrument is promised access to it.
2. **Transport.** An optical or joint reader can recover source order with specified reliability on the pairs contributing to interference. Its inputs transform under the same exchange as in the interference experiment.
3. **Repeatable access.** Even after previous answers, the reader can provide further reliable evidence on the same physical pair. Repeating a recorded guess does not meet this requirement.

The last two claims can fail while the first remains open. We assume standard quantum probabilities, linear optical exchange and a specified set of interventions. A model that changes those rules needs its own scattering and detection predictions. A reversible atomic memory also need not realize irreversible absorption into a thermal reservoir.

<!-- page -->

## 2　Why conservation does not fix a minimum signal

**A storage model.** Let $P$ and $M$ denote optical and material locations of a single excitation. Each has two degenerate internal states. A separate binary register has projectors $Q_0,Q_1$. In units of pulse area, take the write, mark and read operations to be

$$
U_w=\exp[-\mathrm{i}(\pi/2)X_{PM}],\quad
U_\theta=\exp[-\mathrm{i}\theta\, |M\rangle\langle M|\otimes Y\otimes Q_1],\quad U_r=U_w^\dagger .
$$

Here $X_{PM}$ exchanges locations and $Y$ is the internal Pauli matrix. The write operation empties $P$. All three operations commute with the record projectors and preserve total excitation, although optical number changes. On resonance they conserve the energy of the free Hamiltonian in this degenerate sector. Starting with internal state $|0\rangle$, the outputs for the two records are $|0\rangle$ and $\cos\theta|0\rangle+\sin\theta|1\rangle$. The external register stays behind. The swap expectation of the two emitted states is $\cos^2\theta$. It can approach one continuously at strictly nonzero coupling. Ordinary polarization rotation reproduces the same data.

The operations act on modes in a bosonic field. The exchange generator is the one-excitation restriction of a sum of resonant hopping terms $a_k^\dagger b_k+b_k^\dagger a_k$. A stored excitation is a standard memory mechanism [1]. Record conservation supplies no positive lower bound on $\theta$. This is a finite effective model, with no construction of a Lorentz-covariant photon worldline, gauge charge or relativistic field dynamics.

**Finite protocols.** Include the full ordinary memory, accessible references and classical transcript. If each outcome map intertwines discarding $L$ with the ordinary map on every reachable subnormalized branch, equality of initial reduced states propagates by induction for every adaptive strategy [2]. Equality of system marginals alone is insufficient when a correlated environment returns.

For perturbations $\lambda G_k$ of the Hamiltonian, the interaction-picture integral bounds the operator-norm unitary change by $|\lambda|\int\|G_k\|dt/\hbar$. Telescoping, with trace-distance contraction between uses, bounds total variation of the transcript by $|\lambda|B$ when the sum of these integrated generator norms without $\lambda$ is uniformly bounded by $B$. Thus a test with false-rejection probability at most $\alpha$ under **each** positive coupling also rejects at zero with probability at most $\alpha$ by continuity. This quantifier concerns one fixed finite protocol. It permits consistent tests of any fixed separated alternative.

<!-- page -->

## 3　An optical test of a carried identifier

Take one photon in each spatial input. In the input-mode representation let $\rho$ include both internal systems and arbitrary correlated side information. Let $S$ exchange all transported internal degrees of freedom and act trivially on the side system. Set $s=\mathrm{Tr}(\rho S)$. A lossless mode-independent beam splitter of intensity transmission $T$ gives

$$
P_{\mathrm{coin}}=T^2+(1-T)^2-2T(1-T)s .
$$

Indeed, in the coincidence sector the two amplitudes combine as $TI-(1-T)S$. Squaring gives the formula including mixed and entangled inputs [3–5]. At balance, a matched fully distinguishable reference gives $P_R=1/2$ and visibility $1-P_{\mathrm{coin}}/P_R=s$. Arbitrary fitted dip depths need not equal $s$.

**Reader bound.** A fair hidden switch presents $\rho$ or $S\rho S$. A common measurement guesses the switch or abstains. Let $q$ be the probability of answering and $p\ge1/2$ the probability of being right given an answer. Then

$$
|s|\le B(q,p)=1-q+2q\sqrt{p(1-p)} .
$$

**Proof.** Purify $\rho$ to $|\psi\rangle$. Its overlap with $S|\psi\rangle$ is $s$, extending $S$ by the identity. Insert the measurement effects, use the triangle inequality and Cauchy–Schwarz term by term. This gives $|s|\le\sum_y\sqrt{P_0(y)P_1(y)}$ for the two output laws. The abstention term is at most $1-q$ by the arithmetic–geometric mean inequality. Grouping the two guesses and applying Cauchy–Schwarz gives at most $2\sqrt{q p\,q(1-p)}$. The bound decreases in either promised minimum. It limits any physically allowed reader, including one with a correlated reference, provided the switch leaks no flag.

**Sharpness.** For $s\ge0$ choose the pure input $|0\rangle(\sqrt{s}|0\rangle+\sqrt{1-s}|1\rangle)$. Its exchange has overlap $s$. At equality the two vectors of outcome amplitudes $(\sqrt{qp},\sqrt{q(1-p)},\sqrt{1-q})$ and its first-two-coordinate exchange have the same Gram matrix as the input pair. An isometry maps one pair to the other. For $s<1-q$ use perfect conclusive answers with two failure vectors of overlap $s/(1-q)$. This recovers the known fixed-inconclusive discrimination curve [6]. A given mixed input may perform worse.

<!-- page -->

## 4　When a weak reader can be queried repeatedly

Keep the hidden exchange bit fixed. A reader acts sequentially on one pair, with any private quantum memory, recording guesses and abstentions. At step $k$, require that after **each** prefix possible under both assignments, under **each** true assignment the chance of answering is at least $q_k$, and the chance of a correct answer conditional on answering is at least $p_k\ge1/2$. The device may disturb the state. The promise must survive the disturbance. This requirement is stronger than reporting the same accuracy averaged over histories.

**Conditional theorem.** Let $F_k=\sum_h\sqrt{P_0(h)P_1(h)}$ sum over length-$k$ transcripts. Each shared prefix contributes its old weight times the overlap of its two conditional next-answer distributions. Weight those two distributions equally for this calculation, regardless of the posterior odds. The classical part of Section 3 bounds that overlap by $B(q_k,p_k)$. Nonshared prefixes have weight zero. The entire adaptive reader is one measurement on the input. Therefore

$$
|s|\le F_m\le\prod_{k=1}^{m}B(q_k,p_k).
$$

A uniform $q_k\ge q>0$ and $p_k\ge1/2+\epsilon$ with fixed $\epsilon>0$ at all depths forces $s=0$. More generally $\sum_k q_k(p_k-1/2)^2=\infty$ suffices since $1-B\ge2q_k(p_k-1/2)^2$. This is a restriction on information available from one pair. Testing many freshly prepared pairs does not satisfy that premise. Repeatable records and sequential discrimination have substantial prior theory [7,8].

**Two failure cases.** With forced guesses of accuracy 0.60, independent fresh binary evidence for 14 queries gives overlap $0.979796^{14}\simeq0.751447$. Replaying one guess 14 times keeps each marginal accuracy at 0.60 but the transcript overlap stays 0.979796. Also, an advantage of $0.1/k$ at every step need not force orthogonality. Independent degrees with that accuracy give a limiting product $\sqrt{\sin(\pi/5)/(\pi/5)}\simeq0.967207$. Finite products are realized by placing a separate pair of internal modes for each query in a tensor product and using the Section 3 reader. This construction requires only finite depth for each finite product.

An exactly readable register left in the laboratory is compatible with identical outgoing photons. An orthogonal internal code that follows each photon makes the two orderings orthogonal, even if the detectors never read that code. Moving the code changes which degrees of freedom the beam splitter exchanges.

<!-- page -->

## 5　Published observations and the selection problem

**External evidence.** Su et al. [9], Fig. 2(c,d), report Hong–Ou–Mandel (HOM) visibility 76% with a cold-atom memory and 82% without it. They varied storage time in 150 ns steps and integrated coincidences over 640 ns. Davidson et al. [10], Fig. 3(b), report $76\pm2$% with room-temperature synchronization and $88\pm2$% without the memory. The synchronized data average over retrieval times up to 100 ns and the electronic delay is scanned. In both cases one photon is retrieved and interferes with another. Neither paper tests the hidden-order reader.

**Sensitivity only.** If a separate calibration certified $s\ge0.76$ on the target population, the maximum forced accuracy would be 82.50%. At 80% response the limit would be 85.71%. An error-free reader could answer at most 24%. For forced responses with the stated minimum accuracy on all shared prefixes, the following are the first depths ruled out by this hypothetical lower bound.

| $p$ | 51% | 55% | 60% | 70% | 80% | 90% |
|---|---|---|---|---|---|---|
| $m$ | 1372 | 55 | 14 | 4 | 2 | 1 |

The reported central value is **not** a certified lower limit. At $s=0.74$, for example, 14 readings at 60% are no longer excluded by this bound. The data sets use different baselines and cannot be pooled here. We have not obtained event-level time tags or a simultaneous bound on mode-dependent filtering, accidentals, multiphoton events, reference drift or selection. We assign no retrospective significance.

**Loss matters.** Suppose a classical flag precedes the choice of reader or interference. The tasks share an input within each stratum. A fraction $h$ pass, with the same prior in each stratum. If the passed sample has swap expectation $s_+$, the all-input rate of error-free answers is at most $1-h|s_+|$, allowing perfect information in failures. A source can transmit only the identical 25% and reject the perfectly marked 75%. The passed sample then has unit swap expectation despite a 75% all-input error-free response rate. This fraction is a thought experiment. An end-to-end efficiency quoted separately does not give the required $h$.

<!-- page -->

## 6　A prospective test on all eligible gates

Freeze the claim $q\ge0.8,\ p\ge0.9$ on the interference-weighted population, so that $s\le c=0.68$. Before looking at outcomes fix the herald logic, delay, exposure, coincidence window and eligibility rule. After preparation randomly choose a matched distinguishable reference R or an interfering test T with independent fair coins. On every eligible gate count one specified coincidence or zero. Retain no-click gates. Missing logs invalidate the run. No retrospective dip search.

For gate $k$, let $r_k,t_k$ be conditional event probabilities for the two choices given the past. Require $r_k-t_k=w_k s_k+d_k$ where $0\le w_k\le r_k$ is the calibrated exchange contribution and $\sum d_k/N\le\delta$. For a single-pair signal with reference rate $a_k$, $w_k=a_k\,2T(1-T)/(T^2+(1-T)^2)$. Require the reader promise on the mixture weighted by $w_k$, hence $\sum w_k s_k\le c\sum w_k$. Then the score $Z_k$ equal to $2(1-c)$ for R coincidences, $-2$ for T coincidences and zero otherwise has average predictable mean at most $\delta$.

**Fixed endpoint.** Use $N=500000$, $\delta=0.0005$ as a proposed acceptance budget, and reject only when

$$
\sum_{k=1}^N\log[1+0.06(Z_k-\delta)]>\log 200 .
$$

Each positive factor divided by its predictable mean has conditional mean one. The product of the denominators is at most one by the arithmetic–geometric mean inequality on paths satisfying the budget and reader constraint. Markov's inequality for the normalized product bounds false rejection on these paths by 0.005 [11]. Reserve another 0.005 for simultaneous calibration failure. This proof permits memory but only at the frozen endpoint and under the stated constraints.

With synthetic constant $r=0.020,t=0.0048$, the rejection probability is 0.99765. An ordinary change in transmission can produce the same rates with $s=0$ and $d=0.0152$. This violates the proposed budget. The count rule is unusable without a separate transfer check.

<!-- page -->

## 7　When more coincidences cannot resolve the claim

Consider the same **synthetic** event rates as in Section 6. Let $w=r=0.02$ for a balanced splitter. In world A an ordinary pair of polarizations has $s=0.76$, with matched routes. In world B a pair carries readable codes with $s=c$. On T only, an ordinary attenuator in one arm transmits with probability $\eta$, independently of the code. Put the reader promise upstream of this attenuator. Then

$$
t=\eta r(1-c),\qquad d=r(1-c)-t .
$$

To match $t=0.0048$, choose $\eta=t/[r(1-c)]$. The required bias depends on the actual claim.

| Reader | $c$ | $\eta$ | $d$ |
|---|---:|---:|---:|
| Perfect, or unlimited uniform access | 0 | 0.24000 | 0.015200 |
| Answer 80%, correct 90% | 0.680000 | 0.75000 | 0.001600 |
| Fourteen fresh forced guesses at 60% | 0.751447 | 0.96559 | 0.00017105 |

The last row is inside the proposed bias budget. The two worlds give exactly the same probabilities for (R click pair, R other, T click pair, T other), namely $(0.01,0.49,0.0024,0.4976)$. Independent repetitions give identical product distributions for every sample size. Any statistic of just these records has identical laws. Even a perfectly estimated dip of 76% could not exclude this 14-query model under this budget. This counterexample does not reproduce singles, independent monitor records or every possible intervention.

**What would change the conclusion?** Keep singles and monitor transmission on both routes with distinguishable probes matched to the actual spectral, temporal and spatial populations. The 14-query target requires total one-sided bias below 0.00017105 even before sampling error in this example. The 80% / 90% target is less demanding. Its threshold is a proposed physical commitment, with no derivation from identity conservation.

<!-- page -->

## 8　Reproduction and interpretation

With seed 150601, direct Fock-space propagation on 300 random mixed inputs with an ancillary qubit agreed with the coincidence formula within $4.45\times10^{-16}$. Nine optimizations over three-outcome measurements agreed with the pure-state accuracy bound within $6.1\times10^{-10}$. In a six-step feedback experiment, an unobserved conserved control of a phase shift was exactly mimicked by a fixed unknown detuning with two possible signs. All 64 transcripts were retained. This illustrates a specific degeneracy, without ruling out other interactions.

Of 20,000 synthetic trials per setting, the count rule crossed the threshold 19,953 times for the Section 6 alternative, once at the independent boundary and four times under a block-memory null. These frequencies check the implementation. They do not establish calibration. The next empirical task is to bound how much the reference changes ordinary transmission for the actual pair population. The theory combines existing tools and makes no claim of a new particle property.

## References

1. M. Fleischhauer & M. D. Lukin. Quantum memory for photons. [Phys. Rev. A 65, 022314 (2002)](https://doi.org/10.1103/PhysRevA.65.022314).
2. G. Chiribella, G. M. D’Ariano & P. Perinotti. Quantum networks. [Phys. Rev. A 80, 022339 (2009)](https://doi.org/10.1103/PhysRevA.80.022339).
3. C. K. Hong, Z. Y. Ou & L. Mandel. Two-photon interference. [Phys. Rev. Lett. 59, 2044 (1987)](https://doi.org/10.1103/PhysRevLett.59.2044).
4. J. C. García-Escartín & P. Chamorro-Posada. SWAP and HOM. [Phys. Rev. A 87, 052330 (2013)](https://doi.org/10.1103/PhysRevA.87.052330).
5. V. S. Shchesnovich. Partial indistinguishability. [Phys. Rev. A 91, 013844 (2015)](https://doi.org/10.1103/PhysRevA.91.013844).
6. E. Bagan et al. Fixed rate of inconclusive outcomes, Eq. (13). [Phys. Rev. A 86, 040303(R) (2012)](https://doi.org/10.1103/PhysRevA.86.040303).
7. W. H. Zurek. Repeatable records and orthogonality. [Phys. Rev. A 87, 052111 (2013)](https://doi.org/10.1103/PhysRevA.87.052111).
8. J. Bergou, E. Feldman & M. Hillery. Sequential discrimination. [Phys. Rev. Lett. 111, 100501 (2013)](https://doi.org/10.1103/PhysRevLett.111.100501).
9. K. Su et al. Synchronization and phase shaping, Fig. 2. [Chin. Phys. Lett. 38, 094202 (2021)](https://doi.org/10.1088/0256-307X/38/9/094202).
10. O. Davidson et al. Room-temperature synchronization, Fig. 3. [Phys. Rev. Lett. 131, 033601 (2023)](https://doi.org/10.1103/PhysRevLett.131.033601).
11. I. Waudby-Smith & A. Ramdas. Betting for bounded means. [J. R. Stat. Soc. B 86, 1–27 (2024)](https://doi.org/10.1093/jrsssb/qkad009).
