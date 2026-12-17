# When calibration records cannot certify optical reset

## An exact two-mode counterexample with known label errors

**Abstract.** Consider a reset apparatus whose analyzer alternates between two phase magnitudes. Suppose we know every quantum state conditional on the logged settings and, separately, the complete classical confusion matrix of the phase log. Can we certify a bound on the difference between two history-conditioned event probabilities? We construct two ordinary optical preparations that agree on both data sets at a 5% mismatch rate. Their true contrasts, 0.00485427 and 0.00502309, straddle an illustrative tolerance of 0.005. We derive the sharp interval over all compatible qubit decompositions and exhibit a single joint statistic that recovers the missing term. A separate design calculation specifies which minimum-response hypotheses could be excluded by a null result. All data are synthetic. No conclusion about the persistence of individual photons follows from the witness.

## 1　The information lost in separate calibrations

A laboratory writes one of two histories, applies a reset, prepares a probe and reads a fixed event. Let $D$ be the event probability for history 0 minus that for history 1. Throughout the optical example, certification means $|D|<\tau$ for this event, with $\tau=1/200$. This threshold is a design choice. Neither cancellation nor a null result for one event implies that every degree of freedom was reset. What counts as memory depends on the intervention sequence [1].

Correlated state-preparation and measurement errors are established theoretically and experimentally [2,3]. Nonunique ensembles of a density matrix [4] and partial identification under misclassification [5] are also established. Inverting a known assignment matrix [6] works under a specified measurement channel. Our question concerns the extra independence needed when the error flag can share a cause with the optical preparation.

Consider a switching transient that changes both the probe phase and the probability of attaching the wrong time stamp. A tomography run records the probe and its reported setting. A second run checks settings against a reference but discards the probe. Neither run tells us the probe state on the particular gates that were mislabeled. We quantify the consequences even with infinite samples, perfect transfer of both marginals, and a lossless two-mode probe.

<!-- page -->

## 2　Equal calibrations, opposite decisions

Within history $j=0,1$, the direction $t=\pm1$ and logged index $\ell=0,1$ are independent fair labels. The true index $i$ equals $\ell$ except on a fraction $e=1/20$ **conditional on each** $(j,t,\ell)$. Thus $i$ is fair and the full binary error matrix is symmetric. Independent gates give the analyst either a qubit with $(j,t,\ell)$ or a reference record $(j,t,\ell,i)$. No gate supplies both. Timing, preparation ancillas and actual main-path outcomes are unavailable to this calibration.

Write $s=(-1)^j t(2\ell-1)$, $A=5/101$, $p_1=1/101$ and $p_0=p_1+11/2500$. In a fixed mode basis the normalized logged state $R$ and subnormalized wrong-label block $M$ of our two examples are

$$
R=\begin{pmatrix}1-p_j&-\mathrm{i}s A\\ \mathrm{i}s A&p_j\end{pmatrix},
\qquad M=\begin{pmatrix}e-d_j&-\mathrm{i}s b_j\\ \mathrm{i}s b_j&d_j\end{pmatrix}.
$$

The correct block is $R-M$. To realize the ensemble, sample the labels, draw the error flag with probability $e$, and prepare $M/e$ or $(R-M)/(1-e)$ accordingly. This uses only a common classical cause. For model I choose $d_j=e p_j$, $b_j=-e A/(1-2e)$. For model II choose $d_j=e/10$, $b_j=-e/4$. In I the state given the true setting is independent of the log. In II it depends on the error flag.

**Physicality and equivalence.** Diagonal entries are positive. The determinants $d_j(e-d_j)-b_j^2$ and $(p_j-d_j)(1-e-p_j+d_j)-(A-b_j)^2$ are positive for both histories. The smallest in I is $14/826281$ and in II is $11/160000$. Summing over the unobserved flag always gives $R$. Tracing the two blocks gives the same classical probabilities. Equality of both accessible laws persists under independent repetition, collective measurements on logged outputs and adaptive decisions based only on accessible records.

The actual projector has ket $(\sin(a/2),\exp(\mathrm{i}ti\beta)\cos(a/2))^T$, with $(C,S)=(\cos a,\sin a)=(399,40)/401$ and $(V,W)=(\cos\beta,\sin\beta)=(264,23)/265$. A normalized lower off-diagonal entry $x+\mathrm{i}y$ contributes $S[x\cos(i\beta)+ty\sin(i\beta)]$ in addition to $(1-C)/2+C p$. Replacing the logged index by the true one only in $M$ and averaging gives

$$
D_L=C(p_0-p_1)+SW A,\qquad D=D_L-SW(b_0+b_1).
$$

Hence $D_{\mathrm{I}}=234448853/48297442500<0.005$ and $D_{\mathrm{II}}=26955817/5366382500>0.005$. Any calibration-only rule certifies both with the same probability. Limiting false certification of II to 5% also limits certification of I to 5%.

<!-- page -->

## 3　Sharp bounds over all compatible qubit states

Now allow any complex block $0\le M\le R$ of trace $e$ independently in each cell. For a block of trace $m$ define its vector as the real and imaginary parts of the lower off-diagonal entry and the second diagonal entry minus $m/2$. Positivity is equivalent to a vector length at most $m/2$ by the determinant criterion. Write $u$ for the vector of $M$ and $v=(0,sA,p_j-1/2)$ for that of $R$. The entire feasible set is the intersection

$$
\|u\|\le r=e/2,\qquad \|v-u\|\le q=(1-e)/2 .
$$

Set $L=\sqrt{(V-1)^2+W^2}$ and $n=(-1)^j(2\ell-1)(V-1,tW,0)/L$. The actual minus logged contribution to the contrast in one cell is $-SL(n\cdot u)/4$. The real part matters even though it vanishes in $R$. For each history the four cells have identical geometry, since $n\cdot v=c=AW/L$ and $H=\|v\|$ depends only on $j$.

**Endpoint construction.** Keep the projections of $\pm rn$ and $v\pm qn$ that are feasible. If $|r-q|\le H\le r+q$, add the two projections

$$
\frac{c k\ \pm\sqrt{H^2-c^2}\sqrt{r^2-k^2}}{H},\qquad
k=\frac{r^2-q^2+H^2}{2H}.
$$

An extremum with one active sphere is a pole. With both active, subtracting the squared constraints puts $u$ in the plane $v\cdot u=Hk$. Projecting the intersection circle gives the last two values. Singletons are included as zero-radius poles. Let $m_j,M_j$ denote the smallest and largest retained projections. Since cells can be prepared independently and convex mixtures fill the range, the sharp interval is

$$
[D_L-SL(M_0+M_1),\ D_L-SL(m_0+m_1)].
$$

| Error rate | Lower | Upper |
|---|---|---|
| 1% | 0.00471999 | 0.00489331 |
| 2.5% | 0.00459587 | 0.00500674 |
| 5% | 0.00444828 | 0.00510983 |
| 25% | 0.00388277 | 0.00531890 |

The upper endpoint first reaches 0.005 at $e\approx0.02387493$. Mixing feasible blocks shows the upper endpoint is concave in $e$. It starts below tolerance and exceeds it at 0.05, so the crossing on this bracket is unique. This is a property of these logged states, not a universal instrumentation limit.

<!-- page -->

## 4　Which additional measurement resolves the ambiguity?

The two examples agree on the error matrix. Recording more mismatches alone cannot distinguish them. Instead, on randomly selected audit gates, obtain an independent optical record of the actual analyzer index and measure the probe on the **same gate**. The optical record must follow the physical phase, not a copy of its command. We assume a trustworthy reference, noninvasive monitoring of the analyzer and random routing after preparation. Audit and target routes must sample the same conditional preparation and setting law.

Draw histories with equal probability. Measure the Pauli observable $Q_t=((V-1)X+tWY)/L$, with outcomes $o=\pm1$, where $X,Y$ are the standard Pauli matrices in the mode basis. The basis uses only the trusted direction. Score every initiated audit gate by

$$
Z=(-1)^j(2\ell-1)\,\mathbf{1}_{i\ne\ell}\,o.
$$

Within a cell the score mean is $2n\cdot u$ because the wrong-label block already includes its probability. Averaging over eight equally likely cells gives exactly

$$
D=D_L-SL\,\mathbb{E}Z .
$$

This identifies the specified contrast without reconstructing each hidden state. If direct readout on comparable gates is available, the target event can instead be estimated directly. The joint statistic is useful when one wants to audit the transfer from calibration to that readout. It provides no intrinsic sample advantage.

**Sampling error.** For $N$ independent gates and known $D_L$, a two-sided Hoeffding interval [7] around $D_L-SL\bar Z$ has half-width $SL\sqrt{2\log(2/\alpha)/N}$. At $N=4,000,000$ and $\alpha=0.01$ the half-width is 0.000014105. Using the exact three-outcome probabilities, 20,000 simulated repetitions per model gave all intervals below the tolerance for I and above it for II. No missed coverage was observed. This conservative result assumes the logged state is known exactly.

**What breaks the calculation.** If the binary reference bit is wrong with probability at most $\eta$, changing only the mismatch indicator changes the mean by at most $\eta$ even for outcome-dependent errors. Add $SL\eta$ to the radius. A separate bound on $D_L$ must contribute its own width and failure probability. A reference that disturbs the probe, coherent leakage outside the two modes, losses, afterpulsing, polar-angle drift and route-dependent crosstalk require a new transfer argument. Dropping such gates invalidates the certificate. Correlations across gates invalidate the independent sampling calculation.

<!-- page -->

## 5　What a null experiment could falsify

An unobserved label can be attached to every history of a standard process without changing any accessible probability. Formally, extend an ordinary state by a register, let every accessible instrument act as the original instrument tensored with the identity on that register, and trace it out. Iterating this construction preserves every accessible record law. This bookkeeping example establishes an operational limitation. It supplies no physical definition of a photon worldline through absorption.

**Separate candidate experiment.** Freeze an apparatus, delay, reset, port and time window before testing. Choose a fresh fair input bit $j$ per gate, encoded in the relative signs of a balanced two-mode excitation. After absorption and reset, send a fixed probe. Define $B=1$ for a designated-port-only detection inside the window and $B=0$ for every other validly recorded result, including no click or a double click. A missing record is an audit failure. Do not condition on successful retrieval. This direct test does not use the calibration-only contrast interval as a bound on ordinary physics.

Consider a restricted persistence model in which a retained sign reaches the detector on fraction $f$ of all gates with conditional probability contrast $v$. Postulate an additive signed contrast $D_*=fv+b$, with valid probabilities, $fv\ge g$ and $b\ge-B_c$ on the same all-gate scale. Then $D_*\ge g-B_c$. The lower bound on transduction and the bound on net cancellation must come from independent physics. Persistence alone implies neither. If destructive interference or memory can cancel the response without limit, this model is inapplicable.

**Illustrative rejection rule.** With independent identical trials, count $K$ gates satisfying $(j=0,B=1)$ or $(j=1,B=0)$. Its success probability is $(1+D_*)/2$. For assumed $g=0.006$, $B_c=0.002$ and two million gates, reject the entire constrained model at one-sided 1% if $K\le1,002,354$. The largest rejection probability within the model occurs at $D_*=0.004$ and equals 0.00997988. Increasing the cutoff by one gives 0.01001757. At zero contrast the rejection probability is 0.99956541. These numbers illustrate a design with fixed constants. No physical lower bound of 0.006 has been derived.

For example, if $K=1{,}000{,}000$, inverting the binomial lower tail gives a 99% upper limit of 0.00164548 on $D_*$, hence 0.00364548 on $fv$ for the stipulated fixed cancellation bound. This is a hypothetical count.

A positive result also lacks specificity. Ordinary matter can store optical information [8]. A classical memory of $j$ followed by preparation of a diagonal qubit with second population $\Pr(B=1\mid j)$ fits the entire binary endpoint exactly. Exclusion of that mechanism requires independent constraints or additional interventions.

<!-- page -->

## 6　Verification and limits of the claim

Exact rational arithmetic checks the two witnesses. Direct complex Born probabilities agree with their scalar expressions to within $10^{-16}$. We independently optimized all eight three-component error blocks without tying their orientations together. Across eight error rates and two optimization directions the largest absolute deviation between the analytic endpoints and a Clarabel second-order cone calculation was below $5.16\times10^{-10}$. These comparisons check implementations. The intersection argument establishes sharpness.

The primary claim would fail if a feasible block fell outside the proposed interval, an endpoint required an inadmissible state, or an allowed measurement distinguished the two calibration laws. The earlier blind challenge tests a different pair with unequal mismatch rates. Its monitor cannot separate the present pair through mismatch counts alone. An external test should independently reconstruct the matrices and then acquire the joint score on held-out gates.

**Conclusion.** The error rate fixes the weight of a hidden subensemble. Its optical state still matters. A same-gate observation supplies the missing correlation. A null result can constrain a specified transduction law only to the extent that the law commits to a detectable response after ordinary cancellation.

**Availability and disclosure.** See the accompanying [source directory](https://github.com/chuanheng/photon-continuity-hypothesis/tree/main/paper/joint_reset/m5) for code, outputs and review notes. No physical measurements, independent replication, formal registration or priority claim. Draft prepared with AI assistance. Author approval and disclosures are pending.

## References

1. P. Taranto et al. Quantum Markov Order. [Phys. Rev. Lett. 122, 140401 (2019)](https://doi.org/10.1103/PhysRevLett.122.140401).
2. C. Jackson and S. J. van Enk. Detecting correlated errors in SPAM tomography. [Phys. Rev. A 92, 042312 (2015)](https://doi.org/10.1103/PhysRevA.92.042312).
3. A. F. McCormick, S. J. van Enk and M. Beck. Experimental demonstration of loop state-preparation-and-measurement tomography. [Phys. Rev. A 95, 042329 (2017)](https://doi.org/10.1103/PhysRevA.95.042329).
4. L. P. Hughston, R. Jozsa and W. K. Wootters. A complete classification of quantum ensembles having a given density matrix. [Phys. Lett. A 183, 14–18 (1993)](https://doi.org/10.1016/0375-9601(93)90880-9).
5. F. Molinari. Partial identification of probability distributions with misclassified data. [J. Econometrics 144, 81–117 (2008)](https://doi.org/10.1016/j.jeconom.2007.12.003).
6. S. Bravyi et al. Mitigating measurement errors in multiqubit experiments. [Phys. Rev. A 103, 042605 (2021)](https://doi.org/10.1103/PhysRevA.103.042605).
7. W. Hoeffding. Probability inequalities for sums of bounded random variables. [JASA 58, 13–30 (1963)](https://doi.org/10.1080/01621459.1963.10500830).
8. M. Fleischhauer and M. D. Lukin. Quantum memory for photons: Dark-state polaritons. [Phys. Rev. A 65, 022314 (2002)](https://doi.org/10.1103/PhysRevA.65.022314).
