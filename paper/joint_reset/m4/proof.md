# An exact two-mode witness for ambiguous optical calibration

Independent check sheet · 18 December 2026 · Theory only

**Claim.** A two-level preparation and a noisy binary phase record can give the same complete logged state as a different preparation with an accurate record. For a particular fixed readout their true probability contrasts lie on opposite sides of $1/200$. The construction is independent of the optimizer and calibration caps in [M3.1](../m31_zh.md). It deliberately allows larger populations and differences. The threshold is illustrative.

### Operational boundary

In each history $j=0,1$, each independent gate has a fair sign $t\in\{-1,1\}$ and independent fair phase index $i\in\{0,1\}$. The actual azimuth is $ti\beta$. The analyst gets $j,t$ and a logged index $l$. They can apply any quantum measurement to the prepared qubit conditional on these records, but cannot access $i$, the actual analyzer, preparation ancillas, timing side channels or main-path outcomes. No phase-sensitive feedback into the prepared qubit occurs after logging. Each history uses the same calibrated bases. For physical context see [Jackson and van Enk, Sec. III](https://arxiv.org/pdf/1508.05633) on correlated preparation and measurement errors. We claim no priority for the general phenomenon.

### Check without software

Set $p_1=1/101$, $p_0=p_1+11/2500$, $y=10/101$. In A use $h=1$ and redraw the log from a fair coin with probability $r=1/2$, otherwise copy $i$. In B use $h=1/2$, $r=0$. A redraw can retain the original value. Define

$$
z=(-1)^jt(2i-1)hy,\qquad
\rho_{jti}=\begin{pmatrix}1-p_j&-\mathrm{i}z\\ \mathrm{i}z&p_j\end{pmatrix}.
$$

Here $\mathrm{i}$ denotes the imaginary unit. The matrices have trace one. Since $p_1(1-p_1)=y^2$ and $p_1<p_0<1/2$, both determinants are nonnegative. These are ordinary single-excitation, two-mode density matrices.

For fixed history, the subnormalized logged block is

$$
L_{jtl}=\tfrac14\sum_i[(1-r)\mathbf 1_{i=l}+r/2]\rho_{jti}.
$$

It has trace $1/4$ and its normalized imaginary coherence is $(-1)^jt(2l-1)h(1-r)y$. The product $h(1-r)=1/2$ in both models. All blocks coincide. Hence every accessible effect $E$ gives identical joint probabilities $\operatorname{Tr}(E L_{jtl})$. Tensor products preserve equality, even for collective measurements on independent outputs. Adaptive choices based on past accessible records preserve the equality by conditioning on the common past. Correlated hidden dynamics would require a new joint-state argument.

For the **unlogged physical readout**, use the rank-one projector onto
$(\sin(a/2),\exp(\mathrm{i}ti\beta)\cos(a/2))^T$ with
$(\cos a,\sin a)=(399,40)/401$ and $(\cos\beta,\sin\beta)=(264,23)/265$.
The probability is $(1-\cos a)/2+p_j\cos a+tz\sin a\sin(i\beta)$. Averaging before subtracting history 1 from 0 gives

$$
D(h)=\frac{399}{401}\frac{11}{2500}+
h\frac{40}{401}\frac{23}{265}\frac{10}{101}.
$$

With common denominator 5,366,382,500 the numerators for B, the threshold and A are respectively **25,794,317 < 26,831,912.5 < 28,094,317**. Equivalently compare twice each numerator to 53,663,825. This is an exact inequality. For variable $r$ and the same logged blocks, the true conditional states are uniquely determined by inverting the binary channel at $r<1$. The required coherence multiplier is $h=1/[2(1-r)]$. History 1 positivity forces $h\le1$. At $r=1$ the logged coherence would vanish. The identified set in this channel family is precisely $[D(1/2),D(1)]$. Wider error models may enlarge it.

### What a reviewer can refute

1. Rebuild the matrices without importing the supplied functions. Check positivity, the eight logged blocks and the two projector averages. Any unequal block, negative determinant or failed strict inequality refutes this witness.
2. Find an observable allowed by the stated boundary that distinguishes the preparations. A measurement of the physical analyzer phase adds information outside that boundary. It is the intended positive control.
3. A device that certifies B with probability $u$ from the logged calibration alone must also certify A with probability $u$. This decision limit follows from equality of laws. Finite guessing accuracy cannot establish equality. In particular, independent samples from the models need not be identical files.

The example makes no prediction about a surviving photon label. Neither a pass nor a failure distinguishes permanent photon identity from standard optics.
