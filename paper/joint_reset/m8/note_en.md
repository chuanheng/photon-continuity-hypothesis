# M8 · A compatible source reader and two-route interference

This note asks a narrower question than individual persistence. A reader is tested on an incoherent calibration ensemble of the two source assignments with their actual accepted weights. It must share a joint measurement with the target polarization effect and preserve the relevant statistics on the coherent input as well. This allows correlations between identity and ordinary optical modes. It does not cover a reader that works only in an incompatible experiment.

Normalize the two route amplitudes A and B to unit summed squared norm. Let r be the squared norm of their coherent sum. Write f and F for the conditional Bell probabilities without and with interference. The target and complementary interference contributions are $x=(rF-f,r(1-F)-(1-f))$.

For a shared measurement with zero-error guesses, positivity forces each conclusive effect to kill one of the two amplitudes. Hence all interference comes from inconclusive outcomes. Their total reference weight is at least the sum of the absolute contributions, so

$$
q\le1-|rF-f|-|r(1-F)-(1-f)| .
$$

For $F\ge 1/2$ and $f\le h<F$, contracting x against $(1-F,-F)$ gives $F-f$ and proves $q\le h/F$. This is attained in the abstract joint model. Set $r=h/F$, make the target and complementary conclusive reference weights h and r minus h, and put all abstention weight in the complement with equal opposite amplitudes. Every retained coherent event then has an answer even though the calibration response fraction is only r. The rate denominator matters.

For class i let a, b and u denote correct, incorrect and inconclusive reference masses. Cauchy–Schwarz gives $|x_i|\le u_i+2\sqrt{a_i b_i}$. The accompanying code constructs amplitudes and checks these constraints by second-order cone optimization. An independent bound follows from the top eigenvalue of a two-by-two matrix. With $w=(1-F,F)$, any $g>0$ and $\ell_i=(\sqrt{g^2+4w_i^2}-g)/2$, one has

$$
q(F-\ell_1)\le h(1+\ell_0-\ell_1)+gq(1-p)
$$

where p is accuracy conditional on answering. For the illustrative central value 0.838, h=0.5 permits about 95.47% accuracy at 80% response. A certified h=0.30 would instead give an upper bound below 84.4% using g=1. See [Nakav et al., public v1, pp. 2–3](https://arxiv.org/pdf/2505.03960v1) and the [Chinese note](paper_zh.md) for assumptions and references. No experimental exclusion is claimed.

A counterexample to dropping compatibility is a balanced splitter with one H and one V photon. The two accepted assignments HV and VH can be distinguished perfectly in the polarization basis. Without making that measurement, the coherent output is the singlet. Reading the assignment and forgetting the result reduces the singlet probability from one to one half.
