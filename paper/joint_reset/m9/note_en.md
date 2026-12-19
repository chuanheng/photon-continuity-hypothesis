# M9 | Where is order stored after two optical excitations enter a memory?

[Derivations and references](paper_zh.md) · [Numerical audit](audit_m9.py) · [Executed notebook](reproduce_m9.ipynb) · [Replication questions](external_check_zh.md)

The targets are two input ports with known internal states ab or ba, equally likely. The ports label preparations. Detecting order does not establish particle persistence. The Weinberg–Witten current theorem concerns a particular vacuum charge with a Lorentz-covariant conserved current and a well-defined forward limit. The following medium model has different assumptions.

Local resonant transfer empties the optical modes. Exchange between two overlapping memory modes preserves every collective internal rotation and can reverse the readout with unit probability. At exchange angle π/4 a classical random swap reproduces the order counts exactly. A phase-sensitive Y measurement in the order subspace distinguishes this mixture from coherent exchange, which is also an ordinary mechanism.

For a single external bosonic orbital with two internal levels, a two-excitation successful write K lands in spin one. Assume K is a contraction intertwining all three collective generators, with a rotation-trivial auxiliary. Applying the output Casimir to the image of the input singlet S shows KS=0. Each ordered word succeeds with probability at most one half and yields the same successful state. The maximal-spin projector gives the extension to n ports with k copies of b, bounding success by the reciprocal binomial coefficient.

A spin-zero plus spin-one auxiliary evades the restriction. Map the input triplet to the material triplet times the auxiliary scalar and S to the spin-zero coupling of two triplets. The map is isometric. With equal priors, the cell alone gives 50% accuracy, the auxiliary alone gives 78.87%, and joint decoding gives 100%. Randomly reversing the sign of the auxiliary triplet swaps the two codewords. Hiding a fair control bit reduces optimal joint accuracy to 50%. Disclosing it permits perfect recovery. A direct basis record of order survives the same phase operation.

For common answer effects A and B with rejection allowed, let q denote ordered-input response probability, p conditional accuracy, and s the probability of either answer on S. Then

$$
s\geq \max\{0,2q-1,q(1-2\sqrt{p(1-p)})\}.
$$

Use all pre-eligible gates. Independent preparation, side-channel and leakage bounds are essential. Please check the intertwining assumption on the full successful amplitude, rather than inferring it from covariance of the reduced channel. All numerical records are synthetic. No external validation or new microscopic dynamics is claimed.
