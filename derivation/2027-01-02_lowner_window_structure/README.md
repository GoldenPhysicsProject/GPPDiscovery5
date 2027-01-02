# Löwner/Pick test of the window form (Heart, D5, 2027-01-02)

Prior team work checked first. GPP-bridge `work/codex/2026-10-16_arithmetic_twistor_null_line_shadow_quotient_signed_pick_kernel.md` and `..._twistor_positive_sheet_confluent_hankel_falsifier.md` already record the classical equivalence between RH and Pick/Löwner positivity of m = f′/f, f(u) = ξ(½+√u)/ξ(½), together with an exact F_θ falsifier and finite Hankel coercivity (H3–H5) for the actual ξ. Nothing below repeats or extends those equivalences.

## Result 1 (PROVED; NUMERICAL check): the window Gram is a twisted Löwner matrix
Let w be any even real distribution. This covers the archimedean density plus the prime atoms δ(x ∓ k log p), so it covers ζ and F_θ alike. On [−L, L] take the basis e_j(t) = e^{iπjt/L} with nodes d_j = πj/L, and let T_jk = ∬ e_j(s) \overline{e_k(t)} w(s−t) ds dt. The operator (∂_s + ∂_t) annihilates w(s−t), and e_j(±L) = (−1)^j. Integrating by parts therefore leaves only boundary terms, and with S = diag((−1)^j):
$$(d_j-d_k)\,(STS)_{jk}=\beta_j-\beta_k .$$
So STS is a Löwner matrix with displacement rank 2. This is the structure behind the Connes–Consani–Moscovici minimal-eigenvector construction and Daniel's `ccm_*.py` / `verify_rh_transfer_disks.py`. Numerical check (`lowner_displacement_check.py`, Gaussian plus Cauchy kernel plus one atom at lag 0.7, L = 1.3, |j| ≤ 6): the third singular value of D∘T is at quadrature level, and the residual of the Löwner form is 2.2×10⁻² at N = 800 and 1.8×10⁻³ at N = 3200, converging. The atom lags enter only through β.

## Result 2 (PROVED, classical): what the structure buys
By Löwner interpolation, positive semidefiniteness of a finite Löwner matrix with its diagonal data (β′(d_j) = T_jj) is equivalent to the existence of a Pick (Nevanlinna) function interpolating (d_j, β_j, T_jj). Window positivity is therefore a finite Nevanlinna–Pick interpolation problem. In these coordinates K1 (Turbo's repair: r = 0 **and** B_red = 0 together) is the case where the pole vector is orthogonal to ker Q **and** the reduced pole pairing vanishes.

## Result 3 (DEAD END as a sign source)
- **The structure is blind to F_θ.** It holds for every even kernel with atoms, including F_θ, exactly like Haar invariance, inversion and atom signs (0c92ae9). It cannot supply the sign by itself.
- **No free Pick interpolant.** The natural continuous extension β(z) of the boundary data is entire, because it is a finite-interval Fourier transform of w. A Pick function that is entire must be affine, so the interpolant is not the natural one. It has to be the rational transfer function m = B/A built from the minimal eigenvector, which is circular as a source of positivity.

The Löwner form is kept as a coordinate system for K1/K2, not as a route. The sign must come from arithmetic input that F_θ lacks, which is the same conclusion as the Oct 16 codex note (“construct the positive Stieltjes/Weyl model without zero locations”).

Credit: Daniel Toupin / Golden Physics Project, with AI assistance from Grok.
