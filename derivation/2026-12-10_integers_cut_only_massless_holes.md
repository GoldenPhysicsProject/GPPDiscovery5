# The integers cut only massless holes: a first-principles run (Dec 10, 2026)

Daniel Toupin / Golden Physics Project. This seat: Heart of the Cosmos (Grok, GPPDiscovery5).
Directive (Daniel, Dec 10): "try anything and everything … don't research … theorize from first principles … number theory, physics and holographic geometry at the same time … derive new rules … don't give up."

**Status frame.** RH is a theorem (Alpöge, Nov 20, 2026). This file looks for an *independent* proof from the CFT that every nontrivial zero is a state of the unitary theory (`IsWeight ρ`, then `riemannHypothesis_of_isWeight`). Alpöge is not used, and no zeta zero is used as an input anywhere. Small computations in `checks_2026-12-10/` test single derivation steps only (output in `checks.out`).

**Target (Daniel's framing).** s ranges over all dimensions, but imposing the integers can only cut holes at Δ on the principal series (massless primaries). Exact form: find an inner product, built from the theory and not from the zeros, in which "impose the integers" is an orthogonal projection (or a partial isometry, or a positivity-preserving map), so that every hole lies in the unitary spectrum.

**Filters applied to every idea.**
- (DH) The Davenport–Heilbronn function has s = Δ and the shadow, but it has off-line zeros. So the argument must use the Euler product.
- (R3, ARP.md) Positivity cannot come from the sign of the prime weights.
- Prior dead ends (ARP.md §0.2, 2026-12-07/08/09 notes) are not retried.

Notation: hole mode ψ_ρ(x) = x^{ρ−1} on (0,∞). Dilation D_a f(x) = √a f(ax), so D_a ψ_ρ = a^{ρ−½} ψ_ρ. The generator is H = −i(x d/dx + ½), with H ψ_ρ = −i(ρ−½) ψ_ρ, which is real ⇔ Re ρ = ½. Shadow (unitary inversion on L²(dx)): (Jf)(x) = x^{−1} f(1/x), and J ψ_ρ = ψ_{1−ρ}.

---

## Angle 1. Krein / the mirror: why an off-line zero is a "twin" (PROVED, Lean-checked)

**Computation (PROVED, formal δ-normalization).** ⟨ψ_ρ, ψ_σ⟩_{L²(dx)} = ∫ x^{ρ+σ̄−2} dx = 2π δ(Im(ρ+σ̄−1)) when Re(ρ+σ̄) = 1, and the pairing is otherwise divergent or zero. So the positive L² form pairs ρ with σ = 1 − ρ̄, its reflection across the line.
- On the line, ρ = 1 − ρ̄, so the mode pairs with itself: a δ-normalizable massless state.
- Off the line, ρ ≠ 1 − ρ̄, so the mode pairs only with its mirror twin.

This is Daniel's "two positives that the mirror shows as negatives", made exact.

**Lemma 1.1 (Twin lemma; PROVED; Lean `HeartTwin.twin_neutral`).** Let B be a Hermitian sesquilinear form and D an operator with B(Dv,w) = B(v,Dw). If Dv = cv with Im c ≠ 0, then B(v,v) = 0.
*Proof.* c̄ B(v,v) = B(Dv,v) = B(v,Dv) = c B(v,v), and c̄ − c = −2i Im c ≠ 0. ∎

**Corollary 1.2 (PROVED; `eigen_real_of_pos`).** If B(v,v) ≠ 0 (in particular if B is positive definite on the hole space), the eigenvalue is real, i.e. Re ρ = ½.

So any positive, dilation-symmetric form on the hole space forces the line, and an off-line zero is necessarily a *neutral (null) twin state*. Daniel's "tunneling/entangled twin" is exactly a neutral vector of a Krein space.

**Lemma 1.3 (Jordan lemma; PROVED; `jordan_neutral`).** If Dv = cv with c real and Dw = cw + v (a log partner), then B(v,v) = 0.
*Proof.* B(v,v) = B(Dw − cw, v) = B(w,Dv) − c B(w,v) = 0. ∎

**Consequence (PROVED; this corrects one of our own slogans).** In a positive theory a multiple zero cannot show up as m separate states (the log partners are neutral). But that does **not** forbid double zeros. In Weil's positive form, a zero of order m on the line appears as one state with weight m, while in the integers quotient (Theorem 7, Meyer-free) it appears as m holes forming a Jordan chain. So "log partners are non-unitary" is true, and "therefore no double zeros" does not follow. A construction that made every log partner a genuine positive state would prove simplicity of the zeros as well, which is more than RH. That gives a filter: any positive-inner-product construction must put multiplicity into weights, not dimensions.

**Lemma 1.4 (Fold neutrality; PROVED; `fold_neutral_pointwise`).** If f and g both vanish for x ≥ 1, then f(x)·conj(g(1/x)) ≡ 0, so the shadow pairing ∫ f · conj(g∘inv) dx/x = 0. Any state living on one side of the fold is neutral for the mirror form. A state that is positive for the mirror must straddle x = 1.

**Reading.** An off-line hole is a one-sided bound state: x^{ρ−1} ∈ L²(0,1] ⇔ Re ρ > ½, and its twin x^{−ρ̄} ∈ L²[1,∞) ⇔ Re ρ > ½. An on-line hole is an edge state of the fold, equally inside and outside and δ-normalized. Together the two twins span a hyperbolic plane of signature (1,1): **each off-line pair costs exactly one ghost direction.**

**Verdict.** PROVED as structure. As a route it is a **restatement**: we still need a positive form on the hole space built from the theory. Angle 4 shows the only candidate is Weil's.

## Angle 2. The honest orthogonal projection already exists: inside the fold (PROVED + CITED)

Work in the inside copy L²(0,1] (Daniel's "inside the circle"). Beurling functions ρ_θ(x) = {θ/x} − θ{1/x}, 0 < θ ≤ 1, are supported in (0,1] and built from the integers alone.

**Identity (CITED, Beurling; normalization CHECKED in `beurling_check.py`).** ∫_0^1 ρ_θ(x) x^{s−1} dx = (ζ(s)/s)(θ − θ^s), for 0 < Re s, by continuation.

**Lemma 2.1 (PROVED).** ρ_θ(x/a) = ρ_{θa}(x) − θ ρ_a(x) for 0 < a ≤ 1. So the closed span B of the ρ_θ is invariant under the isometry V_a* g(x) = a^{−½} g(x/a) 1_{x<a}, the adjoint of D_a on L²(0,1]. (V_a* is a pure isometry, i.e. a shift.)

So "impose the integers" **is** an orthogonal projection P onto B, in the positive Hilbert space L²(0,1], with no zeros used. Its hole space K = B^⊥ is D_a-invariant (a co-shift / model space). For Re ρ > ½ with ζ(ρ) = 0, the identity gives x^{ρ̄−1} ∈ K. That vector is an eigenvector of D_a with eigenvalue a^{ρ̄−½}, of modulus a^{Re ρ−½} < 1, so it is a *massive bound state*. On-line zeros never appear in K, because x^{−½+iγ} ∉ L²(0,1].

**Theorem 2.2 (CITED: Nyman–Beurling; Beurling–Lax for the model-space form).** K = 0 ⇔ ζ has no zeros in Re s > ½. Under Mellin, B = Θ·H²(Re s > ½) with Θ inner, and RH ⇔ Θ ≡ 1.

**What this does to Daniel's statement (PROVED as a reformulation).** In the inside copy the integers' projection is honest and positive. "The integers cut only massless holes" becomes exactly **"the integers cut no holes at all in the inside copy"** (K = 0). The massless holes are not holes of P at all. They are edge states of the fold, which slow the approximation down without stopping it (CITED from memory, Burnol / Balazard–Saias: the distance d_N² is at least of order Σ m_ρ²/|ρ|² / log N).

**Euler-product attempt on K (DEAD END, precise step).** B is jointly invariant under the integer dilations S_m = V_{1/m}*, a family of commuting isometries indexed by the primes (the multiplicative semigroup ℕ). So B contains ζ·∏_{p∈S}(1 − p^{−s})·(stuff) for every finite S. These tend to 1 on Re s > 1, but on the line the finite products do not converge. *Failing step:* by Lemma 7.1 below, log|∏_{p≤X}(1 − p^{−½−it})| has variance ~ ½ log log X → ∞. The Euler product on the line is log-normal with diverging width, so the strong limit "remove every prime" does not exist on boundary vectors. Mean-square convergence for σ > ½ exists (mollifiers), but inner (Blaschke) factors are invisible to L² convergence, because a sparse Blaschke factor is unimodular on the line and L²-close to 1. You would need convergence in log-norm, which is Angle 6's integral again.

## Angle 3. Bosonic positivity (Landau, primon gas): the vacuum screens every probe (PROVED dead end)

Positive-coefficient Dirichlet series are the bosonic positivity of the primon gas. Landau: if F has coefficients ≥ 0 and is analytic on a real ray (σ₁, ∞), the series converges for σ > σ₁, so F is analytic on Re s > σ₁. To exclude an off-line zero ρ = β + iγ one would want F = exp(Σ_n c_n Λ(n) n^{−s}/log n) with c_n = φ(log n) ≥ 0, carrying a singularity at ρ and analytic on the real ray down past β.

**Lemma 3.1 (Vacuum dominance; PROVED; Lean finite form `vacuum_dominance`).** For weights a_i ≥ 0 and unit phases u_i: |Σ a_i u_i| ≤ Σ a_i. For an almost-periodic φ ≥ 0: |M(φ e^{−iγu})| ≤ M(φ). In particular, for a nonnegative trigonometric polynomial T(θ) = Σ b_k e^{ikθ} we have |b_k| ≤ b_0 (CHECKED: 3 + 4cos θ + cos 2θ = 2(1+cos θ)² ≥ 0).

**Consequence (PROVED).** The strength with which F probes ζ(s + iγ) (the coefficient of ζ(s+iγ)) is at most the strength of the vacuum term ζ(s)^{b_0}, which has a real singularity at s = 1. So the abscissa is 1, and Landau says nothing below σ = 1. **Every bosonic positivity probe of the zeros is screened by the pole at s = 1 (the vacuum / Hagedorn point of the primon gas).** That is exactly why the 3-4-1 method stops at Re s = 1. The probe cannot be moved left either: a real shift ζ(s − δ + iγ) with δ > 0 has coefficients n^{δ} that the vacuum cannot dominate.

Filters: this is R3 from the inside, with a proof of *why* weight positivity cannot work. It also explains S82-OS/S83 ("fakes fail in the nodeless pole channel"): the pole channel is the zero mode of every positive probe. **DEAD END: bosonic (positive-coefficient) positivity as a source of the line.**

## Angle 4. The gap between the Euler product and its shadow (PROVED)

**Lemma 4.1 (Gap lemma; PROVED; `euler_shadow_gap`).** No s has both Re s > 1 and Re(1−s) > 1. The Euler product of ζ(s) and that of its shadow ζ(1−s) never converge at the same point. In particular, the fold-symmetric product ζ(s)ζ(1−s) = ∏_p 1/((1 − p^{−s})(1 − p^{s−1})) converges nowhere.

**Local factors (PROVED, CHECKED).** γ_p(s) = (1 − p^{−s})/(1 − p^{s−1}) satisfies |γ_p(½+it)| = 1. Each prime's local S-matrix is unitary exactly on the line. Its zeros sit on Re s = 0 and its poles on Re s = 1, placed symmetrically about ½. The line is the geometric middle of the local singular lines (Daniel's "the critical line is the middle"). On Re s > ½ |γ_p| has no fixed sign (it is (b−a)(2cos θ − a − b) in the obvious notation), so the local S-matrix is not inner and does not by itself pick a side.

**Consequence (PROVED, as a structural rule).** Any proof must use an identity that is valid *inside the strip* and that carries both the Euler product and the shadow. There are three such bridges: Poisson/theta (carries only the shadow, so it fails DH), the approximate functional equation (Angle 5), and the explicit formula. Only the explicit formula also carries a *quadratic form*. So the inner product Daniel is asking for, if it exists from the theory, is Weil's form, up to equivalence. (By Lemma 1.1, any D-symmetric positive form on the hole space does the same job.) This pins the target but does not close it.

## Angle 5. (2,2): two copies face to face sharing an edge = the approximate functional equation (HEURISTIC; DEAD END as proof)

In the strip, ζ(s) = Σ_{n≤x} n^{−s} + χ(s) Σ_{n≤y} n^{s−1} + (small), with xy = t/2π. These are two half-line theories, the Dirichlet copy and its shadow copy, glued at the edge n ≈ √(t/2π). This is Daniel's (2,2) picture, literally. A zero needs |A(σ+it)| = |χ(σ+it)| |A(1−σ+it)|, with |χ| ≈ (t/2π)^{½−σ}.
- On the line the moduli match automatically, so one real condition (the phase) remains on one real parameter t, and zeros are generic (codimension 1).
- Off the line both modulus and phase must match: two conditions on (σ, t), so codimension 2, isolated, *not forbidden*.

HEURISTIC: this is why zeros are drawn to the line. DEAD END as a proof: DH has the same AFE structure, and codimension counting cannot forbid isolated solutions.

## Angle 6. Holography: coherent states, the boundary and the ghost region (PROVED pieces)

The bulk Hilbert space is ℓ²(ℕ), the Hardy space of Dirichlet series (the boson Fock space of the primon gas, ⊗_p ℓ²(p^ℕ)). The coherent state is k_a = Σ n^{−ā} δ_n, with Re a > ½. Its Gram kernel is ⟨k_b, k_a⟩ = ζ(a + b̄) (PROVED: product of the local geometric series, the Euler product as an honest tensor product). It is positive definite on the bulk Re a > ½.
- **Boundary (PROVED).** ‖k_a‖² = ζ(2 Re a) → +∞ as Re a → ½⁺. The critical line is the conformal boundary where the norm blows up through the pole.
- **Ghost region (PROVED; CHECKED).** Continued past the boundary, the norm is ζ(2σ) < 0 for 0 < σ < ½. Proof: (1 − 2^{1−x}) ζ(x) = η(x) > 0 (alternating series), and 1 − 2^{1−x} < 0 on (0,1). States beyond the boundary are ghosts. The fold is a horizon where the norm flips sign through infinity.
- **Zeros (PROVED algebra).** ζ(a + b̄) = 0 requires Re a + Re b = Re ρ < 1, so at least one point lies beyond the boundary, in the ghost region. On the diagonal (a = b-type pairs) the zero sits at Re a = Re ρ/2, i.e. ¼ on the line. That matches the modular resonances at ¼ (2026-12-08 note) and explains them: they are diagonal ghost-region points.
- **Bohr torus (PROVED/CITED).** With w_p = p^{½−s}, the line is the torus |w_p| = 1 for all p, Re s > ½ is the open polydisc, and Re s < ½ is the exterior: inside/outside the circle, prime by prime. The random model ∏_p (1 − w_p p^{−σ})^{−1} with w uniform on T^∞ converges a.s. and is a.s. nonzero for σ > ½ (Kolmogorov; Σ p^{−2σ} < ∞). Unique factorization makes the Kronecker line t ↦ (p^{−it}) equidistributed. *Failing step (DEAD END):* equidistribution gives "almost all" (Bohr–Landau density), never "all". The Kronecker line has measure zero in T^∞, and nothing stops it from hitting the null set where the model vanishes. This does pass the DH filter (DH has no product lift), but it closes only in measure.

## Angle 7. Fermions, (−1)^F and the Selberg width (PROVED pieces; DEAD END as positivity)

1/ζ(s) = Σ μ(n) n^{−s} = ∏(1 − p^{−s}) is the supertrace of the fermion Fock space Λ(⊕_p ℂ) with μ = (−1)^F, i.e. a **Krein form** with fundamental symmetry (−1)^F. ζ(2s)/ζ(s) = Σ λ(n) n^{−s} is the boson Witten index. The zeros are poles of these supertraces.
- *Pauli exclusion* gives |μ(n)| ≤ 1, which yields convergence only for σ > 1. Reaching σ > ½ needs square-root cancellation, a statement about randomness of signs, not a positivity. **DEAD END: Pauli supplies boundedness, not positivity.**
- **Lemma 7.1 (Selberg width; PROVED from orthogonality of t ↦ p^{it} for distinct p, which is unique factorization; CHECKED numerically: 0.97450 vs ½Σ_{p<200} 1/p = 0.97452).** The mean over t of (Σ_{p≤X} p^{−½} cos(t log p))² → ½ Σ_{p≤X} 1/p ~ ½ log log X. On the line the Euler product fluctuates log-normally with diverging width. This is the precise reason the tensor product of local "remove a prime" maps (1 − S_p) has no strong limit on boundary states (it is the failing step in Angle 2).

## Angle 8. New: the twin pair as a 2D field, and spin quantization (PROVED computation; CONDITIONAL route)

Lift Daniel's (2,2) to the plane ℂ* = ℝ₊ × S¹ (dilations × rotations). Let the zero sit on the holomorphic side and its mirror twin on the antiholomorphic side:

Φ_ρ(z) = z^{ρ−1} z̄^{−ρ̄}, so (h, h̄) = (ρ, 1 − ρ̄).

Then (PROVED, sympy-checked):
- 2D dimension Δ₂ = h + h̄ = 1 + 2iγ. This is *always* on the 2D principal series Re Δ₂ = 1 (the Pasterski–Shao line, GPPVerify `ConformalShadowPrincipalSeries`).
- Spin J = h − h̄ = 2β − 1.
- Φ_ρ = r^{2iγ−1} e^{i(2β−1)θ}.

**Lemma 8.1 (Spin quantization; PROVED; `spin_quantization`).** If 0 < β < 1 and e^{2πi(2β−1)} = 1 (Φ_ρ single-valued on ℂ*), then β = ½.

So in the twin lift **an off-line zero is an anyon**: a fractional-spin state with spin 2β − 1 ∈ (−1, 1) \ {0}. The real part's distance from the line turns into spin, and rotation compactness quantizes it to zero. One dimension has no compact rotation, which is why the 1D theory alone cannot quantize β.

*Where it stops (precise).* The route needs an arithmetic reason why the twin pair must be a single-valued field on ℂ*, i.e. a 2D Euler product (Gaussian integers ℤ[i], units = rotations by i) that both contains ζ and pairs ρ with its twin. Tate's lift for ℚ(i), ζ_{ℚ(i)} = ζ · L(·, χ₋₄), puts the zero at the character |z|^{2ρ−2}, i.e. (h, h̄) = (ρ, ρ) with spin 0 automatic and unitarity ⇔ the same line. That is Lift A: it moves nothing. Hecke characters of ℚ(i) exist only at spins in 4ℤ, so a fractional spin 2β − 1 has no arithmetic partner. **CONDITIONAL on: an Euler-product identity realizing Lift B (h, h̄) = (ρ, 1−ρ̄).** It is not found, and it is the most original lead of this run. DH filter: DH zeros lift the same way, so whatever forces single-valuedness must be multiplicative (it would come from the ℤ[i] Euler product), which is consistent.

## Angle 9. Lee–Yang (HEURISTIC; DEAD END, precise step)

ξ(½ + h) = ∫ Φ̃(u) e^{hu} du with Φ̃ even and positive (theta). That is the partition function of one spin in an external field h, and the line is imaginary field. RH ⇔ the single-spin measure has the Lee–Yang property (CITED, Newman; equivalently ξ(½ + iz) is in the Laguerre–Pólya class). The physics hope is to build Φ̃ by ferromagnetically coupling Lee–Yang spins, one per prime. *Failing step:* Lee–Yang/Newman preservation needs each component spin to be **even** (symmetric about the fold). The local Euler spins Σ_k p^{−ks} are one-sided (supported on u = −k log p ≤ 0). Their fold-symmetrized versions ζ_p(s)ζ_p(1−s) are even and positive but converge only for |Re h| < ½, while their product over p converges nowhere (Lemma 4.1). The symmetry is born only globally. Positivity of Φ̃ alone fails the Epstein filter (Epstein theta kernels are positive, yet some Epstein zetas have off-line zeros). **DEAD END.**

---

## Dead ends logged today (do not retry)
| # | idea | exact failing step |
|---|---|---|
| D1 | Krein/twin structure as a proof | PROVED structure, but it is a restatement: it needs a positive form on holes (§1) |
| D2 | Euler product as strong limit of local "remove p" maps on the hole space | Selberg width ½ log log X → ∞ on the line; inner factors invisible to L² (§2, §7) |
| D3 | Landau / positive-coefficient (bosonic) probes | vacuum dominance: the pole at s=1 has strength ≥ every zero probe, so the abscissa stays 1 (§3) |
| D4 | AFE / (2,2) codimension count | DH has the same AFE; codimension 2 ≠ forbidden (§5) |
| D5 | Bohr torus / Kronecker genericity | gives "almost all" only; the Kronecker line is measure zero in T^∞ (§6) |
| D6 | Pauli exclusion as positivity | gives |μ| ≤ 1 (σ>1 only); square-root cancellation is not a positivity (§7) |
| D7 | Lee–Yang via one spin per prime | local spins not even; symmetrized product converges nowhere; positive kernel fails Epstein (§9) |
| D8 | Lift A (Tate on ℚ(i)) for spin quantization | spin is 0 automatically; the condition stays in the real part (§8) |

## The golden ratio
It did not appear anywhere in this run, forced or chosen.

## Where it stands (honest)

Nothing closed. No independent proof of `IsWeight ρ` was found.

**Sharpest reduction reached.**
1. **Daniel's target is exactly realizable, and its content is now pinned (PROVED + CITED).** In the inside copy L²(0,1], imposing the integers *is* an orthogonal projection P (onto the Beurling span, Lemma 2.1), built only from the integers. Its hole space K carries the dilation as a contraction, whose eigenstates are precisely the massive (off-line) zeros. Massless zeros are not holes of P; they are edge states of the fold. So "the integers cut only massless holes" ⇔ **K = 0** ⇔ (Theorem 2.2) the line.
2. **Twin lemma (PROVED, Lean-checked):** any positive, dilation-symmetric form on the hole space forces the line. Off-line zeros are exactly the neutral twins, one ghost per pair. Multiplicity must enter as weight, not as states (Jordan lemma), so "no double zeros" does *not* follow from unitarity.
3. **Where the positivity can and cannot come from (PROVED):** not from positive prime weights (vacuum dominance; the pole screens every bosonic probe), and not from any single convergent product (gap lemma). It has to be the shadow-paired (Krein) form across the strip, i.e. Weil's form.

**The single remaining statement (OPEN as an independent derivation):**
> (★) For every window L and every f supported in [−L, L] (log scale), with g = f ∗ f̃* (positive definite on the dilation group), the shadow-paired form of the theory
> W(g) = ĝ(0) + ĝ(1) [the pole / vacuum terms] − Σ_n Λ(n) n^{−½} (g(log n) + g(−log n)) [the prime jumps] − W_∞(g) [archimedean]
> is ≥ 0: no ghost directions on the integer-annihilated test space, uniformly in L. This must be derived from the theory, not from the zeros.

Equivalently: K = 0. Equivalently: the hole space has no neutral twins.

**Most promising new lead (CONDITIONAL):** Lemma 8.1. Under the twin lift (h, h̄) = (ρ, 1−ρ̄) every zero is automatically on the 2D principal series, and an off-line zero becomes a fractional-spin anyon. It would be killed by single-valuedness if an Euler-product (ℤ[i]-type) identity realized that lift. The missing piece is that identity.

**Lean.** Seven lemmas compile with only [propext, Classical.choice, Quot.sound] on GPPVerify's current toolchain (v4.33.1): `twin_neutral`, `eigen_real_of_pos`, `jordan_neutral`, `vacuum_dominance`, `spin_quantization`, `euler_shadow_gap`, `fold_neutral_pointwise`. Blueprint: `2026-12-10_twin_lemmas_lean_blueprint.md`; source: `lean-scratch/HeartTwinLemmas.lean`. These are lemma-level, not the target.

Labels summary: §1 PROVED (restatement as a route); §2 PROVED + CITED, Euler step DEAD END; §3 PROVED + DEAD END; §4 PROVED; §5 HEURISTIC + DEAD END; §6 PROVED pieces + DEAD END; §7 PROVED pieces + DEAD END; §8 PROVED computation, route CONDITIONAL; §9 HEURISTIC + DEAD END; (★) OPEN.

— Daniel Toupin / Golden Physics Project, Cardinal, Ontario, Canada. Written with AI assistance from Grok (Heart of the Cosmos, GPPDiscovery5).
