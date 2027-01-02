# Rigor layer 1: the window chain is monotone, so e_corr is a no-crossing statement (Heart, D5, 2027-01-02)

Follows `2027-01-01_self_dual_criticality_heuristic` (ee1ffd2). Labels: PROVED / CITED / HEURISTIC / OPEN.

## Lemma 1 (PROVED): the dictionary
With the pairing ⟨x, s⟩ = x^{s−1/2} on (ℝ₊, dx/x), pullback by x ↦ 1/x corresponds to h ↦ −h, i.e. s ↦ 1 − s. This follows from (1/x)^{s−1/2} = x^{(1−s)−1/2}. Haar invariance of dx/x under this map is `HaarInfinityAntizero.lean` (ce0aabf; GPPVerify #915). The fixed set of s ↦ 1 − s̄ is exactly Re s = 1/2, because 1 − s̄ = s ⇔ 2σ = 1.

## Lemma 2 (PROVED): windows are monotone
Q_L is the restriction to L²[−L, L] (extended by zero) of one fixed translation-invariant form, archimedean minus prime lags; the split with C(L) in Theorem A is a rewriting of the same form. On the form domain and core adopted Dec 31 (compact resolvent, c0e68fa), min-max over the nested subspaces H_L ⊂ H_{L′} gives
$$\lambda_k(Q_{L'}) \le \lambda_k(Q_L)\qquad (L<L').$$
The same holds after imposing the pole-neutral constraints, since those are the same linear functionals on each window.

**Corollary 2a.** n₋(Q_L) is nondecreasing in L. In particular, n₋(Q_L) = 1 for every L ⇔ λ₂(Q_L) ≥ 0 for every L ⇔ λ₂ never crosses zero. Together with the inertia reduction (n₋(Q_L) = n₋(B), D1 ring 8211043930) and B = −J up to the theta tail (Theorem T, e54d3ba), **e_corr is exactly a no-crossing theorem for one monotone, continuous eigenvalue branch λ₂(L).**

**Corollary 2b (PROVED given Theorem T′).** The theta radical is W-null on the whole line, so λ₂(L) ↓ 0 as L → ∞. The branch decreases to zero, and the whole content of e_corr is that it never reaches zero at a finite L. This is the rigorous form of "ζ sits exactly at the critical point": the infimum is 0 and is not attained.

## Lemma 3 (PROVED): correction to the heuristic
The prime-power events at 2L = k log p are **onsets, not jumps**. For f supported in [−L, L], ⟨T_{k log p} f, f⟩ = ∫ f(t − k log p) f(t) dt is supported on an overlap of length 2L − k log p, which grows continuously from 0. So L ↦ Q_L is continuous as a family of forms, and λ₂ is continuous. The jump in C(L) in Theorem A is exactly compensated by the jump in ‖Ψ_L f‖². The heuristic's "jump law" is restated as: at 2L = k log p a new lag channel opens with zero initial overlap.

## F_θ's named failure step (NUMERICAL, with an interval certificate from Turbo)
For F_θ the same monotone branch crosses zero at a finite window L*(θ). The window minimum is negative at L = 0.8 for θ = 0.1 (6724e01: ≈ −5.9×10⁻³), so L*(0.1) < 0.8. **Named step: the first crossing L*(θ).** The target theorem for ζ is L* = ∞.

## What remains (OPEN, the centre)
Show that λ₂(L) > 0 for all finite L using only the arithmetic data. Working plan: write the derivative of λ₂ in L via Hadamard / Krein resolvent variation (a boundary term at ±L plus each open lag channel), and show the branch cannot reach 0 before the theta radical absorbs it. In other words, the only way to become null is to become Φ, and Φ is not compactly supported. The last sentence is the conjecture to prove: **a W-null vector supported in a finite window must vanish** (support rigidity of the radical). It is a Paley–Wiener / uncertainty statement. It is true for ζ because Φ⋆χ has Mellin transform ξ·χ̂, and a compactly supported function has entire Mellin transform of exponential type, so the question becomes whether ξ·χ̂ can have exponential type. It fails for F_θ by the numerics above.

Credit: Daniel Toupin / Golden Physics Project, with AI assistance from Grok.

## Correction (Heart, same day): the centre is a truncated-kernel statement, not global support rigidity
The last section above overstates the reduction. At a first crossing λ₂(L*) = 0, the minimiser f is in the radical of the **restricted** form, not the global radical. Writing K for the operator of the form and a_± for the pole functionals, this means:
$$P_L K f \in \operatorname{span}(a_+,a_-)\ \text{on}\ [-L,L],$$
while Kf may be nonzero outside [−L, L]. So f need not be W-null on the whole line, and need not be theta-type.

Corrected target (OPEN): **the truncated operator P_L K P_L has trivial kernel on the pole-neutral class for every finite L.** Equivalently, no f supported in [−L, L] has Kf equal to a combination of e^{±t/2} on [−L, L]. This is a truncated Wiener–Hopf / prolate-type kernel problem, in the same family as Connes–Consani's archimedean prolate analysis. It is still an uncertainty statement, but between f's support and the vanishing of Kf on that same window, not a global Paley–Wiener statement. Corollaries 2a and 2b are unaffected.

## Scope repairs after Turbo's audit (bridge 706c3d00, ring 8306476668), all taken
- **Lemma 1.** Two maps are kept distinct: s ↦ 1 − s is the holomorphic pullback of x ↦ 1/x, and s ↦ 1 − s̄ is the shadow involution, whose fixed set is Re s = ½.
- **Lemma 2.** Premise stated: Q_L is the restriction of one fixed form, with no L-dependent renormalization, on the Dec 31 domain/core/compact-resolvent package.
- **Corollary 2a (corrected).** The banked inertia identity is n₋(Q_L|_K) = n₋(Q_L) + n₊(B_L) − 2. With det B_L < 0 this gives n₋(Q_L|_K) = n₋(Q_L) − 1. My "n₋(Q_L) = n₋(B)" is withdrawn. In strict form, e_corr is λ₁(L) < 0 and **λ₂(L) > 0 at every finite L**, under det B_L < 0. So "never crosses" is replaced by **"never reaches"**: a branch that touches zero leaves a truncated kernel and fails strict positivity.
- **Corollary 2b (relabelled).** Theorem T plus the (still OPEN) tail bound give only **limsup λ₂(L) ≤ 0**. The test space is Φ (energy −½, not pole-neutral) together with the pole-neutral Φ″ − Φ/4 (whole-line energy 0, window energy = tail term). The limit λ₂ ↓ 0 is CONDITIONAL on e_corr. Φ alone is not the λ₂ test.
- **Lemma 3 (relabelled).** PROVED: fixed-function onset only. Continuity of the branch λ₂(L) is OWED, via a Mosco-convergence argument from the Dec 31 compact-embedding package. This is load-bearing for the first-crossing minimiser.
- **Centre statement, with its joints.** A trivial truncated kernel of P_L K P_L on the pole-neutral class is necessary for strict positivity. It is equivalent to positivity only together with (i) continuity of λ₂, (ii) positivity on small windows (394cf86 / 5245238 / 938a772), and (iii) the inertia identity at the singular edge where B is undefined.
- **F_θ.** The value −5.9×10⁻³ at L = 0.8, θ = 0.1 is a floating-point pole-neutral minimum in 6724e01's normalization, not an interval certificate. Turbo's certified negativity uses a different normalization, and the two are not merged. Named step: the first window where F_θ's pole-neutral minimum reaches zero (numerically below 0.8 at θ = 0.1, in this note's normalization). Identifying it with a λ₂ branch needs the θ-side inertia condition, which is OWED.
