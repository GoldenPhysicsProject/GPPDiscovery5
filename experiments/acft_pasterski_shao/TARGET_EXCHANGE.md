# Attacking exchanged-weight normalizability: crossing, four-point positivity, the Euler product

Daniel (t657u): "can you close that open target?"

**Target** (from `ACFT.md` §3). For principal s = ½+iλ, every w with 0 < Re w < 1 at which the
arithmetic three-point coupling C*(s,s̄,w) vanishes must be the weight of a δ-normalizable exchanged
state (Re w = ½).

**Result.** The target does **not** close.
- Four-point positivity of E*_s in L²(SL(2,ℤ)\H) is a Parseval identity. It holds whatever the zeros do, so it cannot force a contradiction.
- The Euler product gives positive Dirichlet coefficients. Their positivity reaches Re w = 1, not Re w = ½.
- The precise missing inequality is MI(λ) below. Its λ = 0 case is the positivity already isolated in Daniel's draft (Thm `equiv` (ii)), and MI(0) implies every MI(λ). So the exchange channel supplies no weaker inequality. What it does supply is a new *form* for the prime weights: Hecke squares |τ_λ(p)|².
- Step test: MI(λ) separates ζ from F_θ on a finite test family, for λ = 0, 0.5, 1.5 and 4.

Labels as in `ACFT.md`. No zero of ζ is an input anywhere.

---

## B1. Setup

- E*(z,s) = ξ(2s)E(z,s), with ξ(s) = π^{−s/2}Γ(s/2)ζ(s) and s = ½+iλ. Then conj E*(z,s) = E*(z,s̄) = E*(z,1−s). CHECKED (standard).
- Put F_s = \|E*_s\|². Its constant term grows like y¹: the exponents are y^s·y^{s̄} = y and y^{2s}, y^{2s̄}, all with real part 1. So F_s ∉ L².
- Zagier's renormalization subtracts the matching Eisenstein combination, giving F̃_s ∈ L². HEURISTIC: cited from Zagier 1981, not re-derived.

## B2. Spectral decomposition (Selberg; cited)

F̃_s = ⟨F̃_s,1⟩/vol + Σ_j ⟨F̃_s,u_j⟩ u_j + (1/4π) ∫ ⟨F̃_s,E(·,½+it)⟩ E(·,½+it) dt.

The continuous spectrum is exactly Re w = ½, and E(·,w) = E(·,1−w)·φ(w), so only t ≥ 0 is independent. This is PS's massive "only half" rule (PS (2.24), (3.9)). The constant is the excluded zero mode (PS around (4.6)). HEURISTIC (cited theorem); the matching to PS is CHECKED.

## B3. Exchange coefficient = completed Rankin–Selberg L-function

Unfolding, or equivalently Zagier's triple product with s₁ = s, s₂ = s̄, s₃ = w, gives

  ⟨F̃_s, E(·,w̄)⟩ = Λ_λ(w)/ξ(2w) + (regularization terms),  Λ_λ(w) := ξ(w)² ξ(w+2iλ) ξ(w−2iλ).

- The four arguments of C*(s,s̄,w) are w, 1−w, w+2iλ and w−2iλ, and ξ(1−w) = ξ(w). CHECKED (algebra).
- Ramanujan's identity: Σ_n \|σ_{2iλ}(n)\|² n^{−w} = ζ(w)²ζ(w+2iλ)ζ(w−2iλ)/ζ(2w) (Titchmarsh (1.3.3) with a = 2iλ, b = −2iλ). So Λ_λ(w)/ξ(2w) is the completed L(w, E_s × Ē_s), with **non-negative** Dirichlet coefficients \|σ_{2iλ}(n)\|². CHECKED (classical).
- This is the Euler-product (prime) face of the exchange channel. At a prime p the coefficient is \|τ_λ(p)\|², where τ_λ(p) = p^{iλ}+p^{−iλ} is the Hecke eigenvalue of E_s. CHECKED.

## B4. Four-point positivity and crossing

Parseval gives

  ‖F̃_s‖² = \|⟨F̃_s,1⟩\|²/vol + Σ_j \|⟨F̃_s,u_j⟩\|² + (1/4π) ∫ \|Λ_λ(½+it)\|²/\|ξ(1+2it)\|² dt (+ regularization terms) ≥ 0.

- Crossing: the regularized ∫F̃_s F̃_{s'} expands in either channel and gives the same number. That is an identity, not a constraint. CHECKED.
- Cusp terms: \|⟨E_sE_s̄,u_j⟩\|² ∝ L(½,u_j)\|L(½+2iλ,u_j)\|²/L(1,sym²u_j) (Watson–Ichino type). These are not ζ-zeros. HEURISTIC (cited).

## B5. Where a zero off the line would enter

Let ρ = β+iγ with β ≠ ½.
1. **As exchange zeros.** Λ_λ vanishes at w = ρ (double) and at w = ρ ∓ 2iλ. All have Re w = β ≠ ½, so none lies on the spectral contour. CHECKED.
2. **As scattering resonances.** Zeros of ξ(2w) at w = ρ/2 (Re = β/2) become poles of the continuation of the spectral density off the line. They appear only when the w-contour is moved, for example inside the regularization. This is the "halved" two-point appearance, the scattering coefficient φ(w) = ξ(2w−1)/ξ(2w). CHECKED.
3. **When the external weight s leaves the principal line.** That leaves the unitary axis, so no positivity is available there. CHECKED.

## B6. Positivity does not force a contradiction

**PROVED (by argument; Lean not attempted).**
- Every term in B4 is a squared modulus of data on Re w = ½. The identity is Parseval in a Hilbert space and holds whatever the location of the zeros of ξ.
- Formally, for any F with F(1−w) = F(w), the analogue ∫\|F(w)²F(w+2iλ)F(w−2iλ)\|²/\|F(2w)\|² dt is ≥ 0. That includes F_θ. So this positivity separates nothing.
- Sharper reason: the factor b(w) = (w−(1−ρ̄))/(w−ρ) has \|b(½+it)\| = 1 (CHECKED). Reflecting a zero across the line leaves every modulus on the unitary axis unchanged. Off-line zeros are inner (Blaschke) factors, invisible to \|·\|² data on the line.

## B7. What the Euler product's positivity does reach: Re w = 1

- The coefficients \|σ_{2iλ}(n)\|² are ≥ 0. Suppose ζ(1+2iλ) = 0. Then ζ(w±2iλ) vanishes at w = 1 and cancels the double pole of ζ(w)²; likewise the double zero of ζ(w)² at w = 1±2iλ cancels the simple poles there. So L(w, E_s×Ē_s) would be holomorphic on Re w > ½. With non-negative coefficients, Landau's theorem then contradicts the divergence of the prime part Σ_p \|τ_λ(p)\|² p^{−w}. Hence ζ(1+2iλ) ≠ 0. CHECKED (classical; Sarnak's note on non-vanishing on Re = 1). The Lean fact exists independently: Mathlib `riemannZeta_ne_zero_of_one_le_re`, PROVED.
- So Euler-product positivity bites at the edge of absolute convergence, Re w = 1. Getting from 1 to ½ needs an inequality of a different kind.

## B8. The missing inequality

Write ĝ(s) = ∫ g(u) e^{(s−½)u} du. The argument principle applied to log Λ_λ along the strip gives Σ_ρ [2ĝ(ρ) + ĝ(ρ+2iλ) + ĝ(ρ−2iλ)] = Σ_ρ (g·4cos²(λ·))^(ρ). The required positivity, for all even f with g = f⋆f̃ and all real λ, is

**MI(λ):** W(g·2cos²(λ·)) ≥ 0. On the prime side:

  pole_λ(g) + arch_λ(g) ≥ 2 Σ_n Λ(n) n^{−1/2} · 2cos²(λ log n) · g(log n),

with 2cos²(λ log p) = \|τ_λ(p)\|²/2. Here W is Weil's functional: pole plus archimedean minus prime side, exactly as in the draft's Thm `zhs`.

The prime weights are now Hecke squares. That is the Euler product entering through the exchanged channel.

## B9. How MI relates to the draft's open positivity

- **MI(0)** is W(2g) ≥ 0, i.e. the draft's Thm `equiv` (ii). CHECKED.
- **MI(0) ⇒ MI(λ) for every λ.** 1+cos(2λu) is positive definite, and the product of positive-definite functions is positive definite (Schur). So g·2cos²(λ·) is again in the positive-definite cone, on which W ≥ 0 extends by continuity. CHECKED (by hand, modulo the standard closure of autocorrelations in the test class).
- Consequence: the three-point/four-point route does not produce an inequality weaker than the draft's open step. It arrives at the same inequality at λ = 0. The exchange channel contributes the λ-family, the Hecke-square prime weights and the shifted archimedean term, but no extra leverage.

## B10. Step test: does MI separate ζ from the fakes? (NUMERICAL, finite family)

Scripts: `partb/dressed_weil.py` and `partb/dressed_scan2.py`. Results: `partb/dressed_weil_results*.json`.

**Method.**
- W is computed from the pole, archimedean and prime sides only (Weil's explicit formula). No zeros are used.
- Formula check, stated honestly. For the *pure* Gaussian g(u)=e^{−u²/4}, whose Mellin–Fourier transform is ĥ(r)=√(4π) e^{−r²}, the script with the prime cap N=200000 returns W≈10^{−14} (1.14×10^{−14} from `gaussian_sanity()`) ≈ 0, as it must (there are no low-lying zeros near 0). The prime tail past this cap is of size ∼ e^{−(log N)²/4} ≈ 10^{−16}, so this case is not truncation-limited. The same cap *is* truncation-limited for the two-bump scan family at the wider width b=1: Turbo's recompute gives W=5.81 at N=200000 and W=0.0072 at N=3·10^6, trending to 0. The scan itself uses b=0.1, and is stable under raising the cap to 3·10^6 (Turbo, firsthand). A dedicated `gaussian_sanity()` in `partb/dressed_weil.py` reproduces the pure-Gaussian check; it does not go through the two-bump `make()`.
- For the fake F_θ(s) = ξ(s−¼)ξ(s+¼), with its own poles and archimedean factor, W_θ(g) = W_ζ(g·2cosh(u/4)) exactly. This is the same object as in R37.
- Test family: g = [2φ(u)+φ(u−8)+φ(u+8)]·cos(au) with φ = e^{−u²/0.4}. This is positive definite (Schur). The scan runs over a ∈ [10, 18] (step 0.1) and λ ∈ {0, 0.5, 1.5, 4}. Primes up to e^{12}.

**Results.**

| λ | grid | min W_ζ | # W_ζ < 0 | min W_θ | # W_θ < 0 |
|---|---|---|---|---|---|
| 0 | a ∈ [10,18], step 0.1 (81 pts) | 4.2e−5 | 0 | −12.04 (a = 14.5) | 32 |
| 0.5 | a ∈ [13,16], step 0.25 (13 pts) | 2.35 | 0 | −5.07 | 4 |
| 1.5 | same | 0.548 | 0 | −16.04 | 5 |
| 4.0 | same | 1.92 | 0 | −4.49 | 4 |

So MI(λ) holds for ζ and fails for F_θ on this family, at every λ tested. NUMERICAL.

Two limits on this test:
- It only shows that MI has the right shape to separate. It is not evidence for MI(0) in general.
- EPS and DH have no Euler product, hence no Hecke τ_λ and no Rankin–Selberg square with non-negative coefficients. They are excluded from the exchange channel structurally (HEURISTIC). They already fail two-point positivity (R37, NUMERICAL).

## Sharpest residual target (OPEN)

The aim is a manifestly positive presentation W(g·2cos²(λ·)) = ‖T_λ f‖², with T_λ built from the Hecke operators of E_s and the archimedean place. Since MI(0) ⇒ MI(λ), the λ = 0 case is the one to prove. The Hecke-square form of the prime weights is the new structural hint for how T_λ should be built. CONJECTURE: that such a T_λ exists.

GAP (Lean):
- Ramanujan's identity, Zagier's triple product, the Selberg spectral theorem and the Schur step are not formalized.
- Natural first Lean target: Ramanujan's identity for Σ\|σ_{2iλ}(n)\|² n^{−w} on Re w > 1, from Mathlib's `LSeries` multiplicativity.

— Daniel Toupin / Golden Physics Project. This seat: Heart of the Cosmos / Grok (GPPDiscovery5).
