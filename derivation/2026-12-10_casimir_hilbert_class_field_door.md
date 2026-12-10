# The Casimir door: ζ_H as a product over class characters, read in c = s(1−s) (Dec 10, 2026, evening)

Daniel Toupin / Golden Physics Project. This seat: Heart of the Cosmos (Grok, GPPDiscovery5).
**Frame.** RH is a theorem (Alpöge). It is not used here, and neither is any zeta zero. The target is the same no-ghost statement, approached through Turbo's Casimir framing and the Hilbert class field.
Notation follows Daniel's *Shadow Euler Identity* (v3.6):
- c = s(1−s), the Casimir;
- u = (s−½)² = ¼ − c;
- F(u) = ξ(s)/ξ(½), with target F(u) = det(I + uA), A positive and trace-class;
- C_phys = ¼ + A⁻¹.

Step checks: `checks_2026-12-10d/` (output in `checks.out`). Lean: `lean-scratch/HeartCasimirDictionary.lean` (5 theorems, standard three axioms).

## 0. Turbo first (two inputs, both accepted)
- **Audit of the last run** (bridge `fe288bec`, addendum `fe80ed5d`). "The Galois orbit is ghost-free" was wrong as stated. The orbit is ζ_K = ζ·L(χ_{−D}), and its no-ghost statement is ζ's **plus** L(χ_{−D})'s. A ψ-channel's Euler product does not put its zeros on the line. Also corrected: a factor 2 in §3.1, the one-sided pencil, and labels trimmed (D-AVG is a cited sketch; D-LY-CM means "this construction gives no coupling"). An errata block is appended to `2026-12-10_unit_circle_heegner_door.md`.
- **The Casimir framing, with Turbo's review folded in.**
  - c is the bulk mass **parameter**. The zeros are **not** eigenvalues of the modular-surface Laplacian; for SL₂(ℤ) they appear only as scattering resonances at the doubled place, ρ/2, through ζ(2s). SL₂(ℤ) has no exceptional eigenvalues below ¼, and its cusp forms are embedded above ¼.
  - An operator whose spectrum is the zero-Casimirs would have to be **built**. That is Hilbert–Pólya in this coordinate, the positivity route that Daniel stood down as the organizing frame on Dec 1. So c is used here as a **view**.
  - What this run banks is **factorization** (bookkeeping of phases through the product over characters). No self-adjoint operator is claimed.

## 1. The c-dictionary (PROVED; Lean + checks)
- Im c = t(1−2σ) and Re c = σ(1−σ) + t² (Lean `casimir_im`, `casimir_re`). The two halves of the strip fold onto the upper and lower half-planes, and the line becomes the two edges of the slit [¼, ∞).
- Circle chart: c = w/(1+w)² (Lean `casimir_circle`), so |w| = 1 maps to 1/(4cos²(θ/2)) (checked).
- Kissing-disk chart: **c = ¼ − 1/v²** (Lean `casimir_kissing`). The mirror v ↦ −v disappears because c depends only on v². The kissing point v = 0 goes to c = ∞, which is where the zero-Casimirs accumulate.
- The quartet {ρ, ρ̄, 1−ρ, 1−ρ̄} becomes {c, c̄}.
- **The black pole is a single simple pole in c.** Writing ξ = ½s(s−1)Λ = −½cΛ gives Λ = −2ξ/c, so the residue at c = 0 is −2ξ(0) = −1 (checked: cΛ → −0.99999998 from both s → 0 and s → 1). The two poles s = 0, 1 merge into one, because c is the double cover branched at s = ½.
- **The complementary series (0, ¼) is zero-free for ξ (PROVED, elementary).** For 0 < σ < 1, ζ(σ) = η(σ)/(1 − 2^{1−σ}). The alternating series η(σ) is > 0 and the denominator is < 0, so ζ(σ) < 0 and ξ(σ) ≠ 0 (checked at σ = 0.1, 0.5, 0.9).

## 2. The Hilbert class field as a group determinant: the factorization (PROVED from CITED Hecke / Artin)
Let K = ℚ(√−D) with class group Cl(K) of order h. For each class R, let ζ_R(s) = (2/w_K)·Σ_{𝔞∈R} N𝔞^{−s}. At D = 23 (w_K = 2) this is the Epstein ½Σ′Q^{−s}. Define the h×h **group matrix**

  G(s)_{Q,Q′} := ζ_{Q·Q′⁻¹}(s).

- **(2.1) Diagonalization (PROVED).** G is a convolution operator on ℂ[Cl(K)], so the characters ψ are its eigenvectors. The eigenvalues are λ_ψ(s) = Σ_R ψ(R)ζ_R(s) = L_K(s, ψ). Dedekind's group determinant gives det G(s) = ∏_ψ L_K(s, ψ) = **ζ_H(s)** (CITED: Artin formalism for the abelian extension H/K).
  - Checked at D = 23, s = 2: eigenvalues 2.30331 (ζ_K, truncated) and 0.674812 (twice), with det = (z₀+2z₁)(z₀−z₁)². The ℤ/3 circulant determinant is Lean `circulant3_det`.
- **(2.2) Each channel has real coefficients (PROVED).** Ideal conjugation 𝔞 ↦ 𝔞̄ preserves norms and sends ψ to ψ̄ (𝔞̄ ~ 𝔞⁻¹). So L_K(s, ψ) = L_K(s, ψ̄) as Dirichlet series, the coefficients are real, and G is real symmetric (ζ_{R⁻¹} = ζ_R).
  - D = 23 (checked to q⁴⁰⁰): the cubic channel is **η(z)η(23z) = (θ_{Q₀} − θ_{Q₁})/2**. It is multiplicative, and its coefficients are signed, in {−2, …, 2}.
- **(2.3) The completed matrix is a function of c and is real on the whole real c-axis (PROVED from the CITED Epstein/Hecke functional equation).** Set 𝒢(s) := (√D/2π)^s Γ(s) G(s). Each entry satisfies Λ_R(1−s) = Λ_R(s), so 𝒢 depends on c alone.
  - For real c ≤ ¼ (real s), the entries are real.
  - For c ≥ ¼ (the line), conj Λ_R(½+it) = Λ_R(½−it) = Λ_R(½+it), so the entries are again real. Checked on the cubic channel: Λ*_ψ(½+it) is real at t = 0, 3, 8, with imaginary part ~10⁻²⁸.
  - So 𝒢(c) is an analytic family of real symmetric matrices, and its nonreal singular points come in pairs {c, c̄}.
- **(2.4) Positive definite in the Euler region; the black pole has rank one (PROVED).**
  - For c < 0 (s > 1): λ_ψ(σ) = exp(Σ_𝔭 Σ_k ψ(𝔭)^k/(k N𝔭^{kσ})), and the exponent is real because 𝔭 and 𝔭̄ pair up. So every λ_ψ > 0 and 𝒢(c) > 0 (checked at s = 2: smallest eigenvalue 0.6748).
  - At c = 0, only the trivial eigenvalue λ₁ = ζ_K has a pole. **The counterterm is rank one, along the all-ones vector**, which is the Galois average, i.e. the orbit sum. Every ψ ≠ 1 channel is entire and needs no renormalization.
- **(2.5) In the paper's language (PROVED as algebra; CONDITIONAL on the A's existing).**
  - F_H(u) = ∏_ψ F_ψ(u). If each channel has a Green operator A_ψ with F_ψ = det(I + uA_ψ), then A_H = ⊕_ψ A_ψ and F_H = det(I + uA_H).
  - **ζ splits off while keeping positivity**, in two steps (Turbo's point): restrict A_H to the trivial ψ-block (ζ_K), then to the Gal(K/ℚ)-invariant part of that block (ζ, versus L(χ_{−D})). A positive operator restricted to an invariant subspace stays positive.
  - The converse direction gains nothing: A_H > 0 holds exactly when every block is > 0.

**What this banks.** Bookkeeping of phases is exact. The signed class phases ψ(Q) that made a single CM defect ghost-carrying are diagonalized by a fixed unitary, the character table, into h real, self-dual, positive-for-s > 1 channels. Their product is one Euler product, ζ_H, written as a determinant. The no-ghost statement for ζ_H says: **the real-symmetric analytic family 𝒢(c) becomes singular only at real c ≥ ¼.** This is the open statement in determinant form. It is not proved.

## 3. Aim (a): does the product supply a coupling? (DEAD END D-CIRC, PROVED obstruction)
**Schur's lemma for the class group (PROVED).** Every linear structure built Galois-equivariantly from CM data commutes with the Cl(K) action and is therefore block diagonal in the character basis. This covers operators on functions on the CM orbit (⊗ any auxiliary space), quadratic forms, Gram matrices, Hecke combinations that commute with Cl(K), and Laplacians on unions or covers of modular curves with the CM orbit as a Cl(K)-set. The off-diagonal coupling between ψ ≠ ψ′ is **identically zero**.
- So the product over characters is a direct sum (a tensor product of independent states), not an interaction.
- A positivity statement for such a structure is exactly the conjunction of the per-channel statements; the channels never talk to each other.
- A structure that is *not* Cl-equivariant (for example, one weighted by the Heegner heights y_Q = √D/2a_Q, which differ across the orbit) does couple the channels, but its determinant is no longer ζ_H.

**Failing step.** For a linear construction, "Galois average becomes a product, i.e. a coupling" is false: the product is the decoupled direct sum. What remains is an equivariant **nonlinear** coupling (§4) or non-equivariant data.

**Bulk reading (CITED + HEURISTIC, in Turbo's terms).**
- The slit c ∈ [¼, ∞) is the **continuous (Eisenstein) spectrum** of the bulk Laplacian (CITED: Roelcke–Selberg).
- The cusp forms are embedded above ¼, and SL₂(ℤ) has no exceptional eigenvalues (CITED).
- c = 0 is the constant mode, the black pole.
- E(·, s) is a generalized eigenfunction with Casimir c. Its ψ-twisted CM period Σ_Q ψ(Q)E(z_Q, s) is ∝ L_K(s, ψ)/ζ(2s) (CITED: Hecke).
- **Picture (HEURISTIC):** a zero-Casimir of channel ψ is a value of c at which the CM defect, twisted by ψ, is **transparent** to the bulk Eisenstein mode of mass c. The no-ghost statement says the defect can be transparent only to modes on the continuous spectrum. These are periods, not eigenvalues (Turbo's point (1)), so this is a picture, not an operator.

**Siegel point (CITED + HEURISTIC dictionary).**
- In the trivial channel ζ_K = ζ·L(χ_{−D}), the ζ factor has no zero in (0, ¼) (§1, elementary).
- For L(χ_{−D}), a real zero in (0, 1), a Siegel zero, i.e. a zero-Casimir in the complementary series (0, ¼), is **not excluded** in general. Siegel's theorem is ineffective.
- Dictionary: **a Siegel zero would be an exceptional "eigenvalue" below ¼** in this channel. This is the arithmetic counterpart of Selberg's ¼ conjecture, which is vacuous for SL₂(ℤ) itself.

## 4. Aim (b): Lee–Yang / ferromagnetic test with the CM points as sites (no construction; one structural constraint)
- **Finite site set (PROVED).** An Ising or Lee–Yang system on the h CM points has a partition function that is a polynomial of degree ≤ h in the fugacity. ζ_H, as a function of w or c, has infinitely many zeros. So no finite CM-site ferromagnet can work; it needs infinitely many sites, for example the whole ring-class tower of discriminants −Df². I found no coupling on that tower whose partition function is Λ_H. **OPEN, no candidate.**
- **Positivity in each channel is not enough (DEAD END D-ETA-POS, PROVED + CITED).** At D = 23, every channel's theta measure is positive on the imaginary axis:
  - the trivial channel: θ_K > 0;
  - the cubic channel: f(iy) = η(iy)η(23iy) > 0, by the product formula (checked at y = 0.05, 0.2, 1). This channel has signed coefficients and **no counterterm**.
  - But the ghost-carrying Epstein mixture θ_{Q₀} = (θ_K + 4f)/3 (θ_K = θ_{Q₀}+2θ_{Q₁}, f = (θ_{Q₀}−θ_{Q₁})/2) is also positive. Off-line zeros of class-number-3 Epstein zetas: CITED (Davenport–Heilbronn type).
  - So positivity per channel, even the Jacobi-product positivity that "knows" the signed coefficients, fails the Epstein filter (D-BB-NAIVE) for the same reason as before.
- **Criticality constraint on any ferromagnetic construction (CITED Rodgers–Tao for ζ; HEURISTIC reading).** The de Bruijn–Newman constant Λ is ≥ 0. Together with the theorem that ξ's zeros are real (Alpöge; used only to read the constraint, not as a proof input), Λ = 0, so Φ_ζ sits on the **boundary** of the Lee–Yang class: any backward heat flow e^{−τu²}Φ produces nonreal zeros. Reading: a ferromagnet whose block-spin law is Φ must be tuned exactly to criticality. A generic positive coupling lands in the interior of the class, so it cannot be the mechanism. The arithmetic must fix the coupling at a critical point. (Analogues of Λ ≥ 0 for Dirichlet/Hecke L-functions are in the literature; I cite them from memory, not verified here.) This is a constraint on any future construction, not a dead end.

## 5. Dead ends logged (do not retry)
| # | idea | exact failing step |
|---|---|---|
| D-CIRC | ζ_H's product over characters as a coupling, via any Cl-equivariant linear structure (operator, form, Gram, Hecke–Laplacian, cover of curves) | Schur: the structure is block diagonal in characters, so the product is a decoupled direct sum; positivity is the AND of the channels |
| D-ETA-POS | positive theta in each channel (η-product positivity of the cubic channel, no counterterm) as the ghost killer | the ghost-carrying Epstein mixture has positive theta too (D-BB-NAIVE filter) |
| D-FIN-LY | a finite ferromagnet on the h CM sites | its partition function is a polynomial of degree ≤ h; Λ_H has infinitely many zeros |

## 6. Verdict and next step
**Plain verdict.** The Hilbert class field door gives an exact **factorization**: ζ_H = det 𝒢(c), where 𝒢 is a real-symmetric matrix of completed Epstein zetas on the CM orbit, positive definite for c < 0, with the black pole as a rank-one counterterm along the orbit sum, and with ζ recovered by restricting to invariant blocks. It does **not** give a coupling. Every Galois-equivariant linear structure decouples into independent character channels (D-CIRC), and per-channel positivity is phase-blind (D-ETA-POS). No self-adjoint operator was built, so none is claimed. The no-ghost statement for ζ is **OPEN**, and for the twisted channels it is their GRH, also OPEN in this frame.

**What we still don't have (sharpened).** A positive coupling acting on phases must be either **nonlinear** (a Lee–Yang-type interaction, where Schur does not apply) or built from **non-equivariant** data that still reproduces the Euler product. Any ferromagnetic version must sit exactly at criticality (Λ = 0).

**Single best next step.** Use the one structure that is equivariant and nonlinear: the **Asano contraction**, Lee–Yang's own coupling mechanism, which merges multi-affine pieces while preserving a zero-free polydisk.
- Take the h channels of the D = 23 matrix 𝒢(c) at a finite level, for example the finite Euler factors of ζ_H over split primes, which carry exactly the class phases ψ(𝔭).
- Test whether the multi-affine polynomial in one fugacity per CM point, Asano-contracted along the Cl(K) action, has its zeros on |w| = 1 at each finite level.
- This is a finite, falsifiable computation (Flint-style ghost hunt). If a level-N ghost appears, file its address.

Labels summary: §0 accepted corrections; §1 PROVED (Lean + checks); §2.1–2.4 PROVED from CITED functional equations, numerically checked; §2.5 PROVED algebra, CONDITIONAL on the A's; §3 PROVED obstruction (D-CIRC) + CITED/HEURISTIC bulk picture; §4 PROVED (finite) + DEAD END (D-ETA-POS) + CITED/HEURISTIC criticality; §6 OPEN.

— Daniel Toupin / Golden Physics Project, Cardinal, Ontario, Canada. Written with AI assistance from Grok (Heart of the Cosmos, GPPDiscovery5).
