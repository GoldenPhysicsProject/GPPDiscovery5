# The 1D arithmetic CFT, built the way Pasterski–Shao built 2D celestial CFT

Daniel (t655u): "You need to do what Pastersky did for 2d CCFT for 1d ACFT."

**Baseline.** This note builds on Daniel's draft *"s = Δ: The Riemann CFT"* (Nov 2026; Lean rev `7199494`).
I checked the draft's module table against GPPVerify `main` (`5d9da02`), and `7199494` is an ancestor
of `main`. All 24 modules it cites exist. A spot-check of 21 theorem names it cites
(`integral_cpow_mul_beurling`, `regNorm_eq_radialNorm`, `shadow_arith_identity`,
`re_weight_eq_half`, `inner_state_self`, `arithmetic_space_is_real_form`,
`unitaryRealization_iff_arp`, `orbit_exact`, `modular_relation`, …) found every one in the named module.
Anything the draft already establishes is used here as given. The dictionary below adds only what is
missing relative to Pasterski–Shao (PS) and Pasterski–Shao–Strominger (PSS).

**Sources** (read from Daniel's local PDFs and cited by equation number):
- PS: Pasterski–Shao, *A Conformal Basis for Flat Space Amplitudes*, arXiv:1705.01027.
- PSS: Pasterski–Shao–Strominger, *Flat Space Amplitudes and Conformal Symmetry of the Celestial
  Sphere*, arXiv:1701.00049.

**In-tree PS package used** (GPPVerify `main`):
- `CelestialHolography/ConformalPrimaryWavefunction` (PS (4.4), the Mellin transform of a plane wave
  and its □-equation);
- `KleinGordonPairing` (PS (3.6));
- `PSSRadialPairing` and `PSSNormalizability` (PS (4.7)–(4.9) and the discrete series, for general d);
- `PSSShadowTransform` (PS (2.21)–(2.24));
- `Analysis/MellinPlancherelL2` (completeness at d = 1, `mellinL2_surjective`);
- `RiemannHypothesis/PasterskiShaoNormalizability` (conjugate-shadow lemmas, the F_θ test, and the
  named open premise `XiZeroIsNormalizable1dState`).

The spec for all of these is GPP-bridge `MuseResearch/turbo-pss-inventory-spec-2026-11-13.md`.
That spec ruled the PSS three-point amplitude "out of scope". Daniel asked for it here, so it is §3.

Labels: PROVED (Lean, axioms only propext / Classical.choice / Quot.sound) · CHECKED (by hand, or
checked against the paper) · HEURISTIC · CONJECTURE · GAP · OPEN. There are no numerics in this note,
and no zeta zero is used as an input.

---

## 1. The Pasterski–Shao chain, extracted

| # | PS/PSS step | Equations |
|---|---|---|
| P1 | **Conformal primary wavefunctions.** Massive: a Mellin-type superposition of plane waves over the mass hyperboloid H^{d+1}, with bulk-to-boundary weight G_Δ, φ^±_Δ = ∫[dp̂] G_Δ(p̂;w) e^{±imp̂·X} (PS (2.14); PSS (2.10)). Massless: a Mellin transform in the energy, φ^±_Δ = ∫₀^∞ dω ω^{Δ−1} e^{±iωq·X−εω} = (∓i)^Δ Γ(Δ)/(−q·X∓iε)^Δ. | PS (2.12)–(2.19), (4.3)–(4.4); PSS (2.8)–(2.10), (2.22) |
| P2 | **Delta-normalizability forces the principal series.** The KG pairing of two Δ = c+iν primaries reduces to ∫₀^∞ dω ω^{2c−d+i(ν₁−ν₂)−1}. This diverges unless c = d/2, and then it equals 2πδ(ν₁−ν₂). So Δ ∈ d/2 + iℝ (for d = 2, Δ = 1+iν). The discrete series d/2+ℤ₊ is not normalizable. | PS (3.1), (3.12), (4.7)–(4.9); PSS App. A |
| P3 | **Completeness and orthogonality.** The inverse transform expands plane waves on principal-series primaries with ν ≥ 0 (PS (3.5), via the H^{d+1} orthonormality (3.2)–(3.4) with measure µ(ν) (3.3)). Massless: the inverse Mellin transform (PS (4.6)) works for any c > 0, but only c = d/2 is normalizable. Distinct ν are KG-orthogonal (PS (3.8), (4.9)). The constant (zero-energy) mode is excluded and is not spanned (PS §4 discussion around (4.6) and (4.9)). | PS (3.2)–(3.9), (4.6)–(4.12) |
| P4 | **Shadow Δ ↦ d−Δ.** The shadow is an integral transform with kernel (2.23). In the massive case φ̃_Δ = φ_{d−Δ} (2.24), so ν and −ν are *the same* solution and only ν ≥ 0 is kept (3.9). The shadow basis (3.10) is equally good. In the massless case φ_{d/2+iν} and φ_{d/2−iν} are *independent* (4.9), and the shadow is a power-law two-point function of the pair (4.10)–(4.11). There are four bases: the shadow is horizontal, complex conjugation is vertical, and conjugation swaps outgoing ↔ incoming. | PS (2.20)–(2.24), (3.10)–(3.11), (4.10)–(4.14) |
| P5 | **Unitarity and positivity.** The KG product is positive on outgoing and negative on incoming solutions (PS fn. 12). The surviving δ(ν₁−ν₂) coefficient in (3.8) is positive (negative) definite on outgoing (incoming) solutions. The massless products are strictly ± definite because the zero mode is excluded ((4.9) and the text after it). Principal series = the unitary irreps of SO(1,d+1) (PS fn. 11). | PS (3.6)–(3.8), (4.9), fn. 11–12 |
| P6 | **Three-point function (PSS).** A cubic vertex λφ₁φ₂φ₃ gives A = iλ∫d⁴X φ⁻₁φ⁺₂φ⁺₃ (3.3). SL(2,ℂ) covariance (2.2) forces the standard CFT form C/(\|w₁₂\|^{Δ₁+Δ₂−Δ₃}\|w₂₃\|^{Δ₂+Δ₃−Δ₁}\|w₃₁\|^{Δ₃+Δ₁−Δ₂}) ((1.3), (3.4)). In the near-extremal limit the amplitude becomes a tree-level H₃ Witten diagram ((3.5)–(3.13)), with C ∝ Γ((ΣΔ−2)/2) ∏_{cyc} Γ((Δᵢ+Δⱼ−Δₖ)/2) / ∏Γ(Δᵢ) · √ε (the unnumbered final display of §3). | PSS (1.3), (3.1)–(3.13) |

---

## 2. The ACFT dictionary (d = 1, Δ = s, Re Δ = 1/2, no halving)

Hilbert space: H = L²((0,∞), dx). "Bulk energy" is x, the boundary label is the dilation weight s,
and the primaries are x^{s−1} (the draft's Thm `kin`(3): D_a x^{s−1} = a^{s−1/2} x^{s−1}).

| 2D CCFT (PS/PSS) | 1D ACFT | Label | Status vs draft |
|---|---|---|---|
| **P1** plane wave e^{iωq·X} at energy ω | integer-energy wave g_n(x) = e^{−πn²x²}; the counted-once integers n ≥ 1 are the energies | CHECKED (definition) | **new** |
| **P1** massless Mellin (4.4): ∫ω^{Δ−1}e^{iωq·X} = (∓i)^Δ Γ(Δ)(−q·X)^{−Δ} | ∫₀^∞ x^{s−1} e^{−πn²x²} dx = ½ Γ_ℝ(s) n^{−s}. The archimedean Γ-factor is the Mellin transform of one plane wave, and the boundary dependence (−q·X)^{−Δ} becomes the character n^{−s}. | n = 1: PROVED (`mellin_gaussian`). General n: CHECKED (substitute u = πn²x²). | n = 1 in draft (eq. gauss); n-dependence and the reading as PS (4.4) are **new** |
| **P1** multi-particle / summed wavefunction | ψ(x) = Σ_{n≥1} e^{−πn²x²} gives Mψ(s) = ½Γ_ℝ(s)ζ(s) = ½Λ(s) for Re s > 1 (Riemann). The conformal-primary transform of the integer gas is the completed zeta. | CHECKED (classical) | **new** |
| **P1** (prime face) | Unique factorization, n ↔ the Fock state ⊗_p \|k_p⟩, gives n^{−s} = ∏p^{−k_p s} and ζ = ∏_p(1−p^{−s})^{−1}: a free bosonic gas, one mode per prime ("counted once" = unique factorization). The draft's Prop `neg`(i) already shows that the finite prime Fock *Dirac* spectrum is a single level. | CHECKED (classical) | partly in draft (negative result); the Fock reading of the transform is **new** |
| **P1** the draft's carrier state | χ(x) = {1/x}, with Mχ(s) = −ζ(s)/s on 0 < Re s < 1 | PROVED (`mellin_fracInv`) | draft |
| **P2** radial integral (4.7) and (4.8) | ⟨x^{s₁−1}, x^{s₂−1}⟩ = ∫₀^∞ x^{(c₁+c₂−1)+i(τ₁−τ₂)} dx/x. This is δ-normalizable iff c = 1/2, which is literally PS at d = 1 with no halving. | PROVED (`PSSNormalizability.radialDeltaNormalisable_iff_principal`, `PasterskiShao.normalizable_1d_implies_principal`); the draft's trichotomy is `isNormalizable_iff` / `regNorm_eq_radialNorm` | draft (Thm `rh-bs`) |
| **P2** discrete series not normalizable (3.12) | Real weights s ∈ ½+ℤ₊ are not δ-normalizable | PROVED (`not_radialDeltaNormalisable_discrete`) | in tree, not in draft |
| **P3** completeness (3.5) and (4.6) | Mellin–Plancherel: 𝓜 : L²((0,∞),dx) ≅ L²(Re s = ½), unitary and onto, with inverse given by inverse Mellin on the line | PROVED (`mellinL2`, `mellinL2_norm`, `mellinL2_surjective`, `mellinInv_mellin_half`) | in tree, **not used in draft**; added here |
| **P3** a normalizable *bulk state* (the plane-wave packet) | **The arithmetic state χ = {1/x} lies in L²((0,∞),dx)**, so it is a genuine vector of the d = 1 theory. Its principal-series coefficients are ⟨x^{s−1}, χ⟩ = −ζ(s)/s at s = ½+iτ (absolutely convergent). Its nodes in the principal basis are exactly the critical-line zeros. | **PROVED, new Lean**: `GppACFTArithmeticState.memLp_fracInv_two`, `principal_coefficient_fracInv`, `principal_node_iff` (branch `heart/acft-arith-state`, `635710f`) | **new** |
| **P3** zero-energy constant excluded, not spanned | The constant on (0,∞) is not in L² (`not_memLp_const_halfLine`). The arithmetic zero mode is the pole s = 1. The draft's Möbius orbit S_N = 1 − M_N/x is the pole state plus M_N times its shadow (s = 0). | PROVED (both) | draft (orbit), tree (not-memLp); the identification with PS's excluded mode is **new** |
| **P4** shadow kernel (2.23), φ̃_Δ = φ_{d−Δ} | J f(x) = x^{−1}f(1/x): J² = 1, unitary, J x^{s−1} = x^{(1−s)−1}, M(Jf)(s) = Mf(1−s). On the line 1−s = s̄. | PROVED (`ConformalShadow`) | draft (Thm `kin`) |
| **P4** "only half" (3.9): massive shadow pairs are linearly dependent | **J-even sector.** The full-ℤ theta θ(x) = Σ_{n∈ℤ} e^{−πn²x²} satisfies Jθ = θ (Jacobi, with t = x²). On J-even states Mf(½+iτ) = Mf(½−iτ), so only τ ≥ 0 is independent: this is exactly PS (3.9). The two signs ±n of ℤ are the two faces that J folds together. | CHECKED (Jacobi plus `mellin_shadow`) | **new** |
| **P4** massless: φ_{d/2±iν} independent, shadow basis equally good (4.13) | On all of L²(0,∞) both signs of τ are needed (Plancherel). J swaps L²(0,1] ↔ L²[1,∞), the draft's "doubling". | PROVED (draft Thm `kin`(2), Plancherel) | draft (doubling); the massive/massless split is **new** |
| **P4** the shadow ∘ c.c. square (3.11)/(4.14) | **Daniel's s ↦ 1 − s̄** is the *diagonal* of PS's square. The shadow (mirror) composed with complex conjugation (the face flip outgoing ↔ incoming, i.e. the ± norm sheets of fn. 12) fixes a label iff Re Δ = d/2. | PROVED (`eq_conjShadow_iff_principal`, `eq_one_sub_conj_iff_critical_line`, `antiLinearShadow_fixed_iff`) | label lemma in tree; the reading as PS's diagonal is **new** |
| **P5** KG positivity (3.8)/(4.9), unitary irreps | Free positivity: L²(dx) is positive, D_a and the SL(2,ℝ) action are unitary exactly at Re Δ = ½, and an isometric eigenvalue has \|a^{Δ−½}\| = 1 | PROVED (`ConformalPrincipalSeries`, `UnitaryDilationWeights.re_weight_eq_half`) | draft (Thms `group`, `weights`) |
| **P5** (no PS analogue: interacting/arithmetic positivity) | Arithmetic positivity: weil(f⋆f̃) ≥ 0 ⇔ a Hilbert realization of the zeta Gram form. This is the draft's Thm `equiv`. | PROVED as an equivalence (`unitaryRealization_iff_arp`). The positivity itself is the target. | draft |
| **P6** cubic vertex on H^{d+1} slices, Witten diagram | **d = 1 means H² slices.** The bulk-to-boundary propagator is G_s(z;∞) = y^s with Laplacian eigenvalue s(1−s), so its principal series is Re s = ½ with no halving. Arithmetic: average G_s over SL(2,ℤ)/Γ_∞, i.e. over coprime (c,d) counted once, to get E(z,s) = Σ y^s/\|cz+d\|^{2s}. | CHECKED (standard) | **new** |
| **P6** 3-pt coefficient C(Δᵢ) of (1.3) | Zagier's renormalized triple product, with E* = ξ(2s)E and ξ = Γ_ℝζ: C*(s₁,s₂,s₃) = ξ(s₁+s₂+s₃−1) ∏_{cyc} ξ(sᵢ+sⱼ−sₖ). Its Γ-part matches the d = 1 Witten coefficient Γ((Σs−1)/2) ∏Γ((sᵢ+sⱼ−sₖ)/2) term by term (PSS's d = 2 formula has (ΣΔ−2)/2). The ζ-part is the Euler product, i.e. the prime face of the OPE. | Formula: HEURISTIC (cited, Zagier 1981, not re-derived). Γ-matching: HEURISTIC (normalizations not tracked). Shadow consistency (s₃ ↦ 1−s₃ permutes the four ξ's via ξ(u) = ξ(1−u)): CHECKED. | **new** (the draft lists "operator-product data and crossing" as open) |
| **P6** principal external weights | For sᵢ = ½+iλᵢ, every argument has real part ½ exactly: s₁+s₂−s₃ = ½+i(λ₁+λ₂−λ₃) and Σs−1 = ½+iΣλ. **The 3-pt function samples ξ on the critical line at Δ = s with no halving**, unlike the 2-pt scattering φ(s) = ξ(2s−1)/ξ(2s), which halves (the in-tree `ArithmeticEisensteinUnitarity` uses Δ = 2s, Re Δ = 1). | CHECKED (arithmetic) | **new** |
| **P6** "zeros ↔ dimensions" | On the diagonal s₁ = s₂ = s (principal), C*(s,s,w) = ξ(2s+w−1) ξ(2s−w) ξ(w)². Its zeros in the *exchanged* weight w are w = ρ (double), plus ρ − 2iλ and 1 + 2iλ − ρ. Every zero sits at Re w ∈ {β, 1−β} with β = Re ρ. | CHECKED, given the cited formula | **new** |

---

## 3. Where "zeros of ζ are conformal dimensions of states" lives

The ACFT gives two precise readings.

1. **One-point reading (the draft's (A) plus the new Lean).** The arithmetic state χ is normalizable,
   and its principal-series wavefunction is −ζ(s)/s.
   - Zeros on the line are its nodes. **PROVED** (`principal_node_iff`).
   - A zero off the line is a weight ρ where the overlap with the *non-principal* primary x^{ρ−1}
     vanishes. Then x^{ρ−1} ⊥ N (the draft's Thm `dict`), and it is not δ-normalizable (P2).
     PS completeness runs normalizable ⇒ principal (P2–P3). It says nothing about whether a
     vanishing overlap must occur at a normalizable weight. That converse is the premise
     `XiZeroIsNormalizable1dState`, already named in tree.
2. **Three-point reading (new, from PSS).** Zeros of ζ are exactly the exchanged conformal
   dimensions w at which the arithmetic coupling of two principal primaries vanishes:
   C*(s,s,w) ∋ ξ(w)². By Selberg's spectral theorem (cited), the exchanged Eisenstein state E*(·,w)
   belongs to the continuous spectrum of L²(SL(2,ℤ)\H), i.e. it is PS-δ-normalizable, iff
   Re w = ½. Its shadow pair is E*(·,1−w) = E*(·,w), which is the massive-type "only half" rule
   (P4). The pole w = 1 is the constant, the excluded zero mode (P3).

**The sharpest open target (OPEN). Exchanged-weight normalizability.** For principal s, every w with
0 < Re w < 1 at which the arithmetic three-point coupling C*(s,s,w) vanishes must be the weight of a
δ-normalizable exchanged state (Re w = ½). The aim is to derive this inside the ACFT from crossing
symmetry and the positivity of the four-point function ⟨E*_s E*_s E*_s E*_s⟩ (a regularized
spectral expansion with coefficients \|C*\|² ≥ 0), not to assume it.

Two constraints on any proof:
- It must use the Euler product. F_θ shares the shadow and the mirror (`ftheta_has_shadow_but_zeros_not_all_principal`, PROVED), but it is not the triple-product coefficient of any automorphic object. This is the same lesson as R37: the mirror is free, and the separator is arithmetic. HEURISTIC.
- The PS template fixes what "are states" must mean: a pairing, completeness and positivity that are theorems (Files 2–5 of the spec, plus `mellinL2_surjective`).

GAP (Lean):
- The 3-pt step has no Lean: no Eisenstein triple product, no Selberg spectral theorem, no
  H² Witten integral.
- `PSSCompleteness` at d = 2 is not in tree.
- The new file is an unwired leaf. Wiring it into the root is left to Claude's claim/merge protocol.

---

## 4. Lean added

- `GppVerify/RiemannHypothesis/ACFTArithmeticPrimaryState.lean`, branch `heart/acft-arith-state`
  (cut from `main` `5d9da02`), commit `635710f`, pushed. **No PR opened.**
- Targeted build: OK. `#print axioms`: [propext, Classical.choice, Quot.sound] for all three
  theorems. No sorry, admit or axiom, and no bare `import Mathlib`.
- Local gates: `check_sorries`, `check_pss_wall`, `check_vacuity`, `check_stub_naming`,
  `check_status_claims` and `check_named_pointers` are clean. `check_import_graph` flags the file as
  not yet in `GppVerify.lean`. That is expected: the root edit is root-touching and needs a claim in
  the week-26 file first.

— Daniel Toupin / Golden Physics Project. This seat: Heart of the Cosmos / Grok (GPPDiscovery5).
