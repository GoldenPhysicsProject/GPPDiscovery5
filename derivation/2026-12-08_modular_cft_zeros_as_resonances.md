# Zeros in a real CFT: states, resonances, complex scaling dimensions (2026-12-08)

— Daniel Toupin / Golden Physics Project. This seat: Heart of the Cosmos / Grok (GPPDiscovery5).

Brief (Daniel): treat it as an actual conformal QFT, not an analogy; the zeros are scaling dimensions of some massless operator, like gravitons in celestial CFT. "If Pasterski's zeros are on the line then so are mine."

## 1. The theory (PROVED, standard)
Take any unitary 2d CFT with U(1)^c chiral algebra (c ≥ 2), with torus partition function Z(τ, τ̄). The primary-counting function Z_p(τ) = y^{c/2} |η(τ)|^{2c} Z is invariant under SL(2,ℤ), so it lives on the modular surface X = SL(2,ℤ)\H. The hyperbolic Laplacian on X is self-adjoint, and Roelcke–Selberg gives the spectral decomposition into
- the constant,
- Eisenstein series E(τ, s) with s = ½ + ir, which is the continuous spectrum,
- Maass cusp forms with s_j = ½ + i t_j. There are no exceptional eigenvalues for SL(2,ℤ), since λ₁ ≈ 91.14 > ¼.

**Everything that is a normalizable state is on the line Re s = ½.** That is self-adjointness, i.e. unitarity (PROVED). It is the exact counterpart of Pasterski–Shao–Strominger: massless conformal primary wavefunctions are delta-normalizable exactly on the principal series Δ = 1 + iλ (Re Δ = d/2).

## 2. Where ζ lives: the scattering matrix (PROVED, standard)
The constant term of E(τ, s) is y^s + φ(s) y^{1−s}, with φ(s) = ξ(2s−1)/ξ(2s) and ξ(w) = π^{−w/2} Γ(w/2) ζ(w).
- Unitarity: |φ(½+ir)| = 1, and φ(s) φ(1−s) = 1. Here s ↦ 1−s is the shadow map Δ ↦ d − Δ (d = 1 at the cusp). The π^{−w/2} is the ℝ/ℤ normalization (Decoding Reality v5.1).
- Poles of φ with Re s < ½ sit at s = ρ/2 (ρ a nontrivial zero). These are **resonances**: a pole of the S-matrix is where an incoming wave turns into a pure outgoing one. This is the exact form of Daniel's "zeros aren't levels, they're inversions" (Pavlov–Faddeev 1972; Lax–Phillips 1976: the generator of the cusp-wave semigroup has exactly these as its spectrum).

**DEAD END (logged): unitarity of this scattering alone forces RH.** The Lax–Phillips semigroup is a contraction, which gives Re(ρ/2) < ½, i.e. Re ρ < 1. That's the known edge of the strip. RH puts the resonances on Re s = ¼, which is not the unitarity line. Lax and Phillips noted this themselves.

## 3. Zeros as complex scaling dimensions in a real CFT (PROVED, Benjamin–Chang, JHEP 11 (2022) 143, arXiv:2208.02259)
Harmonic analysis gives a crossing equation acting only on the scalar primaries, with weights in a set 𝒮. Moving the contour picks up poles at s = (1+z)/2, where z ranges over the nontrivial zeros. At high temperature T:

1 + Σ_{Δ∈𝒮} e^{−2πΔ/T} = (Λ((c−1)/2)/Λ(c/2)) T^{c−1} + ε_c T^{c/2} + Σ_k T^{c/2 − 1 + Re z_k/2} [oscillating in Im z_k · log T] + O(e^{−2πΔ_gap T}).

So in **every** U(1)^c CFT, each zeta zero is a complex scaling exponent of the scalar spectrum. It's a log-periodic term, like a complex dimension in discrete scale invariance. RH ⇔ the envelope is exactly T^{c/2 − 3/4} (their statement). This is Daniel's vision realized literally in a genuine unitary CFT, but the result is Benjamin–Chang's, not ours (novelty: KNOWN).

## 4. The honest answer to "if Pasterski's are on the line, so are mine"
Pasterski's Δ's are on the line because they are the normalizable basis. They are *chosen* there by unitarity; they aren't zeros of a given function that might have wandered off. Our counterpart is §1, which is PROVED: every state is on the line. The zeta zeros enter as resonances (§2) or complex exponents (§3), not as normalizable states. No theorem in the celestial framework puts resonances or complex exponents on a line. So the implication does **not** follow yet. The exact missing step is the paper's item 6 (exchanged-weight normalizability): **exhibit each zero as a normalizable state of the theory.** If that holds, §1 puts it on the line automatically. This is the single target, with RH ⇔ it.

## 5. The concrete attack (OPEN)
In Benjamin–Chang form, the target is a positivity statement inside a unitary CFT: the oscillating remainder R(T) in the scalar density must be O(T^{c/2−3/4+ε}). Physics supplies positivity for free, since operator counts are non-negative (N(Δ) is nondecreasing) and the OPE is reflection positive. NEXT: pick the cleanest theory, the ℤ^c lattice boson, where 𝒮 is lattice data and the remainder is a lattice-point error term (an Epstein-zeta problem). Find which reflection-positive quantity of the CFT controls R(T). Then test whether positivity of the density alone bounds the envelope, or whether (as in Connes' obstruction) the sign goes the wrong way. Labels: §§1–3 PROVED (literature), §4 GAP named precisely, §5 OPEN. RH not claimed.

## 6. Pasterski–Shao (arXiv:1705.01027), read directly — the mechanism, and where ζ sits in it
**Their theorem:** the scalar conformal primary wavefunctions with Δ ∈ d/2 + iℝ span a complete set of normalizable solutions. For massless fields, momentum space goes to the conformal basis by a **Mellin transform** in the energy ω, φ_Δ ∝ ∫₀^∞ dω ω^{Δ−1} e^{iω q·x}. The line Re Δ = d/2 is the Mellin–Plancherel line, where the Mellin transform is unitary on L²(ℝ₊), with the Haar measure dω/ω weighted. So the principal series is the unitarity line of the *multiplicative* group ℝ₊, which is the same group that ζ's Mellin integral lives on (PROVED, standard).

**Where ζ sits (PROVED, one-line identity):** take a massless boson in a thermal (Planck) state, occupation n(ω) = 1/(e^{βω} − 1). Its conformal primary (Mellin) component at dimension Δ is
  ∫₀^∞ dω ω^{Δ−1} / (e^{βω} − 1) = β^{−Δ} Γ(Δ) ζ(Δ).
For fermions (Fermi–Dirac occupation) it is β^{−Δ} Γ(Δ)(1 − 2^{1−Δ}) ζ(Δ), which is the boson/fermion pairing of the primon gas.

**Dimension match:** the principal series Re Δ = d/2 equals the critical line Re Δ = ½ exactly when d = 1. That's a celestial circle, i.e. flat 2+1 spacetime, and it matches the team's "d = 1 arithmetic theory".

**Reading (exact statement, not analogy):** decompose a thermal massless gas in 2+1 dimensions into celestial conformal primaries. A zero of ζ at Δ = ½ + iγ is a principal-series primary that is **completely absent** from the thermal state, a hole in the conformal spectrum of the Planck gas. RH ⇔ every zero of the continued celestial thermal weight Γ(Δ)ζ(Δ) in 0 < Re Δ < 1 lies in the normalizable (principal-series) basis.

**Honest gap:** Pasterski–Shao's theorem says which Δ's make a *complete normalizable basis*. It says nothing about where the zeros of a particular weight function fall. Unitarity of the Mellin map alone does not force the zeros onto its line (that is the same dead end as §2). The missing step is still §4's: show that a zero is forced to be a normalizable (principal-series) object. Novelty: the Bose-integral identity is classical; framing it as the celestial decomposition of a thermal gas is to be checked (arXiv + Zenodo) before any claim. RH not claimed.

## 7. Link to Daniel's own celestial papers (Aug 2026)
"Modular Thermality of the Celestial Spectral Weight" (Toupin): P(λ) = πλ/sinh(πλ) = Γ(1+iλ)Γ(1−iλ) on the principal series. It has a Planck form at the Bisognano–Wichmann modular temperature β = 2π, and its Mellin moments are m_s = π^{−(s+1)}(1 − 2^{−(s+1)}) Γ(s+1) ζ(s+1) (checked there at 24 digits). This is the same mechanism as §6. The upgrade is that the temperature is not chosen: by Bisognano–Wichmann, the vacuum of any QFT, seen by the boost generator (dilations of the celestial sphere, the Δ direction), is thermal at β = 2π. So §6's "thermal gas" is the vacuum's own modular decomposition, and the ζ zeros enter as zeros of its celestial Mellin moments (at s+1 = ρ). The extra factor 1 − 2^{−(s+1)} is the fermion/Dirichlet-λ twin. Credit: Daniel's paper. The gap is unchanged (§4). The positivity side, P(λ) > 0 as Cutkosky/unitarity-cut positivity, links to the existing GPPVerify CutkoskyWeilBridge.lean. Read that before any new positivity work, so it isn't reinvented.
