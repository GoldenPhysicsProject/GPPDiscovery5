# The KMS / modular-mirror door: does equilibrium hand us the positivity? (2026-12-10)

— Daniel Toupin / Golden Physics Project, with AI assistance from Grok. This seat: Heart of the Cosmos (D5), task HOTC-24.

RH is a theorem (Alpöge, Lean, Nov 20 2026). The open target is the theory of *why*: an independent derivation that every zero is a physical state (s = Δ). No zero is used as a proof input below. Labels: PROVED / CITED / CONDITIONAL / NUMERICAL / HEURISTIC / OPEN / DEAD END.

## 0. Daniel's principle and the door

Each object has two descriptions (s and 1−s, forward and backward) with the same observables.
- Set-level ambiguity: the zero set is mirror symmetric. PROVED (twin lemma).
- State-level ambiguity: each zero is fixed by M_K : s ↦ 1−s̄, i.e. sits on the line. This is the OPEN content from the theory alone.

Every earlier attempt had to impose positivity by hand. Logged dead ends: Krein structure alone, positive weights, Lee–Yang one-spin-per-prime, Schur splitting of class-group channels, and bulk-to-boundary (gives |ζ|², not phases).

The door: in equilibrium, KMS plus Tomita–Takesaki gives a mirror J and a positive cone for free. By Bisognano–Wichmann, J is CPT (times a rotation) for the vacuum. The Bost–Connes system has Z = ζ(β), with its phase transition at β = 1.

## 1. What the team already has (checked: GPPVerify main 54bba01, GPP-bridge main d50d45e4, GPPDiscovery5 main a941fbf)

GPPVerify (Lean):
- `BostConnesKmsAlgebra`, `KMSCriticalLimit`: the finite-place BC/KMS midpoint field, and its tame β → 1 limit.
- `BostConnesFiniteNoGo`: finite BC range projections give no lower frame. Null vectors exist for every choice of weights.
- `TomitaRatioFlow`: on |m,n⟩, Δ = n/m. J is ratio reversal |m,n⟩ ↦ |n,m⟩, and Δ^{it} is the principal-series factor r^{−it}.
- `CriticalPrimeTFD`, `PrimeTfdDictionary`, `TFDMobiusCurrent`: the prime thermofield double and its exact finite identities. Includes Codex's one-prime phase obstruction and the zeta current as a TFD vacuum expectation.
- `ShadowKMSRigidity`: if a physical shadow/CPT implementation preserves the dilation-character norm at one scale, the parameter is on the principal series. Abstract and conditional.
- `HorizonModularDuality`: shadow = J is kept as a hypothesis.
- Others: `OrientationThermofieldDouble`, `ThermalKmsPieces`, `BpyDoubledKmsWedge`, `KMSMetricWeylPositivity`.

Bridge notes:
- Codex 2026-10-11 (OS/KMS transport): the KMS two-point function ζ(β+τ) is unconditionally OS-positive, but only at Re > 1.
- Codex 2026-10-23 (critical prime TFD): the β = 1 product state exists, but the sum clock is disjoint from it. A positive critical KMS state does not fix the zero ordinates.
- Claude 2026-10-20 (two times via modular theory): BW gives J = CPT∘R(π), and the modular flow is the boost.
- GROK notes R30b: the FE is the KMS (occupation ↔ Matsubara) duality, but the gas's positive quantities enter the Weil form with a minus sign.
- GROK notes Dec 8: the H² circle model is the BC regular representation, and BW on the horizon gives inversion = s ↦ 1−s̄.
- Grok S62 (Oct 17): the ζ Weil ground state at support 2.7 is simple and even, CERTIFIED with Arb.

GPPDiscovery5:
- Round 21: the BC TFD is positive automatically and the zeros never enter it. The theta TFD is indefinite. The right level is log ξ (Weil).
- Round 30b: modular/KMS supplies the Hilbert space and the Weyl element, but reality of the Casimir is the open statement.

**Team verdict so far:** the modular structure of BC itself is fully understood in-house. Its spectrum is log(m/n), never the zeros.

## 2. Literature (arXiv, Zenodo, web)

1. Bost, Connes, *Hecke algebras, type III factors and phase transitions with spontaneous symmetry breaking in number theory*, Selecta Math. (N.S.) 1 (1995) 411–457. https://doi.org/10.1007/BF01589495. CITED:
   - For 0 < β ≤ 1 the KMS_β state is unique and is a type III₁ factor state.
   - For β > 1 the extremal KMS_β states are type I_∞. They are indexed by the embeddings of ℚ^cycl (Ẑ^× acting), with partition function ζ(β).
   - Modular group: σ_t(μ_n) = n^{it}μ_n.
2. Uniqueness for β ≤ 1 by other routes, CITED: Laca, JFA 152 (1998) 330–378, https://doi.org/10.1006/jfan.1997.3166; Neshveyev, Proc. AMS 130 (2002) 2961–2970, https://doi.org/10.1090/S0002-9939-02-06357-X.
3. Bisognano, Wichmann, J. Math. Phys. 16 (1975) 985, https://doi.org/10.1063/1.522605, and 17 (1976) 303. Hislop, Longo, CMP 84 (1982) 71–85, https://doi.org/10.1007/BF01208372. CITED: for an interval in a conformal theory, the modular flow is the conformal dilation fixing the endpoints and J is the conformal reflection. On dilation characters x^{−s} this J acts as s ↦ 1−s̄.
4. Connes, *Trace formula in noncommutative geometry and the zeros of the Riemann zeta function*, Selecta Math. 5 (1999) 29–106, arXiv:math/9811068. CITED:
   - Zeros appear as an absorption spectrum.
   - The unitary (Hilbert) version sees only critical zeros.
   - The δ-Sobolev version sees all zeros but is not unitary.
   - The global trace formula is equivalent to Weil positivity.
5. Meyer, *On a representation of the idele class group related to primes and zeros of L-functions*, Duke Math. J. 127 (2005) 519–595, arXiv:math/0311468. CITED: an unconditional spectral realization of all zeros, on a nuclear (non-Hilbert) space. It has no positivity.
6. Connes, Consani, Marcolli, *Noncommutative geometry and motives: the thermodynamics of endomotives*, Adv. Math. 214 (2007) 761–831, arXiv:math/0512138, Thm 4.16. CITED, and the closest hit to this door. Starting from the BC state and its modular flow, they do three things: cool (extremal KMS_β, β > 1), distill (a cokernel), then take the dual action of ℝ*₊ on HC₀. The result is the spectral realization of the zeros of L_χ. Modular theory does produce the zeros, as the spectrum of the dual of the modular flow (Takesaki duality). But it lives on a cyclic-homology cokernel with no inner product, J or cone. It captures every zero in the strip, so it forces nothing about the line. The type III nature is essential; type I/II gives nothing.
7. Connes, Consani, Marcolli, *The Weil proof and the geometry of the adeles class space*, arXiv:math/0703392. CITED: the Hodge-index (positivity) analogue is exactly what's missing.
8. Connes, Consani, *Weil positivity and trace formula, the archimedean place*, Selecta Math. 27 (2021), arXiv:2006.13771. CITED:
   - Archimedean Weil positivity, for support in (1/2, 2), comes from the positive functional Tr(ϑ(g) S ϑ(g)*).
   - Here S is the projection onto the Sonin space, the functions that vanish together with their Fourier transform on [−1, 1].
   - The difference from W_∞ is an infinitesimal (compact).
   So the positivity comes from a compression, not from a state.
9. Connes, Consani, *Spectral triples and ζ-cycles*, Enseign. Math. 69 (2023) 93–148, arXiv:2106.01715. Connes, Moscovici, PNAS 119 (2022) e2123174119, arXiv:2112.05500 (prolate). Connes, Consani, Moscovici, Ann. Funct. Anal. (2024), arXiv:2310.18423, and *Zeta Spectral Triples*, arXiv:2511.22755. Connes, *The Riemann Hypothesis, past, present and a letter through time*, arXiv:2602.04022.
10. **Andrews, Connes, La Gatta**, arXiv:2611.13129 (Nov 2026). CITED. **Not yet in any team repo.**
    - The Mellin transform of the ground state of QW_λ has only real zeros (i.e. on the line) whenever the lowest eigenvalue is simple and even under u ↦ u⁻¹.
    - Dictionary: QW_λ ↔ the uncertainty operator U_λ = 2 − P_λ − P̂_λ on even functions, through E(f)(u) = u^{1/2} Σ f(nu). The two Fourier sectors ±1 map to the two u ↦ u⁻¹ sectors.
    - QW_λ ≈ a finite minuscule part (the Fuchs ladder δ_n ~ c_n λ^{2n+1} e^{−4πλ²}) ⊕ a strictly positive part coming from the Sonin space, where U_λ = 2.
11. Connes, Kastoris, *On eigenvalues of the Weil quadratic form*, arXiv:2612.11934 (Dec 7, 2026). CITED: the upper bound ε_λ ≤ C δ₄(λ)(log λ)³. The lower bound is not proved.
12. Rieffel, van Daele, *A bounded operator approach to Tomita–Takesaki theory*, Pacific J. Math. 69 (1977) 187–221, https://doi.org/10.2140/pjm.1977.69.187. CITED:
    - Start from two closed real subspaces K, L with K ∩ L = 0 and K + L dense, with projections P, Q, and set R = P + Q.
    - The modular conjugation is the phase of P − Q.
    - The modular operator is a function of R.
13. Zenodo, 2026, unrefereed. Bolin, 10.5281/zenodo.24430235: TT/TFD "variational characterizations" of σ = ½ for a strip-reflection model Hamiltonian. Vidal, 10.5281/zenodo.20666636, claims a modular-KMS proof of RH. Neither touches the gap below (the first is a model built to be symmetric; the second rests on the Robin inequality). Not used.

## 3. Answers

**(a) Is there a known vN algebra and state whose modular J implements s ↦ 1−s (1−s̄) on a space where zeros index vectors?**
No. Three known pieces each miss one ingredient:
- **J = s ↦ 1−s̄ exists, but there are no zero vectors.** CITED: BW/Hislop–Longo (interval, or horizon) and the team's Round 21 J f(x) = x⁻¹ f̄(1/x). PROVED in-house: `TomitaRatioFlow`, Dec 8 note. The modular generator has continuous spectrum filling the whole line Re s = ½, and nothing singles out the zeros.
- **BC modular theory: J exists, the spectrum is log(m/n), no zeros.** CITED (BC 1995) and PROVED in-house (`TomitaRatioFlow`, Round 21, Codex 10-23).
- **Zeros from modular theory, but with no J.** CITED (CCM 2007): the dual action of the modular flow on a non-Hilbert cokernel. It sees all zeros in the strip, so it can't distinguish the line.

The missing object is OPEN. It would settle the "why" at once: a modular generator is self-adjoint, so any eigen-exponent of log Δ is automatically fixed by J. That is exactly Daniel's state-level ambiguity, for free. This is the Hilbert–Pólya problem with a named source of positivity.

**(b) Where does the natural cone meet Weil positivity?**
- PROVED (standard): with ξ = aΩ, a ∈ M, the natural cone gives ⟨ξ, Jξ⟩ = ⟨aΩ, Δ^{1/2} aΩ⟩ ≥ 0. That is reflection (OS) positivity with J as the reflection.
- CITED/team: Weil positivity is an OS/positive-type statement of exactly this shape. W(f ∗ f*) ≥ 0, and the OS form [K(t_i + t_j)] is PSD.
- So Weil positivity *would* follow if the Weil distribution could be written as ⟨ξ_f, J ξ_f⟩ with ξ_f in a standard subspace. **No such representation is known. That is exactly the gap.**
- What is known, CITED: the BC KMS state gives positive quantities only at Re > 1, and they enter the Weil form with a minus sign (team R30b). Connes–Consani get the archimedean positivity from a projection compression, not from a state.

**(c) Verdict: PARTIALLY KNOWN, with one concrete open first step.**
- Who did what: BC (state, phase transition); BW/Hislop–Longo (J = mirror); Connes 1999 and Meyer 2005 (zeros as spectrum; positivity ⇔ Weil); CCM 2007 (modular flow → zeros, no positivity); CC 2021 to ACL 2026 (Weil positivity from the uncertainty pair and Sonin space; J-even simple ground state ⇒ on-line zeros).
- Sub-route DEAD END (logged): "positivity from the BC KMS state itself". Its modular spectrum is log(m/n), its positive quantities live at Re > 1 with the wrong sign in Weil, and the critical TFD clock is disjoint (team PROVED, BC CITED).

## 4. The new observation, and the concrete first step

**Observation (PROVED, elementary plus cited facts).** On the real Hilbert space of real even L² functions (where the Fourier transform F is real, F² = 1, and F P_λ F = P̂_λ), set K = ran P_λ and L = ran P̂_λ.
1. K ∩ L = 0 (Benedicks / Amrein–Berthier). Also K ∩ L^⊥ = 0 and K^⊥ ∩ L = 0, since a compactly supported function has an entire Fourier transform.
2. K^⊥ ∩ L^⊥ is the Sonin space, which is infinite dimensional (CITED).
3. So the pair (K, L) is in generic position exactly on the orthocomplement of the Sonin space. There, Rieffel–van Daele produce modular data:
   - J = phase of (P_λ − P̂_λ);
   - Δ is a function of R = P_λ + P̂_λ = 2 − U_λ. That is the ACL uncertainty operator itself.
4. F anticommutes with J and commutes with R (one line: F(P−Q)F = Q−P, FRF = R). So I := FJ satisfies I² = −1 and JI = −IJ: J is antilinear for the complex structure I.
5. All of it is diagonalized by the prolate functions. Per prolate block with concentration angle θ_n (cos θ_n = |χ_n|), R has eigenvalues 1 ± cos θ_n, so U_λ's small eigenvalue is 1 − cos θ_n = δ_n, the Fuchs ladder.

So the ACL decomposition QW_λ ≈ (finite minuscule part) ⊕ (Sonin positive part) is the split (modular/generic part) ⊕ (where the pair fails to be standard). F, which E carries to the inversion u ↦ u⁻¹, i.e. Daniel's s ↔ 1−s, is the swap of the two descriptions. The positive part is the Sonin piece, where both descriptions vanish. The delicate part, the minuscule eigenvalues, is exactly the modular part.

**HEURISTIC prediction (to verify).** The RvD modular weight of block n is tan²(θ_n/2) = (1 − cos θ_n)/(1 + cos θ_n) ≈ δ_n/2. If so, the modular energies are the Fuchs ladder, which ACL find numerically matches log ε_λ(j).

**First step (OPEN, well posed, zero-free).**
1. Write down the RvD (J, Δ) of the pair (ran P_λ, ran P̂_λ) explicitly in the prolate basis, and confirm or fix the tan² formula.
2. State the missing Weil lower bound as a modular inequality: QW_λ(E f) ≥ c(λ) · ⟨f, Δ^{1/2}-type weight f⟩ on the generic part. This is the complement of Connes–Kastoris's proved upper bound.
3. Test whether that inequality is a natural-cone statement ⟨ξ, Jξ⟩ ≥ 0 for ξ in the standard subspace K. If it is, positivity comes from equilibrium rather than by hand, and the ACL theorem (J-even simple ground state ⇒ on-line zeros) turns it into state-level ambiguity, at each finite λ.

Risk, stated honestly: the pair (P_λ, P̂_λ) is purely archimedean, and the primes enter only through E and QW_λ. The modular positivity must survive E. That is where bulk-to-boundary died before. If (3) fails, log this sub-route as DEAD END with the failing block.

## 5. Status summary
- RvD/modular reading of the uncertainty pair: points 1–4 of §4 are PROVED. Point 5 is CITED (prolate commutation, Slepian). The tan² weight is HEURISTIC.
- (a): no known vN algebra/state with J = mirror on zero-indexed vectors. OPEN.
- (b): natural-cone positivity has the OS shape of Weil positivity, but the Weil distribution has no known natural-cone representation. OPEN (this is the gap).
- BC-KMS-state positivity as the source: DEAD END.
- Next: the §4 first step, written as a Lean-ready finite-block blueprint once the tan² formula is checked.
