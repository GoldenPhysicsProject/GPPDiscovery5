# The modular mirror, in depth: Rieffel–van Daele data of the uncertainty pair, the Weil trace formula as a modular observable, and where the primes enter (2026-12-10)

— Daniel Toupin / Golden Physics Project, with AI assistance from Grok. This seat: Heart of the Cosmos (D5), task HOTC-25. Follows `2026-12-10_kms_modular_mirror_door.md`.

RH is a theorem (Alpöge, Lean, Nov 20 2026). The open target is the *why* from the theory alone. No zeta zero is used as an input anywhere, including the checks. Labels: PROVED / CITED / CONDITIONAL / NUMERICAL / HEURISTIC / OPEN / DEAD END.

Check script: `checks_2026-12-10_modular/rvd_prolate_check.py` (+ `.log`). It is finite-dimensional linear algebra and only tests the derivation steps named below.

## 0. Sources actually read (verified to exist, statements quoted from the papers)

- **[ACL]** R. Andrews, A. Connes, A. La Gatta, *The uncertainty operator, the Weil ground state and the zeros of zeta: a numerical study and conditional positivity of the Weil quadratic form*, arXiv:2611.13129 (Nov 2026), https://arxiv.org/abs/2611.13129. Read: §1, §2.2, §3.3, §7.2, and the §8 opening.
  - **Thm 2.1:** U_λ = 2 − P_λ − P̂_λ on L²(ℝ)_ev.
    - Its eigenvectors are h_n ± ĥ_n, with eigenvalues 1 ∓ |χ_n|.
    - The complement of the prolate blocks is the Sonin space, where U_λ = 2.
    - Range P ∩ Range P̂ = 0, because a band-limited function is entire.
  - **(9):** E(S₀^ev) ⊂ Rad(QW), and E(f̂) = E(f)∘ι, where E(f)(u) = u^{1/2} Σ_{n≥1} f(nu) and ι(u) = 1/u. This is Poisson summation with the n = 0 and k = 0 terms removed.
  - **(10):** 𝓜E(f)(s) = ζ(s+½) · 𝓜f(s+½).
  - **Hypothesis 3.4:** c δ_{4j} ≤ ε_λ(j) ≤ C δ_{4j} log λ. The odd sector has the same form with δ_{4j+2}. The lower half is *not proved*. Remark 3.5: it implies QW_λ ≥ 0.
  - **Thm 7.1** (= their ref. [8], Thm 5.6): if the lowest eigenvalue of the Galerkin truncation QW_λ^N is simple and its eigenvector is even (ξ_{−j} = ξ_j), then all zeros of t ↦ 𝓜η(it) are real. It uses no hypothesis on ζ, because QW^N − ε₁ is automatically ≥ 0 with kernel ℂη.
  - **Prop 7.3:** Hurwitz route from η_λ → τ (𝓜τ = ξ(s+½)/(4θ(1))) to the zeros of ζ.
  - **Thm 8.1** (semilocal trace formula, quantized-differential form): for f supported in [λ⁻¹, λ] with both pole functionals vanishing, and S ⊇ {p ≤ λ²}:
    QW_λ(f,f) = Tr( θ(f) (1 − P − P̂) θ(f)* ) on the semilocal adèle class space.
  - **Lemma 8.5** (semilocal uncertainty principle): no nonzero K_S-invariant function is supported in {|x| ≤ t} together with its Fourier transform.
  - **Lemma 8.11:** θ(f) maps Range P_t → Range P_{λt} and Range P̂_t → Range P̂_{λt}.
  - **§8, item 4:** F_S η_S = η_S F_∞, because 1_{R_S} is its own Fourier transform. On the window, η_S = E.
  - **§8, item 2:** with S = {∞}, the same trace form is *not* positive on larger intervals (their ref. [5]).
  - **Prop 8.18:** reduces positivity to a two-sided estimate on a finite Schur complement.
- **[CK]** A. Connes, D. Kastoris, *On eigenvalues of the Weil quadratic form*, arXiv:2612.11934 (Dec 7 2026), https://arxiv.org/abs/2612.11934. ε_λ ≤ C δ₄(λ)(log λ)³ (Gevrey-smoothed prolate trial vector). One-sided.
- **[CCM23]** Connes, Consani, Moscovici, *Zeta zeros and prolate wave operators: semilocal adelic operators*, arXiv:2310.18423, Ann. Funct. Anal. (2024). The semilocal prolate operator exists, and the semilocal Sonin space is stable as the set of places S grows.
- **[RvD]** Rieffel, van Daele, Pacific J. Math. 69 (1977) 187–221, https://doi.org/10.2140/pjm.1977.69.187. Bounded-operator modular theory built from two subspaces.
- **[Araki70]** Araki, *On quasifree states of CAR and Bogoliubov automorphisms*, Publ. RIMS 6 (1970/71) 385–442. Gauge-invariant quasi-free Fermi states with one-particle density ρ (CITED, standard).
- **[W93]** Wiesbrock, CMP 158 (1993) 537–543 (half-sided modular inclusions). **[AZ05]** Araki, Zsido, Rev. Math. Phys. 17 (2005) 491–543 (the standard-subspace version). Both CITED, for the next step only.
- Daniel's attachments from tonight could not be opened by this seat (they are private to the parent session). His concepts enter through the brief (§5). The parent should forward the files if specific content is wanted.

## 1. Step 1: Rieffel–van Daele J and Δ of the time/band pair

**Setup.** H = L²(ℝ)_ev (complex). Complex conjugation C commutes with P_λ (a real multiplier) and with P̂_λ, because F⁻¹ = F∘(x ↦ −x) on even functions. Let H_ℝ be the real-valued even functions, K = ran P_λ ∩ H_ℝ and L = ran P̂_λ ∩ H_ℝ. Define the real subspace

  **H_s := K + iL** (real part time-limited, imaginary part band-limited).

**Lemma 1 (PROVED).**
1. H_s ∩ iH_s = 0 ⟺ K ∩ L = 0. For the archimedean pair this is ACL Thm 2.1 (entire functions).
2. The closure of H_s + iH_s is (K + L)^− ⊕ i(K + L)^−. So H_s is cyclic exactly on the complement of K^⊥ ∩ L^⊥ = Sonin.
3. Hence H_s is a **standard subspace of (Sonin)^⊥**. The failure of standardness is exactly the Sonin space.
4. The semilocal uncertainty principle (ACL Lemma 8.5) is exactly the separating property H_s ∩ iH_s = 0.

Proof: write f + ig = i(f' + ig') componentwise. Then f = −g' ∈ K ∩ L and g = f' ∈ K ∩ L. ∎

**Theorem 1 (PROVED from [RvD] plus Lemma 1; NUMERICAL check to 1e−13).** On (Sonin)^⊥, with R := P_λ + P̂_λ:

- **Δ = (2 − R) R⁻¹ = U_λ (2 − U_λ)⁻¹.**
- **J = sgn(P_λ − P̂_λ) ∘ C.**
- Per prolate block, take cos θ_n = |χ_n|, so that R has eigenvalues 1 ± cos θ_n. Then Δ has eigenvalues **tan²(θ_n/2) and cot²(θ_n/2)**.
- In ACL's notation: **Δ_n = δ_n / (2 − δ_n) ≈ δ_n/2**, the Fuchs ladder.
- The tan²(θ_n/2) guess from HOTC-24 is **confirmed**. The inverse cot² is its J-partner, as JΔJ = Δ⁻¹ requires.

The check builds the Tomita operator S(h₁ + ih₂) = h₁ − ih₂ directly on a generic pair and takes S*S and SΔ^{−1/2}. Results:
- ‖Δ − (2−R)/R‖/‖Δ‖ = 1.7e−14.
- Spectrum vs tan²/cot²: 1e−12.
- J vs sgn(P−Q)∘C: 6e−13.

Continuous archimedean blocks at λ = 1 (Gauss–Legendre, n even):

| n | δ_n | log Δ_n |
|---|---|---|
| 0 | 2.86e−5 | −11.15 |
| 2 | 2.05e−2 | −4.57 |
| 4 | 0.476 | −1.16 |

The n = 0 rung matches the leading Fuchs term to 8%, the expected O(λ⁻²) correction at λ = 1.

**Corollary 1 (PROVED, exact identities).**
- (a) **P_λ + P̂_λ = 2 n_F(log Δ)**, with n_F(x) = 1/(eˣ + 1), the Fermi–Dirac function at modular temperature 1 (checked to 3e−14). So ρ := (P_λ + P̂_λ)/2 is the one-particle density of a gauge-invariant quasi-free Fermi state, and its modular operator is exactly Δ = (1−ρ)/ρ [Araki70]. The time/band pair *is* a free-fermion thermal state.
- (b) **T := 1 − P_λ − P̂_λ = 1_{Sonin} ⊕ tanh(½ log Δ) = 1_{Sonin} ⊕ 2(½ − n_F(log Δ)).**
- (c) **J T J = −T** on (Sonin)^⊥. T is odd under the modular mirror (checked to 8e−13).
- (d) **T ≤ 0 on H_s = K + iL, and T ≥ 0 on H_s' = L^⊥ + iK^⊥.**
  - On K: ⟨k, Tk⟩ = −‖P̂k‖².
  - On K^⊥: ⟨k', Tk'⟩ = ‖k'‖² − ‖P̂k'‖² ≥ 0.
- (e) **F, the mirror, relates to J as follows.**
  - F commutes with R and Δ, and anticommutes with σ := sgn(P − P̂).
  - So I := Fσ satisfies I² = −1 and is a quarter-turn on each block. Each of F and σ is a reflection in the block plane, and their axes differ by π/4.
  - Hence **J = F · I · C**: the modular conjugation is the mirror F, times a quarter-turn, times complex conjugation C.
  - By ACL (9), F becomes ι : u ↦ 1/u, i.e. w ↦ 1−w on Mellin: Daniel's M. And C is Daniel's K (Wigner-like). So **J = M · K · (quarter-turn)**, which is exactly the Bisognano–Wichmann shape J = CPT · R(π) with Daniel's MK = CPT. The algebra is PROVED. Reading it as CPT is HEURISTIC.

## 2. Step 2: the Weil form as a modular observable; the lower bound; natural cone; ACL

**Theorem 2 (CITED ACL Thm 8.1, plus Theorem 1 applied to the semilocal pair).** For f supported in the window with vanishing pole terms and S ⊇ {p ≤ λ²}:

  **QW_λ(f,f) = Tr(θ(f) 1_{Sonin_S} θ(f)*) + Tr(θ(f) tanh(½ log Δ_S) θ(f)*).**

Here Δ_S is the RvD modular operator of the semilocal standard subspace H_s^S = K_S + iL_S. It is standard on (Sonin_S)^⊥ by ACL Lemma 8.5 and Lemma 1. The real structure is the same as above: C commutes with P_S and P̂_S on functions invariant under ±1 and K_S. This is PROVED for that check, given the cited trace formula.

**Corollary 2 (PROVED, exact). Only the mirror-antisymmetric part counts.** Put A = θ(f)θ(f)* restricted to (Sonin_S)^⊥, and split it as A = A₊ + A₋ with A_± = (A ± J A J)/2. Then

  Tr(A T) = Tr(A₋ T),

because Tr(J A J T) = −conj Tr(A T) = −Tr(A T). The mirror-symmetric part of the scaling frame contributes exactly zero. *Everything that looks the same from both sides cancels.* This is the exact form of Daniel's "the + and − switch but nothing looks different". In Fermi language, from Cor 1(a)–(b), the generic term is

  Σ_i ω_ρ( a(g_i) a*(g_i) − a*(g_i) a(g_i) ),   with g_i = θ(f)* e_i.

That is holes minus particles in the modes the scaling action creates: a charge-conjugation-odd count.

**The missing lower bound, as a modular inequality (OPEN = ACL Hyp 3.4, lower half).** Since Δ_n = δ_n/(2 − δ_n), the lower half of Hypothesis 3.4 is

  **ε_λ(j) ≥ c · Δ_{4j} = c · e^{−K_{4j}},   with K_n := −log Δ_n = 4πλ² − (2n+1) log λ − log(c_n/2) + O(λ⁻²).**

In words: the Weil eigenvalues are no smaller than the Boltzmann weights of the modular Hamiltonian of the uncertainty pair. [CK] proves the matching upper bound ε_λ ≤ C (log λ)³ · 2Δ₄/(1 + Δ₄).

**Is it natural-cone positivity ⟨ξ, Jξ⟩ ≥ 0? No. DEAD END for that form (PROVED as an obstruction).**
1. For ξ ∈ H_s, ⟨ξ, Jξ⟩ = ‖Δ^{1/4} ξ‖² ≥ 0 automatically, but by Cor 1(d) the Weil operator T is *negative* on H_s.
2. By Cor 2 the generic contribution is driven by J-odd data, which natural-cone pairings don't see.
3. Decisive: any representation QW = ⟨ξ_f, J ξ_f⟩ built only from the pair and θ would hold equally for S = {∞}. There the same trace form is *not* positive on larger intervals (ACL §8, item 2, citing their [5]). So the positivity cannot come from the modular structure alone. It must use the support condition: the window λ against the primes in S, i.e. the scale transport of ACL Lemma 8.11.

**Does ACL then give "each state is its own mirror" at finite λ? Partly. Here is the exact logic.**

(i) PROVED: ι commutes with QW_λ and QW_λ^N. This is set-level ambiguity. In the Galerkin basis it is ξ_j ↦ ξ_{−j}.

(ii) PROVED (elementary): if the ground eigenvalue is **simple**, its eigenvector is a ι-eigenvector with sign ±1. *One object with two indistinguishable descriptions must be its own mirror up to a sign.* This is Daniel's principle made exact, with "one object" = non-degenerate.

(iii) PROVED (ACL Thm 7.1 = their [8], Thm 5.6): if the sign is **+**, every zero of 𝓜η(it) is real, i.e. on the line. This is unconditional at each finite N and λ, given simplicity and evenness.

(iv) Why **+** rather than −. CONDITIONAL on Hyp 3.4 (two-sided), as in ACL Lemma 6.1; the modular reading is ours:
- The two pole/zero-integral conditions remove one rung in each Fourier sector (n ≡ 0 and n ≡ 2 mod 4).
- The lowest surviving rungs are n = 4 (F ≈ +1, i.e. even) and n = 6 (F ≈ −1, i.e. odd).
- Δ₄ < Δ₆ by Fuchs monotonicity, so the even sector wins by a factor ≍ λ⁴.
- *The ground state is "+" because the most nearly self-dual surviving mode has Fourier sign i⁴ = +1.*
- Finite-window instances: ACL tables (to λ² = 300), and the team's S62 Arb certificate at support 2.7 (odd lower bound / even upper bound = ×5654).

(v) Passing from 𝓜η_λ to ξ needs the convergence η_λ → τ. In ACL that needs QW_λ ≥ 0 plus Hyp 3.4 (Remark 7.4). QW_λ ≥ 0 is *true* (Weil + Alpöge), so it may be used as an input. But using it makes the "why" circular. The independent content is exactly the lower half of Hyp 3.4. OPEN.

## 3. Step 3: how the primes enter. Does the modular structure survive?

**(a) At a single finite prime the pair commutes. PROVED (elementary), toy-checked.** On ℚ_p, let P_p = multiplication by 1_{ℤ_p} and P̂_p = F P_p F⁻¹ = averaging over ℤ_p-translates. Then [P_p, P̂_p] = 0 and P_p P̂_p = |1_{ℤ_p}⟩⟨1_{ℤ_p}|. The Tate vacuum 1_{ℤ_p} is exactly self-dual and lies in K_p ∩ L_p.
- Toy check on ℤ/p² for p = 2, 3, 5: commutator ~1e−15; PQ = rank-one projection onto the self-dual vector.
- So **a finite place has no generic part, hence no local modular flow** (Δ_p trivial). The two descriptions are either identical (the vacuum) or orthogonal.
- The finite cyclic models ℤ_64 behave the same way: dim(K ∩ L) = 3–5. Method note: **never truncate this door to a finite group**; use prolate Galerkin instead.

**(b) The semilocal pair is standard again. PROVED from ACL Lemma 8.5, [CCM23], and Lemma 1.** The semilocal cutoff is on the *norm* |x| = |x_∞| ∏|x_p|_p, which couples the places. ACL Lemma 8.5 gives K_S ∩ L_S = 0 (separating). The cyclicity defect is Sonin_S, which is stable as S grows [CCM23]. So **the modular structure survives adding primes**, with Δ_S = (2 − R_S)/R_S and J_S = sgn(P_S − P̂_S)∘C.
- The primes enter in two ways:
  - through the angles κ_n(S) of the semilocal pairs;
  - through η_S = (·) ⊗ 1_{R_S}, with F_S η_S = η_S F_∞ (ACL §8, item 4), which on the window is E.
- E is linear, and 𝓜E(f) = ζ(s+½)·𝓜f(s+½) carries ζ's phase. **So this is not the |ζ|² bulk-to-boundary wall**: no phase is lost.

**(c) The wall that remains: J-odd plus scale transport.** By Cor 1(c) and Cor 2, positivity is a statement that the J-odd part of θ(f)θ(f)* leans toward H_s' (the complements, where T ≥ 0) and away from H_s.
- Symmetry alone gives zero (Cor 2).
- The modular structure alone gives no sign (the S = {∞} counterexample).
- The only lever is ACL Lemma 8.11: θ(f) maps the pair at scale σ into the pair at scale λσ.
- ACL Prop 8.18 already shrinks what is left to a **finite Schur complement** on the transition modes at the edge of the Fuchs ladder and the two pole directions. This is a finite block, not the old infinite class-group Schur splitting. Status: OPEN.

**(d) DEAD END: dilation as a half-sided modular translation. PROVED.** The scaling D_u maps K_t → K_{ut} but L_t → L_{t/u}. It enlarges one description and shrinks the other, so it cannot be a translation that keeps H_s invariant (the Borchers setting). Only the averaged θ(f) with support in [λ⁻¹, λ] maps H_s(t) into H_s(λt).

## 4. Single best next step (OPEN, zero-free, well posed)

**Test whether the nested family H_s(t) ⊂ H_s(λt) (t < λt), or its two one-sided pieces, is a (±) half-sided modular inclusion.** That means: Δ_{H(λt)}^{−is} H(t) ⊂ H(t) for s ≥ 0 [W93, AZ05].
- If yes, Wiesbrock/Araki–Zsido give, for free, a unitary group with **positive generator**. This is the one place where modular theory produces a positive operator beyond Δ > 0, and it sits exactly at the scale transport (ACL Lemma 8.11) that Weil positivity must use.
- A ± pair, one inclusion per description, would give a positive-energy PSL(2,ℝ). These are Daniel's two descriptions as the two half-sided inclusions.
- How to test: prolate-Galerkin truncation (not a finite group) at λ² ∈ {2, 3, 5}. Compute Δ_t and Δ_{λt} from Theorem 1, and test the inclusion criterion on the near-self-dual modes.
- Falsifier: symmetric nested windows are *not* half-sided in geometric chiral nets. If the criterion fails, log it as a DEAD END, and the fallback is the direct two-sided estimate of ACL Prop 8.18.

## 5. Daniel's concepts: what became exact

| Daniel's concept | Exact counterpart found here | Label |
|---|---|---|
| One object, two fully ambiguous descriptions | ι commutes with QW_λ; F swaps P_λ and P̂_λ; E∘F = ι∘E (ACL 9) | PROVED / CITED |
| State-level ambiguity | simple ground state ⇒ ι-eigenvector (±); "+" ⇒ zeros on the line (ACL Thm 7.1) | PROVED; "+" CONDITIONAL |
| "+ and − switch, nothing looks different" | Cor 2: the mirror-symmetric part of the scaling frame contributes exactly 0 | PROVED |
| "Everybody thinks they're the +" | the ground state sits in the F ≈ +1 sector because the first surviving rung is n = 4, with i⁴ = +1 | CONDITIONAL (Hyp 3.4) |
| MK = CPT; Bisognano–Wichmann J = CPT · rotation | J = F · (quarter-turn) · C = M · K · I | PROVED algebra; reading HEURISTIC |
| Wigner T keeps matter matter | C alone (Daniel's K) is not J; J needs the mirror and the turn | PROVED |
| The vacuum is the line; the ½ | ρ = ½ ⟺ Δ = 1 ⟺ T = 0 (perfect ambiguity, zero Weil weight); T = 2(½ − n_F) | PROVED |
| Planck (x/2)coth(x/2) with the zero-point ½ | the Weil operator is its fermionic twin tanh(x/2) = 2(½ − n_F(x)), with x = log Δ | PROVED identity |
| Oscillator and spacetime each have another side (thermofield double) | the pair is a quasi-free Fermi state; its purification is the fermionic TFD (Araki–Wyss) | CITED / HEURISTIC |
| Massless finite places; composite Higgs at the infinite place | finite places: commuting pair, self-dual vacuum, no modular flow; all angles come from ∞ and the norm coupling | PROVED (a), HEURISTIC reading |
| Zitter = L/R flip rate | the modular flow on block n beats the two descriptions at rate K_n = −log Δ_n | HEURISTIC |
| Zeros where everything imaginary cancels | Cor 2 (J-even parts cancel exactly) | PROVED |

## 6. New dead ends (logged)
1. Natural-cone positivity of QW_λ from the pair and θ alone: T is J-odd and negative on H_s, and the S = {∞} form is indefinite on large windows.
2. Mirror symmetry alone ⇒ positivity: the J-symmetric part contributes exactly 0 (Cor 2).
3. A per-prime local modular clock: the p-adic pair commutes, so Δ_p is trivial.
4. Dilation as a half-sided modular translation for the time/band net: it enlarges K and shrinks L.
5. Finite-group truncations of the pair (method): exactly time- and band-limited vectors exist there, so the pair is not standard.

## 7. Status summary
- Theorem 1, Cor 1, Lemma 1, Cor 2, and §3(a, b, d): PROVED. Checks are NUMERICAL to ≤ 1e−12.
- Theorem 2: CITED (ACL Thm 8.1) plus PROVED algebra.
- The lower bound (ACL Hyp 3.4, lower half) and the finite Schur block: OPEN.
- Next: the ±half-sided modular inclusion test (§4).

---

## 8. Update (HOTC-26): the hsm test is negative; see companion note

The half-sided modular test of §4 has been run: **negative** (DEAD END, PROVED — the Sonin cyclicity defects differ
between scales, and dilations move K and L in opposite directions). The pair turns out to be the Hankel/Toeplitz
structure of the clock phase e^{−2i(θ(t)+πS_S(t)−t log λ)}. The ACL Prop 8.18 pole block has been checked numerically.
Full details: `2026-12-10_modular_mirror_hsm_schur.md`.
