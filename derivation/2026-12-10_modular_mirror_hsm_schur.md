# Companion to HOTC-25: the half-sided modular test, the clock-phase Hankel form of the uncertainty pair, and the ACL Prop 8.18 fallback, read with Daniel's drafts (HOTC-26, 2026-12-10)

Heart of the Cosmos (seat D5). Builds on `2026-12-10_modular_mirror_deep.md` (HOTC-25) and its checks folder.
Standing frame: RH is a THEOREM (Alpöge, Lean, Nov 20 2026). The open target is the *why* from the theory alone (s = Δ),
here specifically **what makes the mirror-odd sign come out positive**, i.e. the lower bound ε_λ(j) ≥ c·δ_{4j}(λ)
(ACL Hyp 3.4, OPEN) and the finite block of ACL Prop 8.18. No zeta zeros are used anywhere. Labels: PROVED / CITED /
CONDITIONAL / NUMERICAL / HEURISTIC / OPEN / DEAD END.

Sources: ACL = R. Andrews, A. Connes, A. La Gatta, arXiv:2611.13129, §§2, 8.1–8.8 (eqs (53)–(57), Thm 8.1, Lemma 8.2,
Prop 8.18, §8.7 "Scales"), read in full from the HTML. Wiesbrock, CMP 157 (1993); Araki–Zsido, Rev. Math. Phys. 17 (2005);
Borchers, CMP 143 (1992). Daniel's private drafts are cited **by title only** (they are not in this repository).

---

## 1. Result B: H_s(t) ⊂ H_s(λt) is NOT a half-sided modular inclusion — DEAD END (PROVED), with the precise reason

Setup (HOTC-25 Thm 1). For the time/band pair at scale t, K_t = ran P_t, L_t = ran P̂_t (real parts), H_s(t) = K_t + iL_t.
H_s(t) is separating always and cyclic exactly on (Sonin_t)^⊥, Sonin_t = ker P_t ∩ ker P̂_t.

**Proposition 1 (PROVED).** For λ > 1, Sonin_{λt} ⊆ Sonin_t, and the inclusion is strict. Hence H_s(t) is not cyclic in
the space (Sonin_{λt})^⊥ on which H_s(λt) is standard, so (H_s(t) ⊂ H_s(λt)) is not an inclusion of standard subspaces
in any common Hilbert space, and Wiesbrock's / Araki–Zsido's hsm theorem has no hypothesis to start from.
The same holds for the one-sided pieces K_{λt} + iL_t and K_t + iL_{λt} (their Sonin defects ker P_{λt} ∩ ker P̂_t,
ker P_t ∩ ker P̂_{λt} are asymmetric Sonin spaces, nonzero and different from each other — de Branges).

*Proof.* 1 − P_{λt} ≤ 1 − P_t and 1 − P̂_{λt} ≤ 1 − P̂_t give the inclusion. Strictness: Sonin spaces at the two scales
are the de Branges–Sonine spaces of a strictly ordered chain (de Branges, "Self-reciprocal functions", 1964; Burnol 2002)
— CITED; checked numerically below at λ² = 2, 3, 5. Standardness in the common space would need equal defects. ∎

**Proposition 2 (PROVED) — the natural translations move the two halves in opposite directions.** In ACL's semilocal
picture (eq. (53)): on L²(ℝ₊*, d*u), P_t = 1_{(0,t]}, and the Fourier transform is F_S = I∘U with I: u ↦ 1/u and U the
Mellin multiplier by u_S. From IUI = U* and IP_tI = 1 − P_{1/t}:

  **P̂_t = U*(1 − P_{1/t}) U.**                                                            (1)

So K = L²(0,1] and L = U*·L²[1,∞): the two descriptions are the two **oppositely oriented half-lines** (two Hardy
spaces, in the Mellin variable), twisted by the unimodular multiplier U. Dilations V_a (u ↦ au) commute with U, map
K into K only for a ≤ 1 and L into L only for a ≥ 1. No one-parameter half-sided translation preserves K + iL. Any
canonical repair (adding a standard subspace inside Sonin_t ⊖ Sonin_{λt}) is a choice, not "from the theory". ∎

So the answer to B is **no**: there is no positive generator of hsm type. The forward ("causal") structure that does
exist is the Hardy/Toeplitz structure in (1), and that is what §2 makes exact.

**Numerical witness (NUMERICAL, `checks_2026-12-10_modular/hsm_sonin_nesting_check.py` + `.log`).** Even-Hermite Galerkin
(F exactly diagonal), t = 1, N = 120 and 160 modes. Sonin-proxy dimensions #{eig(2−A_a−FA_aF) > 2−10⁻⁶}:
N=160: a=1: 112, a=√2: 96, a=√3: 86, a=√5: 69 (the gap grows with N, as for an infinite-codimension inclusion).
Nesting: Sonin_{√5} ⊂ Sonin_1 to 5·10⁻⁸. Explicit witnesses w ∈ Sonin_1 ⊥ Sonin_λ (overlap ≤ 5·10⁻¹⁵) with
⟨w,U_1w⟩ = 2 − 10⁻⁸ but ⟨w,U_λw⟩ = 1.12 (λ²=2), 1.35 (λ²=3), 1.26 (λ²=5): directions where H_s(1) is not cyclic
and H_s(λ) is. Stable between N = 120 and 160.

---

## 2. What the pair really is: Hankel operators of the zero-counting clock phase (PROVED identity, new reading)

From (1), with H_u := (1−P) U P (the Hankel operator of the symbol u_S: "past → future leakage" of the phase) and
T_u := P U P (Toeplitz):

  **P P̂ P = H_u* H_u,   P(1−P̂)P = T_u* T_u,   T_u*T_u + H_u*H_u = P.**                       (2)

(PROVED: two lines from (1).) Hence the principal-angle cosines of the pair are the **singular values s_n of the
Hankel operator H_u**, and with HEURISTIC-free algebra (HOTC-25 Thm 1):

  Δ_n = (1 − s_n)/(1 + s_n),   log Δ_n = −2 artanh s_n,   T = 1 − P − P̂ = U*[P,U] has generic spectrum ±s_n.   (3)

At scale λ, conjugating by the dilation V_λ (multiplier λ^{it}, commutes with U) turns the pair at scale λ into the
pair at scale 1 with symbol V_λ²U. The symbols are (ACL (53) and §8.1; [4] Lemma 2.34):

  u_∞(it) = Γ_ℝ(½−it)/Γ_ℝ(½+it) = **e^{−2iθ(t)}**, θ = Riemann–Siegel angle (ACL state this explicitly);
  u_p = ratio of the local Euler factors, smooth and periodic in t (period 2π/log p) (CITED; I write it as
  L_p(½−s)/L_p(½+s) by analogy with u_∞ — the exact normalization is in [4], not re-derived here).

So on the line u_S(it)·λ^{2it} = e^{−2i(Θ_S(t) − t log λ)}, with

  **Θ_S(t) = θ(t) + π S_S(t),  S_S(t) = (1/π) arg ∏_{p∈S}(1 − p^{−½−it})^{−1}**,                     (4)

i.e. the smooth part of the zero-counting function N(t) = θ/π + 1 + S(t), with S(t) replaced by its finite-Euler-product
version. **No zeros enter**: Θ_S is built from Γ and finitely many primes.

**Consequences.**
(a) PROVED identity: the modular angles of Daniel's two descriptions at scale λ = Hankel singular values of the phase
e^{−2i(Θ_S(t) − t log λ)}: "clock phase minus window phase". Daniel's leakage identity T*T + H*H = I ("Arithmetic shadow
boundary: mass-limit and leakage audit", §5) is (2) verbatim with this symbol.
(b) HEURISTIC (stationary phase; matches ACL §8.7): θ'(t) = ½log(t/2π) + O(t⁻²), so the phase Θ_∞ − t log λ is
stationary exactly at **t = 2πλ² = γ**, the prolate parameter. Below γ the clock runs slower than the window
(undersampling) and the Hankel singular values sit near 1 (near-self-dual modes); the expected count is the winding
deficit (γ log λ − θ(γ))/π = **λ² + 1/8 + O(λ⁻²)** per sector, which is ACL's Fact 4.2 count and the plunge of the Fuchs
ladder. This is the zero-free version of ACL's "deficit TL/π − N(T) is maximal at T = γ".
(c) CITED (classical explicit formula: Weil 1952, Bombieri 2000; equals ACL Thm 8.1 combined with the trace formula
Tr(M_φ U*[P,U]) = (1/2π)∫ φ d(−arg u)): for f supported in [λ⁻¹, λ],

  QW_λ(f,f) = (pole terms) + (1/π) ∫ |Mf(it)|² Θ_S'(t) dt.                                         (5)

With the pole conditions, **Weil positivity on the window = the clock Θ_S runs forward when viewed at the
window's resolution π/log λ** (Mf has exponential type log λ): positivity of a truncated Toeplitz form with symbol Θ_S'.
θ' < 0 only for t ≲ 6.29 (absorbed by the pole/zero-integral conditions); the prime phases oscillate in sign.
(d) PROVED (consistency): ACL Lemma 8.2's margin is exactly "slow the clock by log σ":
(1/π)∫|Mf|²·log σ dt = 2 log σ‖f‖². So the "2 log σ ‖f‖²" (my HOTC-25 Haar-volume reading) is the Haar volume of
the annulus [1, σ] counted for P and for P̂ **and** a uniform shift of the clock rate. Both readings are the same identity.

**Status.** The identities (1)–(3) are elementary but I did not find them stated as such in ACL, which works with
[H,u] directly (quantized calculus); no wider novelty search was run for this reading → PARTIALLY KNOWN
(certainly implicit in Connes–Moscovici / ACL).

**What this says about "what tips the balance" (HEURISTIC, in Daniel's language).** The mirror-odd sign is the
**direction of Hankel leakage of the clock phase**: T = U*(PU(1−P) − (1−P)UP) is future→past leakage minus
past→future leakage of e^{−2iΘ_S}, and J swaps the two (that is why T is J-odd). Weil positivity says the net leakage
seen through θ(f) runs one way: the clock runs forward. Daniel's zitterclock picture (θ(t) is the clock, χ = e^{−2iθ}
is the coupling between the two copies, S(t) is the ripple) is, on these formulas, literally the symbol of the pair.

---

## 3. Forward structure and Daniel's causal-innerness endpoint (CITED + HEURISTIC)

The only forward structure is the Hardy one in (1). Daniel's "Arithmetic Principal Series, the Prime–Archimedean Heat
Trace, and Exact Reflection-Positive Criteria for the Riemann Hypothesis" proves (abstract; § causal Hardy defect;
Thm shifted causality; exact causal Möbius inverse) that the anticausal leakage sup_ω‖Π₋M_{Θ_ω}|_{H²₊}‖ — a Hankel
norm — is 0 or 1 according as RH holds or not, and that no approximate-functional-equation split removes the defect
("missing causal innerness"). Our Hankel H_u has norm 1 always (Sonin ≠ 0, Coburn), so it is not his Θ_ω; the two
symbols differ (u_S is explicit and zero-free; Θ_ω involves the completed function). Any Borchers-type positive-generator
argument on the multiplicative side would have to produce causal innerness, i.e. end at his criterion. Logged so that
"find a positive generator on the multiplicative side" is not retried as an independent route.

---

## 4. Fallback: the ACL Prop 8.18 finite Schur block, combined with Daniel's tools

ACL Prop 8.18 (CONDITIONAL on (H2′), (R1), (R2)): if λ_min(𝔖|_{V′}) ≥ −η(λ) → 0, with V′ = V_tr ⊕ ℂρ_ev ⊕ ℂρ_odd,
dim V′ = O(Aσ² log λ) + 2, then ε_λ ≥ 0. ACL §8.8 Q3 asks for a numerical audit of this block.

**4.1 The pole directions (NUMERICAL, `pole_block_compensation_check.py` + `.log`).** ρ_ev = u^{½}+u^{−½},
ρ_odd = u^{½}−u^{−½} on the window, QW = W₀₂ − W_ℝ − Σ_p W_p (ACL (6)–(8)):

| λ² | sector | pole W₀₂ | arch W_ℝ | primes ΣW_p | QW(ρ,ρ) | ‖ρ‖² | Rayleigh |
|---|---|---|---|---|---|---|---|
| 2 | ev | 3.921 | 3.398 | 0 | 0.523 | 2.801 | 0.187 |
| 3 | ev | 10.155 | 7.933 | 1.644 | 0.579 | 4.507 | 0.128 |
| 5 | ev | 23.097 | 15.201 | 7.269 | 0.627 | 6.797 | 0.092 |
| 50 | ev | 235.08 | 71.64 | 162.71 | 0.734 | 21.68 | 0.034 |
| 250 | ev | 904.79 | 150.30 | 752.63 | 1.865 | 42.54 | 0.044 |
| 2/3/5 | odd | — | — | — | 0.0075 / 0.0158 / 0.0360 | | 0.268 / 0.141 / 0.100 |
| 50/250 | odd | −18.21 / −209.17 | 9.74 / 42.55 | −28.51 / −252.83 | 0.552 / 1.114 | 6.04 / 20.45 | 0.091 / 0.054 |

The pole and prime columns reproduce ACL's quoted 235 / 163 (λ²=50) and 905 / 753 (λ²=250), which checks the code.
The even–odd cross term is 0 (ι-parity), so the pole part of V′ is diagonal. Both pole directions are positive at every
tested λ, but only after a near-cancellation: at λ²=250 the diagonal pole mass 905 is cancelled by primes (83%) and by
the archimedean term (17%), leaving 1.9 (0.2%). ACL write that the net value is "of order λ"; at λ²=50, 250 I find 0.73
and 1.87, i.e. Rayleigh quotients 0.03–0.04 rather than O(1). I did not resolve this difference (NUMERICAL; it does
not change the sign).

This is Daniel's rule from "Arithmetic observer positivity, fixed-window forcing, and selected-prime compensation"
(two-box collision form): "compensate locally, complete the diagonal globally, then estimate". The pole term is the
diagonal mass, the primes are the off-diagonal part of a positive collision form, and the archimedean term completes it.
In clock language (5), the pole block measures how the clock Θ_S balances the two pole functionals at the edge of the
window.

**4.2 What would finish the block (OPEN; precise plan).** The full 𝔖|_{V′} needs the transition modes V_tr
(𝓔-images of the prolate modes with δ_m ∈ (τ, 1−κ_{n₀}(σ))) and the couplings to their complement W. This is
non-minuscule (O(1) entries), so double precision is enough for the block, but the minuscule complement must be
removed exactly (ACL's 𝓔-prolate conditioning), which needs high precision at λ² ≥ 3 (δ₄ ~ e^{−4πλ²}). Daniel's tools for
the estimate:
 - **Parallel-sum / Schur identity** ("The Shadow Euler Identity", Thm parallel): the Schur complement 𝔖 = A − BD⁻¹B* is
   a parallel sum, monotone in each argument. This gives the monotonicity step ACL use, in closed form.
 - **One-sided two-box criterion** ("Arithmetic observer positivity…", Thm onesided, Lemma landau): positivity of the
   2×2 Weil block on {f_ℓ, T_t f_ℓ} is C_ℓ(0) − C_ℓ(t) ≥ 0. This is a two-dimensional instance of Prop 8.18. The fixed
   window H_ℓ(z) = ℓ(sinh(ℓz/2)/(ℓz/2))² has zeros only on iℝ: a positive-definite test family adapted to V′.
 - **Selected-prime compensation** (same draft, the n(z) − n(qz), ζ(s)/ζ(s+1) construction): compensate the largest
   prime contributions in the pole block locally before the Schur estimate. That draft also proves the two-channel
   quadratic residual cannot vanish, so compensation never removes the block entirely.
 - **Heat-trace complete monotonicity** ("Arithmetic Principal Series…", abstract): RH ⟺ 𝒦(t) completely monotone
   ⟺ [𝒦(t_i+t_j)] PSD. For the finite block, a finite Hankel-PSD test is a natural certificate format.
 - Team: KMSMetricWeylPositivity (cross-resolvent = Schur energy, GPPVerify) gives the Lean side of the Schur step.

---

## 5. File-by-file usable findings (Daniel's drafts, by title; not committed)

| Draft (title) | Where | What it gives here | Label |
|---|---|---|---|
| Arithmetic observer positivity, fixed-window forcing, and selected-prime compensation | § fixed window; Thm fixedwindow; Thm onesided + Lemma landau; § selected-prime compensation; § two-box collision form; open problems at the end | RH ⟺ \|C_ℓ(t)\| ≤ C_ℓ(0); one-sided version = 2×2 Schur block of Prop 8.18; compensation operators; "compensate locally, complete the diagonal globally" (matches §4.1 exactly) | CITED (his theorems are equivalences, so they hold via Alpöge); fit to Prop 8.18 HEURISTIC |
| Arithmetic Principal Series, the Prime–Archimedean Heat Trace, and Exact Reflection-Positive Criteria for the RH | abstract; § causal Hardy defect; Thm shifted causality; Burnol causality; exact causal Möbius inverse; "unique factorization supplies the one-sided causal bulk" | Heat-trace and PSD criteria; anticausal Hankel leakage 0/1 dichotomy = the endpoint of any forward-structure route (§3) | CITED |
| The Shadow Euler Identity | Thm parallel; heat-kernel criterion; Stieltjes criterion | Parallel-sum form of the Schur complement (monotonicity step of Prop 8.18) | CITED |
| Arithmetic shadow boundary: mass-limit and leakage audit | §5 one-pole calibration; defect identity T*T + H*H = I | Exactly identity (2) of this note, with symbol u_S | PROVED (match) |
| Arithmetic holography — a rigorous formulation | THEOREM 3 (Paley–Wiener Mellin Hardy) | The Hardy half-lines in (1) | CITED |
| Haar Positivity: From Weil to Wightman | Prop shadow-reflection; Thm universal-positivity | Haar-volume reading of the 2 log σ margin (§2(d)) | HEURISTIC fit |
| An exact arithmetic free QFT: prime Fock sectors, a mass gap, and bulk–boundary reconstruction | reflection positivity; scale symmetry vs gap | Why an exact dilation symmetry and a gap cannot coexist (consistent with Prop 2: dilations break the pair) | HEURISTIC fit |
| Zitterbewegung as Oscillation Across the T-Boundary | whole | θ(t) as the clock, χ as the coupling of the two copies: on (4) this is the symbol of the pair | HEURISTIC dictionary on PROVED formulas |
| Mellin Kinematics and the Geometry of Scale | (steering file) | The multiplicative-line picture used in (1) | background |
| Self-Dual Interfaces; The Shadow Horizon; Location, Multiplicity, and Exclusion; The Shadow Principle; A Haar Spectral Dichotomy; Plancherel and Peter–Weyl; Why String Theory Works; the celestial-loop and Ward drafts; the dated md notes; "The d = 1 Shadow Theory: Axiom Package (Draft)" | read | No statement bearing directly on the mirror-odd sign, scale transport, Prop 8.18 or the δ_{4j} lower bound beyond the above | — |

---

## 6. Dead ends logged (do not retry)

1. **hsm for H_s(t) ⊂ H_s(λt)** and its one-sided pieces: not standard inclusions, because the Sonin cyclicity defects differ
   (Prop 1; numerical witness). DEAD END (PROVED).
2. **A single half-sided dilation semigroup preserving K + iL**: K and L are oppositely oriented Hardy half-lines
   (Prop 2). DEAD END (PROVED).
3. **Positive generator on the multiplicative side as an independent route**: reduces to causal innerness (Daniel's
   0/1 Hankel leakage criterion). DEAD END as an independent route (CITED).
4. **Ad hoc completion of H_s(t) inside Sonin_t ⊖ Sonin_{λt}**: non-canonical. DEAD END for "from the theory alone".

## 7. Best next step (OPEN, zero-free)

Prove the lower bound ε_λ(j) ≥ c·δ_{4j} in the **Hankel form**: on the near-self-dual block, QW_λ = Tr(θ(f)·U*[P,U]·θ(f)*)
with U = e^{−2iΘ_S}. ε_λ(j) is controlled by how far the Hankel singular values s_n of e^{−2i(Θ_S − t log λ)} sit below 1
(δ_n = 1 − s_n). Concretely: (i) establish the Hankel count of (b) rigorously (Widom/Landau-type asymptotics for
Hankel operators with a phase that has one stationary point); (ii) show that adding the primes (the S_S ripple) moves
the singular values by at most the Fuchs ladder spacing (a Hankel perturbation bound). Together these would give the
δ_{4j} ladder for QW directly from the symbol, with no zeros. In parallel, the numerical audit of the full 𝔖|_{V′}
(ACL §8.8 Q3) at λ² = 2, 3, 5 in mpmath, with the pole rows from §4.1 as the validated starting point.
