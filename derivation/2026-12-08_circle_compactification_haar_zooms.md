# Closing the scale direction into the circle: Haar zooms and an invariant vacuum (2026-12-08)

— Daniel Toupin / Golden Physics Project. This seat: Heart of the Cosmos / Grok (GPPDiscovery5).

RH is NOT claimed. Follows derivation/2026-12-08_arithmetic_reeh_schlieder.md (inside: positive energy, no invariant vacuum; outside: invariant vacuum, no positive energy).

## 1. The circle model of the inside (CHECKED, known)
L²(0,1) ≅ H²(Re s>½) ≅ H²(disk) by a Cayley-type map (Daniel's w-picture: the line becomes the unit circle).
Noor (arXiv:1809.09577): RH ⇔ 1 ∈ closed span{h_k : k ≥ 2} in H², h_k(z) = (1/(1−z)) log((1+z+…+z^{k−1})/k);
equivalently RH ⇔ span{h_k} dense in H².
Peter–Weyl for the circle group gives the discrete basis z^m; positive energy = H² = {m ≥ 0}.

## 2. Whole-number zooms on the circle are Haar isometries (CHECKED, classical)
C_n f(z) = f(z^n). z ↦ z^n pushes Haar measure on the circle to Haar measure, and z^n is inner with value 0 at 0,
so C_n is an isometry of H² (Nordgren 1968). C_m C_n = C_{mn}. The vacuum 1 is invariant: C_n 1 = 1.

**So in the circle model all three Reeh–Schlieder inputs hold in ONE space:**
(a) positive energy (H², m ≥ 0), (b) invariant vacuum (C_n 1 = 1, Haar), (c) the zooms are unitary-type (isometries).
This is the compactified version Daniel asked for (Haar + Peter–Weyl + unitarity + whole-number zooms). CHECKED.

## 3. Where ζ's data sits: one explicit weight (CHECKED by direct computation)
Noor's semigroup W_n f = (1+z+…+z^{n−1}) · f(z^n) satisfies W_n = M_{D_n} C_n with D_n(z) = (1−z^n)/(1−z),
and W_n h_k = h_{nk} − h_n (Noor). Direct check:
  D_n · C_n h_k = (1/(1−z)) [log(1−z^{nk}) − log(1−z^n) − log k] = h_{nk} − h_n.
So the Nyman–Báez-Duarte vectors are covariant under the Haar zooms only up to the multiplier D_n
(a Dirichlet-kernel weight, zero at the n-th roots of unity except z = 1).
Interpretation (HEURISTIC): D_n is the "mass" at the fold point 1 — it equals n at z = 1 and is the only place ζ's integer structure enters the zoom action.

## 4. Status
- Compactification gives an invariant vacuum + positive energy + Haar-isometric zooms: CHECKED.
- Reeh–Schlieder conclusion (span{h_k} dense, i.e. RH): OPEN. The missing bridge is locality: a Reeh–Schlieder proof needs the local vectors to be (operator)·(invariant vacuum) with the operators commuting with or covariant under the symmetry. Here the covariance is twisted by D_n.
- Exact next target (OPEN): either (i) find a unitary U on H² with U C_n U^{-1} = W_n-compatible action and U1 still invariant, absorbing D_n; or (ii) show D_n is a coboundary for the semigroup (D_{mn}(z) = D_m(z) D_n(z^m) — CHECKED cocycle identity, since (1−z^{mn})/(1−z) = [(1−z^m)/(1−z)]·[(1−z^{mn})/(1−z^m)]) of the form D_n = g(z^n)/g(z) with g, 1/g bounded. g(z) = 1/(1−z) solves it formally but is not bounded: D_n = (1−z^n)/(1−z) = g(z)/g(z^n)·… (exact: D_n = g(z)/g(z^n)). The unboundedness of g = 1/(1−z) at the fold point z = 1 is exactly the pole of ζ at s = 1.
So the whole obstruction is concentrated at the single point z = 1 (the fold point / critical-line "1").

## Novelty
H² / W_n formulation: Noor 2019; Dixit–Ghosh–… 2111.05398, 2203.05030. C_n isometry: Nordgren 1968. The observation that W_n = M_{D_n}C_n is a coboundary twist by g = 1/(1−z), concentrating the obstruction at z = 1, not found in those three; Zenodo check pending.

## 5. Untwisting: primes appear at the fold point (CHECKED; sympy check k ≤ 39, d ≤ 59)
D_n = g(z)/g(z^n) with g = 1/(1−z), so W_n = M_g C_n M_{1/g}. Set u_k = (1−z) h_k = log(D_k(z)/k). Then
  C_n u_k = u_{nk} − u_n   (pure Haar-isometric covariance, no weight).
D_k(z) = ∏_{d|k, d>1} Φ_d(z) (cyclotomic polynomials) and Φ_d(1) = p if d = p^a, else 1, i.e. log Φ_d(1) = Λ(d) (von Mangoldt).
Hence u_k = Σ_{d|k, d>1} v_d with v_d(z) = log(Φ_d(z)/Φ_d(1)) = log Φ_d(z) − Λ(d), and span{u_k} = span{v_d} (Möbius).
Reading (HEURISTIC): the basic "fields" are log Φ_d; the vacuum subtraction that makes them vanish at the fold point z = 1 is exactly Λ(d) — the primes live at the fold point.
Logic: M_{1−z} is bounded, injective, with dense range (1−z outer), so RH ⇒ span{v_d} dense in H² (PROVED from Noor). Converse: OPEN (it would need control of M_{1/(1−z)} at z = 1).
Target (OPEN): Reeh–Schlieder for (H², vacuum 1, Haar isometries C_n) with local vectors v_d, then transfer back through the single point z = 1.

## 6. Transfer through z = 1 — honest outcome (same day)
CORRECTION: Noor (arXiv:1809.09577, Thm 9) proves (I−S)𝒩 = span{u_k} is dense in H² UNCONDITIONALLY (S = shift, I−S = M_{1−z}).
So "RH ⇒ span{v_d} dense" (§5) is superseded: the Haar-covariant circle side is complete for free and carries NO RH information.
All of RH sits in the transfer through z = 1:
  RH ⇔ inf_{u ∈ span{v_d}} ∫_circle |(1−z) − u|² / |1−z|² dθ = 0,
i.e. completeness in H² with the weight |1−z|^{−2}, which is non-integrable exactly at the fold point. (CHECKED: ‖1 − u/(1−z)‖_{H²} equals that weighted norm.)
In that weighted space the vacuum 1 has infinite norm — the same obstruction as §1 of the Reeh–Schlieder note (x^{−1/2} ∉ L²), now localized at one point.
DEAD END (logged): Reeh–Schlieder via Haar zooms on the circle. It proves only what is already unconditional (density in H², Noor Thm 9; compact-open density, Thm 10); it cannot see the weight at z = 1.
OPEN target (exact): completeness of {log Φ_d(z) − Λ(d)} in H²(|1−z|^{−2}dθ) modulo approximating (1−z). Equivalent to RH; attack it at the single point z = 1 (local behaviour of Σ c_d (log Φ_d − Λ(d)) near the fold point).
RH NOT claimed.

## 7. Local analysis at the fold point z = 1 (Dec 8, 2026)

**PROVED (elementary; sympy-CHECKED d = 2..79):**
- For d ≥ 2, Φ_d is palindromic of degree φ(d), so Φ_d'(1)/Φ_d(1) = φ(d)/2. Also Φ_d(0) = 1.
- Hence v_d(z) = log Φ_d(z) − Λ(d) **vanishes at z = 1**, and v_d(z)/(1−z) → −φ(d)/2 there (Euler's φ appears).
- So every prime piece cancels the weight 1/|1−z|² by itself: near z = 1 all the functions g_d := v_d/(1−z) are smooth. **The fold point is not a local obstruction.** This corrects the "all RH sits at z = 1" phrasing of §6.
- Inner product with the vacuum: ⟨g_d, 1⟩_{H²} = g_d(0) = −Λ(d). The von Mangoldt function is the vacuum overlap of each piece.

**Where the singularities really are:** g_d has logarithmic singularities exactly at the primitive d-th roots of unity e^{2πi a/d}, i.e. at the Farey fractions a/d on the circle (z = 1 is the fraction 0/1 = 1/1, where the singularity is removed by subtracting Λ(d)).

**Status of the target:** since u_k = Σ_{d|k, d>1} v_d, span{g_d} = span{h_k}; the weighted target of §6 is exactly Noor's criterion RH ⇔ 1 ∈ closure span{h_k} in H². It is a restatement, not new content (labelled honestly).

**Converged picture (HEURISTIC → target):** the RH content lives on the Farey points of the circle, not at the single point 1. Approximating the vacuum 1 requires the log-singularities at all roots of unity to cancel in L²-mean, with coefficients obeying Σ c_d Λ(d) → −1. This is the circle form of Franel–Landau (RH ⇔ Farey discrepancy O(N^{½+ε})). OPEN: a direct estimate of that cancellation.

DEAD END logged: "localize at z = 1" — the weight is neutralised piece by piece, nothing to gain there.

## 8. The circle model is the Bost–Connes system; Noor's criterion in its language (Dec 8, 2026)

**Dictionary (PROVED, direct):** on H²(disk) with basis z^m:
- multiplicative isometries μ_n : z^m ↦ z^{nm} (the Haar zooms C_n of §2);
- additive phases e(a/d) : f(z) ↦ f(e^{2πi a/d} z), i.e. z^m ↦ e^{2πi am/d} z^m (rotation by Farey points, §7);
- energy H z^m = (log m) z^m, Tr e^{−βH} = ζ(β) on the span of z^m, m ≥ 1.
These satisfy the Bost–Connes relations (μ_n e(r) μ_n* = (1/n)Σ_{ns=r} e(s), μ_n*μ_n = 1); this is the regular representation of the BC algebra (Bost–Connes 1995), with an added vacuum Ω = z^0.

**Noor's vectors in BC form (PROVED; sympy-CHECKED k = 2..8 to order 39):**
with the "log state" L = Σ_{m≥1} z^m/m = −log(1−z),
  u_k = log((1+z+…+z^{k−1})/k) = (1 − μ_k) L − (log k) Ω.
The energy of state k is exactly the vacuum coefficient. So:

**Target (equivalent to RH, via Noor 2019 + §6):** (1−z) lies in the closure of span{(1−μ_k)L − (log k)Ω : k ≥ 2} in H²(|1−z|^{−2}dθ).
In words: the zoom-defects of the log state, each corrected by its own energy times the vacuum, must reach the fold vector 1−z.

**Link to "s = Δ: the Riemann CFT" (v5, Toupin, Dec 2026), §7:** the paper's Möbius orbit S_N = −Σ μ(k) U_k{1/x}, U_k f(x) = f(kx), is the same structure on L²(0,∞): U_k is the half-line version of μ_k, and the fractional part {·} is the ℝ/ℤ wrap (Decoding Reality v5.1 conclusion: "no circle is required; only the group structure of ℝ/ℤ").

**Honest status:** the BC system is a theory built with no zeros (open item 1 of the paper wants exactly this kind of object), but its Hamiltonian spectrum is {log n}, not the zeros. The zeros enter only through the Noor/e_corr pairing, i.e. the open step is unchanged: identify the pairing. Connes' sign obstruction (paper item 4) is the known wall for BC-type routes. RH not claimed. NEXT: the KMS/Haar state at β = 1 restricted to span{u_k}: compute its Gram matrix ⟨u_j,u_k⟩ in the weighted norm in closed form (Λ, φ, log terms).
