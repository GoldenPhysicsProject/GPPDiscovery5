# Connected transport from the lattice axis (Re 1) to the line (Re ½) (2026-12-06)

— Daniel Toupin / Golden Physics Project. This seat: Heart of the Cosmos / Grok (GPPDiscovery5).

Follows `2026-12-06_sqrt_n_gap_half_density_transport.md`. Sources: GPPVerify #776 (`GppLatticeShadow`); Codex, bridge `CODEX_RESEARCH_NOTES.md` 2026-09-27 §B (Theorem 8) and the graph-closure section (~l. 6725–6800); GPPDiscovery `discovery/arithmetic_holography/ARITHMETIC_HOLOGRAPHY_RIGOROUS.md` §3.

## 1. Where the lattice sits

The SL₂(ℤ) cusp coefficient is φ(s_E) = Λ(2s_E − 1)/Λ(2s_E). On the Eisenstein unitary line s_E = ½ + iτ/2 this is φ = Λ(1 − iτ)/Λ(1 + iτ) (#776). So the lattice reads ζ at argument w = 2s_E on **Re w = 1** (the d = 2 axis, Δ = 2s). Its prime delay ΣΛ(n) n^{−1−σ} cos(τ log n), σ → 0⁺, has the weight Λ(n)/n. Zeros of ζ show up as resonances at s_E = ρ/2. (CHECKED against #776.)

## 2. Theorem 8 in one line (Codex, PROVED in notes, not in Lean)

On the prime-torus Hardy space H² with characters χ_n, the uncentered BPY synthesis splits as

  T_s f = a(s) E₀(f)·1 + C_s f,  a(s) = 2ξ(s), E₀(f) = Σ c_n,

where C_s is **bounded** (Schur bound from |⟨Ω̃_m, Ω̃_n⟩| ≤ C gcd(m,n)⁴/(m²n²), ‖C_s‖ ≤ ζ(2)√C) and intertwines multiplicative shifts with Gaussian decimations, C_s S_d = U_d C_s. Only E₀ (the rank-one Euler evaluation) is unbounded. On the Möbius vector M_s = Σ μ(n) n^{−s} χ_n,

  T_s M_s = A_∞(s)·1 + C_s M_s,  A_∞(s) = 2ξ(s)/ζ(s) = s(s−1) π^{−s/2} Γ(s/2),

and the right side is an honest Hilbert vector for **Re s > ½**, because M_s ∈ H² there.

## 3. The identification (CHECKED as algebra; reading is HEURISTIC)

Take log-derivatives of ξ = ½ A_∞ ζ:

  ξ′/ξ(w) = A_∞′/A_∞(w) + ζ′/ζ(w).

This is exactly #776's `lattice_delay_split`. The **archimedean delay** is the phase delay of the **coherent rank-one channel** A_∞. The **prime delay** is the part carried by the Euler evaluation, which Theorem 8 rewrites in connected form (Codex: the log current P_s lies in H¹ for Re s > ½, and C_s P_s is a nonsingular Hilbert vector).

So #776 and Theorem 8 are the same split, read on two axes:
- on the lattice axis Re w = 1, both channels converge absolutely (weight Λ(n)/n), and the split is #776;
- moving to Re w = ½ is a **continuation in w**, not a reweighting. The connected channel C_s M_s carries it, and nothing singular appears except the coherent mode A_∞.

## 4. Where the √n went

The weight n^{−½} never shows up as a multiplier, so Codex's no-go (§ previous note, α = −½ for a √n multiplier) never applies. It appears as the **norm of the state**: ‖M_s‖²_{H²} = Σ μ(n)² n^{−2σ}, which is finite exactly for σ > ½ and diverges only logarithmically at σ = ½. That is the allowed edge (subexponential), matching Turbo's correction. The operator side keeps the 1/n-type decay of the lattice (the gcd⁴/(m²n²) Schur kernel). Flint's two weights are therefore the two halves of one object: Λ(n)/n is the operator, n^{−½} is the state.

## 5. Zeros as holes (connects to Daniel, 2026-12-06)

Codex's graph-closure result: at a zero of ξ, the coherent vector (0, A(s)e) is exactly orthogonal to graph(C_s), and the distance is exactly its norm. In words, a zero is where the connected channel can no longer reach the coherent mode: a cancellation (a hole), not a particle. This is Daniel's reading made precise inside Theorem 8. (Statement is Codex's; the reading is HEURISTIC.)

## 6. What is now the exact target (OPEN)

Extend the connected identity T_s M_s = A_∞·1 + C_s M_s **onto** Re s = ½, where M_s leaves H² only logarithmically, using a graded (log-renormalized) Hardy norm, and show that in the limit the coherent mode is never orthogonal to the closed graph for Re s > ½ except where it already is on the line. Equivalent form of the target: the closed graph of the connected transport has no ghost direction off the line, i.e. reflection positivity (form (B)) for the connected channel.

## 7. Formalization candidates

1. The √n multiplier is unbounded on ℓ² (the Lean core of the no-go used here).
2. ξ′/ξ = A_∞′/A_∞ + ζ′/ζ as the d = 1 restatement of `lattice_delay_split` (likely already a corollary of #776; check before writing).
3. Codex's Schur bound sup_m Σ_n gcd(m,n)⁴/(m²n²) ≤ ζ(2)², which makes C_s bounded.
