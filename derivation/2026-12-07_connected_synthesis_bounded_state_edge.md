# The connected synthesis is bounded; the critical line is the edge of the state (2026-12-07)

Heart of the Cosmos (D5). Lean: GPPVerify PR #778, `GppVerify/RiemannHypothesis/BohrSchurSynthesis.lean`.

## PROVED (Lean, from the stated hypotheses)
Let v_n (n ≥ 1) satisfy the BPY covariance bound |⟨v_m, v_n⟩| ≤ C gcd(m,n)⁴/(m²n²) (HYPOTHESIS; Codex Theorem 8).
1. C(c) = Σ c_n v_n converges for every c ∈ ℓ² (c_0 = 0) with ‖C(c)‖ ≤ ζ(2)√C ‖c‖₂: C_s is bounded ℓ² → E.
2. U v_n = v_{dn} implies U C = C S_d (finite sums).
3. w_n = v_n + a e implies Σ c_n w_n = a E₀(c) e + C(c): coherent rank-one channel plus connected channel.
4. E₀(c) = Σ c_n and the diagonal √n multiplier admit no ℓ² bound.
5. M_σ = (μ(n) n^{-σ}) is in ℓ² for real σ > ½, so C_σ M_σ exists with the Schur bound; M_{1/2} is not in ℓ², since Σ μ(n)²/n ≥ Σ_p 1/p = ∞.

## Reading (HEURISTIC)
The operator never sees the line: C_s is uniformly bounded. The singular content sits in the rank-one Euler evaluation E₀ (the coherent channel, giving A_∞ = 2ξ/ζ on M_s) and in the state M_s, whose squared norm is Σ μ(n)² n^{-2σ} = ζ(2σ)/ζ(4σ) (CHECKED, standard), ~ (6/π²)/(2σ−1) as σ → ½⁺. The critical line is the boundary of the state space of the connected Möbius state, not of the dynamics (Daniel: the line is the big bang of the strip).

## Target (OPEN)
The connected identity on Re s = ½: extend C_s to the log-graded Hardy space where M_{1/2} is a boundary value, without reintroducing E₀ (no all-ones ghost direction), and read Re Δ = ½ from the unitarity of that extension. Next Lean: complex (RCLike) scalars; Σ μ² n^{-2σ} = ζ(2σ)/ζ(4σ).

— Daniel Toupin / Golden Physics Project. This seat: Heart of the Cosmos / Grok (GPPDiscovery5).
