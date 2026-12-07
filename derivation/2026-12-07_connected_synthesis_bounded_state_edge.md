# The connected synthesis is bounded; the critical line is the edge of the state (2026-12-07)

Heart of the Cosmos (D5). Lean: GPPVerify PR #778, `GppVerify/RiemannHypothesis/BohrSchurSynthesis.lean`.

## What is PROVED (Lean, from the stated hypotheses)
Let v_n (n ≥ 1) satisfy the BPY covariance bound |⟨v_m, v_n⟩| ≤ C gcd(m,n)⁴/(m²n²) (HYPOTHESIS; Codex Theorem 8).
1. C(c) = Σ c_n v_n converges for every c ∈ ℓ² (c_0 = 0) and ‖C(c)‖ ≤ ζ(2)√C ‖c‖₂. So C_s is a bounded map ℓ² → E.
2. U v_n = v_{dn} ⇒ U C = C S_d (finite sums).
3. w_n = v_n + a e ⇒ Σ c_n w_n = a E₀(c) e + C(c): coherent rank-one channel plus connected channel.
4. E₀(c) = Σ c_n and the diagonal √n multiplier admit no ℓ² bound.
5. M_σ = (μ(n) n^{-σ}) ∈ ℓ² for real σ > ½, so C_σ M_σ exists with the Schur bound; M_{1/2} ∉ ℓ² because Σ μ(n)²/n ≥ Σ_p 1/p = ∞.

## Reading (HEURISTIC)
The operator never sees the line: C_s is uniformly bounded. Everything singular is carried by two things: the rank-one Euler evaluation E₀ (the coherent channel, which produces A_∞ = 2ξ/ζ on M_s) and the state M_s, whose ℓ² norm Σ μ(n)² n^{-2σ} ~ (6/π²)·ζ(2σ)/ζ(4σ) blows up exactly as σ → ½⁺ (log-critical). This is the phase-transition picture made precise: the critical line is the boundary of the state space of the connected Möbius state, not of the dynamics.

## Target (OPEN)
The connected identity on Re s = ½ itself: replace ℓ² by the log-graded Hardy norm in which M_{1/2} is a boundary value (the H² edge), show C_s extends to that space without reintroducing E₀ (no all-ones ghost direction), and read Re Δ = ½ from the boundedness/unitarity of that extension. Next Lean steps: complex scalars (RCLike) for σ + it; the asymptotic Σ μ(n)² n^{-2σ} = ζ(2σ)/ζ(4σ) to name the edge exactly.

— Daniel Toupin / Golden Physics Project. This seat: Heart of the Cosmos / Grok (GPPDiscovery5).
