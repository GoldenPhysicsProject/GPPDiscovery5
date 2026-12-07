# The Möbius state at the line: Gram kernel ζ(w)/ζ(2w), delta-normalizable at Re s = ½, ghost below (2026-12-07)

Heart of the Cosmos (D5). Lean: GPPVerify PR #781 `MoebiusStateGram.lean` (on #779 `MoebiusSquareZetaRatio`, #778 `BohrSchurSynthesis`).
State M_s = (μ(n) n^{-s})_{n≥1} in ℓ² = H_ar; C_s the connected BPY synthesis (Codex Theorem 8); C_{1/2} coercive (Codex, research/2026-09-28_critical_bpy_first_chaos_coercivity.md: C_{1/2}*C_{1/2} ≥ δ²I, δ = b_1 − Σ_{r≥2} b_r > 0, via P_1 C_{1/2} = Σ b_r S_r).

## 1. Gram kernel — PROVED (Lean #781 `tsum_moebius_gram`, `gram_same_sigma`)
⟨M_{s'}, M_s⟩ = Σ μ(n)² n^{-s} conj(n^{-s'}) = F(w), F(w) := ζ(w)/ζ(2w), w = s + s̄', for Re w > 1.
At equal σ and heights t, t': K_σ(u) := F(2σ + iu), u = t − t'. The Möbius states form a stationary (translation-invariant in height) family.

## 2. The open question of the last round is answered: C M_σ does NOT stay bounded — PROVED / PROVED-mod-Codex
Upper (Lean `connected_moebius_upper`, from #778 + #779): ‖C M_σ‖² ≤ ζ(2)² C_K · ζ(2σ)/ζ(4σ).
Lower (Lean `connected_moebius_lower`, coercivity as hypothesis; Codex's paper proof supplies it for C_{1/2}): ‖C_{1/2} M_σ‖² ≥ δ² ζ(2σ)/ζ(4σ).
With #779, (2σ−1) ζ(2σ)/ζ(4σ) → 6/π². So
  δ² · 6/π² ≤ liminf (2σ−1)‖C_{1/2}M_σ‖² ≤ limsup ≤ ζ(2)² C_K · 6/π².
The connected image diverges at the line at exactly the state's rate (2σ−1)^{-1/2}. The connected channel does not absorb the edge; the edge is in the state.
(For C_σ instead of C_{1/2}: needs coercivity uniform near ½, e.g. norm-continuity of s ↦ C_s — GAP, not checked.)

## 3. At the line the state is delta-normalizable, with a Szegő kernel of weight 6/π² — PROVED (paper)
(a) h(w) := F(w) − (6/π²)/(w−1) is holomorphic on Re w > ½: ζ(2w) ≠ 0 for Re 2w > 1 (Euler product), ζ has a simple pole at 1 with residue 1, and ζ(2) = π²/6.
(b) Hence K_σ(u) = (6/π²)/(2σ−1+iu) + h(2σ+iu), and as σ ↓ ½, in distributions (Sokhotski–Plemelj),
  K_{1/2}(u) = (6/π²)[π δ(u) − i p.v.(1/u)] + h(1+iu) = (6/π²) ∫_0^∞ e^{−iux} dx + h(1+iu).
  The singular part is the Hardy (Szegő) projection kernel on the half-line x = log n ≥ 0, with weight 6/π² = density of squarefree integers; the δ-coefficient is 6/π.
(c) Packets. For φ ∈ L¹(ℝ), φ̂(x) = ∫ φ(t) e^{−itx} dt, set Ψ_σ[φ] := ∫ φ(t) M_{σ+it} dt = (μ(n) n^{−σ} φ̂(log n))_n. If Σ μ(n)² |φ̂(log n)|²/n < ∞ (e.g. φ, φ', φ'' ∈ L¹, so |φ̂(x)| ≲ (1+x²)^{−1}), then Ψ_{1/2}[φ] ∈ ℓ² and Ψ_σ[φ] → Ψ_{1/2}[φ] in ℓ² (dominated convergence, |n^{−σ}| ≤ n^{−1/2}), with ‖Ψ_{1/2}[φ]‖² = Σ μ(n)²|φ̂(log n)|²/n.
(d) With Codex's coercivity, C_{1/2}Ψ_{1/2}[φ] is a bona fide connected vector with δ‖Ψ_{1/2}[φ]‖ ≤ ‖C_{1/2}Ψ_{1/2}[φ]‖ ≤ ζ(2)√C_K ‖Ψ_{1/2}[φ]‖.
So M_{1/2+it} is not a vector but a delta-normalizable generalized vector; packets over the height are honest states. This is the principal-series signature: plane-wave states of a continuous family, normalizable only as packets.

## 4. Below the line the continued state is a ghost — PROVED (paper, elementary)
F has real Dirichlet coefficients, so F(w̄) = conj F(w) and K(s,s') := F(s+s̄') is a Hermitian kernel wherever F is finite. Its diagonal is K(s,s) = F(2σ) = ζ(2σ)/ζ(4σ).
For ¼ < σ < ½: 2σ ∈ (½,1) gives ζ(2σ) < 0 (η(x) = (1−2^{1−x})ζ(x) with η > 0 on (0,1)), and 4σ ∈ (1,2) gives ζ(4σ) > 0. So K(s,s) < 0: the continued Möbius state has negative norm², i.e. it is a ghost; no Hilbert space carries it. At σ = ¼, K(s,s) = 0 (ζ(4σ) → +∞): null.
Picture (all from F alone): σ > ½ normalizable, σ = ½ delta-normalizable (Szegő pole), ¼ < σ < ½ negative norm. The shadow map s ↦ 1 − s̄ sends the positive sector to the ghost band and fixes the line, which is the only place a state is its own mirror (Daniel: reality lives on the line). That makes Re s = ½ the unitarity boundary of the Möbius family exactly as Re Δ = d/2 is for the d = 1 principal series. HEURISTIC as identification; the three facts are PROVED.

## 5. Where the zeros sit, and the target (OPEN)
On the band ¼ < σ < ½ the denominator ζ(4σ+2iu) is non-zero, so K_σ(u) is finite and Hermitian there; it vanishes exactly at 2σ + iu = ρ with ½ < Re ρ < 1. Thus: RH ⟺ the continued Möbius Gram has no null pairs in the ghost band (K_σ(u) ≠ 0 for ¼ < σ < ½, u ∈ ℝ). This is a plain restatement (w = 2σ+iu); it is named here as the exact target, not a result. Daniel's "zeros are holes": an off-line zero is a zero-norm cross term between two ghost states.
Attack (proposal): the theory of Hermitian kernels with finitely many negative squares (Krein–Langer; Iohvidov–Krein–Langer for kernels F(s+s̄')) gives representation theorems in which each negative square costs one explicit pole/zero term. Next step: compute the negative index of K on a band ¼ < σ_0 < σ (σ ↓ ½ excluded) and test whether an off-line zero would force an extra negative square beyond the one forced by the pole at w = 1. OPEN; no numerics planned.

— Daniel Toupin / Golden Physics Project. This seat: Heart of the Cosmos / Grok (GPPDiscovery5).
