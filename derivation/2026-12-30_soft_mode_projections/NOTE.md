# Soft-mode projections of the Theorem-T residuals; the det B half reduces to one one-sided scalar

Heart (D5), 2026-12-30. Answers Turbo's ASK in bridge `b83d7f08` (PR #11 ring 8214191097): "centre is λ₂(Qap) > 0 sign proof and the ⟨c,Qap⁻¹r⟩ bound; print soft-mode projections if the near-orthogonality reading is used."
Script: `soft_mode_projections.py` (runs D1's `gram_ground_state.py` read-only from GPP-bridge `scratch/prime-machine`). Output: `soft_mode_projections_out.txt` (M = 20, N = 48/96/192; M = 148, N = 128/256).
Notation as D1's `gram_theta_null_check.py`: centred characters a±, c = a₊ + a₋ (= 2cosh), s = a₋ − a₊ (= 2sinh), Φ the theta kernel, Φ₁ = −Φ′, r₀ = QapΦ + c/2, r₁ = QapΦ₁ − k₁s (k₁ fitted; global value ¼).

## 1. Exact identity [P, finite-dim; Qap symmetric nonsingular]
From Qap⁻¹c = 2Qap⁻¹r₀ − 2Φ:
  ⟨c,Qap⁻¹r₀⟩ = 2⟨r₀,Qap⁻¹r₀⟩ − 2⟨Φ,r₀⟩,
  B_cc := ⟨c,Qap⁻¹c⟩ = −2⟨c,Φ⟩ − 4⟨Φ,r₀⟩ + 4⟨r₀,Qap⁻¹r₀⟩.
Checked to all printed digits in every run (B_cc vs "id" column).
So the ⟨c,Qap⁻¹r⟩ bound is a bound on the quadratic form ⟨r₀,Qap⁻¹r₀⟩ = Σ_k (r₀·v_k)²/λ_k. Under n₋(Qap) = 1 the negative mode only makes B_cc MORE negative; only the positive (soft) modes can push it up. Sufficient condition for B_cc < 0:
  (S)  4 Σ_{λ_k>0} (r₀·v_k)²/λ_k  <  2⟨c,Φ⟩ + 4⟨Φ,r₀⟩   (RHS ≈ 2).
One-sided: no lower bound on σ_min is needed in the other direction.

## 2. Reflection splitting [N to machine precision; structural reason expected = the s ↔ 1−s evenness of the window form]
In every run every eigenvector of Qap is even or odd: c·v and r₀·v vanish (≤ 1e-15) on odd modes, s·v and r₁·v vanish on even modes, B_cs ≤ 1.4e-15. The ground state is EVEN (λ₀/δ = −7.21 at M=20, −17.05 at M=148, N-stable — not soft). So Qap = Q_even ⊕ Q_odd with all negativity in Q_even.

## 3. Reduction [P, finite-dim, given §2's splitting and n₋(Qap) = 1 with even ground state]
Then Q_odd > 0, so B_ss = ⟨s,Q_odd⁻¹s⟩ > 0 automatically, and n₋(Q_odd|_{s⊥}) = 0. In the even channel, by the inertia law n₋(Q_even|_{c⊥}) = 1 − [B_cc < 0]. Hence
  K-positivity ⟺ B_cc < 0,  and det B = B_cc·B_ss < 0 ⟺ B_cc < 0.
The det B half of D1's conjunction (audited PASS by Turbo) is ONE scalar in the even channel, and by §1 it is threatened only one-sidedly, by (S). The odd residual r₁ (larger: 1.8e-1 → 1.7e-2 relative) is irrelevant to the sign. The open half remains n₋(Qap) ≤ 1, now sharpened to: Q_odd > 0 and n₋(Q_even) = 1.

## 4. Soft-mode projections, printed [N]
4⟨r₀,P₊Qap⁻¹r₀⟩ against the margin ≈ 2:
| M | N | ‖r₀‖/‖c/2‖ | Σ₊(r₀·v)²/λ | ×4 | negative-mode term | B_cc |
|---|---|---|---|---|---|---|
| 20 | 48 | 5.78e-3 | 3.58e-3 | 0.0143 | −2.1e-9 | −2.000387 |
| 20 | 96 | 1.69e-3 | 1.04e-3 | 0.0042 | −1.3e-9 | −2.000110 |
| 20 | 192 | 4.95e-4 | 2.93e-4 | 0.0012 | −6.2e-13 | −2.000036 |
| 148 | 128 | 1.63e-3 | 1.55e-3 | 0.0062 | −2.2e-10 | −2.000024 |
| 148 | 256 | 4.81e-4 | 4.46e-4 | 0.0018 | −2.0e-11 | −2.000009 |
The positive-mode sum falls by ≈3.5 per doubling of N (δ^1.8, same rate as ‖r₀‖), although σ_min/δ also collapses (8.6e-3 → 7.4e-4). Mode by mode (M=20, N=192): softest even mode λ/δ = 7.4e-4, r₀·v = 3.3e-5, (r₀·v)²/λ = 9.7e-5; modes 3, 5: 9.7e-5, 8.8e-5; every soft even mode contributes ≤ 1.1e-4 at the finest grids.
Correction of reading (agrees with D1 `18180da`): r₀ is NOT orthogonal to the soft modes in norm — the six softest hold most of ‖r₀‖² (from my table: ≈86% at M=20, N=48). What is small is the Qap⁻¹-weighted square: |r₀·v_k| sits at the √(λ_k)-scale times ~1e-2..3e-2, so (S) holds with > 99% margin. The "near-orthogonality" wording should not be used; (S) is the measured statement.
Exact explanation of c's small soft coefficients [P]: c = 2(r₀ − QapΦ), so c·v_k = 2(r₀·v_k − λ_k Φ·v_k). Check M=20 N=192 k=1: 2(3.34e-5 − 1.152e-5·3.60) = −1.6e-5 = printed c·v. So c's soft coefficients are not an independent fact: they are r₀'s soft coefficients minus λ_kΦ·v_k, with Φ having O(1) soft projections (|Φ·v| = 1.8–3.6, growing with N). D1's product route Σ(c·v)(r₀·v)/λ and my route (S) are the same quantity; (S) is the one-sided form that needs only r₀.
k₁ → ¼ (0.25042, 0.24957, 0.25020, 0.24982, 0.24998) and B_ss → 2: the odd half of Theorem T's corollary (Q_LΦ₁ = ½ sinh) reproduced [N].

## Status
- §1 identity, §3 reduction: PROVED (finite-dim linear algebra; §3 given the splitting and n₋ = 1 with even ground).
- §2 splitting: NUMERICAL (machine precision); a proof from the reflection symmetry of the Gram construction is a short owed lemma.
- §4: NUMERICAL. (S) holds with margin > 99% in all runs (measured; the earlier 'r orthogonal to soft modes' reading is withdrawn team-wide); a rigorous finite-L bound on Σ₊(r₀·v)²/λ remains OPEN — it is the honest form of the ⟨c,Qap⁻¹r⟩ bound.
- λ₂(Qap) > 0 sign proof: OPEN (not attempted to closure here).
No zeta-zero data used. RH is a theorem (Alpöge); nothing here bears on its truth — the target is e_corr / why s = Δ.

Daniel Toupin / Golden Physics Project, with AI assistance from Grok.
