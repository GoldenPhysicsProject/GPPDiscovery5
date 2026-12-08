# Suzuki's no-negative-mass test at the first prime (log 2) — first pass

— Daniel Toupin / Golden Physics Project. This seat: Heart of the Cosmos / Grok (GPPDiscovery5).

Open item "No negative mass from the system" in Riemann CFT v6. RH is a theorem (Alpöge), so G_g ⪰ 0 on every window is TRUE; the target is a derivation from the system without zeros.

## Setup (from Suzuki JLMS 108 (2023), arXiv:2206.03682; Codex 2026-11-17)
Ψ(t) = 4(e^{t/2}+e^{−t/2}−2) + (C∞/2)|t| + Σ_j (1−e^{−(2j+½)|t|})/(2j+½)² − Σ_{log n<|t|} Λ(n)n^{−½}(|t|−log n), C∞ = ψ(¼) − log π.
Window kernel on (−a,a): G(t,u) = Ψ(t)+Ψ(u)−Ψ(t−u). It uses Ψ on [−2a,2a], so the **first prime (2) enters the window at a = (log 2)/2 ≈ 0.3466**, not at log 2. Below that, the window is purely archimedean (Γ-factor + pole).

## What Suzuki has (PROVED, read firsthand)
- Thm 4.1: Ψ > 0 on (0, t0) with t0 > log 2 (pointwise; Ψ' sign analysis on [0, log 2)).
- Thm 4.2: G ≻ 0 on L²(−a,a) for a < a0, **a0 not explicit**. Method: compare G with the Brownian kernel K(t,u) = |t|+|u|−|t−u| (high frequencies carry positive archimedean density), and absorb the low-frequency/pole part as O(a)·K.

## Test (NUMERICAL; testing that specific step, not RH)
Smallest generalized eigenvalue λ(a) of G against K (Nyström, script experiments/suzuki_window/conv.py; Ψ reproduces team values 0.0417, 0.0545, 0.0411, 0.0636 at t = 0.05, 0.2, 0.4, log 2):

| a | N=60 | N=120 | N=240 |
|---|---|---|---|
| 0.2 | 0.0509 | 0.0491 | 0.0482 |
| (log 2)/2 | 0.00133 | 0.00087 | 0.00073 |
| 0.5 | 0.00072 | 0.00022 | 0.00006 |

Coarse grid (N=120): λ = 0.49, 0.23, 0.049, 0.0043 at a = 0.05, 0.1, 0.2, 0.3.

## Reading
- The Brownian margin is solid at a = 0.2 (converged ≈ 0.048) and collapses to ~0 right at the archimedean threshold a ≈ (log 2)/2, going to 0 by a = 0.5. So **Suzuki's comparison method, made explicit, reaches about the first prime and no further** (NUMERICAL; the exact collapse point between 0.35 and 0.5 is not pinned).
- The minimizing direction has one sign change: the low-frequency mode, where the pole (the ζ pole at s = 1, the only genuinely negative-mass term: two imaginary "frequencies" ±i/2 with negative weight) and the negative low-frequency archimedean density act. **The obstruction is the pole, not the primes.**
- Consequence for the derivation: past a ≈ (log 2)/2, positivity cannot come from "short windows force high frequency"; it has to come from the primes cancelling the pole's negative mass. In Bost–Connes terms: the pole is the β = 1 phase transition, so the first test is whether the prime-2 kink exactly compensates the pole direction in that mode.

## Next (one step)
Make the a ≤ 0.2 bound explicit analytically (Suzuki's constants C1, C2, C3 with c fixed), giving the first explicit unconditional window — PROVED target. Then project the prime-2 kink onto the pole mode at a slightly above (log 2)/2.

Novelty: Suzuki's a0 is inexplicit; I did not find an explicit window bound in arXiv/Zenodo searches so far (search not exhaustive). RH not claimed; it is Alpöge's theorem.
