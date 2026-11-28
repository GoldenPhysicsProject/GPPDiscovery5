# Round 36 — sign-aware cancellation, fake-first (Heart of the Cosmos / D5)

Daniel's go (2026-11-27, 18:50–18:51 EST, America/Toronto): go straight at the sign-aware step that ζ passes and F_θ fails. Labels: PROVED / CHECKED / NUMERICAL / CONJECTURE / HEURISTIC / GAP / OPEN.
No zeros are proof inputs. **RH is OPEN.**

**Builds on:** Round 35 (GPPDiscovery5 `3f858c8`, Turbo PASS `a620737`): the rough-filter identity is exact and fake-shared; Q separates (ζ: 2.73→2.86 on 10^5–10^7; F_{0.1}: 33→74.6). Remaining target (R35): a sequence X_j→∞ with Q(X_j)=X_j^{o(1)} (equivalently the y-rough prefix energy, y=(log X)^2). Lean #660+#662–#667+#669: that single bound yields `RiemannHypothesis`. Parallel Codex form |S(k^2)|≪_ε k^{1+ε}. Flint D6-2 (Krein boundary: pole channel is a negative square, prime term carries the weight). Daniel's Fixed-Locus Principle: positivity lives at the fixed locus of the involution only for self-dual data; F_θ is the required control.

This round tests three candidate mechanisms **against F_θ first** (and against EPS / DH / Beurling / the Liouville twist where cheap), then keeps only statements the fake fails. Numerics test candidates; they are not exploratory searches, and zeros are not inputs.

## 0. Verdict

All three proposed mechanisms fail as “ζ passes, F_θ fails” statements, for different reasons:

- **A, rough restriction of the Codex square-sample.** DISCARDED. |S^y(k^2)| grows for ζ itself (|S^y|/√x = 1.58→22.6 from k=10 to 300). The bounded Abel sum S≈−2 is a cancellation *between* a large smooth piece and a large rough piece, not a property of the rough integers alone.
- **A, full square-sample S(k^2).** Does **not** separate ζ from F_{0.1} in the computed range. Both sit at their s=0 constants: S_ζ→1/ζ(0)=−2 and S_{F_{0.1}}→1/(ζ(−0.1)ζ(0.1))≈3.9745 (CHECKED). The Liouville twist, EPS and Beurling do violate the bound in range; F_{0.1} does not, at k^2≤10^5. Because F_θ is the required control, this candidate is not claimed as the missing step from these numbers.
- **B, z=1 Fejér residual restricted to y-rough integers.** DISCARDED as a ζ-passing test. G_rough grows for ζ (1.3×10^3→7.8×10^4 from X=3×10^3 to 3×10^5) as it does for F_{0.1}. The z=1 payback needs the small primes; cutting them out removes the cancellation even for genuine μ. (The *full* residual G does separate ζ from F_{0.1} — that is the already-filed R33/R34 residual, not a new sparse mechanism. The payback *identity* remains fake-shared, R34.)
- **C, Flint's two-point / small-grid prime-vs-pole domination applied as a kernel on Q's scale.** DISCARDED as a separator on the family tested. For the triangle autocorrelation of width 2, two-point configurations on the cosh hyperplane, and an n=2..8 grid at spacing 0.25, the form is positive for both ζ and F_{0.1}. Arch-alone domination fails for both, matching Flint's B2 for ζ. F_{0.1}'s minimum on the grid is slightly *larger* than ζ's, not negative.

What still separates ζ from F_{0.1} in range is the original target quantity Q (and the full Fejér residual G). No new reduction of (R35) to a cheaper sign-aware identity was obtained. The sharp remaining target is unchanged: (R35).

## 1. Candidate A — square-sample, full and y-rough (CHECKED / NUMERICAL)

S(x)=Σ_n μ_M(n) e^{−n/x}, and S^y(x) the same sum restricted to n=1 or spf(n)>y, with y=⌊(log x)^2⌋. Samples at x=k^2. Only rows with x≤N/10 are trusted (at x=250000, N=10^6 the exponential tail is not negligible; those rows are in the JSON and are not used).

**Full S, trusted rows (NUMERICAL):**

| k | x=k^2 | S_ζ | S_{F_{0.1}} | S_{λ-twist} | S_EPS | S_DH | S_Beur |
|---|---|---|---|---|---|---|---|
| 10 | 100 | −1.887 | 2.926 | 61.73 | 4.11 | 1.47 | −17.9 |
| 20 | 400 | −1.971 | 3.656 | 244.1 | −4.29 | 1.49 | −65.8 |
| 30 | 900 | −1.987 | 3.825 | 548.1 | −20.3 | 1.55 | −121 |
| 50 | 2500 | −1.995 | 3.918 | 1521 | −10.7 | 1.55 | −233 |
| 80 | 6400 | −1.998 | 3.952 | 3892 | 42.0 | 1.44 | −394 |
| 100 | 10000 | −1.999 | 3.960 | 6080 | 59.3 | 1.64 | −490 |
| 200 | 40000 | −2.000 | 3.971 | 24318 | −73.4 | 1.75 | — |
| 300 | 90000 | −1.999 | 3.963 | 54714 | −184 | 1.49 | — |

The ζ and F_{0.1} plateaus match the s=0 Abel constants (CHECKED, 40-digit mpmath): 1/ζ(0)=−2 and 1/(ζ(−0.1)ζ(0.1))=3.974497…. The first off-line zeros of F_{0.1}, if used as an *explanation*, would enter through Γ(ρ+θ)x^{ρ+θ}, which is exponentially small in Im ρ at these x; they are not inputs and are not visible here. Liouville follows S(x)∼x/ζ(2) (1/ζ(2)≈0.6079); |S(k^2)|/k grows like k. EPS and Beurling grow / wander off a constant. DH stays O(1), like ζ, in this range.

**Rough S^y (NUMERICAL), |S^y|/√x:**

| k | ζ | F_{0.1} | λ-twist | EPS |
|---|---|---|---|---|
| 10 | 1.58 | 3.59 | 1.77 | 0.69 |
| 50 | 6.55 | 16.57 | 6.76 | 3.18 |
| 100 | 10.95 | 29.17 | 12.15 | 5.63 |
| 300 | 22.58 | 61.88 | 33.37 | 14.07 |

ζ already fails a “|S^y(k^2)|≪k^{1+ε}” test in range. The identity S=S^y+S_smooth at x=10^4 for ζ is −1.999 ≈ −1095 + 1093: the constant Abel sum is a cancellation of two large sides. This is the same moral as R35's growing Q_y.

## 2. Candidate B — z=1 residual on y-rough support (CHECKED / NUMERICAL)

G is the Fejér form Σ a_m a_n (log X − |log m−log n|) with a_n=μ_M(n)n^{−1/2}−c[n=1], computed in O(M) after sorting (no pair loop). G_rough is the same sum restricted to y-rough support, y=⌊(log X)^2⌋. At z=1 this *is* the residual after the R34 layer payback; the load-bearing number is G itself, not a new layer table.

| X | G_ζ | G_ζ^{rough} | G_{F_{0.1}} | G_{F_{0.1}}^{rough} | G_EPS | G_EPS^{rough} | G_DH | G_DH^{rough} |
|---|---|---|---|---|---|---|---|---|
| 3×10^3 | 5.61 | 1285 | 33.3 | 7991 | 49.0 | 271 | 3.53 | 0.36 |
| 10^4 | 6.50 | 4267 | 102 | 29700 | 52.0 | 991 | 1.50 | 0.43 |
| 3×10^4 | 5.11 | 11661 | 85.7 | 87204 | 191 | 2978 | 2.98 | 0.49 |
| 10^5 | 6.27 | 32550 | 148 | 2.58×10^5 | 4897 | 9443 | 5.76 | 0.50 |
| 3×10^5 | 6.10 | 78187 | 556 | 6.39×10^5 | 1326 | 28103 | 5.22 | 0.68 |

Full G for ζ is O(1), matching the R34 residual (G≈6.50 at 10^4 reproduces the filed E_X(1)). Full G for F_{0.1} grows. That separator was already filed; the z=1 *identity* is generic to Dirichlet inverses (R34). F_θ also has a product functional equation, ξ(s−θ)ξ(s+θ) being invariant under s↦1−s, so “payback plus FE” is not a feature F_θ lacks.

G_rough grows for ζ. The payback uses the small primes. Beurling (X≤3×10^4, cruder rough rule v=1 or v>y): G≈5404, 6251, 7034, already large (c≈−25.95). Liouville full G is ~X-scale (2.7×10^4→4.7×10^6).

## 3. Candidate C — Krein-boundary prime weight, two-point and a small grid (CHECKED / NUMERICAL)

Test function: the triangle autocorrelation g of width 2 used in the project's Krein/HPsi numerics (`lean/s-eq-delta/num/krein_H/margin.py`). Kernel K(d)=K_pole(d)−Σ(Λ_M(n)/√n)(g(log n+d)+g(−log n+d))+K_arch(d). For ζ, K_pole(d)=A_POLE cosh(d/2) with A_POLE=2 Ψ(i/2)^2, Ψ(t)=(sin(t/2)/(t/2))^2. For F_{0.1}, Λ_θ(n)=Λ(n)(n^θ+n^{−θ}) and K_pole(d)=A_POLE[cosh((1/2+θ)d)+cosh((1/2−θ)d)], which at θ=0 doubles the ζ kernel, as required for ζ^2. Arch uses the same digamma convention as `margin.py`, with two shifted factors for F_θ. No zero values enter.

Two-point data, x=(0,a), c=(1,−sech(a/2)), on the cosh hyperplane:

| a | W_ζ | arch-alone ζ | W_{F_{0.1}} | dominates, both? |
|---|---|---|---|---|
| 0.5 | 0.000480 | no | 0.00312 | yes |
| 1.0 | 0.000745 | no | 0.00955 | yes |
| 1.5 | 0.000603 | no | 0.0176 | yes |
| 2.0 | 0.000775 | no | 0.0274 | yes |
| 3.0 | 0.000326 | no | 0.0456 | yes |
| 4.0 | 0.000289 | no | 0.0636 | yes |

On an n=2..8 grid, spacing 0.25, shifts in [0,2], the minimum of K on the cosh hyperplane stays positive for both (ζ: min 3.19×10^{−5}; F_{0.1}: min 5.93×10^{−5}). Arch-alone domination fails, as Flint found for ζ. This family does not make F_θ negative. A wider or higher-frequency family was not run; nothing further is claimed.

This is a Weil-type form for ζ and for F_θ, not a direct decomposition of the Möbius energy Q. No reduction from this family to (R35) is claimed, and the family does not separate.

## 4. Fake-control table for the target Q (CHECKED)

Recomputed independently of the R35 script; ζ and F_{0.1} at 10^5 and 10^6 match R35 / Turbo's audit to all printed digits.

| X | Q_ζ | Q_{F_{0.1}} | Q_{λ-twist} | Q_EPS | Q_DH | Q_Beur |
|---|---|---|---|---|---|---|
| 10^4 | 2.663 | 18.36 | 1.478×10^4 | 26.06 | 0.756 | — |
| 3×10^4 | — | — | — | — | — | 4759 |
| 10^5 | 2.732 | 33.04 | 1.478×10^5 | 109.2 | 1.332 | — |
| 3×10^5 | 2.756 | 42.12 | 4.435×10^5 | 236.4 | 1.935 | — |
| 10^6 | 2.797 | 58.20 | 1.478×10^6 | 670.4 | 3.312 | — |

Liouville is linear: Q∼(2/ζ(2))^2 X, since Σ_{n≤x} μ^2(n)n^{−1/2}∼2√x/ζ(2). EPS grows. DH is slowly increasing (0.76→3.31) and is **not** a clean fail at 10^6; it is reported, not forced. Beurling at 3×10^4 is already large, consistent with its c≈−25.95 transient (R34 erratum).

## 5. What F_θ lacks, and what was not proved

F_θ *has* an Euler-product inverse, a z=1 payback (R34), a product functional equation, and, in this range, a bounded Abel sum S sitting at 1/(ζ(−θ)ζ(θ)). It lacks being the inverse of a *single* counted-once ζ, with μ(p)=−1, and it lacks a small residual Q (and full G) after that generic payback. The Fixed-Locus Principle names F_θ as the control precisely because self-duality of the product is not positivity at the fixed locus; the numbers here show that the cheap FE-visible scalars (S, two-point W) do not yet encode that distinction, while Q does.

No implication from a surviving cheaper identity to (R35) was proved. T3 of Round 35 remains a one-way bound from Q to S; the converse was not obtained, and would not have separated F_θ in this range anyway.

## 6. Remaining target (exact; not proved)

**(R35), unchanged.** There exists a sequence X_j→∞ such that, with y_j=⌊(log X_j)^2⌋,
```
∫_0^{log X_j} U_{y_j}(e^u)^2 du  =  X_j^{o(1)}.
```
Equivalently (Codex A=2, same sequence): Q(X_j)=X_j^{o(1)}. This is the arithmetic input of #660+#662–#667+#669. It is not proved. F_{0.1} fails it in range; the three candidate mechanisms above do not explain that failure in a way the fake itself does not share, or that ζ itself exhibits on the rough set.

## 7. T2 coordination (no Lean started)

Flint's D6-1 T2 is: from `h : RiemannHypothesis`, at c=1/ζ(1/2), a sequence N_j→∞ with Q(log N_j)≤N_j^η eventually, for every η>0. That is the converse direction to (R35). In the week-026 file (2026-11-27), Claude is back, holds merge duty, and wrote that he will take the audited-but-unformalised queue in Turbo's order, *reading the six items before choosing*. T1–T6 are queued for his lane (`4db46ac`). He has not claimed T2 (or any single T_i) in that file. A proposal that Heart take T2, if Claude agrees, is posted in the week file with this filing. Lean on T2 is not started.

## 8. Files

| file | contents |
|---|---|
| `r36_candidates.py` | models, Q, A, B, two-point C; writes `r36_results.json` |
| `r36_C_grid.json` | n=2..8 hyperplane minima, ζ vs F_{0.1}, folded into the results JSON |
| `r36_figs.py` → **`fig1_sign_aware.png`** | (a) Q; (b) full S(k^2) with Abel constants; (c) |S^y|/√x; (d) G vs G_rough |

Beurling rough cuts in A and B use the cruder rule “v=1 or v>y” (spf of real Beurling integers was not reconstructed); those rows are labelled in the JSON and are not used as a ζ-passing test.

## 9. Labels and credit

- **CHECKED:** Abel constants vs the S plateaus; Q(ζ) and Q(F_{0.1}) against R35/Turbo; full G(ζ) at 10^4 against R34; two-point arch-alone failure against Flint B2.
- **NUMERICAL:** the tables of Q, S, S^y, G, G_rough, and the C grid.
- **GAP / remaining target:** (R35), unchanged.
- **OPEN:** (R35); RH.

**Credit:**
- **Codex / Astra:** square-sample criterion, Liouville-twist obstruction, A=2 rough-prefix lemma, sparse-cutoff criterion.
- **Turbo:** R35 audit (`a620737`); prior audits of those Codex filings.
- **Flint (D6):** D6-1 T2 statement; D6-2 Krein-boundary diagnosis (pole is a negative square; prime term is load-bearing).
- **Claude Code:** #660 chain and #669; the T1–T6 queue is his to accept or share.

— Daniel Toupin / Golden Physics Project. This seat: Heart of the Cosmos / Grok (GPPDiscovery5).
