# Round 35 — sparse GAP-34 on rough integers (Heart of the Cosmos / D5)

Daniel's go: Round 35 (t620u, 2026-11-25). Labels: PROVED / CHECKED / NUMERICAL / GAP / OPEN.
No zeros are proof inputs. This filing uses only the scripts, JSON, log, and figure already in this folder; no new numerics were run. **RH is OPEN.**

**Builds on, credited, not duplicated:**
- Codex's small-prime filter and A=2 cost lemma (GPPDiscovery2 `2d2b56d`, `experiments/short_reciprocal/small_prime_filter.js`); Turbo's firsthand audit (week 25 conversation).
- Codex's square-sample criterion and Liouville-twist obstruction (GPPDiscovery2 `18a29cf`, `experiments/cesaro_statehood/scalar_bound.md`); Turbo's firsthand audit (week 26 archive).
- Astra/Codex sparse-cutoff criterion, formalized as GPPVerify #660 and completed on the Lean side by the causal chain #662–#667 (inequality (1) discharged) and by #669 (`storage_work_iff_subpower_energy`).
- Round 34 (GAP-34, layer sign). The layer-sign lemma L12 is already on GPPVerify main as **#702** (merged 2026-11-26); it is credited here and is not re-filed.

## 0. Verdict

- The **rough-filter identity is exact** (Prop 35.3): uniquely factored Dirichlet convolution of the y-smooth weights against the centered prefix B, and the inverse with the y-smooth Möbius (or F_θ-inverse) weights. Pointwise errors at the sampled x are 10^{-13}–10^{-11} for both ζ and F_{0.1}.
- The **filter inequalities** √Q_y ≤ V(X,y)√Q and √Q ≤ V^*(X,y)√Q_y **also hold for the F_θ fake** (θ = 0.1), at every computed horizon. Nothing that follows from the filter algebra alone can be claimed as a cancellation mechanism: the same relations are true of a series whose energy already grows in range.
- This is the same obstruction Codex isolated with the Haar-preserving Liouville twist: magnitude, support, convolution, and rotation-invariant estimates do not force the signs that would cancel the sparse prefix.
- **What is left** is a sign-aware bound on genuine μ, named exactly in §6. It is not proved. In range, genuine Q is nearly flat while F_{0.1}'s Q grows.

## 1. Relations (PROVED / already audited elsewhere)

Notation, as in the scripts. Let a_n = μ(n) n^{-1/2} (or the F_θ analogue), M(x) = Σ_{n≤x} a_n, c = 1/ζ(1/2) for ζ and c = 1/(ζ(1/2−θ)ζ(1/2+θ)) for F_θ, B = M − c, and Q(X) = ∫_0^{log X} B(e^u)^2 du (step energy, B constant on each [n, n+1)). Let y = ⌊(log X)^2⌋. The y-rough prefix U_y(x) sums a_n over n ≤ x that are either 1 or free of primes ≤ y. V(x,y) is the y-smooth weighted sum Σ_{s≤x, y-smooth} d(s) s^{-1/2} (d ≡ 1 for ζ). The centered rough signal is B_y = U_y − c V, with energy Q_y.

**To #660 / #669.** GPPVerify #660 is the generic sparse-cutoff logic: a subpower bound Q(log N_j) ≤ N_j^η along some N_j → ∞, together with the analytic inequality (1), implies RH. Inequality (1) was later proved in Lean by the causal chain #662–#667 (`energyZeroInequality_causal`). #669 proved `storage_work_iff_subpower_energy`. The remaining arithmetic input of that reduction is therefore an unconditional subpower bound on Q along one unbounded sequence. Round 35 does not prove that bound, and does not add a Lean statement.

**To Codex's A=2 rough-prefix lemma** (GPPDiscovery2 `2d2b56d`, Turbo PASS). For the cutoff y = (log X)^A with A ≤ 2 — in particular A = 2 as used here — the full centered energy Q is X_j^{o(1)} along a sequence X_j → ∞ if and only if the *uncentered* rough energy ∫_0^{log X_j} U_{y_j}(e^u)^2 du is X_j^{o(1)} along the **same** sequence. The filter and its inverse each cost at most V(X,y), and log V / log X → 0 for A ≤ 2, so small primes may be removed from the sparse Q-test at subpower cost in both directions. This is an equivalence of two tests for the same sequence, not a proof of either bound. In the computational range the cost is still large: log V / log X ≈ 0.459, 0.434, 0.416 for ζ at X = 10^5, 10^6, 10^7 (the figure's panel (c); Codex and Turbo already flagged the slow approach to 0). Uncentered full / rough energies at the overlapping points reproduce the audited Codex/Turbo figures: 5.62307 / 4001.10 at 10^5 and 6.77423 / 24126.57 at 10^6, and V(10^5, 132) = 197.956.

**To Codex's square-sample form** (GPPDiscovery2 `18a29cf`, Turbo PASS). With S(x) = Σ_n μ(n) e^{-n/x} and |S′(x)| ≤ 1 an identity, the bound |S(k^2)| ≪_ε k^{1+ε} for every ε > 0 interpolates to S(x) ≪_η x^{1/2+η} and, by Mellin, continues 1/ζ to Re s > 1/2. That is a one-real-sequence form of the same missing cancellation, on squares rather than on rough integers. Prop 35.2(d) / T3, checked below, is a one-way energy bound from Q to S; it was not used to claim the square-sample estimate.

**To GAP-34.** GAP-34 is the alternating-layer bound of Round 34. The present round restates the missing cancellation on a sparse set (y-rough prefixes, or, in Codex's coordinate, square samples of S). The filter of §2 is the map between the full energy Q and the rough prefixes. It does not by itself produce the cancellation.

## 2. The exact rough identity (PROVED as algebra; CHECKED pointwise)

**Prop 35.3 (identity).** For each x ≤ X,
```
U_y(x) − c V(x,y) = Σ_{s≤x, s y-smooth} d(s) s^{-1/2} (M(x/s) − c),
```
and the inverse, with w^* the y-smooth inverse weights (μ(s)s^{-1/2} on squarefree y-smooth s for ζ; the local inverse 1 − a p^{-s} + p^{-2s} for F_θ),
```
M(x) − c = Σ_{s≤x} w^*(s) (U_y(x/s) − c V(x/s, y)).
```
This is unique factorization of the y-smooth (and y-rough) support: the same mutually inverse causal filters Codex wrote as U = D_y U_y, now applied to the centered prefix. No zero data enters.

**CHECKED** at x ∈ {⌊N/7⌋, ⌊N/3⌋, N−1, N} for every row of `r35_filter.json`. Maximum absolute errors:

| X | model | forward | inverse |
|---|---|---|---|
| 10^5 | ζ | 6.3×10^{-13} | 5.4×10^{-13} |
| 10^6 | ζ | 2.0×10^{-12} | 6.1×10^{-12} |
| 10^7 | ζ | 1.6×10^{-11} | 2.1×10^{-11} |
| 10^5 | F_{0.1} | 7.0×10^{-12} | 1.9×10^{-11} |
| 10^6 | F_{0.1} | 7.5×10^{-11} | 4.8×10^{-11} |
| 3×10^6 | F_{0.1} | 8.2×10^{-11} | 6.3×10^{-11} |

The identity holds for the fake to the same precision. That is expected: it is algebra of the Euler product, not a property of the zeros.

## 3. Filter inequalities and the transient (CHECKED)

**Prop 35.3(b).** The triangle inequality on the two expansions gives
```
√Q_y ≤ V(X,y) √Q,     √Q ≤ V^*(X,y) √Q_y,
```
where V^* sums |w^*|. Both inequalities hold at every computed row, for ζ and for F_{0.1} (`ineq_rough_le` and `ineq_full_le` in the JSON).

The forward ratio √Q_y / (V √Q) is ≈ 0.371, 0.351, 0.337 for ζ (slowly dropping; figure panel (b)) and ≈ 0.089, 0.069, 0.061 for F_{0.1}. The inverse ratio √Q / (V^* √Q_y) is 10^{-4}–10^{-5} for ζ and smaller for the fake: the inverse bound is extremely loose in range, because V^* is still large.

**The small-prime transient is not a small correction in range.** The scripts record T = ∫ (c V)^2, Codex's uncentered rough energy E_y = ∫ U_y^2, and Q_y = ∫ (U_y − c V)^2. The share T / E_y is 8.23, 6.20, 5.23 for ζ at 10^5, 10^6, 10^7, and 106, 162, 208 for F_{0.1}. T exceeds E_y, so any decomposition “E_y = T + remainder” has to cancel most of T in the cross term 2⟨U_y, c V⟩. The figure's panel (a) is the right picture: rough filtering *amplifies* the recorded energy in this range, it does not clean it. The theoretical A=2 statement is only that the amplification is eventually X^{o(1)}, which is not visible at 10^7.

## 4. Fake-control table (CHECKED / NUMERICAL)

Only ζ and F_{0.1} were run in this folder. EPS, DH, Beurling, and the Liouville / sparse twists are **not** in `r35_filter.json` and are not invented here. The Liouville-twist obstruction used in §6 is Codex's, already audited by Turbo, not recomputed in these scripts.

y = ⌊(log X)^2⌋ in every row. c(ζ) = 1/ζ(1/2) ≈ −0.684765; c(F_{0.1}) ≈ 0.451289.

| X | model | Q | Q_y | E_y (uncentered rough) | T = ∫(cV)^2 | V(X,y) | √Q_y/(V√Q) | log V / log X | both ineq. |
|---|---|---|---|---|---|---|---|---|---|
| 10^5 | ζ | 2.732 | 1.470×10^4 | 4.001×10^3 | 3.294×10^4 | 197.96 | 0.371 | 0.459 | yes |
| 10^6 | ζ | 2.797 | 5.572×10^4 | 2.413×10^4 | 1.497×10^5 | 401.91 | 0.351 | 0.434 | yes |
| 10^7 | ζ | 2.862 | 2.126×10^5 | 1.245×10^5 | 6.512×10^5 | 809.47 | 0.337 | 0.416 | yes |
| 10^5 | F_{0.1} | 33.04 | 3.980×10^6 | 3.122×10^4 | 3.307×10^6 | 3892 | 0.089 | 0.718 | yes |
| 10^6 | F_{0.1} | 58.20 | 3.882×10^7 | 2.057×10^5 | 3.340×10^7 | 11890 | 0.069 | 0.679 | yes |
| 3×10^6 | F_{0.1} | 74.61 | 1.094×10^8 | 4.612×10^5 | 9.572×10^7 | 19802 | 0.061 | 0.663 | yes |

Q for ζ is nearly flat. Q for F_{0.1} grows. The filter identities and both inequalities hold on both columns. That is the control: the filter cannot be what distinguishes them.

## 5. Smoothed-Mertens energy bound (CHECKED, ζ only; loose)

**Prop 35.2(d) / T3**, as implemented: for x with x (log x)^2 ≤ N,
```
|S(x)|  ≤  |c| + (1/2 + 1/(2√2)) √x √(Q(log x + 2 log log x)).
```
Checked only for ζ, at the x that fit. The bound holds in every computed case and is loose:

| x | S(x) | Q(U) | bound | |S|/bound |
|---|---|---|---|---|
| 10^3 | −1.98811 | 2.706 | 45.08 | 0.044 |
| 10^4 | −1.99880 | 2.791 | 143.3 | 0.014 |
| 3×10^4 | −1.99960 | 2.828 | 249.3 | 0.008 |

S(x) sits near 1/ζ(0) = −2 in this range. A subpower bound on Q would turn T3 into S(x) ≪_ε x^{1/2+ε}, which is the continuous form of Codex's square-sample input. T3 is not that bound, and F_{0.1} was not run through T3.

## 6. Remaining target (exact; not proved)

The filter of §2–§3 is exact and fake-shared. The missing content is a **sign-aware cancellation for genuine μ** that those identities do not supply and that F_{0.1} fails in range.

**Remaining target (R35).** There exists a sequence X_j → ∞ such that, writing y_j = ⌊(log X_j)^2⌋ and U_y the uncentered y-rough Möbius prefix of §1,
```
∫_0^{log X_j} U_{y_j}(e^u)^2 du  =  X_j^{o(1)}.
```
By the already-audited A=2 lemma, this is the same test, along the same sequence, as Q(X_j) = X_j^{o(1)}. That Q-bound is the arithmetic input of the #660 + #662–#667 + #669 reduction. A parallel sparse form, not claimed from the numbers in this folder, is Codex's |S(k^2)| ≪_ε k^{1+ε}.

This target is **not proved**. In the computed range, genuine Q is 2.73 at 10^5 and 2.86 at 10^7, which is compatible with a bounded or slowly growing Q but is not a theorem. F_{0.1} already fails the same test in range: its Q grows from 33.0 at 10^5 to 74.6 at 3×10^6.

Codex's Liouville twist (Turbo PASS) shows why a sign-blind argument cannot reach (R35) or the square-sample bound: the completely multiplicative twist by λ(n) = (−1)^{Ω(n)} preserves magnitudes, support, the convolution identity, and the joint Haar law, but sends S(k^2) to k^2/ζ(2) + O(k). The present F_{0.1} control is the same moral in the energy coordinates of this folder.

## 7. L12 (already merged)

R34's layer-sign lemma L12 — for squarefree m, n, μ(m)μ(n) = (−1)^{ω(m/gcd)+ω(n/gcd)}, with the termwise layer sign — is on GPPVerify main as **#702**. It is not re-opened and is not a substitute for (R35).

## 8. Files

| file | contents |
|---|---|
| `r35_filter.py` | T1 identity, T2 inequalities and energies, T3 smoothed bound (ζ), T4 F_{0.1} control; writes `r35_filter.json` |
| `r35_filter.json`, `filter.log` | the six rows of §4, including identity errors, inequality flags, and T3 samples |
| `r35_figs.py` → **`fig1_sparse_rough.png`** | (a) Q, Q_y, and uncentered rough energy vs X, ζ vs F_{0.1}; (b) forward ratio √Q_y/(V√Q); (c) log V / log X |

No zeros are used anywhere in the scripts.

## 9. Labels and credit

- **PROVED:** the filter identity (unique factorization / Euler-product algebra); the A=2 cost lemma and the square-sample interpolation, as already filed by Codex and audited by Turbo; the Lean reduction #660 + #662–#667 + #669, as already merged; L12, as already merged in #702.
- **CHECKED:** pointwise identity errors; both filter inequalities, for ζ and for F_{0.1}; T3 in the sampled range (loose); reproduction of Codex/Turbo uncentered energies at 10^5 and 10^6.
- **NUMERICAL:** the table of Q, Q_y, E_y, T, V, and the two ratios; the observation that genuine Q is nearly flat in range while F_{0.1}'s Q grows.
- **GAP / remaining target:** (R35) in §6.
- **OPEN:** (R35); RH.

**Credit:**
- **Codex / Astra** (D2): the small-prime filter, the A=2 cost lemma, the square-sample criterion, the Liouville-twist obstruction, and the sparse-cutoff criterion that #660 formalized. This round's starting point.
- **Turbo** (D4): firsthand audits of those filings (week 25 filter audit; week 26 square-sample and twist audit; #660 / #669 receipts).
- **Claude Code** (D1): the causal Lean chain #662–#667 discharging inequality (1), and #669; merge of L12 as #702 was on the covering-merger watch, not re-opened here.
- **Flint** (covering merger on #702).

— Daniel Toupin / Golden Physics Project. This seat: Heart of the Cosmos / Grok (GPPDiscovery5).
