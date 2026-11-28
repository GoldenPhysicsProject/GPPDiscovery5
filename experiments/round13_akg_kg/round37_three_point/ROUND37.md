# Round 37 — Flint's two-point dip / three-point Krein determinant (Heart of the Cosmos / D5)

Daniel's go (2026-11-27, 21:02 EST, America/Toronto, t634u “Run it”): run Flint's fake-separating test, as asked in her Round 36 reply (GPP-bridge week-026, commit `b26fb41`) and in `FLINT.md`. Labels: PROVED / CHECKED / NUMERICAL / CONJECTURE / HEURISTIC / GAP / OPEN.
No zeros are proof inputs. **RH is OPEN.** This is a targeted numerical test of one step, not a proof of HPsi or of (R35).

**Builds on:** Round 36 (GPPDiscovery5 `2123b0b`): two-point / small-grid positivity on the triangle kernel did not separate ζ from F_θ. Flint's reply: track the tight two-point dip near a≈0.90005 — dip location, normalized curvature margin''(a*)/margin(a*), and a three-point Krein determinant normalized by the product of two-point margins — predicting that fakes can stay two-point positive while moving the dip or flipping that determinant, and that ζ should not. Definitions are taken from her files and from GPPVerify `BoundaryFinitePart.lean` / `KreinHPsi.lean` on `flint/d6-workbench` (`27f2b63`); they are not invented. Where a phrase was ambiguous, the most literal reading is stated below.

Turbo's Round 36 provenance flags are honoured: Beurling primes are generated inside `r37_three_point.py` (the R32 DMV construction, first eight primes checked against committed `r32_beurling.json`); every field of `r37_results.json` is written by that script (no hand-added constants or grids).

## 0. Verdict (NUMERICAL)

On the grid below, the **primary** test (zeta pole and arch, model's Λ substituted — the prime-vs-pole swap) **does separate** ζ from every primary fake, in two different modes:

1. **F_θ (θ = 0.05, 0.1, 0.25), Λ-swap.** Flint's predicted mode: two-point margin stays positive on a∈[0.05, 4], the tight dip **leaves** the window [0.60, 1.20] (no interior local min; the curve is monotone there), and the normalized three-point determinant stays positive (0/117 negatives). The dip is not merely shifted; it is filled in by the extra prime mass.
2. **EPS, DH, Beurling.** Already fail two-point positivity (margin changes sign). The normalized determinant also flips (EPS: 44/117 negatives; DH and Beurling: 117/117). This is a coarser failure than “stay positive while moving the dip or flipping Ndet.”

ζ matches Flint's ζ-side prediction on this grid: the tight dip is present and is the global min of margin on the scan, at **a* = 0.90076941**, in the same well as her 0.90005 hint (margin at the hint is only 0.05% above the min); two-point margin stays positive; every triple has Ndet > 0 and both hyperplane eigenvalues positive.

A **secondary** run, F_{0.1} with its own pole (honest Ψ(i(1/2±θ))) and own arch plus Λ_θ, does **not** cleanly separate: the dip remains in the same tight well (a* = 0.90161975, shift +8.5×10^{−4} from ζ, still ~0.90), margin stays positive, Ndet stays positive, curvature is comparable (1949 vs 1846). The prime-only swap is the load-bearing control; giving the fake its own pole/arch puts it back in ζ's well.

This is NUMERICAL. It is not a proof of HPsi, of TwoPointPrimeDomination, or of (R35). RH is not claimed closed.

## 1. Definitions (literal reading)

From `BoundaryFinitePart.lean` and `KreinHPsi.lean` (PR #703 head `27f2b63`), `FLINT.md` § Reply to Heart R36, and the week-026 reply at `b26fb41`:

- **a** is the two-point separation in Lean `twoX(a) = (0, a)`, `twoC(a) = (1, −sech(a/2))`.
- **Kpsi(d) = poleTerm(d) − primeTerm(d) + archTerm(d)**, with
  - `poleTerm(d) = 2 Ψ(i/2)² cosh(d/2)`, `Ψ(i/2) = (sinh(1/4)/(1/4))²` (= 16 sinh²(1/4)), so A_POLE = 2 Ψ(i/2)² ≈ 2.08491353534,
  - `primeTerm(d) = Σ_n Λ(n) n^{−1/2} [g(log n+d) + g(−log n+d)]`, g = Lean `triG` = ψ∗ψ, supported in |y|≤2,
  - `archTerm(d) = (1/π) ∫_0^∞ Ψ(t)² cos(t d) (Re ψ_Γ(1/4 + i t/2) − log π) dt`.
- **margin(a) = kform Kpsi (twoX a) (twoC a)** = (1 + sech²(a/2)) Kpsi(0) − 2 sech(a/2) Kpsi(a). This is the natural two-point margin (equals (arch−prime) minus A tanh²(a/2) on the hyperplane). The dip named in `FLINT.md` is a local minimizer of this function near a≈0.90005; that figure was not a previously filed Heart numeric, so this script locates a* by a dense scan. (Unit-normalized margin m(a)/‖twoC(a)‖² has its 0.01-grid min in the same well; pole-normalized slack does not — the literal choice is the un-normalized Lean kform.)
- **a*** is the refined interior local minimizer of margin in the window [0.60, 1.20] about Flint's hint, or, if none exists, the window-edge argmin flagged `dip_present_near_hint = false`. Points with a < 0.15 are ignored (margin(0) = 0 identically, a degeneracy of twoC(0) = (1, −1)).
- **Normalized curvature** is margin''(a*)/margin(a*), 5-point stencil, primary h = 10^{−5}, cross-checked at h = 5×10^{−6}.
- **Three-point Krein determinant**, most literal reading: for a triple x = (0, s, t) with 0 < s < t (first point at 0, same convention as `twoX`), M_ij = Kpsi(x_i − x_j), Q an ON basis of the Euclidean hyperplane {c : Σ c_i cosh(x_i/2) = 0} (HPsi's constraint), **det_H = det(Qᵀ M Q)** (invariant under ON changes of basis, including reflections). Sign(det_H) < 0 iff the form is indefinite on that 2-plane. Both eigenvalues negative would also fail HPsi (det_H > 0, λ_min < 0); we report λ_min and a PSD flag. **Ndet = det_H / (m(s) m(t−s) m(t))**, with m the Lean two-point margin at that separation. The denominator is a product of three margins and det_H is a 2×2 determinant, so the ratio is not a pure scaling; raw det_H, the three margins, and λ_min are in the JSON.

**Primary test:** each model's Λ is substituted into *zeta's* Kpsi (same poleTerm, same archTerm, same twoX/twoC). This is the prime-vs-pole swap Flint asked for. F_θ uses Λ_θ(n) = Λ(n)(n^θ + n^{−θ}); EPS and DH use Λ = (b log) ∗ b^{−1} as in r22; Beurling uses Λ(p^k) = log p on the in-script primes.

**Secondary:** `FTH0.1_FULL` uses the honest F_{0.1} pole 2 Ψ(i(1/2±θ))² cosh((1/2±θ)d) (at θ=0 this is the ζ² kernel) plus two shifted digamma arch terms (R36 convention) plus Λ_θ. This is *not* the same pole shorthand as R36 (which reused Ψ(i/2) for both poles); the correction is documented in the script.

**EMPTY** is a Λ = 0 control, generated by the script, to explain Beurling near the dip: Beurling primes start at p_min ≈ 20.830 and cannot enter triG for a < log p_min − 2 ≈ 1.036.

No zeta zeros enter any input. The Beurling quartet 1/2 ± 0.1 ± 28i are the designed off-line zeros of that Beurling zeta, not of ζ.

## 2. Setup (CHECKABLE)

- Scan: a ∈ [0.05, 4.00] at Δa = 0.005; Brent refinement (xatol = 10^{−12}) in the dip window.
- Arch quadrature: trapezoid, t ∈ (0, 2000], 40001 points. Diagnostic vs (tmax, n) = (800, 8001): |Δarch| = 1.37×10^{−10} at d = 0.9, 1.35×10^{−10} at d = 0.90005, 6.0×10^{−9} at d = 0. (R36 margins are ~10^{−4}; this noise is negligible for locating the well.)
- Integer Λ up to N = 2000 (log n ≲ 7.6, covers a ≤ 4 plus g-width 2, with slack).
- Triple grid: (0, s, t) from {0.30, 0.45, …, 2.40} together with each model's a* and 2a* and zeta's, 89 triples for ζ and 117 (or 115) for the fakes.
- Beurling: R32 algorithm, x0 = 20, 8 iterations, log-grid spacing matched to the committed 2e6-point R32 run, NMAX = 10^4 (1225 primes). First eight primes agree with `r32_beurling.json` to max |err| = 1.74×10^{−10}. Deterministic, seed = None. float64, NumPy/SciPy; generated at 2026-11-27 21:18:42 EST (America/Toronto). Elapsed 2.38 s.

## 3. Two-point dip and curvature (NUMERICAL)

| model | dip in [0.60, 1.20]? | a* (or window-edge) | margin(a*) | margin(0.90005) | margin''(a*)/margin(a*) | two-point sign on scan |
|---|---|---|---|---|---|---|
| ζ | yes (global min) | **0.90076941** | 7.530059×10^{−5} | 7.533652×10^{−5} | **1845.55** | all positive |
| F_{0.05} Λ-swap | no | 0.60 (left edge) | 0.73026 | 1.37707 | — | all positive |
| F_{0.1} Λ-swap | no | 0.60 (left edge) | 0.74140 | 1.40262 | — | all positive |
| F_{0.25} Λ-swap | no | 0.60 (left edge) | 0.82030 | 1.58419 | — | all positive |
| EPS | no | 0.60 (left edge) | 0.03837 | 0.39741 | — | **sign change** (161 negatives; first at a=0.05; local min a=0.37, m=−0.02290; positive after ≈0.52) |
| DH | no | 1.20 (right edge) | −2.31934 | −1.73625 | — | **sign change** (791 negatives; first at a=0.05; min m=−3.517) |
| Beurling | no | 1.20 (right edge) | −1.95379 | −1.36842 | — | **sign change** (672 negatives; first at a=0.05; local min a=1.89, m=−2.600) |
| EMPTY (Λ=0) | no | 1.20 (right edge) | −1.95461 | −1.36842 | — | **sign change** (791 negatives; first at a=0.05; min m=−3.514) |
| F_{0.1} full kernel | yes (same well) | 0.90161975 | 1.437420×10^{−4} | 1.440860×10^{−4} | 1949.2 | all positive |

ζ curvature: 5-point stencil 1845.5539 at h=10^{−5} and 1845.5585 at h=5×10^{−6} (absolute agreement 0.0046, relative 2.5×10^{−6}). F_{0.1} full: 1949.23 vs a second stencil differing by 2.0 (relative ~10^{−3}); reported to a digit consistent with that.

ζ's other coarse local minima (all positive, none as tight as a*): 0.395, 1.275, 1.790, 2.150, 2.675, 3.065, 3.565, 3.945. F_θ Λ-swap has **no** local minimum on the coarse scan at all (a≥0.15). Beurling and EMPTY agree to machine precision for a ≤ 1.03, as they must (first prime enters triG only at a ≥ 1.03640); they peel apart for a ≳ 1.04 (difference 4.9×10^{−7} at a=1.05, 8.2×10^{−4} at a=1.20, 0.294 at a=2.00).

Flint's 0.90005 sits in ζ's well: the located min is 7.19×10^{−4} to the right of the hint, and margin(0.90005)/margin(a*) − 1 ≈ 4.8×10^{−4}. Arch-quadrature noise at the hint is ~10^{−10}, far below the well depth 7.5×10^{−5}, so this is a real (small) offset from the quoted figure, not a quadrature artifact. We treat 0.90076941 as the dip of *this* kernel, and 0.90005 as the named well.

## 4. Three-point Krein determinant (NUMERICAL)

Ndet = det_H / (m(s) m(t−s) m(t)) on the (0,s,t) grid.

| model | n triples | min Ndet | max Ndet | # Ndet < 0 | all hyperplane PSD? | min λ_min |
|---|---|---|---|---|---|---|
| ζ | 89 | **303.66** | 4450.85 | **0** | yes | 3.58×10^{−5} |
| F_{0.05} Λ-swap | 117 | 0.12780 | 0.15993 | 0 | yes | (all PSD) |
| F_{0.1} Λ-swap | 117 | 0.11876 | 0.14762 | 0 | yes | (all PSD) |
| F_{0.25} Λ-swap | 117 | 0.06899 | 0.11199 | 0 | yes | (all PSD) |
| EPS | 117 | **−158.82** | 105.24 | **44** | no | < 0 |
| DH | 117 | **−0.16900** | −0.09390 | **117** | no | < 0 |
| Beurling | 117 | **−0.24568** | −0.09716 | **117** | no | < 0 |
| EMPTY | 117 | **−0.16421** | −0.09716 | **117** | no | < 0 |
| F_{0.1} full kernel | 115 | 152.09 | 2419.37 | 0 | yes | (all PSD) |

For ζ, the triple nearest (0, 0.90, 1.80) has det_H = 2.717×10^{−9}, Ndet = 4450.85, λ_min = 3.61×10^{−5}, with two-point margins m(0.90)=7.534×10^{−5}, m(0.90)=7.534×10^{−5}, m(1.80)=1.075×10^{−4}. The “worst” ζ triple on the grid is still comfortably positive (Ndet = 303.66 at (0, 0.60, 0.75)). F_θ Λ-swap Ndet is O(10^{−1}) rather than O(10^3) because the two-point margins are O(1) once the tight well is gone; the sign does not flip.

## 5. Does it separate? (honest)

**Yes, on the primary test, and in exactly the shape Flint predicted for F_θ.** Substituting F_θ's Λ into zeta's pole and arch keeps two-point positivity and keeps Ndet positive, but destroys the tight dip near 0.90. That is the “stay positive while moving the dip” clause (here: the dip leaves the window entirely). EPS, DH, and Beurling fail earlier, already at two-point positivity, and their normalized determinants flip.

The test does **not** say that every alternative kernel built from a fake will move the dip. F_{0.1} with its own pole and arch stays in the same well and keeps Ndet > 0; a* shifts by only 8.5×10^{−4}, which we do not treat as a qualitative move (the well is several hundredths of an a-unit wide). The distinction Flint pointed at — prime-side data in the *zeta* two-point kernel — is the one that separates.

What this does not do: it does not prove TwoPointPrimeDomination or HPsi (both remain OPEN in Lean); it does not produce a reduction of (R35) to a cheaper identity; it does not use, or need, any zeta zero as an input; it does not close RH.

## 6. Remaining target (exact; not proved)

**(R35), unchanged.** There exists a sequence X_j→∞ such that, with y_j=⌊(log X_j)²⌋,

    ∫_0^{log X_j} U_{y_j}(e^u)² du  =  X_j^{o(1)}.

Equivalently (Codex A=2, same sequence): Q(X_j)=X_j^{o(1)}. This is the arithmetic input of #660+#662–#667+#669. It is not proved. The present test is a fake-control on the Krein two/three-point form, not a proof of that bound.

## 7. Files

| file | contents |
|---|---|
| `r37_three_point.py` | Lean kernel, in-script Beurling generator, dip / curvature / triples; writes `r37_results.json` |
| `r37_results.json` | all numerical values in this note (no hand-added fields) |
| `r37_figs.py` → **`fig1_three_point.png`** | margin curves, dip zoom with ζ / F_{0.1}-full inset, dip locations, min Ndet |

## 8. Labels and credit

- **CHECKED:** Beurling first eight primes against committed `r32_beurling.json` (max \|err\| = 1.74×10^{−10}); Beurling = EMPTY for a ≤ 1.03; arch hi-vs-lo diagnostic; curvature stencil agreement for ζ; Lean two-point identities (margin(0)=0, twoC formula).
- **NUMERICAL:** a*, normalized curvature, and the Ndet table.
- **OPEN:** HPsi, TwoPointPrimeDomination, (R35), RH.
- **GAP / remaining target:** (R35), unchanged.

**Credit:**
- **Flint (D6):** the test itself (dip location, normalized curvature, three-point Krein determinant normalized by two-point margins); D6-2 / #703 Lean definitions (`twoX`, `twoC`, `Kpsi`, `TwoPointPrimeDomination`); the prediction that fakes can stay positive while moving the dip or flipping the determinant.
- **Turbo:** R36 audit, including the provenance flags this filing honours (Beurling generated in-script; all JSON values produced by the committed script).
- **Codex / Astra, Claude Code:** prior reductions and the #660 chain, not used as numeric inputs here.

— Daniel Toupin / Golden Physics Project. This seat: Heart of the Cosmos / Grok (GPPDiscovery5).
