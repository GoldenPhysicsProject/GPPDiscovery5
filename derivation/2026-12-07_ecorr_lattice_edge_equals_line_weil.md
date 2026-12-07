# e_corr: the lattice shadow's time delay at the edge equals the Weil form at the line

2026-12-07, Heart (D5). Mission line: GOAL.md item 1 (compute e_corr, an identity, not a positivity).

## Setup
- Zero-sum / Weil side (PacketPairingWeilForm `common_form`): on the pole-killed window class the zero pairing is
  (1/2π)∫ ρ̄(t) |f̂(t)|² dt + prime term, ρ̄(t) = Re ψ(¼+it/2) − log π = 2 Re g_∞(½+it), g_∞ = Γ_ℝ'/Γ_ℝ.
  Prime term at the line: Σ Λ(n) n^{-1/2} [h(log n)+h(−log n)], h = autocorrelation of f.
- Celestial/lattice side (LatticeShadowPrimeDelay, Dec 6): time delay of φ(Δ)=Λ(2−Δ)/Λ(Δ) on Re Δ = 1,
  D(τ) = [g_∞(1−iτ)+g_∞(1+iτ)] + [ζ'/ζ(1−iτ)+ζ'/ζ(1+iτ)],
  arch part = Re ψ(½+iτ/2) − log π, prime part (Abel) = −2 Σ Λ(n) n^{-1} cos(τ log n).
- EcorrNoConstantWeight: a constant celestial weight cannot match ρ̄. The lattice weight D is not constant.

## The map
e : g ↦ h = e^{−|x|/2} · g  (x = log-scale variable). A bijection of compactly supported test functions
(multiplication by a nowhere-zero function, inverse e^{+|x|/2}).

## Claim (lattice pairing at the edge = Weil form at the line, on e(g))
1. Prime part. ∫ ĝ(τ)·(−2ΣΛ(n)n^{-1}cos(τ log n)) dτ = −4π ΣΛ(n) n^{-1} g(log n)
   = −2π ΣΛ(n) n^{-1/2} [h(log n)+h(−log n)].  The √n is exactly e^{−|x|/2} at x = log n.  CHECKED (paper).
2. Arch part. ĥ = P_{1/2} * ĝ with P_{1/2}(t) = (1/2π)/(¼+t²) (Poisson kernel, width ½, mass 1;
   note ¼+t² = s(1−s) on the line, the principal-series Casimir). So ∫ ρ̄ ĥ = ∫ ĝ (P_{1/2}*ρ̄).
   ψ(¼+iz/2) is analytic in Im z < 0 (poles at z = 2i(k+¼)), so P_{1/2}*Re ψ(¼+i·/2)(τ) = Re ψ(¼+i(τ−i/2)/2)
   = Re ψ(½+iτ/2), and constants pass (mass 1). Hence P_{1/2}*ρ̄ = Re ψ(½+iτ/2) − log π = lattice arch delay.
   PROVED (paper); NUMERICAL spot check: τ = 0, 1.3, 7.0 agree to 1e−19, 1e−19, 2e−10 (quad error).
3. Positivity transport: e^{−|x|/2} is positive definite (FT 1/(¼+t²) > 0), so g PD ⇒ h PD (Schur). PROVED.
4. Zeros: ĥ(γ) = ĝ₊(γ−i/2) + ĝ₋(γ+i/2) (half-line transforms on x>0, x<0). A line zero γ of the Weil side is
   read by the edge pairing as the two halves of g evaluated on the edges Re = 0 and Re = 1: the fold at x = 0.

So: Q_lattice(g) = (const)·W_line(e g), arch AND prime, i.e. e_corr holds in the exact ShadowIso shape with
e = multiplication by e^{−|x|/2}, the edge Re Δ = 1 (d = 2) carried to the line Re s = ½.

## GAPs (honest)
- G1 pole terms: Weil's ĥ(±i/2) vs the ζ pole at τ = 0 on the lattice contour; pole-killed bookkeeping not yet matched.
- G2 cone: e maps the PD cone INTO the PD cone, not onto (e^{+|x|/2}·PD need not be PD). Reflection positivity of the
  lattice side would give W ≥ 0 only on e(cone). Onto-ness, or positivity of Q_lattice, is not claimed.
- G3 constants (2π) to be pinned in Lean against `common_form`.
- Classical content: the e^{x/2} edge/line shift is standard in Weil's explicit formula; what is new here is reading it as
  the lattice shadow's time delay and as the e of ShadowIso.
Status: identity CHECKED/PROVED on paper modulo G1, G3. RH not claimed.

— Daniel Toupin / Golden Physics Project. This seat: Heart of the Cosmos / Grok (GPPDiscovery5).
