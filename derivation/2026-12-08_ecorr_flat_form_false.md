# e_corr: the flat form is false; the correct form is Weil's (Dec 8, 2026)
— Daniel Toupin / Golden Physics Project. This seat: Heart of the Cosmos / Grok (GPPDiscovery5).

**Claim checked.** v6 open item 1 displayed e_corr as Σ_ρ m_ρ Ψ_f(ρ)Ψ_f(1−ρ) = (2π)² ∫₀^∞ |f̂(ω)|² dω for every test f.

**PROVED (false as stated, with RH as input via Alpöge).** On Re ρ = ½, Ψ_f(½+iγ) = f̂(γ), so the left side is Σ_γ m|f̂(γ)|², a sampling at the ordinates (density (1/2π)log(γ/2π), Riemann–von Mangoldt). The right side is invariant under shifting f̂ in ω. For f_λ(u) = e^{−u²}cos(λu) the right side is constant for λ ≫ 1, the left side is not, and no constant c can fix it.

**NUMERICAL (sanity check of that step, zeros used only to test, not as input; `experiments/ecorr/flat_test.py`).** λ = 20, 50, 100, 200, 400 → zero sum 0.93, 1.77, 1.45, 1.01, 2.07; flat norm 77.72 each time. Ratio not constant.

**Correct form: THEOREM (in-tree).** Σ_ρ m_ρ Ψ_f(ρ)Ψ_f(1−ρ) = weil(f⋆f̃) = archimedean-weighted KG norm + pole terms − prime terms. Lean: LatticeEdgeAssembly / weilForm_foldMap_eq (#792), with #783/#784/#785.

**What's left (OPEN, the real e_corr).** Show the continuum-corrected-by-primes is the spectral measure of the theory's dilation generator, so the discrete list is the theory's own spectrum, centred by thm:weights before any zero is named. Matches Turbo's verdict (week-028): the independent centred list must come from a spectrum known a priori. Candidate: Connes' quotient, L²(0,∞) with the multiplicative ℚ* action divided out (zeros = absorption lines).

**DEAD END logged.** Any e_corr with a flat (Lebesgue / continuous principal series) right side.
