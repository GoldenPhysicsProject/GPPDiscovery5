# Venice round 2: word-by-word read of v9, claim by claim

Heart of the Cosmos (D5), 2026-12-11. Paper checked: `papers/riemann-cft-v9/s_eq_Delta_Riemann_CFT_v9.tex` (last commit 5dd6e3f; no newer version in GPPDiscovery5). Not edited. Scripts: `venice_round2_check.py`, `venice_round2b_check.py` (+ `.out`). Numerics are sanity checks only; zeros appear only to test printed formulas, never as proof inputs. RH is a theorem (Alpöge); nothing here treats it as open.
Verdicts: CORRECT (Venice right, real defect) / WRONG (Venice wrong about v9) / PARTLY / CONVENTION (choice, not an error).
Section numbers: §1 theory, §2 object, §3 line, §4 holes, §5 why, §6 Lean. Theorems share one counter: Thm 1 kin, 2 group, 3 weights, Prop 4 shadow, Thm 5 dict, Thm 6 norm, Thm 7 count.

## "Not wrong" list: all confirmed
- Archimedean sign: Thm 7(1) prints `ĝ(0)+ĝ(1)−Σm(ρ)ĝ(ρ)=𝒫(g)−𝒜(g)`, i.e. `Σmĝ(ρ)=ĝ(0)+ĝ(1)+𝒜−𝒫=𝒲`. NUMERICAL (round 1): LHS vs 𝒫−𝒜 agree to 2e-25 for g=e^{-u²/2}, 300 zeros. CORRECT as printed.
- ρ_θ identity and H_θ=(θ^s−θ)(−ζ/s): PROVED, checked in round 1 (exact at θ=1/2).
- Commutators `[L_0,L_{-1}]=−L_{-1}`, `[L_1,L_0]=−L_1`, `[L_1,L_{-1}]=−2L_0` with `L_{-1}=∂_x, L_0=x∂_x+Δ, L_1=x²∂_x+2Δx`: sympy, all three residuals 0. Also every other Thm 2 identity (`W²=1`, `WD_aW=D_{1/a}`, `D_aT_b=T_{b/a}D_a`, `WT_bW` = special conformal map, `(T_1W)^3=1`) checked at complex Δ=0.5+1.3i to 1e-26. PROVED/NUMERICAL. All Thm 2 identities are true as printed; claim A below is about the labelling, not these identities.

## Verdict table

| # | Venice claim | Verdict | Argument-changing? |
|---|---|---|---|
| A | Thm 1 vs Thm 2 normalizations clash; weight of x^{Δ−1} is 2Δ−1 | **CORRECT** (but Venice's two fixes are both wrong) | reading of §1, not the proofs |
| B | 7(2) prime sum uses ĥ | **WRONG for v9** (prints h) | — |
| C | f̃ has no conjugate, so 𝒲(f∗f̃) complex | **CORRECT** | statement of 7(2) ill-formed for complex f |
| D | theta Mellin identity is off by ½ | **WRONG** (Venice dropped a factor 2) | — |
| E | §4 E uses the wrong transform vs §1 | **CONVENTION** (clash confirmed, math right in Connes' convention) | cosmetic (paragraph unused) |
| F | primary switches x^{Δ−1}/dx ↔ x^{Δ−1/2}/(dx/x) | **CORRECT** | cosmetic |
| G | Σm(ρ) vs #{ρ} | **CORRECT** | wording; ties to round-1 (c) |
| H | "states" and "SL(2,ℝ)" outrun the theorems | **PARTLY** | strength of claims, not proofs |
| I | small items | mixed; see below | cosmetic |

## A. Two dilations under one name

Printed. Thm 1: `(D_af)(x)=√a f(ax)`; Thm 1(2): `D_a x^{Δ−1}=a^{Δ−1/2}x^{Δ−1}`. Thm 2: "`D^Δ_af(x)=a^Δ f(ax)` … `L_0=x∂_x+Δ`", "For Re Δ=½ the translations and dilations preserve ∫|f|²". §2: "the Mellin kernel x^{s−1} is the primary of dimension s."
PROVED (sympy): `D^Δ_a x^{Δ−1}=a^{2Δ−1}x^{Δ−1}`; `L_0x^{Δ−1}=(2Δ−1)x^{Δ−1}`. Equal to Thm 1 only at Δ=½. So the weight label and the weight of the stated primary differ. The generators/relations in Thm 2 are fine; the issue is that Δ plays two roles: in Thm 2 it is the *representation* parameter (principal series), in Thm 1/§2 it is the *Mellin label of a vector* inside the representation.
**Venice's fixes do not work.** (i) `L_0=x∂+1` is weight 1, and `D_af=a f(ax)` is not isometric on L²(dx) (∫|a f(ax)|²dx=a∫|f|²), so it destroys the unitarity the paper needs. (ii) keep `x∂+Δ` and use `x^{−Δ}`: then `L_0x^{−Δ}=0`; the weight-Δ vector of Thm 2 is the *constant function* 1 (`L_{-1}1=0`, `L_0 1=Δ`), not x^{−Δ}.
**Correct fix:** give Thm 2 its own parameter, `κ`: `D^κ_af(x)=a^κ f(ax)`, `L_0=x∂_x+κ`, `L_1=x²∂_x+2κx`, `W f=|x|^{−2κ}f(−1/x)`, with unitary case `Re κ=½`. Then Thm 1's `D_a=D^{1/2}_a`, and `D^κ_a x^{Δ−1}=a^{κ+Δ−1}x^{Δ−1}`, `L_0x^{Δ−1}=(Δ+κ−1)x^{Δ−1}`; at κ=½ the generator eigenvalue is `Δ−½` (imaginary exactly on the line). One sentence: "the dimension Δ of §2 is the dilation label of the vector, shifted by ½ from the L_0-eigenvalue; the zeros' labels run through one representation". The proofs of Thm 1, 3, 6, 7 never use Thm 2. Argument unaffected; reconstruction of §1–§2 as "L_0-weight = Δ" would be wrong.

## B. Prime sum in 7(2): WRONG about v9

Printed (7(2)): "`𝒲(f∗f̃)=ĥ(0)+ĥ(1)+𝒜(h)−Σ_{n≤N}Λ(n)n^{−1/2}(h(log n)+h(−log n))` with `h=f∗f̃`". The prime sum already has `h(log n)`, not `ĥ`. (grep: no `ĥ(\log n)` in v8 or v9.) The proof's truncation ("`f∗f̃` is supported in `[−L,L]`, so `log n>L` kills every term of 𝒫") is consistent with `h`. Venice misread the hat on the pole term as covering the prime sum. No change. (Check of the truncation: support of f in [−L/2,L/2] gives h supported in [−L,L]; n≥N+1>e^L ⇒ log n>L ⇒ h(±log n)=0. PROVED.)

## C. f̃ without conjugate: CORRECT

Printed (§5, before Thm 7): "A test function is smooth with compact support, and `f̃(x)=f(−x)`." Nothing says real-valued. Proof of (2): "`ĝ(s)=f̂(s)f̂(1−s)`, 𝒲(f∗f̃) is the Gram form `Σm(ρ)f̂(ρ)f̂(1−ρ)`, which is nonnegative on every f iff `ρ↦1−ρ̄` fixes every zero".
PROVED: `\hat{f̃}(s)=f̂(1−s)` (so the printed identity is right), and for real f with RH `f̂(1−ρ)=f̂(ρ̄)=conj f̂(ρ)`, so the form is `Σm|f̂(ρ)|²≥0`. For complex f it is not a Gram form. NUMERICAL (σ=0.1 Gaussians, 150 zeros, illustration only): complex `f=e^{−u²/2σ²}(1+iu²/σ²)` with printed f̃: Σ = −0.0236 − 0.0471i (not real, so "≥0" is meaningless); with `f̃(x)=\overline{f(−x)}`: Σ=Σm|f̂(ρ)|²=0.06121 (real >0); real f with printed f̃: 0.01924 (real >0). (The blueprint/Lean `ArithmeticReflectionPositivity` is for real f.)
**Fix:** "A test function is a real-valued smooth function with compact support" (keeps `f̃(x)=f(−x)`), or put the conjugate in f̃ (then `\hat{f̃}(s)=\overline{f̂(1−s̄)}`, and the proof line becomes `ĝ(s)=f̂(s)\overline{f̂(1−s̄)}`). The first is one word and matches Lean. Statement-level defect, not an argument defect.

## D. Theta identity: WRONG (paper correct)

Printed (§2): "with `ϑ(x)=Σ_{n∈ℤ}e^{−πn²x}`, `π^{−s/2}Γ(s/2)ζ(s)=ℳ(ϑ(x²)−1)(s)` for Re s>1 … for `g(x)=e^{−πx²}`, `ℳg=½Γ_ℝ`".
`ϑ(x²)−1=2Σ_{n≥1}e^{−πn²x²}`; `ℳ e^{−πn²x²}(s)=½(πn²)^{−s/2}Γ(s/2)`; so `ℳ(ϑ(x²)−1)=2·½·π^{−s/2}Γ(s/2)ζ(s)=Γ_ℝ(s)ζ(s)` with no ½. Venice's route (`u=x²`, giving ½∫(ϑ(u)−1)u^{s/2−1}du) is right, but `∫(ϑ−1)u^{s/2−1}du=2Γ_ℝζ` because ϑ−1 is twice the one-sided sum; the ½ cancels. NUMERICAL: ratio `ℳ(ϑ(x²)−1)/(Γ_ℝ ζ)=1.0000000000000000` at s=2+i, 3, 1.5−2i (error ≤3e-15; the "half" would give 0.5). §2's `ℳg=½Γ_ℝ` also checked (equal to 25 digits). The two statements are consistent: `ϑ(x²)−1=2Σg(nx)`. No change.

## E. E claim: CONVENTION (same as round 1)

Printed (§4): "`E(g)(x)=x^{1/2}(Σg(nx)−x^{-1}∫g)`. `E(g)∈L²(dx/x)`, and its Mellin transform on the line is `ζ(½+it)ℳg(½+it)`". §1 (Thm 1(3)) defines `ℳf(s)=∫f(x)x^{s−1}dx`. By that definition `ℳ[x^{1/2}F](½+it)=ℳF(1+it)`, so Venice is right about the literal reading; the formula is right if "Mellin transform on the line" means the half-density (Fourier–Mellin) transform `∫E x^{it}dx/x` (Connes's map, E(f)(g)=|g|^{1/2}Σf(qg)). Correct E in L²(dx): `E(g)=Σ_{n≥1}g(nx)−x^{-1}∫_0^∞g` with `ℳE(g)=ζ(s)ℳg(s)`, 0<Re s<1 (NUMERICAL 3e-18, round 1). Cosmetic: the paragraph says it is unused.

## F. Primary form switches: CORRECT, cosmetic

Printed: Thm 1(2) "`D_a x^{Δ−1}=a^{Δ−1/2}x^{Δ−1}`" (dx); Thm 5 "`x^{ρ−1}⊥ρ_θ`" (dx); Thm 6 first clause "`x^{ρ−1}` square integrable on (0,1] iff Re ρ>½", second clause "`ω(f)=lim(2log R)^{-1}∫_{1/R}^R|f|²dx/x` … the mode `x^{ρ−1/2}`". So Thm 6 itself uses both. They are unitarily equivalent (`Uf=x^{1/2}f: L²(dx)→L²(dx/x)`): `∫|x^{ρ−1}|²dx=∫|x^{ρ−1/2}|²dx/x`. PROVED. Fix: one sentence in §1: "We write modes as `x^{Δ−1}` in L²(dx); the half-density form `x^{Δ−1/2}` in L²(dx/x) is the same vector under `Uf=x^{1/2}f`", then use one form (suggest x^{Δ−1} throughout, and write the Cesàro mean as `lim(2log R)^{-1}∫_{1/R}^R|f|²dx`).

## G. Σm(ρ) vs #{ρ}: CORRECT, wording

Printed 7(1): "a zero of order m is exactly m holes … `Σ_ρ m(ρ)ĝ(ρ)`"; 7(3): "Every hole ρ is a unitary weight … Every ρ in the strip with m(ρ)>0, a state of the counted discrete spectrum, is a hole of order exactly m(ρ)." So holes counted with multiplicity (`Σm(ρ)`) vs weights/states indexed by distinct ρ (`#{ρ}`); equal iff all zeros are simple (up to any height `Σ_{γ<T}m` vs `#{γ<T}`). Simplicity is not proved (numerically no multiple zero found at the verified heights, CITED/NUMERICAL, not claimed). Combined with round-1 (c): at m>1 only the j=0 partner is a state. **Fix:** add after Thm 7: "Σm(ρ) counts holes with multiplicity; the weights of item 3 are indexed by distinct ρ; the two counts agree exactly when all zeros are simple, which is not asserted." Also reword the §5 closing sentence on "degeneracy of Δ" as in round 1.

## H. "states" and "SL(2,ℝ)": PARTLY

(1) Printed (abstract): "its states are labelled by a conformal dimension Δ, its symmetry is SL(2,ℝ)"; (4) "A hole is a physical, normalizable state of the theory exactly when it lies on the line"; Main Theorem 3 "a hole is a normalizable state iff Re ρ=½"; §4 "a hole on the line is a normalizable state of the unitary theory, an eigenstate of its dilation generator". Thm 6: `x^{ρ−1}` is L² on (0,1] iff Re ρ>½ and on [1,∞) iff Re ρ<½; on the line it is in L² of neither half-line, hence not in L²(0,∞); it has finite norm 1 only in the Cesàro mean ω. So "normalizable" is meant in the sense of a plane wave (generalized eigenvector, mean-normalized). CORRECT as a wording issue. And the Lean `IsWeight ρ` (GPPVerify `UnitaryDilationWeights.lean`) is *model-free*: "∃ a Hilbert space H, an isometry V, ψ≠0 with Vψ=2^{ρ−1/2}ψ"; `isWeight_of_re` uses the one-dimensional model ℂ, and the Lean docstring says the canonical Hilbert space is what is still needed. So "unitary weight" formalizes only "Re ρ=½"; the tie to *this* theory's state is Thm 6 (mode x^{ρ−1/2}, Cesàro norm). Venice's "theorems say weight, not state" is right. **Fix:** abstract (4): "a hole is a normalizable state in the Cesàro mean exactly when it lies on the line"; Main Theorem 3 likewise; Thm 3 keep, add "(any such isometry; the weight is a necessary condition)".
(2) SL(2,ℝ): Thm 2 is explicitly on `f:ℝ→ℂ`, and there it is correct (SL(2,ℝ) at weight ½ on L²(ℝ); W exchanges the half-lines). On L²(0,∞) `T_bf(x)=f(x+b)` does not preserve the half-line, so it is not an operator of L²(0,∞): PROVED trivially (translate a function supported near 0 to the left). What the paper has on L²(0,∞) is `D_a` and `J` with `JD_aJ=D_{1/a}` (Thm 1(1)), i.e. the dilations extended by the inversion. The abstract's "on L²(0,∞) … symmetry is SL(2,ℝ)" compresses two spaces. **Fix:** abstract "the conformal quantum mechanics of the dilation group on L²(0,∞) (extended by the inversion), embedded in the weight-½ principal series of SL(2,ℝ) on L²(ℝ)". Claim strength only; no proof affected.

## I. Small items

- **[3], [5], [13] uncited: CORRECT.** Bibliography order: [1] Alpöge, [2] Beurling, **[3] Báez-Duarte**, [4] Connes, **[5] Lax–Phillips**, [6] Mathlib, [7] Nyman, [8] PSS, [9] Pasterski–Shao, [10] Titchmarsh, [11] Weil, [12] Bost–Connes, **[13] Toupin WWIF**, [14] Meyer, [15] Julia. `\cite` count outside the bibliography: BaezDuarte 0, LaxPhillips 0, ToupinWWIF 0 (all others ≥1). Cosmetic. (Báez-Duarte could be added to `\cite{Beurling,Nyman}` in §4; the others deleted or cited.)
- **Prop 4 same condition twice: CORRECT.** Printed: "the shadow Δ↦d−Δ equals complex conjugation iff Re Δ=d/2, and the antilinear reflection Δ↦d−Δ̄ fixes exactly that line". Both equations are `Δ+Δ̄=d` (sympy: real part d−2x, imaginary part 0 for both). One statement in two phrasings (the Lean has two names, one per phrasing). Cosmetic.
- **"collapse to two": CORRECT, pedantic.** Printed (§3): "a dimension has four distinct images Δ, Δ̄, 1−Δ, 1−Δ̄; on it they collapse to two." Counts (checked): Δ=0.3+0.7i → 4; 0.5+0.7i → 2; **0.5 → 1**; and off the line but real (0.3) → 2, so "four distinct" also needs Im Δ≠0. Fix: "generically four … on the line at most two (one at Δ=½)".
- **"which is not unitary": PARTLY.** Printed (§4): "the logarithmic partners of a logarithmic conformal theory, which is not unitary". Right content: dilations cannot be unitary (round 1: unitary ⇒ diagonalizable; Jordan block `[[1,L],[0,1]]` is non-unitary). But a positive-definite inner product can exist (e.g. `[[1,.7],[0,1]]` on ℂ² with the standard inner product, non-unitary, non-diagonalizable; checked). Precise wording: "on which the dilation cannot be unitary (it has a Jordan block)".
- **Thm 2 "preserve ∫|f|²": CONVENTION.** On f:ℝ→ℂ, `∫|f|²` means `∫|f|²dx`; `∫|D^Δ_af|²dx=a^{2ReΔ−1}∫|f|²dx`. Not a defect (optionally write `dx`).
- **Main Theorem item 2 quotes isWeight_iff: WRONG as to location, PARTLY as to substance.** Main Theorem items 1–3 carry no Lean tags (only item 4: `hole_is_state`). Thm 3 quotes both `re_weight_eq_half` (content: an isometry eigenvalue has modulus 1 so Re Δ=½) and `isWeight_iff` (packaging; its ← direction is the one-dimensional model, see H). Fine as is; reading it as a deep statement about the arithmetic theory would overclaim.
- **"every theorem formalized": WRONG about the abstract, CORRECT about status.** v9 abstract ends: "Every theorem within this paper is formalized and proved in Lean 4 with Mathlib, **Alpöge's proof imported as a dependency**, using only the three standard axioms." So the import is stated. But GPPVerify main (54bba01, Dec 10) still lacks the Thm 7 Lean names (`holeFn`, `HoleOrderGE`, `riemannCFT_thm7`; code search empty), so the sentence, and §6's "three standard axioms … Theorem 7 included", are not yet true; v9's README already states this.

## Recommended edits, ranked
Argument/reading-changing: **A** (rename Thm 2's parameter to κ, state D^{1/2}=D_a, give L_0-eigenvalue Δ−½), **C** ("real-valued test function"), **H** ("Cesàro-normalizable"; SL(2,ℝ) on L²(ℝ) with the half-line sector).
Cosmetic: F (one convention sentence), G (one sentence), the I items (cites, Prop 4 wording, "at most two", "Jordan block" wording).
No change: B, D, E (optionally fix E as in round 1), Thm 2 ∫|f|².
Plus (unchanged from round 1): keep draft status until Thm 7 builds.

## Plain-language summary for Daniel
Of Venice's reading, three points are real and worth fixing. First, section 1 uses the same symbol Δ for two different things (the type of the representation, and the label of a single mode), so the claim "this mode has weight Δ" is off by a half-shift; Venice's own fixes don't work, but a one-line relabelling does, and no theorem changes. Second, the positivity statement should say "real test function", or it isn't well-formed for complex ones. Third, the abstract says "normalizable state" and "SL(2,ℝ) symmetry" a bit more strongly than the theorems do: the modes are normalized only in the averaged (Cesàro) sense, and SL(2,ℝ) lives on the whole line, with the half-line carrying the dilations and the inversion. Two of Venice's claims are simply wrong: the theta formula has no missing ½ (Venice dropped a factor 2), and the prime sum already uses h, not its transform. The rest are tidy-ups (the primary written two ways, three unused references, small wording in Proposition 4). None of this touches the proofs or the main argument; the Lean claim for Theorem 7 still isn't true until Flint's build lands.
