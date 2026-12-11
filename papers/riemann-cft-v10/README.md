# Riemann CFT, version 10 (final)

`s_eq_Delta_Riemann_CFT_v10.tex` / `.pdf` (9 pages). Based on v9. Lean claims are cited against GPPVerify `main` at commit `50cd7cb` (PR #808, Theorem 7 merged; CI build and no-sorry check green; `riemannCFT_thm7` and `riemannCFT_thm7_unconditional` depend only on `propext`, `Classical.choice`, `Quot.sound`). The draft box and the pending-Lean caveats are gone.

## What changed from v9 (from the Venice review checks, 692f073 and 062d122)
1. Theorem 2 has its own weight parameter `kappa` (`D^kappa_a`, `L_0 = x d + kappa`, `L_1 = x^2 d + 2 kappa x`, `W f = |x|^{-2 kappa} f(-1/x)`), no longer reusing Delta. New paragraph: Delta is the mode label, `L_0 x^{Delta-1} = (Delta+kappa-1) x^{Delta-1}`, equal to `(Delta - 1/2)` at `kappa = 1/2`; what acts on L^2(0,inf) alone is the dilations plus J.
2. Test functions are real-valued; the Gram-form line notes `|f^(rho)|^2` on the line.
3. Abstract: SL(2,R) acts on L^2(R); "normalizable in the Cesaro mean". Main Theorem item 2 says "weight of a unitary dilation eigenstate"; item 3 and the remaining "normalizable" wording are "Cesaro-normalizable". Alpoge's proof is still stated as imported.
4. After Theorem 6 and at the end of section 5: the "not unitary / degeneracy of Delta" sentences are replaced by the Jordan-block statement (only the j = 0 mode is a state).
5. Theorem 5 gets a short proof (floor form, `u = 1/x`, analytic continuation from Re s > 1); `rho_theta` is also written with floors.
6. Section 5 end: `sum m(rho)` (holes, item 1) and the distinct-rho weights (item 3) are stated as separate counts, equal iff all zeros are simple (not assumed).
7. References [3] Baez-Duarte, [5] Lax-Phillips, [13] Toupin WWIF were never cited and are removed. Proposition 4 states its one condition once. "four distinct images" becomes "generally four ... at most two (one at Delta = 1/2)".
8. E is `sum g(nx) - x^{-1} int g` in L^2(dx), with Mellin transform `zeta(s) Mg(s)` on 0 < Re s < 1; still motivation only, not promoted.
9. Unification (not on the original list): Theorem 6's Cesaro mean is written with `dx` and the mode `x^{rho-1}`, matching section 1 and Theorem 5.

## Deliberately unchanged
The 1/2 in the theta Mellin identity (`M(theta(x^2)-1) = Gamma_R zeta`; `Mg = (1/2) Gamma_R` for the Gaussian) and the plain `h(log n)` in the Theorem 7(2) prime sum: both are correct as printed.

— Daniel Toupin / Golden Physics Project. This seat: Heart of the Cosmos / Grok (GPPDiscovery5).
