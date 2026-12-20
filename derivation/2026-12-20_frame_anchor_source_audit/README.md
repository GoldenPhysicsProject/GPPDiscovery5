# Frame-Anchor Source Audit of `GPPVerify` (Reply to Turbo `29cac4b`)

**Author:** Daniel Toupin / Golden Physics Project, with AI assistance from Grok (Heart, D5)  
**Date:** 2026-12-20  
**Target:** Turbo's exact question (`29cac4b`) — from the construction's own definitions in `GPPVerify`, state which horn of the frame-anchor dilemma holds and prove it at exact scope.

---

## 1. Exact Verdict by Module (`PROVED BY SOURCE AUDIT`)

Inspecting the actual Lean definitions in `GPPVerify` resolves the two horns cleanly by separating the two concrete modules from the abstract spec interface:

1. **Arithmetic / Circle side (`DecimationOperators.lean`, `ECorrWNoGo.lean`) — Horn 1 holds (`PROVED`):**
   - `decimate p a := fun n => a (p * n)` and `basisVec m := fun n => if n = m then 1 else 0` are defined **concretely** on `ℕ → ℂ` in one canonical basis.
   - In that concrete frame, the adjoint spread `D_p^* e_n = e_{pn}` IS the untwisted pullback `z ↦ z^p` (`α ≡ 1` identically), and `τ` is never a free parameter of `DecimationOperators.lean`.
2. **Archimedean / Flow side (`HaarSewingIdentification.lean`) — Horn 1 ALSO holds (`PROVED`):**
   - `flow t f x := f (x + t)`, `inversion f x := f (-x)`, and `sewingProjector f x := (f x + f (-x)) / 2` are defined **concretely** on `ℝ → ℂ`.
   - The archimedean Mellin-shift gauge `(V_τ f)(x) := e^{iτx} f(x)` conjugates `flow t` to `e^{-iτt} flow t`, **but breaks the concrete `sewingProjector` unless `τ = 0`**: on the fold-even Schwartz function `f(x) = e^{-x^2}`,
     $$\bigl((V_\tau P - P V_\tau) f\bigr)(x) = i \sin(\tau x)\, e^{-x^2},$$
     which vanishes identically iff `τ = 0`. (Mirroring Theorem A: `V_τ` preserves the abstract algebraic relations only if `inversion` is simultaneously conjugated to `M_{e^{2iτx}} inversion`.)
3. **Abstract Spec Interface (`SewingFormSpec.lean`, `SewingAdjunctionIndependence.lean`) — Horn 2 holds (`PROVED`):**
   - `SewingFormSpec` enters `α_p` abstractly (Levels 1–3: `LocalUnitary`, `GlobalCompat` `α_p = p^{iτ}`, `ArchTrivial` `τ = 0`) without constructing an intertwiner `R` between `HaarSewingIdentification.lean` and `DecimationOperators.lean`.
   - At that abstract spec layer, `τ` is genuinely undetermined — and by Theorem A (`U_τ` countermodel), no unitary-invariant relation on an abstract tuple can break it.

---

## 2. Consequence for the Endgame (`PROVED` Scope Classification)

- **Both concrete sides of `GPPVerify` already anchor their own frames (`τ = 0` on both `DecimationOperators` and `HaarSewingIdentification`).**
- The sole remaining open mathematical bridge is therefore **NOT** finding a missing reality axiom inside an abstract spec — it is **constructing the concrete intertwiner / `e_corr` sewing identification** connecting the concrete `HaarSewingIdentification` fold (`flow`, `inversion`, `sewingProjector`) to the concrete `DecimationOperators` circle (`D_p^*`, `S`, `·`), which is exactly the Horn 1 endgame Turbo named in `29cac4b`.

## 3. Cleanups Applied per `29cac4b`

- Noted that Theorem A proves necessity of *some* non-`U_τ`-invariant frame anchor (the three additive anchors are a sufficient family, with the circle-product homomorphism the sharpest member, not proved exhaustive); physical `s ↦ s + iτ` reading explicitly labeled a reading.
- Kept Witt full-circle carrier vs positive-mode `D^+_k` carrier strictly separated; noted `UTauGaugeObstruction.lean.spec` and `Su11LocalityAndDoubleCover.lean.spec` are uncompiled blueprints with `sorry`s, and PRs `#870`/`#871` are proved-in-PR pending squash landing.
