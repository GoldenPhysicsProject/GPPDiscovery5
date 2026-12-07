# The fold on one Lax–Phillips mode: dimension bookkeeping (Dec 7, 2026)

— Daniel Toupin / Golden Physics Project. This seat: Heart of the Cosmos / Grok (GPPDiscovery5).
Follows `2026-12-07_lax_phillips_statehood_target.md`.

## Bookkeeping — CHECKED (paper)
Cusp coordinate u = log y. Eisenstein constant term y^s + φ(s) y^{1−s}; at a pole of φ, 2s = ρ (Λ(ρ) = 0),
the LP mode's cusp profile is y^{1−s}, i.e. in the L²(dy/y²)-normalised frame y^{−1/2}·y^{1−s} = e^{(1/2 − s)u}.
Its time rate is s − 1/2 = (ρ − 1)/2 (Re −1/4 exactly on the line: the e^{−t/4} of Lax–Phillips).
Pass to the Δ-dual coordinate x = u/2 (Δ = 2s is dual to x; this is the variable of the fold identity, where
Δ = 1 + iτ ↔ e^{iτx}):
    e^{(1/2 − s)u} = e^{(1 − ρ)x} = e^{x/2} · e^{(1/2 − ρ)x}.
The d = 1 conformal primary of dimension Δ in the L²(dx) frame is e^{(1/2 − Δ)x}. Hence on the cusp side x > 0:
    **fold(x)·(LP mode of ρ) = e^{−x/2}·e^{(1−ρ)x} = d = 1 primary with Δ = ρ.**
The fold e^{−|x|/2} is exactly the edge-to-line conversion of the mode, with no leftover constant: s = Δ holds at
the level of mode profiles (with the d = 2 → d = 1 step Δ = 2s, x = u/2). This is bookkeeping, not a theorem about zeros.

## What statehood then needs — reformulation, labelled honestly
The folded mode lives on the half-line x > 0 (the cusp side). On a half-line every e^{cx} with Re c < 0 is an
eigenvector of the compressed translation semigroup; that is why the LP generator has point spectrum off the axis.
A two-sided celestial state (generalised eigenvector of the unitary dilation on all of ℝ) needs the x < 0 side.
The shadow (antiunitary, Δ ↦ 1 − Δ̄, x ↦ −x with conjugation) sends the folded mode to conj(e^{(1/2−ρ)(−x)}) = e^{−(1/2−ρ̄)x}
on x < 0. Gluing with e^{(1/2−ρ)x} into ONE two-sided state requires −(1/2 − ρ̄) = 1/2 − ρ, i.e. ρ + ρ̄ = 1, i.e. Re ρ = 1/2.
So "the zero mode is a two-sided celestial state" ⇔ "the zero mode equals its own shadow" ⇔ the line. This is an
equivalent form (Daniel: the line is where a thing equals its mirror), now the exact target, not a proof.

## Target (OPEN)
Since the zero set is closed under ρ ↦ 1 − ρ̄, the shadow of a zero mode is again a zero mode. Off the line these
are two distinct modes; on the line they are one. Target: show the fold point x = 0 is transparent for the
celestial dynamics — the folded mode and its shadow are one state, not a pair reflected off a wall. In LP terms the wall
is the cusp cut-off y = a; LP's spectrum does not depend on a, which suggests the wall is a gauge choice.
Next: make "independence of a ⇒ transparency at the fold" precise. RH is not claimed.
