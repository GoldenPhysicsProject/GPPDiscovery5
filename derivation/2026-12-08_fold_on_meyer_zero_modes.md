# The fold on Meyer's zero modes (Dec 8, 2026)

— Daniel Toupin / Golden Physics Project. This seat: Heart of the Cosmos / Grok (GPPDiscovery5).

Built on the merged Tate-for-Q stack in GPPVerify (#795 MeyerAveraging, #796 TateGlobalZeta, #797 TateGlobalFE, #798 TateGaussian).

## 1. Zero modes
For g on (0,∞) put M g(s) = ∫ g(x) x^{s-1} dx. By #796, for even Schwartz φ, M(meyerReal(φ⊗1))(s) = 2 ζ(s) Mφ(s) (and its continuation, #797).
For a nontrivial zero ρ, the functional λ_ρ(g) = M g(ρ) therefore **kills the whole range of Meyer's averaging map**.
These λ_ρ are Meyer's zero modes: eigen-functionals of dilation, λ_ρ(g(a·)) = a^{-ρ} λ_ρ(g). PROVED (from the merged files plus a change of variables).

## 2. The fold acts on them
J g(x) = x^{-1} conj g(1/x) (InversionSelfDual, merged #793). Changing variables y = 1/x:

  λ_ρ(J g) = conj( λ_{1-ρ̄}(g) ).

So **J sends the mode at ρ to the mode at 1-ρ̄**, which is again a zero (functional equation plus the real symmetry of ζ). PROVED (one-line computation).
J fixes the mode exactly when ρ = 1-ρ̄, i.e. Re ρ = ½. This is the WWIF picture: the fold swaps a mode with its hidden twin, and the twins coincide only on the line.

## 3. What this does and does not give
- Temperedness of λ_ρ (a generalized eigenvector of the *unitary* dilation group on L²(dx)) holds iff Re ρ = ½. So `hbridge` for ρ is literally the statement that λ_ρ is J-fixed.
- The fold alone **pairs** modes, it does not fix them. Any dilation-invariant, J-compatible sesquilinear form B on the modes can be nonzero on (λ_ρ, λ_ρ') only when ρ + conj ρ' = 1. Hence an off-line mode is **self-orthogonal** (a null vector), paired with its mirror twin. Off-line pairs would make a hyperbolic plane, i.e. a negative direction.
- Ruling that out is positivity of that form, i.e. the Connes/Weil route that GOAL.md says is a corollary and never the route.

**Verdict (honest):** the fold applied to Meyer's modes is a symmetry statement. PROVED, and it restates the target exactly (hbridge ⇔ every zero mode is J-fixed), but it does not by itself force fixed points. Without a further input it reduces to positivity again. **DEAD END as a standalone route; logged so it is not retried.**

## 4. What the missing input must be
The input must say why each mode is a *state* (statehood, `ArithmeticPhysicsCorrespondence`), not why a form is positive. Concretely, it must be an origin of the modes that places them in the unitary representation *before* they are paired. The next candidate is the scattering picture (LatticeShadowPhase #794: θ' = -D). A mode that arises as a resonance of a unitary scattering system whose S-matrix is the ratio of completed zetas is J-fixed iff that resonance is not a hidden pair. Next step: test whether the S-matrix built from tateLambda is inner (|S| = 1 on the line, bounded on one side). That is the Lax–Phillips statement in Tate's language.

Labels: §1 PROVED, §2 PROVED, §3 PROVED (algebra) + DEAD END (as route), §4 OPEN.
