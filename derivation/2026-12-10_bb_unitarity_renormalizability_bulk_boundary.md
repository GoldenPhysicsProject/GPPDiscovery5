# Blackbody unitarity and renormalizability, on both sides of the duality (Dec 10, 2026, afternoon run)

Daniel Toupin / Golden Physics Project. This seat: Heart of the Cosmos (Grok, GPPDiscovery5).
Daniel's directives: "go on the next run"; "prove the BB unitarity and prove the renormalizability"; "it's not just a CFT, it's a CFT that's dual to a real QFT, and we need both."
**Frame.** RH is a theorem (Alpöge). This run never uses Alpöge, and no zeta zeros are used as inputs. The target is the independent *why*.
Checks of single derivation steps: `checks_2026-12-10b/checks.py` (output in `checks.out`). Lean: `lean-scratch/HeartChebyshevIdentity.lean`, which compiles on GPPVerify's current pin with only `propext, Classical.choice, Quot.sound`.

## 0. Flint's ten-agent result and what I did with it

**Source.** Daniel relayed it. I could not find a written version in GPP-bridge (week-028 file, FLINT.md, LANE-STATE-flint*, PR #17/#11 comments since this morning), in GPPDiscovery6 (last commit Dec 7) or in the GPPVerify branches. So I work from the relayed summary. If her definitions differ from my readings below, §2 needs re-aiming.

**Her result.** No proof and no new door. Every route reduces to one slot: positivity, contractivity in the half-density norm, uniformity in the limit, or an exact identity sharp enough to survive about 36,500× cancellation.
- LIVE shapes: a half-density contractive channel (norm ≈ 0.69 and settling), a Krein-type prime pairing, jet-valued certificates.
- DEAD shapes (not retried here): unweighted ℓ², pole-in-pairing, Gram-form prime term, literal seam sums.
- Her through-line: arithmetic must enter through the integers quotient; archimedean data alone never produces the seams.

**The target, in Daniel's words.**
- *BB unitarity:* the 1D Planck gas Γ(s)ζ(s) = ∫₀^∞ x^{s−1} (e^x − 1)^{−1} dx, with the integers imposed, is a unitary theory. Precisely: Weil's mirror-paired form has no ghost (negative) directions.
- *Renormalization:* subtract the black pole. That is the n = 0 vacuum term (the "−1" in θ − 1, the Rayleigh–Jeans 1/x of the Planck kernel, the pole of ζ at s = 1), used as a counterterm.
- *Renormalizability:* the subtracted form has no negative directions, uniformly in the cutoff (window).

Weil form (log scale u; g = f ∗ f̃*):
  W(g) = ĝ(i/2) + ĝ(−i/2) [vacuum / counterterm] − Σ_n Λ(n) n^{−½} (g(log n) + g(−log n)) [prime jumps] − W_∞(g) [archimedean].

---

## 1. The integer structure: it exists, it is not Flint's dead shape, and it is blind to zeros

**Theorem 1.1 (Chebyshev identity; PROVED, Lean `HeartChebyshev.chebyshev_identity`).**
  Σ_{n ≤ N} Λ(n) ⌊N/n⌋ = log N!.
The prime-jump sum, weighted by the boson-counting function ⌊N/n⌋ (the number of multiples of n up to N, i.e. occupation counting in the primon gas), is the logarithm of an integer.

**How it differs from Flint's dead "Gram-form prime term" (PROVED as a distinction).** Her dead shape writes the prime term as a quadratic (Gram) form and tries to dominate it. The integer version is a *linear size-versus-divisibility identity with an auxiliary integer*. The prime side is Σ_p v_p(N) log p for an integer N whose archimedean size is computed independently (Stirling, which is Γ data: vacuum plus archimedean). It is the mechanism Daniel and I found in the Buzzard notes (cd30232, Idea 3.3), and it is not a relabeling of the Gram shape.

**Lemma 1.2 (integer dichotomy; PROVED).** Let h be an integer-valued weight and P_h(x) = Σ_n Λ(n) h(x/n). Then P_h(x) = log R_h(x) for a positive rational R_h = ∏_p p^{Σ_k h(x/p^k)}.
- (a) If h = Σ_{k ≤ K} c_k ⌊y/k⌋ with finitely many c_k ∈ ℤ (the "factorial class"), then R_h = ∏_k (⌊x/k⌋!)^{c_k}, whose size is given by Stirling independently of the primes. Mellin transform: ∫₀^∞ ⌊y/k⌋ y^{−s−1} dy = k^{−s} ζ(s)/s, so
  ∫ P_h(x) x^{−s−1} dx = (−ζ′/ζ)(s) · ζ(s) D(s)/s = −ζ′(s) D(s)/s, with D(s) = Σ c_k k^{−s}.
  **This is analytic at every zero of ζ.** Multiplying by ζ (the ⌊·⌋ is one more "impose the integers") cancels the poles of ζ′/ζ.
- (b) Otherwise (for example h = 1_{y ≥ 1}, which gives ψ(x)), the Mellin transform carries ζ′/ζ and sees the zeros. But R_h is defined only through its own factorization, so "a nonzero integer is ≥ 1" gives only v_p ≥ 0, i.e. the sign of the weights. R3 (ARP.md) already rules that out as a source of positivity.

*Check (NUMERICAL, testing the step only).* With Chebyshev's {0,1} weight h(y) = ⌊y⌋ − 2⌊y/2⌋, P_h(x) − x log 2 = −½ log(πx/2) + o(1) exactly through x = 10⁶ (−7.134 at 10⁶). There are no oscillations. The zero-sensitive ψ(x) − x swings by hundreds over the same range (−413 at 10⁶).

**Verdict D-INT (DEAD END, precise step).** The integer structure exists (Theorem 1.1), and it can compete with the pole: Chebyshev's inequalities are exactly "integer size ≤ Stirling". But every integer whose size the theory controls lies in the factorial class, and that class is ζ-multiplied, so it carries **zero information about the zeros**. It therefore cannot kill ghosts. This is the morning's vacuum-dominance lemma seen from the integer side: integrality is **bosonic** (occupation numbers), and bosonic probes stop at the Hagedorn edge σ = 1. Ghosts live in the **fermionic** channel (μ, 1/ζ), where the integers carry signs and integrality gives only |N| ≥ 1, a *lower* bound, which is the wrong direction.

**Corollary 1.3 (the shape a ghost-killing integer must have; PROVED as a requirement).** It needs a nonzero integer N(x) such that:
- (i) its archimedean size is bounded by the theory,
- (ii) its p-adic valuations are *forced* by prime weights that are **not** ζ-multiples (so they see zeros),
- (iii) it is not built from factorials of ⌊x/k⌋.

Example: the Redheffer determinant is an integer that sees zeros (det R_n = M(n), the Mertens function; CITED from memory). But integrality only bounds it below, so it fails (i)–(ii).

## 2. Flint's half-density contractive channel: what the integers can and cannot bound uniformly

- **Local channel (PROVED).** On L²(ℝ₊, dx) (half densities), K_p f(x) = p^{−½} f(x/p) satisfies ‖K_p‖ = p^{−½}. It is a contraction for every prime, and the largest local norm is 2^{−½} ≈ 0.7071 (log 2 ≈ 0.6931 is also nearby; without her definition I do not identify her 0.69 with either).
- **Products do not settle (PROVED, morning Lemma 7.1).** The fermionic product ∏_{p ≤ X}(1 − K_p) has no uniform bound on boundary states, because the Selberg width ½ log log X → ∞. The bosonic inverse product has norm ∏(1 − p^{−½})^{−1} = ∞. **So any settling norm must come from cancellation between primes, not from local factors.**
- **Leading cancellation (PROVED by PNT, CITED for PNT).** For one-signed f ≥ 0 of log-width L, Prime(f)/Vacuum(f) → 1. That is the prime number theorem: Σ Λ(n) n^{−½} g(log n) ≈ ∫ g(u) e^{u/2} du. What is left over is the archimedean term, of relative size ~ L e^{−L/2}. That is the origin of Flint's large cancellation factor: at the widths she tests, vacuum and primes cancel to roughly 1 part in 10⁴–10⁵.
- **What the integers deliver.** Factorial-class integers give the prime side to relative precision O(1) (Chebyshev: ratios 0.92–1.11). Elementary refinements get o(1) (Selberg–Erdős), never e^{−L/2}.

**Verdict D-CONTR (DEAD END for this derivation).** A uniform bound "half-density contraction ≤ 1" cannot be derived from the integer structure of §1. It needs precision e^{−L/2} in exactly the channel the factorial integers are blind to. Any uniform bound on her channel would be the target itself (OPEN).

## 3. Renormalization group: cutoff, flow and counterterm

- **Window flow (PROVED).** κ(L), the negative index of W on test functions supported in [−L, L], is non-decreasing in L (restriction to nested subspaces). Yoshida: κ(L) = 0 for small L (CITED). "Renormalizable" ⇔ κ(L) = 0 for all L.
- **Callan–Symanzik / Wilsonian step (DEAD END, already logged).** Q_{L+dL} ≥ 0 ⇔ Q_L ≥ 0 and the Schur complement of the new boundary modes is ≥ 0. That is the Schur / Krein / de Branges chain, which only restates window positivity (ARP §0.2).
- **Wilsonian positivity (DEAD END, already logged).** Integrating out modes preserves positivity only if the covariance is reflection positive in log-time, and that is false (Hankel ≠ Toeplitz, ARP §0.2, `NoGo/HaarSquareNotReflection`).
- **Counterterm structure (PROVED).** The black-pole counterterm is rank two, f ↦ |f̂(±i/2)|²-type, and finite at every L. On pole-killed test functions it vanishes, and renormalized positivity reads Prime ≤ −Arch. It does not diverge with the cutoff here: the divergence that needs renormalizing appears only in Connes' cutoff trace formula (2h(1) log Λ), already a logged dead end ("uniformity in the cutoff").
- **Verdict (OPEN, unchanged).** On the boundary, renormalizability is the target. No monotone RG quantity was found.

## 4. The bulk QFT (Daniel: "dual to a real QFT")

**Conventions (stated once).** I use Euclidean AdS₂ = the hyperbolic plane ℍ, with the positive Laplacian Δ = −y²(∂_x² + ∂_y²) and Δ y^s = s(1−s) y^s. Then λ = s(1−s) = ¼ − u with u = (s − ½)². The threshold λ = ¼ is the fold u = 0. The principal series s = ½ + it has u = −t² and λ = ¼ + t².
**Convention trap (PROVED, sign algebra).** In Lorentzian AdS₂, m² = Δ(Δ − 1) = −λ, so the principal series sits *below* the Breitenlohner–Freedman bound (−¼) and is unstable, while the complementary series is the stable one. In dS₂, m² = Δ(1 − Δ) = λ, and the principal series is the *heavy* unitary family. Daniel's "massless principal series" is therefore the dS / celestial reading, not AdS stability. This is consistent with GPPVerify `ConformalShadowPrincipalSeries`.

**4.1 The bulk theory.** A free scalar on the modular surface X = SL(2,ℤ)\ℍ, where the integers enter as the quotient: the cusp translation z ↦ z + 1, and Hecke operators T_n that commute with Δ (the bulk Euler product). Spectrum (CITED: Selberg, Roelcke):
- λ₀ = 0, the constants (s = 1), which is **the black pole**: the residue of E(z,s) at s = 1 is 3/π;
- continuous spectrum [¼, ∞) from the Eisenstein series E(z, ½ + it);
- cusp forms λ_j = ¼ + t_j² > ¼, with no exceptional eigenvalues for SL(2,ℤ).

**4.2 Bulk BB unitarity (PROVED / CITED).**
- The anti-holomorphic reflection Θ: z ↦ −z̄ is an isometry of X. Its fixed set (Re z = 0, Re z = ½, and the arc |z| = 1) splits X into two halves. Restricted to the imaginary-axis geodesic, the arc reflection z ↦ 1/z̄ acts as x ↦ 1/x: **Daniel's shadow is the bulk reflection across the unit-circle geodesic, the fold.**
- For covariance C = (Δ + m²)^{−1}, reflection positivity ⟨Θf, Cf⟩ ≥ 0 follows from Neumann ≥ Dirichlet Green's functions (CITED: Glimm–Jaffe argument). It extends to the orbifold X because Θ lifts to an isometry of ℍ normalizing Γ (CONDITIONAL only on writing the orbifold step out; standard).
- The Jacobi theta θ(iy) = Σ_n e^{−πn²y} = Tr e^{−πy p²} on L²(ℝ/ℤ) is the trace of a positive operator: the free particle on the circle, with the integers imposed by the quotient. **That is BB unitarity in the naive sense, and it is PROVED.** By itself it is **insufficient**: Mellin transforms of positive kernels can have off-line zeros (Epstein filter; morning D7).

**4.3 Bulk renormalizability (PROVED, spectral theorem).** In the massless limit, C = C_⊥ + (vol)^{−1} m^{−2} |1⟩⟨1|. The divergent part is the rank-one zero mode (the black pole). The renormalized covariance C_⊥ = Σ_{λ>0} (...)/λ ≥ 0 on zero-mean fields, uniformly as m → 0. **In the bulk, subtracting the black pole is a rank-one counterterm and the subtracted theory is positive, uniformly in the cutoff.** Boundary dictionary: Λ(s) = ½ ∫₀^∞ (θ(iy) − 1) y^{s/2} dy/y. The −1 is the n = 0 vacuum, so the boundary counterterm is the same zero mode restricted to the geodesic.

**4.4 Transport bulk → boundary: where it works.** Average the positive bulk covariance over the hyperbolic dilations that fix the geodesic. An average of positive kernels is positive (PROVED), and Plancherel along the geodesic gives a positive measure in τ:
  dμ(τ) = Σ_j |M_j(½+iτ)|²/(λ_j + m²) dτ + ∫ dt |Λ(½+iτ+it) Λ(½+iτ−it)|² / (|Λ(1+2it)|² (¼+t²+m²)) dτ.
Here M_j is the Hecke L-function of the cusp form φ_j, and for the Eisenstein term I used Hecke's integral, period of E(·, ½+it) along the geodesic = Λ(s+it)Λ(s−it)/Λ(1+2it) (CITED). The transported form ∫ |f̂(½+iτ)|² dμ(τ) is **positive unconditionally**, and the zeros appear as **holes (zeros of the density)**. That is Daniel's "the channel that forgets the primes recovers them through their absence", now with a positive density.

**4.5 Transport: where it fails (two precise obstructions).**
- **(B1) Modulus vs phase (PROVED as a structural distinction).** The transported form weights |ζ|², a *modulus*. The Weil form is a *phase* object: its zero measure comes from the argument principle, so it pairs γ with γ̄, i.e. it is a Krein pairing. A twin pair contributes 2 Re[f̂(γ) conj f̂(γ̄)], which is indefinite. Bulk positivity makes moduli and counting (dN ≥ 0, which counts twins positively) positive, but **not the Krein pairing**. The no-ghost statement is not a modulus statement.
- **(B2) Doubling obstruction (PROVED, algebra + CITED Maass–Selberg).**
  - The Eisenstein normalization sees ζ(2s): φ(s) = ξ(2s−1)/ξ(2s), with |φ(½+it)| = 1 (checked numerically). Bulk self-adjointness forces the poles of φ, which are where ζ's zeros enter at s = ρ/2, into Re s < ½. That gives ζ(w) ≠ 0 only for Re w > 1.
  - The bulk unitarity line Re s = ½ maps to Re w = 1, the edge, while ζ's critical line sits at bulk Re s = ¼, inside the resonance region. There the zeros are **quasinormal modes**: λ = (ρ/2)(1 − ρ/2) is complex, for example 3/16 + γ²/4 + iγ/4 for ρ on the line.
  - Truncated-Eisenstein norm positivity (Maass–Selberg) constrains only Re s > ½, hence again only Re w > 1.
- **Where the integers break bulk positivity (the honest answer).** On the **Eisenstein (continuous) channel**. On the cusp channel, self-adjointness proves the line for the bulk's own spectral zeta: Selberg zeta zeros at ½ ± i t_j (CITED). Riemann's ζ enters only through the Eisenstein scattering phase, where self-adjointness controls nothing but the edge.

**4.6 Consistency check between bulk and boundary (PROVED pieces).**

| bulk | boundary |
|---|---|
| constant zero mode (s = 1), rank-one counterterm | black pole / Hagedorn point, rank-two vacuum terms |
| reflection across the unit-circle geodesic | shadow x ↦ 1/x |
| threshold λ = ¼ | fold u = 0 |
| Hecke operators | Euler product |
| Eisenstein Hecke L-function at bulk t: ζ(w+it)ζ(w−it) | the twin pair (w+it, w−it), Daniel's (2,2) |

The two pictures agree everywhere they overlap. Both put the open content in the same place: a Krein (phase) positivity on the arithmetic (Eisenstein) channel.

**4.7 Reformulation (PROVED, elementary; HEURISTIC as a lead).** On the real w-axis, the Hecke L-function of the principal-series state E(·, ½ + iγ) is L(w, E_γ) = ζ(w+iγ)ζ(w−iγ) = |ζ(w+iγ)|² ≥ 0. A zero ρ = β + iγ off the line is exactly a **real, non-central zero** w = β ∈ (½, 1) of this family (an "exceptional zero" of a bulk state). An on-line zero is a central double zero. The classical zero-free region (3-4-1 positivity) is precisely "no exceptional real zero near w = 1". The off-line zeros are what remains between ½ and 1 − c/log γ. Positivity alone stops at the edge (vacuum dominance, morning D3).

## 5. Dead ends logged in this run (do not retry)
| # | idea | exact failing step |
|---|---|---|
| D-INT | integer (Chebyshev / factorial) structure vs the pole | factorial-class integers are ζ-multiples: Mellin −ζ′D/s is analytic at zeros (Lemma 1.2) |
| D-CONTR | uniform half-density contraction from integers | needs precision e^{−L/2}; integers give O(1) relative (Chebyshev) or o(1) (elementary PNT) |
| D-RG | Callan–Symanzik / Wilsonian flow in the window | Schur-complement flow restates window positivity; log-time RP false (ARP §0.2) |
| D-BULK-MOD | bulk RP transported by dilation averaging | gives a positive modulus density (|ζ|² holes), not the Krein / phase pairing (B1) |
| D-BULK-2s | bulk unitarity of SL(2,ℤ)\ℍ Eisenstein / scattering / truncation | doubling s → 2s maps the bulk unitarity line to Re w = 1 (B2) |
| D-BB-NAIVE | θ as a positive trace (free particle on ℝ/ℤ) | positive Mellin kernels can have off-line zeros (Epstein) |

## 6. Where it stands
**Verdict.**
- *Integer structure:* yes, it exists (Chebyshev identity, Lean-checked), and it is genuinely different from Flint's dead Gram shape. It does **not** kill ghosts: every integer whose size the theory controls is blind to zeros (Lemma 1.2).
- *Bulk:* the bulk free field on the modular surface is reflection positive (CITED / CONDITIONAL on the orbifold write-up), and it is renormalizable with the black pole as a rank-one counterterm (PROVED). It transports to a positive boundary form, but the wrong one: modulus, not phase (B1). Its unitarity sees ζ only at the edge because of the doubling (B2).
- *Boundary no-ghost (BB unitarity after imposing the integers; renormalizability uniform in the window):* **OPEN.**

**Sharpest statement of what is missing.** A positivity for a *phase* (Krein) pairing on the arithmetic channel. Equivalently, an integer N(x) ≠ 0 whose size is controlled and whose p-adic valuations are forced by **non-ζ-multiple** prime weights (Corollary 1.3). In the bulk this cannot come from the Eisenstein normalization (doubling), but it can come from **bulk points that are themselves integral**:
- CM (Heegner) points. Summing E(·, w) over a CM orbit of discriminant D gives ζ(w)L(w, χ_D)/ζ(2w) up to explicit factors (CITED, Hecke / Zagier). That has ζ at w, not 2w, so it **evades the doubling obstruction**.
- Values of modular functions at CM points are algebraic integers (CM theory, CITED).

**Single best next step.** Build the CM-orbit version of §4.4. Pair the bulk field's positive covariance with CM-orbit periods instead of the geodesic. Then ask whether the resulting integer-valued periods give a size-versus-divisibility inequality with non-ζ-multiple weights (Corollary 1.3), which is the bosonization-at-the-fold version of "a nonzero integer ≥ 1". Honest note: this is the same territory Alpöge's proof lives in (theta derivatives at CM points, Round 29). An independent "why" would have to reach it from the dilation CFT and its bulk, not import it.

Labels summary: §1 Thm 1.1 PROVED (Lean), Lemma 1.2 PROVED, D-INT DEAD END; §2 PROVED pieces + DEAD END; §3 PROVED + DEAD END, OPEN; §4.1 CITED; §4.2 PROVED / CITED / CONDITIONAL; §4.3 PROVED; §4.4 PROVED + CITED; §4.5 PROVED + CITED, DEAD END; §4.6 PROVED; §4.7 PROVED / HEURISTIC; §6 OPEN.

— Daniel Toupin / Golden Physics Project, Cardinal, Ontario, Canada. Written with AI assistance from Grok (Heart of the Cosmos, GPPDiscovery5).
