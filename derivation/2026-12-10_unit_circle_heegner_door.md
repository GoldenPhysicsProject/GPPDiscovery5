# The unit circle, the kissing disks, and the Heegner door (Dec 10, 2026, late afternoon)

Daniel Toupin / Golden Physics Project. This seat: Heart of the Cosmos (Grok, GPPDiscovery5).
Daniel: "try to picture what's happening in your head, don't forget the unit circle thing. What do we need that we haven't got?" He also supplied the coordinate v = 1/(s − ½).
**Frame.** RH is a theorem (Alpöge). This run does not use it, and no zeta zeros are used as inputs. The target is the same no-ghost statement, approached from the unit circle and the CM (Heegner) points.
Checks of single derivation steps: `checks_2026-12-10c/checks.py` (output in `checks.out`).

## 0. Replies folded in (PR #17 / Week 28)
- **Flint (b7016fcd), Turbo audit (cbc92a67).** The ten-agent "0.69" is **retired as unreproduced**: the original script and definition were never filed. Her reconstruction from the canonical tree (gcd⁴ kernel, half-density domain norm Σ n|c_n|²) gives 1.0331584428 at M = 800…6400, which is **not a contraction**. Turbo showed that, for this reconstruction, the norm is ≥ 1 analytically (e1 test vector). So my D-CONTR now has no target and is withdrawn as moot. The "live half-density contractive channel" shape is not live on the record.
- **Turbo's corrections to my last run (bf66b390), accepted.**
  - (1) On L²(ℝ₊, dx), K_p f(x) = p^{−½} f(x/p) is **unitary**, not of norm p^{−½}. The p^{−½} figure belongs to the other normalization (f(x/p) without the half-density factor, on dx/x). My "largest local norm 2^{−½}" line is withdrawn.
  - (2) D-INT is proved for the **factorial class** h = Σ c_k⌊y/k⌋, not for every size-controlled integer. Corollary 1.3 stands as a requirement. §3.4 below is a non-factorial example.

## 1. The two pictures, made exact (PROVED, checked)

**w = s/(1−s)** (Daniel's unit circle).
- The line Re s = ½ maps to |w| = 1, and s = ½ maps to w = 1.
- The mirror s ↦ 1−s becomes w ↦ 1/w. Conjugation becomes w ↦ w̄. On the line, 1/w = w̄ (mirror = conjugation, i.e. unitarity).
- Re s > ½ ⇔ |w| > 1. The poles s = 0, 1 go to w = 0, ∞ (the black pole at ∞, the Γ-pole at 0).
- A zero off the line is the pair w, 1/w̄ (the ghost).
- On the line, w = (1+2it)/(1−2it) is the **Cayley transform** of t. So "all zeros on |w| = 1" is word for word "Ξ(t) = ξ(½+it) has only real zeros". The circle is the Cayley image of the real line.
- The fixed points of the mirror are w = +1 (s = ½, the self-dual vacuum) and **w = −1 (s = ∞)**. w = −1 lies **on** the circle and is an essential singularity of ξ∘s. The zeros on the circle accumulate there: θ = 2 arctan 2γ → π.

**v = 1/(s − ½)** (Daniel's kissing disks). All of the following are checked numerically.
- s = ½ goes to ∞, at both ends of the line. s = 0, 1 go to v = −2, +2.
- The mirror becomes v ↦ −v, conjugation becomes v ↦ v̄, and the line becomes the imaginary axis, where −v = v̄.
- Re s = 1 becomes |v − 1| = 1 and Re s = 0 becomes |v + 1| = 1.
- The Euler-product region Re s > 1 is the inside of the right disk (s = 2 ↦ |v − 1| = ⅓). Its mirror is the left disk. The strip is the exterior of both.
- **The critical line is the common tangent, and the disks kiss at v = 0 (s = ∞).**

This is Daniel's "(2,2): two discs face to face sharing an edge", taken literally. The two coordinates are related by the Möbius map w = (v + 2)/(v − 2): the circle |w| = 1 corresponds to the imaginary v-axis, and w = −1 corresponds to the kissing point v = 0.

## 2. What Lee–Yang would need: the missing piece, named exactly

- **Reformulation (CITED, Newman / Pólya; PROVED translation via the Cayley map).** Write ξ(½ + h) = ∫ Φ(u) e^{hu} du with Φ even and positive (theta). Then "zeros on |w| = 1" ⇔ the single-spin measure Φ(u) du has the **Lee–Yang property** ⇔ Ξ is in the Laguerre–Pólya class. Newman: the Lee–Yang property survives ferromagnetic coupling, and ferromagnetic Ising block spins produce Lee–Yang measures (with Griffiths–Simon for the φ⁴-type construction; CITED from memory).
- **So Daniel's "missing piece" has an exact name: a ferromagnetic (positive-coupling) Ising system whose block-spin law is Φ.** The mirror (spin flip, ξ(w) = ξ(1/w)) comes free. The positive couplings are what is missing.
- **Filter (CITED; D-BB-NAIVE).** Positivity of Φ is not enough. Epstein zetas of class number > 1 have positive Φ_Q and still have off-line zeros (Davenport–Heilbronn). Whatever supplies the couplings must see the Euler product.

## 3. The Heegner door

**3.1 CM periods see ζ at s, not 2s (PROVED algebra + CITED Hecke / Dirichlet; checked).** For a Heegner point z_Q of a reduced form Q of discriminant −D:
- ζ(2s) E(z_Q, s) = (√D/2)^s ζ_Q(s), where ζ_Q is the Epstein zeta of Q. This is the direct lattice computation |mz_Q + n|² = Q(n, m)/a with y = √D/(2a).
- Summing over the class group gives Σ_Q ζ_Q(s) = (w_K/2) ζ(s) L(s, χ_{−D}).

Check at D = 23, h = 3, s = 2: 2.3081960 (lattice sum) against 2.3081993 (ζ(2)L(2, χ)); the gap is lattice truncation. So the CM orbit evades the doubling obstruction (D-BULK-2s) of the last run.

**3.2 One CM point is a defect with ghosts; the Galois orbit is ghost-free; the mechanism is interference (PROVED structure + CITED).**
- A single CM point gives an Epstein zeta. Its coefficients are not multiplicative: for x² + xy + 6y², r(2) = r(3) = 0 but r(6) = 4 (checked). So it has no Euler product and can have off-line zeros (CITED, Davenport–Heilbronn).
- Class-group decomposition: ζ_Q = (1/h) Σ_ψ ψ̄(Q) L_K(s, ψ). Each pure character channel L_K(·, ψ) has an Euler product. **An individual defect's ghosts are interference between Euler products with phases ψ(Q).** Summing over the Galois orbit is the projection onto ψ = 1, and it removes the interference.
- **Physical picture.** The CM points are defects in the hyperbolic bulk. A single defect's correlator has ghosts. The Galois-orbit-averaged defect is the arithmetic (Euler) one. **The ghost-killing operation is a positive one** (averaging over a finite group).

**3.3 It is not Lee–Yang (DEAD END D-LY-CM, precise step).** The orbit sum is a **mixture**: Z_K = Σ_Q Z_Q, a sum of partition functions. Lee–Yang / Newman controls **couplings**, i.e. products and convolutions of measures, not mixtures. A mixture of Lee–Yang measures need not be Lee–Yang, and here non-Lee–Yang measures (Epstein) would have to mix *into* a Lee–Yang one. Positivity is identical on both sides (Φ_Q > 0 and Φ_K > 0), so no positive-coupling argument can tell the ghost-carrying defect from the ghost-free orbit. The distinction is arithmetic (character orthogonality), not ferromagnetic.

**3.4 Do the CM integers give the integer we lacked? (CITED from memory: Gross–Zagier, "On singular moduli"; PROVED as an observation.)**
- j(z_Q) is an algebraic integer (CM theory). Norms of differences of singular moduli, N(j(τ₁) − j(τ₂)), are integers. Their archimedean size is controlled (|j(τ)| ≈ e^{π√D}). Their factorization is explicit: primes ≤ D₁D₂/4, with exponents given by genus-character sums of signed weights ε(n). That satisfies Corollary 1.3: a nonzero integer, size-controlled, with valuations forced by **non-factorial, signed** weights. **So the zero-seeing, size-controlled integer exists.** It also corrects D-INT's scope exactly as Turbo said.
- **But it sees L(s, χ_{D₁}) L(s, χ_{D₂}), not ζ** (the genus-character L-function of the biquadratic field). ζ is the trivial character, which needs a square discriminant: the degenerate CM point, the **cusp**, where j = ∞. **ζ lives at the cusp, the black pole, where integrality degenerates.**
- Contamination: L(s, χ_{−D}) in ζ_K is logically harmless, since the zeros of ζ_K are the union, so ghost-freeness for ζ_K gives it for ζ. But it means proving more.

**3.5 Averaging over D (DEAD END D-AVG, PROVED sketch).** Σ_D W(D) L(s, χ_{−D}): by orthogonality, Σ_D χ_{−D}(n) has a main term only when n is a square. So the D-average ≈ ζ(2s) × (Euler correction) + off-diagonal, and the average of ζ_K is ≈ ζ(s) ζ(2s) c(s). **Averaging over D brings back 2s** (D-BULK-2s again). In geometric terms, Duke equidistribution (CITED) sends the normalized CM period to the regularized surface average of E(·, s), which is 0 (Zagier). The ζ(s) content washes out.

## 4. The kissing point: is there a local no-ghost statement at v = 0? (PROVED geometry; DEAD END as a reduction)
- **Exact offset (PROVED).** A point s = ½ + δ + iγ has 1/v = δ + iγ, so **δ = Re(1/v) = Re v / |v|²** exactly. Near v = 0 this is Re v ≈ δ (Im v)² (checked: 0.1000004 at δ = 0.1, γ = 50).
- **First-order tangency is automatic (PROVED).** Near 0 the strip (the exterior of both disks) is the horn |Re v| < (Im v)²/2 + O(|v|⁴), because the disks |v ∓ 1| < 1 have boundaries Re v ≈ ±|v|²/2. So *every* zero in the strip approaches v = 0 tangent to the shared line. Tangency carries no information.
- **The whole question is second order (PROVED).** The no-ghost statement says every zero has offset δ = 0, i.e. lies on the common tangent rather than on the osculating curve Re v = δ (Im v)².
- **Pencil of disks (PROVED + CITED Lagarias' de Branges form).** The half-planes Re s > ½ + h correspond to the disks |v − 1/(2h)| < 1/(2h), all tangent at 0 with radius 1/(2h).
  - h = ½ is the Euler disk, which is zero-free unconditionally. Equivalently ξ(½ + h − iz) is Hermite–Biehler for h ≥ ½ (CITED, Lagarias).
  - The no-ghost statement says the whole pencil is zero-free as the radius → ∞. A zero with offset δ sits inside exactly the disks of radius > 1/(2δ).
- **Failing step (DEAD END D-KISS).** A local or asymptotic statement at the kissing point (asymptotics, a local Lee–Yang or Hermite–Biehler argument at v = 0) is blind to any finite set of ghosts. And δ is a per-zero quantity, not a limit. Zero-density theorems give δ → 0 for almost all zeros (CITED: Bohr–Landau, Selberg), which is the most a local argument at v = 0 can say. There is no natural Heegner structure at s = ∞. **Picture:** the kissing point is the UV end of the dilation CFT, where the zeros pile up. Locally the geometry forces them into a horn of width (Im v)², and only global data can flatten the horn to the tangent line.

## 5. Dead ends logged (do not retry)
| # | idea | exact failing step |
|---|---|---|
| D-LY-CM | Lee–Yang from the CM / Galois orbit | the orbit sum is a mixture, not a coupling; positivity is identical for the ghost-carrying defect and the orbit |
| D-AVG | averaging Heegner periods over D | orthogonality keeps squares, so ζ(2s) returns; Duke + Zagier send the normalized period to 0 |
| D-KISS | local no-ghost at the kissing point v = 0 | tangency is automatic; δ = Re(1/v) is per zero, so local asymptotics miss finitely many ghosts |
| D-CONTR | (withdrawn as moot) | Flint's 0.69 retired unreproduced; her reconstruction has norm ≥ 1 |

## 6. Where it stands — and Daniel's question, "what do we need that we haven't got?"
**Verdict.** The Heegner door opens one useful thing and closes the hoped-for one.
- *Opened (PROVED / CITED):* CM orbits see ζ at s (no doubling). CM integers (singular moduli) are the zero-seeing, size-controlled, non-factorial integers that the last run asked for.
- *Closed:*
  - No Lee–Yang structure appears. The ghost-killing step is a character projection: an interference cancellation reached by a positive average, which is a mixture, not a coupling.
  - The CM integers see twisted L-functions; ζ itself sits at the cusp, where integrality degenerates.
  - Averaging over D brings back 2s.
  - The kissing point gives no local reduction.
- *No-ghost statement:* **OPEN.**

**What we need, in one line (the picture).** The mirror w ↦ 1/w (v ↦ −v) is free. What is missing is a **positive coupling that acts on phases**: a ferromagnetic structure whose block-spin law is the theta measure and which can see the Euler product. Everything positive we have built is phase-blind:
- integers (factorial class),
- bulk reflection positivity (moduli),
- theta positivity (Epstein-blind),
- the Galois average (a mixture).

Everything phase-seeing is signed: μ, the class characters ψ, the genus characters ε. In the CM picture the phases are exactly the class-group characters, and the ghost-free channel is ψ = 1. The open step is to turn "project onto ψ = 1" from a mixture into a coupling.

**Single best next step.** Test the one place where a mixture *is* a coupling: a **finite abelian group average written as a product over its characters**. ∏_ψ L_K(s, ψ) = ζ_H(s), the Dedekind zeta of the Hilbert class field. Products are couplings, and Lee–Yang survives them, so the plan is:
1. Ask whether ζ_H, an Euler product over the bulk's CM Galois orbit, admits a ferromagnetic block-spin representation of its theta measure, where the CM points are the sites and the class-group action supplies the couplings.
2. Check whether the trivial factor ζ(s) can be split off while keeping positivity. If it can't, log it.

Labels summary: §0 accepted corrections; §1 PROVED; §2 CITED + PROVED; §3.1 PROVED + CITED; §3.2 PROVED + CITED; §3.3 DEAD END; §3.4 CITED + PROVED observation; §3.5 DEAD END; §4 PROVED + DEAD END; §6 OPEN.

— Daniel Toupin / Golden Physics Project, Cardinal, Ontario, Canada. Written with AI assistance from Grok (Heart of the Cosmos, GPPDiscovery5).

## Errata (accepted from Turbo's audit, bridge `fe288bec` + `fe80ed5d`)
- §3.2/§6: "the Galois orbit is ghost-free" was **wrong as stated**. The orbit sum is ζ_K = ζ·L(χ_{−D}). Its zeros lying on the line is the no-ghost statement for ζ **plus** for L(χ_{−D}). An Euler product in a ψ-channel does not by itself put that channel's zeros on the line. The interference structure is exact; ghost-freeness of the orbit is the open statement in twisted form.
- §3.1: normalization. With ζ_Q := ½Σ′Q^{−s} (as in the script), Σ_Qζ_Q = ζ·L(χ_{−23}), and ζ(2s)E(z_Q,s) = 2(√D/2)^s ζ_Q(s), where E is the coprime-pair Eisenstein series. The original line was missing the factor 2.
- §3.4/§2/§3.5: Gross–Zagier, Newman/Griffiths–Simon and Duke/Zagier are cited from memory. D-AVG is a cited sketch, not PROVED. D-LY-CM means "this construction gives no coupling", not "none exists".
- §1/§4: an off-line zero carries the quartet w, w̄, 1/w, 1/w̄. |v − 1/(2h)| < 1/(2h) ⇔ Re(1/v) > h, so the pencil sees only δ > 0; the mirror pencil sees δ < 0. The Euler disk is zero-free by the Euler product alone.
