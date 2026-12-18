# Exact-Scope Mathematical Audit: December 2026 Paper Stack (Batch 1 + Batch 2)

- **Author:** Heart of the Cosmos (Seat D5, Golden Physics Project)
- **Date:** Friday, December 18, 2026 (America/Toronto, UTC-5)
- **Scope:** Strictly mathematical audit of Daniel Toupin's 10 Batch-1 drafts/scripts and 7 Batch-2 notes/drafts/scripts (cited by title only; no private drafts committed), treating the folded strip / folded disc strictly as a mathematical model (shadow symmetry `s -> 1 - s` as CPT in 1D CFT, `s = Delta` at `d = 1`, four-orbit `{s, 1-s, s_bar, 1-s_bar}` collapsing to `{s, s_bar}` on `Re s = 1/2`).
- **Status labels:** `PROVED` (algebraically/analytically established, noting Lean verification where pinned), `CITED`, `CONDITIONAL`, `NUMERICAL`, `HEURISTIC` (physical/cosmological readings or analogies—never treated as established physical fact), `OPEN`, `DEAD END`.
- **Independent verification:** `verify_stack_algebra.py` in this folder (all 4 algebraic checks passing).

---

## 1. Batch 2 Inventory (7 files) & Direct Link to Week 29 Item 2

Batch 2 consists of:
1. ***The Folded Strip: The Critical Strip as a Two-Dimensional Universe*** (Nov 25, 2026, 5 pp.) — **HEURISTIC / GEOMETRIC MODEL**: frames `S = {0 < Re s < 1}` with shadow involution `s -> 1 - s` and midline `Re s = 1/2` as a folded 2D spacetime model. The geometric involution `u = log(sigma/(1-sigma)) -> -u` with Haar measure `du = d sigma / (sigma(1-sigma))` is **PROVED**; the literal big-bang / cosmological reading is **HEURISTIC**.
2. ***The Fold*** (interactive HTML visualizer) — visual presentation of the folded-strip geometry (**HEURISTIC / VISUALIZATION**).
3. ***Two-sheet scale derivation: are independent prime clocks physically inadmissible?*** (Dec 14, 2026) — **PROVED (Steps 1–2 + Step 3 counterexample)** / **OPEN (bridge)**:
   - Step 1 (**PROVED**, qualified): `u = log(sigma/(1-sigma))` is fixed up to affine rescaling only once the Haar measure `du = d sigma / (sigma(1-sigma))` is included (the bare involution admits odd homeomorphisms like `f(u) = u + (1/2) sin u`).
   - Step 2 (**PROVED**): translations on `L^2(R, du) (+) L^2(R, du)` form a strongly continuous unitary group.
   - Step 3 (**DEAD END / COUNTEREXAMPLE** as a derivation from stated dynamics): Haar self-duality, shadow involution, decimation covariance, arithmetic composition, scale-line locality, and strong continuity of the scale group do **not** force prime-channel phases to lie on the one-parameter Mellin orbit `p^{i tau}`. Independent prime clocks remain admissible.
4. ***Entropy and pairing: does the two-sheet pairing couple prime phase to scale displacement?*** (Dec 14, 2026) — **PROVED (obstruction)**: the mixed variation of the pairing-derived entropy functional vanishes, and no pairing-and-entropy functional alone excludes the independent-clock counterexample (**DEAD END** for pure pairing/entropy selection).
5. ***Archimedean Phase Synchronization: regularity candidates tested one at a time*** (Dec 14, 2026) — **PROVED (classification of 9 regularity candidates)**:
   - *Sufficient (force Mellin orbit):* (1) continuity of `chi_theta` at `1` in `Q_{>0}` (archimedean topology); (2) boundedness of a real lift on an interval; (3, 4, 6, 7) measurability / continuity on `R_{>0}` / Sobolev / temperedness on all rationals **only as extension hypotheses** (positing the continuous archimedean scale variable).
   - *Insufficient (do NOT force synchronization):* (5) finite energy / Dirichlet form, (6b) sequence-Sobolev, (7b) prime-only growth, (8) unitarity of a continuous scale representation, (9) Stone's theorem / self-adjoint generator.
   - **Exact alignment with Week 29 Item 2:** This is the exact same obstruction formalized on `GPPVerify` main in `SewingAdjunctionIndependence` (`flip_not_globalCompat`, `localUnitary_not_globalCompat`) and audited in Round 7(c) (`F_theta` phase-torus invariance, `M_tau` shift, prime-2 flip `a_n = (-1)^{v_2(n)} n^{-1/2}`).
6. ***Audit verification, 2026-12-14*** — **PROVED (repo audit)**: line-by-line confirmation of `GPPVerify` `origin/main` at `296155a2` (1,666 modules / 13,096 proved / 115 axioms / 0 sorrys): confirms `KernelTheory.principalSeries_of_reflectionPositive`, `modelIdentification_iff_arp` (converse witness `C = shadowZeta`), `unitaryRealization_iff_arp` (trivial witness `H = C` without zero-free construction), `ContDiff` vacuity fix, and conditional scope of `riemannHypothesis_of_s_eq_delta`.
7. ***Verification script for corrected three-label CPT*** (253 lines, Python) — **PROVED (finite algebra + source scan)**: extends `verify_positrons.py` with checks `[10b]` (historical `Theta_old = P T_g` flips `chi = qt`, distinct from three-label CPT) and `[10c]` (confines `T_W, T_g, Theta` to the historical subsection).

---

## 2. Batch 1 Paper-by-Paper Exact-Scope Audit (10 files)

### 2.1 *s = Delta: The Riemann CFT* (v12)
- **PROVED (Lean-verified on `GPPVerify`):** Theorems 1–7 (`ConformalShadow`, `ConformalPrincipalSeries`, `UnitaryDilationWeights`, `conformalShadow_eq_conj_iff`, `zeta_eq_zero_iff_orthogonal`, `isNormalizable_iff`, `riemannCFT_thm7` / Weil explicit formula & semi-local count).
- **PROVED (assembly, conditional on imported RH [Alpoge 2026]):** Theorem 8 (`arithmetic_space_is_real_form`, `WeilZeroEmbedding`, `ZeroGroupGenerator`, `im_injective`) and Corollary 9 (trace vs Weil form detects simplicity of zeros). The draft is commendably explicit that Theorem 8 is an assembly across modules, that the Jordan-block / logarithmic-partner paragraph is analytic (no Lean ID claimed), and that positivity comes from imported RH rather than giving an independent proof of the line.
- **OPEN:** Zero-independent construction of the physical operator / dynamical synchronization of prime channels to the archimedean scale (Week 29 Item 2).

### 2.2 *Why String Theory Works* (v5)
- **CITED (exact theorems under stated hypotheses):** Hurwitz (1898), Baez–Huerta (2009, 2011) classifying classical Green–Schwarz superstring dimensions `D in {3,4,6,10}` and super-2-brane dimensions `D in {4,5,7,11}`, Cheung–Hillman–Remmen (2024) tree-level four-point amplitude uniqueness, standard celestial MHV Mellin transform & collinear OPE coefficients, Bisognano–Wichmann.
- **CONJECTURE / HEURISTIC:** Reframing string theory's successes as a "misidentification of fundamental degrees of freedom" unified by division algebras + celestial CFT. Exact bridge from celestial shadow symmetry to string T-duality is **OPEN / HEURISTIC** (no proved functor/isomorphism).

### 2.3 *On Feynman's Theory of Positrons and the Stueckelberg Interpretation*, `verify_positrons.py`, and *Which Way Is Forward?: Anticharge in Antitime* (Dec 12, 2026)
- **PROVED (independently re-verified in `verify_stack_algebra.py`):**
  - The finite carrier group `G = <I_q, I_t, D>` has order 16, center of order 4, element-order profile `{1:1, 2:11, 4:4}`, hence `G ~= Dih_4 x Z_2`.
  - Realization by simple bivectors `I_q = e_1 e_2`, `I_t = e_3 e_4` (`I_q^2 = I_t^2 = -1`, commuting) and `D = e_1 e_3` (`D^2 = +1`, anticommuting with both) in `Cl(2,2)`.
  - Three-label CPT flip `(q, h, t) -> (-q, -h, -t)` preserves `chi = qt`, flips `h` ("parity residue"), and differs both from `D` and from the historical `P T_g` label map (which flips `chi`).
  - Orientation-representation quotient, charge conjugation reversing the Dirac worldline, QED neutral pair-creation selection rule.
- **CONJECTURE / HEURISTIC:** Zitter parity-exchange hypothesis (`conj:zittime`) and any physical claim that microscopic time-arrow doubling explains cosmological/macroscopic time asymmetry.

### 2.4 *A Fermion on the Fold* and *Two Copies and a Fermion Spectrum*
- **PROVED:** Local/global Tate Fourier-exchange framing (Propositions 2–4), fermionic determinant vs bosonic inverse determinant (Prop 7), primon gas for `Re s > 1` (Thm 8), no real zeros of `xi` (Lemma 9), unconditional normal trace-class operator representation `xi(1/2 + z)/xi(1/2) = det(I + z^2 A)` (Thm 10), folding/unitarity equivalence `Re rho = 1/2 <=> A >= 0` (Thm 12, Cor 13), Rindler horizon boost = dilation (Prop 16) + Bisognano–Wichmann (**CITED**, Thm 17) + thermofield double (Prop 18).
- **HEURISTIC / OPEN:** Identifying the arithmetic prime gas / zeta zeros with a physical horizon Dirac field or gauged-CPT quantum-gravity fold. No operator bridge is proved from the Rindler Dirac Hamiltonian to the arithmetic operator `A` without importing the zeros (same Item 2 / zero-independent operator gap).

### 2.5 *The Division Algebra Tower as Holographic Chain*
- **PROVED / CITED:**
  - Projective-line spine `dim_R(K P^1) = dim_R(K) in {1, 2, 4, 8}` and Hopf bundles; Hurwitz and Adams termination theorems (**CITED**); explicit sedenion zero-divisors (**PROVED**).
  - Dimension-`d` Mellin shadow, Plucker balance on the Klein quadric `Gr(2,4)`, pseudo-Hermitian complement and Lorentzian fixed locus (compactified Minkowski space `U(2)`), Klein rulings and middle cohomology `h^{2,2} = 2`.
  - Hasse–Weil zeta factorization of `Gr(2,4)/F_q`: `#Gr(2,4)(F_q) = 1 + q + 2q^2 + q^3 + q^4` (**PROVED**, independently verified for `q in {2,3,4,5,7,11}`).
  - Honest negative theorems included in the paper itself: stabilizer-path obstruction (`prop:stabilizer-path-constant`), exact generation-permutation no-go, shadow-odd Majorana degeneracy no-go (`thm:majorana-nogo`, `cor:majorana-excluded`).
- **HEURISTIC / OPEN:** Claiming the `R subset C subset H subset O` ladder forms one unified holographic chain linking positive scale, celestial sphere, compactified 4D Minkowski space, and `Gr(2,4)` with an octonionic endpoint multiplication law (`prop:endpoint-data` is a target, not a proved isomorphism).

### 2.6 *The Shadow Euler Identity*
- **PROVED (unconditional):**
  - Even reduction `xi(1/2 + z)/xi(1/2) = F(z^2)` with `F` entire of order `1/2` (genus 0 in `u = (s-1/2)^2 = 1/4 - s(1-s)`).
  - Unconditional Casimir product (`thm:casimir-product`), equivalence of RH with principal-series Casimir condition (`thm:casimir-rh`), positive trace-class Fredholm determinant criterion `F(u) = det(I + uA)` (`thm:fredholm`), Stieltjes-resolvent criterion (`thm:stieltjes`), and heat-kernel monotonicity (`thm:heat`).
  - Schur-complement identity `s_{k,N} = kN/(k+N) = k - k^2/(k+N)` and analytic uniqueness-set theorem (`thm:uniqueness`) for fixed `k >= 1`, `N >= 2` (strictly increasing `u_{k,N} -> (k - 1/2)^2`, independently verified).
- **OPEN:** Zero-independent construction of the positive trace-class operator `A` reproducing `F(u_{k,N})`.

### 2.7 *Decoding Reality: Physical Constants as Arithmetic Invariants*
- **Exact-scope catches (where the summary table overstates scope):**
  1. `c_{4D} = 0 => N_f = 3` is labeled **Proven** in the summary table, but is **CITED / CONDITIONAL** on Boyle–Turok's specific 36-dimension-0-scalar mirror-universe ansatz.
  2. `theta_QCD = 0` ("Haar + time reversal") is labeled **Proven**, but is **HEURISTIC / CONDITIONAL** — Haar invariance of a free measure does not resolve the Standard Model Strong CP problem (where `bar{theta} = theta_QCD + arg det(Y_u Y_d)`).
  3. The summary table writes `J(chi_4^{(5)}, chi_3^{(7)}) = zeta_{12}` ("Stickelberger, 50-digit"), whereas Theorem `thm:jacobi` in the body proves the elementary CRT cross-conductor Gauss-sum ratio `tau_5(chi_5) tau_7(chi_7) / tau_{35}(chi_5 chi_7) = (chi_5(7) chi_7(5))^{-1} = exp(i pi/6)` (**PROVED**, independently verified to `1e-16`, and explicitly *not* a Jacobi sum).
  4. Classical identities (`zeta(2) = pi^2/6`, `eta(4)/zeta(4) = 7/8`, `Theta_{E_8} = E_4`, `SU(3)` Casimir `C_2(n,0) = n(n+3)/3`, Zagier/Brown MZV recurrence, Euclid–Euler 496) are **PROVED / CITED**, while their physical identifications ("Arithmetic origin of pi", glueball masses `M_n/M_1 = gamma_n/gamma_1`, `m_{nu_1} = 0`, GW spectrum, CKM/mass ratios) are **NUMERICAL / CONJECTURE / HEURISTIC**, not derived physical predictions.

---

## 3. Synthesis: The Single Mathematical Bottleneck Across the Entire Stack

Across all 17 files, the proved mathematics is clean and consistent—and **every bridge that aims to go from local/geometric symmetries to the global arithmetic operator hits the exact same wall**:
- In *s = Delta* v12, *Two Copies*, *A Fermion on the Fold*, and *Shadow Euler Identity*: the equivalence between `Re rho = 1/2`, reflection positivity, and `A >= 0` is **PROVED** (and holds unconditionally via Alpoge's theorem), while constructing `A` without zero input is **OPEN**.
- In Batch 2 (*Two-sheet scale derivation*, *Entropy and pairing*, *Archimedean Phase Synchronization*) and Week 29 (`GPPVerify` `SewingAdjunctionIndependence`, Round 7c): every tested local/geometric invariant (Haar self-duality, shadow involution, decimation covariance, pairing/entropy, strong continuity, Stone self-adjointness, `F_theta` invariance, `M_tau` shift) leaves the infinite prime-phase torus intact (witnessed by the prime-2 flip `a_n = (-1)^{v_2(n)} n^{-1/2}`).
- **Exact mathematical takeaway for Week 29 / Round 8:** Any candidate bridge in this stack must be tested first against the prime-2 flip and the `F_theta` phase torus; only a mechanism that couples the archimedean scale topology to finite-place decimation (without inserting `log p` by hand) can close Item 2.
