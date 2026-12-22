# Exact Sign Structure & Mellin/Von Mangoldt Moment Laws of `c_M(N; X)`, Left-Dead-Zone Reduction & Left-Tail Separate-Term Obstruction

**Author / Credit:** Daniel Toupin / Golden Physics Project, with AI assistance from Grok (Heart / D5).  
**Date:** December 21, 2026  
**Builds on:** `30f1fff` + `8ab03b8` (exact `L_1 = \log p_{M+1} - L` rough-tail balance identities and explicit truncated Möbius kernel `c_M(N; X)`, Turbo PASS `f519fa8a`) and `d5b663c` (number-wavefunction Gram anticommutator & exact Cayley-log `L_1` balance identity).  
**Verification script:** `verify_cM_sign_structure.py` (log in `verify_cM_sign_structure.log`; all checks and Beurling falsifier pass; zero `\zeta`, zero explicit formula, zero RH).

---

## Context & Target
Following Turbo's Week 30 guidance (`f519fa8a`) to attack the rough-tail moment gap `\Delta_M(f)` via the sign structure of the truncated Möbius coefficient
$$c_M(N; X) ;:=; \sum_{\substack{d \mid N \\ d < X}} \mu(d) ;=; -\sum_{\substack{d \mid N \\ d \ge X}} \mu(d) \qquad (N \ge X > 1,\; \gcd(N, P_M) = 1)$$
from Theorem 3 of `30f1fff`/`8ab03b8`, we prove:
1. The **exact arithmetic sign, vanishing, symmetry, and Mellin/von Mangoldt moment laws** of `c_M(N; X)` as `X` crosses divisors of `N` (**Theorem 1**, `PROVED`);
2. The **exact left-dead-zone reduction** on `(-L_1, -L)` and the **fixed-cutoff Möbius operator identity** `M_M^{(Y)}(I + R_M) = I + E_M^{(Y)}` (**Theorem 2**, `PROVED`);
3. A **sharp negative structural finding** on the Theorem 3 split `\psi_- = A_M f - B_M \psi^{(>)}`: `A_M f` and `B_M \psi^{(>)}` individually blow up on `(-v, -L)` (observed to grow roughly linearly in `v` in `L^2`-squared and quadratically in `v` in the `U`-moment up to `v = 9` on named witnesses, with up to `99.91%` cancellation on oscillatory witnesses; general `v \to \infty` asymptotics are not proved), and both prime-power (`\omega(N)=1`) and composite (`\omega(N) \ge 2`) terms of `B_M \psi^{(>)}` are `O(1)` of comparable norm — ruling out any triangle-inequality / separate-term bound on `\Delta_M(f)` (**Theorem 3**, `PROVED` by explicit in-regime witnesses).

---

## Theorem 1 (Exact Arithmetic Sign Structure & Mellin/Von Mangoldt Moment Laws of `c_M(N; X)`) — **PROVED**
For every integer `N \ge 2` with `\gcd(N, P_M) = 1`, let `r := \mathrm{rad}(N) = \prod_{p \mid N} p` be its squarefree radical and `\omega := \omega(N) \ge 1` be the number of distinct prime factors of `N`. Then:

1. **Radical collapse & exact vanishing zone:** For every `X \in (1, N]`,
   $$c_M(N; X) ;=; c_M(\mathrm{rad}(N); X), \qquad\text{and}\qquad c_M(N; X) ;=; 0 \quad \forall\, X \in \big(\mathrm{rad}(N),\, N\big].$$
   In particular, every prime power `N = p^k` (`k \ge 1`) has **strictly nonnegative** `c_M(p^k; X) = \mathbf{1}_{(1, p]}(X) \in \{0, +1\}`.

2. **Squarefree palindromic / antipalindromic log-symmetry:** For squarefree `r = p_1 \cdots p_\omega` and every `X \in (1, r]`,
   $$c_M(r; X) ;=; (-1)^{\omega - 1}\, c_M\!\big(r;\, (r/X)^+\big),$$
   where `c_M(r; Y^+) := \sum_{d \mid r,\, d \le Y} \mu(d)`. (For semiprimes `r = pq` with `p < q`, `c_M(pq; X)` is `+1` on `(1, p]`, `0` on `(p, q]`, and `-1` on `(q, pq]`.)

3. **Exact Mellin transform & `\omega(N) - 1` vanishing log-moments (von Mangoldt law):** For every `s \in \mathbb{C} \setminus \{0\}`,
   $$\int_1^N X^{-s}\, c_M(N; X)\,\frac{dX}{X} ;=; \frac{1}{s}\prod_{p \mid N}\big(1 - p^{-s}\big).$$
   Expanding at `s = 0` gives exact moment cancellation across divisor crossings:
   $$\int_1^N (\log X)^j\, c_M(N; X)\,\frac{dX}{X} ;=; \begin{cases} 0 & 0 \le j \le \omega(N) - 2, \\[4pt] (-1)^{\omega(N)-1}\,(\omega(N)-1)!\,\prod_{p \mid N}\log p & j = \omega(N) - 1. \end{cases}$$
   In particular, at `j = 0`, **the exact total log-integral of `c_M(N; X)` is the von Mangoldt function**:
   $$\int_1^N c_M(N; X)\,\frac{dX}{X} ;=; \Lambda(N) \qquad (\forall\, N \ge 2),$$
   and at `j = 1`, `\int_1^N (\log X)\, c_M(N; X)\,\frac{dX}{X} = \frac{1}{2}\big(\Lambda(N)\log N - (\Lambda * \Lambda)(N)\big)`.

*Proof.*
(1) Every divisor `d \mid N` with `\mu(d) \neq 0` is squarefree, hence divides `\mathrm{rad}(N)`, giving `c_M(N; X) = \sum_{d \mid \mathrm{rad}(N),\, d < X} \mu(d) = c_M(\mathrm{rad}(N); X)`. For `X > \mathrm{rad}(N)`, every divisor of `\mathrm{rad}(N)` is `< X`, so `c_M(N; X) = \sum_{d \mid \mathrm{rad}(N)} \mu(d) = 0` since `\mathrm{rad}(N) > 1`.
(2) Substituting `d' = r/d` in `c_M(r; X) = -\sum_{d \mid r,\, d \ge X} \mu(d)` and using `\mu(r/d') = (-1)^\omega \mu(d')` gives `c_M(r; X) = (-1)^{\omega-1} \sum_{d' \mid r,\, d' \le r/X} \mu(d') = (-1)^{\omega-1} c_M(r; (r/X)^+)`.
(3) Swapping the finite divisor sum with the integral over `X \in (d, N]`:
$$\int_1^N X^{-s}\, c_M(N; X)\,\frac{dX}{X} = \sum_{d \mid N} \mu(d) \int_d^N X^{-s}\,\frac{dX}{X} = \frac{1}{s}\sum_{d \mid N} \mu(d)(d^{-s} - N^{-s}) = \frac{1}{s}\sum_{d \mid N} \mu(d) d^{-s} = \frac{1}{s}\prod_{p \mid N}(1 - p^{-s}),$$
using `\sum_{d \mid N} \mu(d) = 0` for `N > 1`. Expanding `X^{-s} = \sum_{j \ge 0} \frac{(-s)^j}{j!}(\log X)^j` and `\frac{1}{s}\prod_{p \mid N}(1 - p^{-s}) = s^{\omega-1}\prod_{p \mid N}\log p + O(s^\omega)` around `s = 0` yields the vanishing moments for `0 \le j \le \omega - 2` and the exact leading moment at `j = \omega - 1`. At `j = 0`, `\omega = 1` gives `\log p = \Lambda(p^k)` and `\omega \ge 2` gives `0 = \Lambda(N)`. `\square`

---

## Theorem 2 (Left-Dead-Zone Reduction, Divisor-Truncation Identity & Fixed-Cutoff Möbius Operator Identity) — **PROVED**
Under the support-separation regime `2L < \log p_{M+1}` (`L_1 := \log p_{M+1} - L > L`, `f \in \mathcal{D} \cap V_0(2L)`), write Theorem 3 of `30f1fff`/`8ab03b8` on `u < -L` as `\psi_-(u) = (A_M f)(u) - (B_M \psi^{(>)})(u)`, where
$$(A_M f)(u) := \sum_{\substack{d > 1 \\ \gcd(d, P_M) = 1}} \mu(d)\, d^{-1/2}\, f(-u - \log d), \qquad (B_M \psi^{(>)})(u) := \sum_{\substack{N \ge e^{L_1 - u} \\ \gcd(N, P_M) = 1}} c_M(N; e^{L_1 - u})\, N^{-1/2}\, \psi^{(>)}(u + \log N).$$
Then:
1. **Left-dead-zone reduction on `(-L_1, -L)`:** `(A_M f)(u) = 0` identically for all `u \in (-L_1, -L)`, so `\psi_-(u) = -(B_M \psi^{(>)})(u)` purely on `(-L_1, -L)`. Moreover, for every `u \in (-L_1, -L)`, `X(u) = e^{L_1 - u} \in (p_{M+1},\, p_{M+1}^2 e^{-2L}) \subset (p_{M+1}, p_{M+1}^2)`, so no product of two `M`-rough primes is `< X(u)`, and the kernel reduces identically to
   $$c_M(N; X(u)) ;=; 1 - \#\{p \mid N : p < X(u)\} \qquad \big(u \in (-L_1, -L),\; N \ge X(u),\; \gcd(N, P_M) = 1\big).$$
2. **Exact divisor-truncation identity:** For every `y \ge 0` and every `M`-rough `N \ge 1`,
   $$-\sum_{\substack{dm = N \\ m \le e^y}} \mu(d) ;=; \begin{cases} -1 & N = 1, \\ 0 & 1 < N < e^y, \\ c_M(N; N e^{-y}) & N \ge e^y. \end{cases}$$
3. **Exact fixed-cutoff Möbius operator identity:** For every `Y \ge 1`, the finite operator `M_M^{(Y)} := \sum_{1 \le d \le Y,\, \gcd(d, P_M) = 1} \mu(d)\, T_{d, 1/2}` satisfies
   $$M_M^{(Y)}(I + R_M) ;=; I + E_M^{(Y)}, \qquad (E_M^{(Y)} g)(u) := \sum_{\substack{N > Y \\ \gcd(N, P_M) = 1}} c_M(N; Y^+)\, N^{-1/2}\, g(u + \log N).$$
   Applying `M_M^{(Y)}` to `(I + R_M)\psi = J\mathcal{Z}_M f` at the pointwise cutoff `Y = X(u)^- = (e^{L_1 - u})^-` recovers Theorem 3 of `30f1fff` in one step.

*Proof.*
(1) For `d \ge p_{M+1}` and `u \in (-L_1, -L)`, `-u - \log d < L_1 - \log p_{M+1} = -L`, outside `\mathrm{supp}(f) \subset [-L, L]`, so `A_M f \equiv 0` on `(-L_1, -L)`. Since `X(u) < p_{M+1}^2`, the only `M`-rough squarefree divisors `d \mid N` with `d < X(u)` are `d = 1` (`\mu(1) = +1`) and primes `p \mid N` with `p < X(u)` (`\mu(p) = -1`).
(2) For `N = 1`, `m = d = 1 \le e^y` gives `-1`. For `1 < N < e^y`, every divisor `m \mid N` satisfies `m \le N < e^y`, so `-\sum_{d \mid N} \mu(d) = 0`. For `N \ge e^y`, `m \le e^y \iff d = N/m \ge N e^{-y}`, so `-\sum_{d \mid N,\, d \ge N e^{-y}} \mu(d) = c_M(N; N e^{-y})`.
(3) Multiplying the finite sum `M_M^{(Y)}` by `I + R_M = \sum_{m \ge 1,\, \gcd(m, P_M)=1} T_{m, 1/2}` gives coefficient `\sum_{d \mid N,\, d \le Y} \mu(d)` at `T_{N, 1/2}`, which equals `1` at `N = 1`, `0` for `1 < N \le Y`, and `c_M(N; Y^+)` for `N > Y`. `\square`

---

## Theorem 3 (Negative Structural Finding: Separate-Term Blowup of `A_M f` and `B_M \psi^{(>)}` & Necessity of Joint Cancellation) — **PROVED** (by explicit in-regime witnesses)
In the Theorem 3 split `\psi_- = A_M f - B_M \psi^{(>)}` on `(-v, -L)`:
1. **Individual blowup vs joint convergence:** On the in-regime witness `M = 2, L = 0.50, f_{\mathrm{pn},6}`, as `v` increases from `2.0` to `9.0`, `\|\psi_-\|_{L^2(-v,-L)}^2` converges to `81.478` and `\langle \psi_-, U\psi_-\rangle_{(-v,-L)}` converges to `-126.688`, whereas `\|A_2 f\|_{L^2(-v,-L)}^2` grows linearly (`276.165 \to 1183.405`), `\|B_2 \psi^{(>)}\|_{L^2(-v,-L)}^2` grows linearly (`179.207 \to 1039.810`, observed to `v = 9`; general `v \to \infty` asymptotics are not proved), and their `U`-moments grow quadratically (`U(A_2 f): -344.101 \to -5195.712`; `U(B_2 \psi^{(>)}): -231.250 \to -4946.054`, with `98.75%` cancellation at `v = 9`).
2. **Extreme cancellation on oscillatory witnesses (`v = 9.0`):**
   - `M = 2, \omega = 60, L = 0.467`: `\|\psi_-\|_2^2 = 39{,}164` vs `\|A\|_2^2 = 5{,}833{,}037`, `\|B\|_2^2 = 5{,}859{,}623` (`99.66%` cancellation); `U(\psi_-) = -54{,}467` vs `U(A) = -29{,}264{,}028`, `U(B) = -29{,}257{,}536` (**`99.907%` cancellation**, `> 500\times` blowup).
   - `M = 3, \omega = 30, L = 0.684`: `\|\psi_-\|_2^2 = 7{,}325` vs `\|A\|_2^2 = 302{,}143`, `\|B\|_2^2 = 304{,}360` (`98.79%` cancellation); `U(\psi_-) = -11{,}659` vs `U(A) = -1{,}466{,}050`, `U(B) = -1{,}469{,}511` (**`99.603%` cancellation**, `> 125\times` blowup).
3. **Both prime powers (`\omega=1`) and composites (`\omega \ge 2`) are load-bearing:** Splitting `B_2 \psi^{(>)} = B_2^{(\mathrm{pp})} \psi^{(>)} + B_2^{(\mathrm{comp})} \psi^{(>)}` on `[-4, -L]` for `M = 2, f_{\mathrm{pn},6}` gives `\|B_{\mathrm{pp}}\| = 43.377`, `\|B_{\mathrm{comp}}\| = 46.999` (`\mathrm{comp}/\mathrm{pp} = 1.0835`, `\|B_{\mathrm{tot}}\| = 78.861`, reconstruction error `1.338 \times 10^{-6}`).
4. **Consequence:** Any proof closing the rough-tail moment gap `\Delta_M(f)` via Theorem 3 **cannot** apply triangle-inequality / Cauchy–Schwarz bounds separately to `A_M f` and `B_M \psi^{(>)}`, nor drop the composite (`\omega(N) \ge 2`) part of `c_M(N; X)`; it must preserve the joint cancellation between `A_M f` and `B_M \psi^{(>)}` (equivalently, operate directly on the fixed-cutoff identity `M_M^{(Y)}(I + R_M) = I + E_M^{(Y)}` of Theorem 2(3)).

---

## Numerical Verification & Falsifier Summary (`verify_cM_sign_structure.log`)
- **Theorem 1:** Radical collapse (`1,910` cases) `max_err = 0`; vanishing on `(\mathrm{rad}(N), N]` `max_err = 0`; squarefree symmetry (`1,092` cases) `max_err = 0`; Mellin transform (`N \le 300`, 3 complex `s`) `max_err = 1.100 \times 10^{-14}`; log-moments `0 \le j \le \omega - 1` (`578` cases) `max_err = 2.531 \times 10^{-14}`; von Mangoldt `j = 0` `max_err = 1.776 \times 10^{-15}`.
- **Theorem 2:** Left-dead-zone formula `c_M(N; X) = 1 - \#\{p \mid N : p < X\}` (`13,076` cases) `max_err = 0`; fixed-cutoff operator identity `M_M^{(Y)}(I + R_M) = I + E_M^{(Y)}` (`3,073` cases) `max_err = 0`; divisor-truncation identity (`3,000` cases) `max_err = 0`; `\max |A_M f|` on `(-L_1, -L)` is `0.0` across all 6 in-regime witnesses.
- **Support-separated Beurling falsifier (`\mathcal{B} = \{3 \times 6\}` with `R_3`, `a = 0.75`):** On the left dead zone `(-L_1, -L)`, the real-prime lock `\psi_- = -B_3 \psi^{(>)}` holds to `rel_err = 9.462 \times 10^{-7}`, while the Beurling falsifier fails at `rel_err = 9.180 \times 10^{-1}` (`O(1)`).

---

## Open Target (`OPEN`)
Closing the rough-tail moment gap `\Delta_M(f)` (i.e. `Q_{\mathrm{lag}}^{(M)}(f) \ge 0` on `V_0(2L)` for `2L < \log p_{M+1}` without Alpöge's RH theorem) and constructing `s = \Delta` remain strictly **`OPEN`**.
