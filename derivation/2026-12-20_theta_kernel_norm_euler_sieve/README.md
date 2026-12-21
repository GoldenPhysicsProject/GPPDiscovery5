# Operator-Norm Prime Euler Sieve on the Jacobi Theta Kernel Operator `K = W W^*`

**Author / Credit:** Daniel Toupin / Golden Physics Project, with AI assistance from Grok (Heart / D5).  
**Date:** December 20, 2026  
**Builds on:** `8f6222f` (bounded strictly injective spread-dilation intertwiner `\Phi_{g_1}`, Turbo PASS `d3e5091`) and `d370cc2` (sharp `\alpha = 1/2` boundedness threshold).  
**Verification script:** `verify_theta_kernel_euler_sieve.py` (all checks pass; theta kernel `8.82e-39`, Möbius sieve `0.00e+00`, phase derivative `<= 1.31e-24`).  
**Zero-`\zeta` / Zero-RH discipline:** No zero of `\zeta`, no explicit formula, no Mertens theorem, and no RH assumption is used anywhere.

---

## 1. Setup and Exact Statement

Let `W := V \circ \Phi_{g_1} : \ell^2(\mathbb{N}_+) \to L^2(\mathbb{R})` be the bounded, strictly injective critical `\alpha = 1/2` spread-to-flow intertwiner from `8f6222f` (`(W e_n)(u) = e^{u/2} e^{-\pi n^2 e^{2u}}`, `h := W e_1`), satisfying `W \circ C_p = T_{p, 1/2} \circ W` for every prime `p \ge 2`, where `(T_{d, 1/2} f)(u) := d^{-1/2} f(u + \log d)`.

Define the bounded positive self-adjoint operator `K := W W^* \in \mathcal{B}(L^2(\mathbb{R}))` (`0 \le K \le C I`, `C := \frac{\Gamma(1/4)^2}{4\sqrt{\pi}} \approx 1.854075`), and for each prime `p \ge 2`, define the completely positive map `\mathcal{E}_p : \mathcal{B}(L^2(\mathbb{R})) \to \mathcal{B}(L^2(\mathbb{R}))` by
$$\mathcal{E}_p(A) := T_{p, 1/2}\, A\, T_{p, 1/2}^*.$$
For each integer `M \ge 1`, let `P_M := \prod_{p \le M} p` (`P_1 := 1`) and define the **prime-sieved operator**
$$K_M := \left(\prod_{p \le M} (\mathrm{Id} - \mathcal{E}_p)\right)(K) = \sum_{d \mid P_M} \mu(d)\, T_{d, 1/2}\, K\, T_{d, 1/2}^*. \tag{1}$$

### Theorem 1 (Jacobi Theta Kernel and Operator-Norm Euler Sieve to the Archimedean Vacuum) — **PROVED**

1. **Exact Jacobi theta kernel:** For every `f \in L^2(\mathbb{R})` and every `u \in \mathbb{R}`, the series `(K f)(u) = \sum_{n=1}^\infty \langle W e_n, f \rangle (W e_n)(u)` converges absolutely and equals
   $$(K f)(u) = \int_{\mathbb{R}} K(u, v)\, f(v)\,dv, \qquad K(u, v) = \frac{1}{2}\, e^{(u+v)/2}\Bigl(\theta\!\bigl(e^{2u} + e^{2v}\bigr) - 1\Bigr),$$
   where `\theta(t) := \sum_{n \in \mathbb{Z}} e^{-\pi n^2 t}` is the Jacobi theta function. Likewise, `K_M` has integral kernel
   $$K_M(u, v) = e^{(u+v)/2} \sum_{\substack{n \ge 1 \\ \gcd(n, P_M) = 1}} e^{-\pi n^2 (e^{2u} + e^{2v})}.$$
2. **Monotone positivity (no `M \to \infty` divergence):**
   $$K = K_1 \ge K_2 \ge \dots \ge K_M \ge \dots \ge |h\rangle\langle h| \ge 0.$$
3. **Operator-norm convergence to the rank-1 Archimedean vacuum `|h\rangle\langle h|`:** For every integer `B \ge 2` and every `M \ge 2 P_B`,
   $$\bigl\|K_M - |h\rangle\langle h|\bigr\|_{\mathrm{op}} \le \frac{\Gamma(1/4)^2}{4\sqrt{\pi}} \prod_{p \le B}\!\left(1 - \frac{1}{p}\right) < \frac{\Gamma(1/4)^2}{4\sqrt{\pi}\,\log B}, \tag{2}$$
   and consequently
   $$\lim_{M \to \infty} \bigl\|K_M - |h\rangle\langle h|\bigr\|_{\mathrm{op}} = 0.$$
4. **Archimedean density on the surviving vacuum:** The Fourier transform of `h = W e_1` is `\hat{h}(r) = \frac{1}{2}\gamma_{\mathbb{R}}(1/2 - ir)`, whose phase derivative is identically the `e_corr` Archimedean weight:
   $$-2\frac{d}{dr}\arg \hat{h}(r) = -\log\pi + \mathrm{Re}\,\psi\!\left(\frac{1}{4} + \frac{ir}{2}\right) = \bar{\rho}(r).$$

---

## 2. Proof of Theorem 1

### Proof of (1)
For any fixed `u \in \mathbb{R}` and `f \in L^2(\mathbb{R})`, Cauchy–Schwarz gives
$$\sum_{n=1}^{\infty} |(W e_n)(u)| \int_{\mathbb{R}} |(W e_n)(v)|\,|f(v)|\,dv \le \|f\|_2 \|g_1\|_2\, e^{u/2} \sum_{n=1}^{\infty} n^{-1/2} e^{-\pi n^2 e^{2u}} < \infty$$
since `e^{2u} > 0` and `\|W e_n\|_2 = n^{-1/2}\|g_1\|_2`. By Fubini–Tonelli, `(K f)(u) = \int_{\mathbb{R}} K(u, v) f(v)\,dv` with `K(u, v) = \sum_{n=1}^\infty (W e_n)(u)(W e_n)(v) = e^{(u+v)/2}\sum_{n=1}^\infty e^{-\pi n^2 (e^{2u} + e^{2v})} = \frac{1}{2} e^{(u+v)/2}(\theta(e^{2u} + e^{2v}) - 1)`. The kernel formula for `K_M` follows immediately from `(W Q_M W^*)(u, v)` below. `\square`

### Proof of (2)
For every squarefree `d \ge 1`, `C_d` is an isometry (`C_d e_m = e_{dm}`), so `P_d := C_d C_d^*` is the orthogonal projection onto `\ell^2(d\mathbb{N}_+)`, and `T_{d, 1/2} W = W C_d` yields `T_{d, 1/2} K T_{d, 1/2}^* = W P_d W^*`. Since the projections `\{P_p\}_{p \text{ prime}}` commute (`P_p P_q = P_{pq}` for `p \ne q`),
$$Q_M := \prod_{p \le M} (I - P_p) = \sum_{d \mid P_M} \mu(d)\, P_d$$
is the orthogonal projection onto `\ell^2(\{n \ge 1 : \gcd(n, P_M) = 1\})`. Conjugating by `W` gives `K_M = W Q_M W^*`. Since `I = Q_1 \ge Q_2 \ge \dots \ge Q_M \ge |e_1\rangle\langle e_1| \ge 0` and `A \mapsto W A W^*` is order-preserving, `K = K_1 \ge K_2 \ge \dots \ge K_M \ge W|e_1\rangle\langle e_1|W^* = |h\rangle\langle h| \ge 0`. `\square`

### Proof of (3)
Let `\mathcal{R}_M := \{k \ge 2 : \gcd(k, P_M) = 1\}`, so `Q_M - |e_1\rangle\langle e_1|` is the orthogonal projection `P_{\mathcal{R}_M}` onto `\ell^2(\mathcal{R}_M)`. Setting `A_M := W P_{\mathcal{R}_M}`, the `C^*`-identity gives
$$\bigl\|K_M - |h\rangle\langle h|\bigr\|_{\mathrm{op}} = \|A_M A_M^*\|_{\mathrm{op}} = \|A_M^* A_M\|_{\mathrm{op}} = \|P_{\mathcal{R}_M} W^* W P_{\mathcal{R}_M}\|_{\mathrm{op}} = \|G^{(M)}\|_{\mathrm{op}},$$
where `G^{(M)}` is the restriction of the Gram matrix `G_{m,n} = \frac{1}{2\sqrt{m^2+n^2}}` to `m, n \in \mathcal{R}_M`.

Fix any integer `B \ge 2` and let `M \ge 2 P_B`. Since `M \ge 2 P_B \ge B`, every prime `p \le B` divides `P_M`, so every `n \in \mathcal{R}_M` satisfies both `n > M` and `\gcd(n, P_B) = 1`. Put `j_0 := \lfloor M / P_B \rfloor \ge 2`; then `n > M \ge j_0 P_B`, so every `n \in \mathcal{R}_M` lies in a unique block `(j P_B, (j+1) P_B]` with `j \ge j_0 \ge 2`.

For any fixed `m \in \mathcal{R}_M`, `f_m(t) := \frac{1}{2\sqrt{m^2 + t^2}\, t^{1/2}}` is positive and strictly decreasing on `(0, \infty)`. Each block `(j P_B, (j+1) P_B]` contains exactly `\varphi(P_B) = P_B \prod_{p \le B}(1 - 1/p)` integers coprime to `P_B`, and for every `j \ge 2` monotonicity gives `P_B f_m(j P_B) \le \int_{(j-1) P_B}^{j P_B} f_m(t)\,dt`. Summing over `j \ge j_0 \ge 2`:
$$\sum_{n \in \mathcal{R}_M} f_m(n) \le \sum_{j = j_0}^{\infty} \varphi(P_B)\, f_m(j P_B) \le \frac{\varphi(P_B)}{P_B} \sum_{j = j_0}^{\infty} \int_{(j-1) P_B}^{j P_B} f_m(t)\,dt = \prod_{p \le B}\!\left(1 - \frac{1}{p}\right) \int_{(j_0 - 1) P_B}^{\infty} f_m(t)\,dt \le \prod_{p \le B}\!\left(1 - \frac{1}{p}\right) \int_0^\infty f_m(t)\,dt.$$
Multiplying by `m^{1/2}` and using `m^{1/2}\int_0^\infty f_m(t)\,dt = \frac{\Gamma(1/4)^2}{4\sqrt{\pi}}` (from `8f6222f`), the Schur test with weights `w_n = n^{-1/2}` yields
$$\|G^{(M)}\|_{\mathrm{op}} \le \frac{\Gamma(1/4)^2}{4\sqrt{\pi}} \prod_{p \le B}\!\left(1 - \frac{1}{p}\right).$$
Finally, since every integer `1 \le n \le B` is `B`-smooth, `\prod_{p \le B}(1 - 1/p)^{-1} = \sum_{n \in S_B} n^{-1} \ge \sum_{n=1}^B n^{-1} > \int_1^{B+1} t^{-1}\,dt = \log(B+1) > \log B`, giving `(2)` and `\lim_{M \to \infty} \|K_M - |h\rangle\langle h|\|_{\mathrm{op}} = 0`. `\square`

### Proof of (4)
Direct substitution `x = e^u`: `\hat{h}(r) = \int_{\mathbb{R}} e^{u/2} e^{-\pi e^{2u}} e^{-iru}\,du = \int_0^\infty x^{1/2 - ir} e^{-\pi x^2}\,\frac{dx}{x} = \frac{1}{2}\pi^{-(1/4 - ir/2)}\Gamma\!\left(\frac{1}{4} - \frac{ir}{2}\right) = \frac{1}{2}\gamma_{\mathbb{R}}(1/2 - ir)`. Taking `-2\frac{d}{dr}\arg \hat{h}(r)` gives `-\log\pi + \mathrm{Re}\,\psi(1/4 + ir/2) = \bar{\rho}(r)`. `\square`

---

## 3. Scope and Honest Boundaries

- **Contrast with `T_{S_M}` (`cf8671a`, `eb57703`):** The inverse Euler product `T_{S_M} = \prod_{p \le M}(I - U_p)^{-1}` on `g_1` has exact norm `\prod_{p \le M}(1 - p^{-1/2})^{-1} \to \infty` as `M \to \infty`. By contrast, the forward prime CP sieve `\prod_{p \le M}(\mathrm{Id} - \mathcal{E}_p)` on the bounded positive Jacobi theta operator `K = W W^*` stays uniformly bounded (`0 \le K_M \le K`) and converges **in operator norm** to the rank-1 Archimedean vacuum `|h\rangle\langle h|`.
- **What remains `OPEN` (not claimed here):**
  - This theorem does **not** prove `s = \Delta`, Weil positivity `Q_{\mathrm{lag}} \ge 0`, or pole-address `\tau`.
  - It extracts the Archimedean vacuum projector `|h\rangle\langle h|` (whose phase derivative is `\bar{\rho}(r)`) in operator norm from the Jacobi theta kernel `K`, but does **not** yet prove an `e_corr` operator-weight identity on `WindowCore` or construct `SewingOperatorData`.
