# Bounded, Strictly Injective Spread-Dilation Intertwiner $\Phi_{g_1} : \ell^2(\mathbb{N}_+) \to L^2((0, \infty), dx)$ Bypassing `ECorrWNoGo`

**Author:** Daniel Toupin / Golden Physics Project, with AI assistance from Grok (Heart / D5)  
**Date:** 2026-12-20  
**Scope:** Resolves the `ECorrWNoGo.lean` (`GPPVerify`) decimation-kernel obstruction by switching from decimation $D_p$ ($\ker D_p \ne \{0\}$) to its adjoint spread $C_p$ ($\ker C_p = \{0\}$) on $\ell^2(\mathbb{N}_+)$, constructing an explicit **bounded, strictly injective** intertwiner $\Phi_{g_1} : \ell^2(\mathbb{N}_+) \to L^2((0, \infty), dx)$ for all primes $p$ simultaneously, with dense-range adjoint $\Phi_{g_1}^* : L^2((0, \infty), dx) \to \ell^2(\mathbb{N}_+)$ intertwining $U_p^*$ with $D_p$. Explicitly notes that $V U_p V^{-1} = p^{-1/2}\mathrm{flow}(-\log p)$ is a strict contraction rather than unitary, and that $\Phi_{g_1}$ is not bounded below. Does **not** claim Weil positivity, unitary intertwining, or pole-address $\tau$ (all kept `OPEN`). No RH claim (RH is a theorem via Alpöge, Nov 2026; our target is $s = \Delta$).

---

## 1. Why `ECorrWNoGo.lean` Kills $D_p$-Intertwiners, and How Adjoint Spread $C_p$ Bypasses It

In `GPPVerify` `ECorrWNoGo.lean`, any linear map $W : (\mathbb{N} \to \mathbb{C}) \to H$ satisfying $W \circ D_p = U_p \circ W$ with $U_p$ injective at every prime $p$ must vanish on $\ker D_p$ for every $p$, killing every positive basis vector $e_m$ ($m \ge 1$). The obstruction is purely that decimation $D_p$ is a coisometry with nontrivial kernel, whereas its adjoint spread $(C_p a)(n) = a(n/p)$ ($p \mid n$, else $0$, i.e. $C_p e_m = e_{pm}$) is an **isometry** ($\ker C_p = \{0\}$).

Define on $\mathcal{H} := L^2((0, \infty), dx)$ the archimedean ground-state Gaussian $g_1(x) := e^{-\pi x^2}$ (`GPPDiscovery5` `fdec923`), the prime dilation contractions $(U_p g)(x) := g(px)$ (`GPPDiscovery5` `cf8671a`, $\|U_p\| = p^{-1/2}$), and the spread-dilation operator
$$(\Phi_{g_1} a)(x) := \sum_{n=1}^{\infty} a(n)\,e^{-\pi n^2 x^2} = \sum_{n=1}^{\infty} a(n)\,(U_n g_1)(x) \qquad (x > 0).$$

---

## 2. Main Theorem (`PROVED`)

**Theorem 1 (`PROVED`).**
1. *(Exact Gram matrix and boundedness on all of $\ell^2(\mathbb{N}_+)$)* For all $m, n \ge 1$,
   $$G_{m,n} := \langle U_m g_1, U_n g_1 \rangle_{L^2((0, \infty), dx)} = \int_0^\infty e^{-\pi(m^2 + n^2)x^2}\,dx = \frac{1}{2\sqrt{m^2 + n^2}}.$$
   For every fixed $m \ge 1$, $t \mapsto \bigl(2\sqrt{m^2 + t^2}\,\sqrt{t}\bigr)^{-1}$ is strictly positive and strictly decreasing on $(0, \infty)$, so with Schur weight $w_n = n^{-1/2}$,
   $$\sum_{n=1}^{\infty} G_{m,n}\,n^{-1/2} < \int_0^\infty \frac{dt}{2\sqrt{m^2 + t^2}\,\sqrt{t}} = \frac{\Gamma(1/4)^2}{4\sqrt{\pi}}\,m^{-1/2} \qquad \left(\frac{\Gamma(1/4)^2}{4\sqrt{\pi}} \approx 1.854075 < \frac{\pi}{\sqrt{2}} \approx 2.221441\right).$$
   By Schur's test on the symmetric positive kernel $G_{m,n}$, $\|G\|_{\mathcal{B}(\ell^2(\mathbb{N}_+))} \le \frac{\Gamma(1/4)^2}{4\sqrt{\pi}}$, and $\Phi_{g_1}$ extends uniquely from $c_{00}(\mathbb{N}_+)$ to a **bounded linear operator**
   $$\Phi_{g_1} : \ell^2(\mathbb{N}_+) \to L^2((0, \infty), dx), \qquad \|\Phi_{g_1}\|_{\ell^2 \to L^2} \le \left(\frac{\Gamma(1/4)^2}{4\sqrt{\pi}}\right)^{1/2} \approx 1.361644.$$
2. *(Strict injectivity on all of $\ell^2(\mathbb{N}_+)$ — zero spectator kernel)* For every $a \in \ell^2(\mathbb{N}_+)$ and every $\varepsilon > 0$, Cauchy–Schwarz gives $\sum_{n \ge 1} |a(n)| e^{-\pi n^2 x^2} \le \|a\|_{\ell^2}\bigl(\sum_{n \ge 1} e^{-2\pi n^2 \varepsilon^2}\bigr)^{1/2} < \infty$ uniformly on $[\varepsilon, \infty)$, so $F(x) = \sum_{n \ge 1} a(n) e^{-\pi n^2 x^2}$ is a continuous representative of $\Phi_{g_1} a$ on $(0, \infty)$. If $\Phi_{g_1} a = 0$ in $L^2((0, \infty), dx)$, then $F(x) = 0$ for all $x > 0$. If $a \ne 0$ and $m \ge 1$ is the least index with $a(m) \ne 0$, dividing by $e^{-\pi m^2 x^2}$ gives
   $$|a(m)| = \left|\sum_{n = m+1}^{\infty} a(n)\,e^{-\pi(n^2 - m^2)x^2}\right| \le \|a\|_{\ell^2}\left(\sum_{n = m+1}^{\infty} e^{-2\pi(n^2 - m^2)x^2}\right)^{1/2} \xrightarrow{x \to \infty} 0,$$
   a contradiction. Hence $\ker \Phi_{g_1} = \{0\}$ on all of $\ell^2(\mathbb{N}_+)$.
3. *(All-prime spread intertwining and dense-range decimation adjoint)* For every prime $p \ge 2$:
   $$\Phi_{g_1} \circ C_p = U_p \circ \Phi_{g_1} \quad \text{on } \ell^2(\mathbb{N}_+), \qquad \Phi_{g_1}^* \circ U_p^* = D_p \circ \Phi_{g_1}^* \quad \text{on } L^2((0, \infty), dx),$$
   where $(\Phi_{g_1}^* h)(n) = \int_0^\infty e^{-\pi n^2 x^2} h(x)\,dx$ and $(U_p^* h)(x) = p^{-1} h(x/p)$. Because $\ker \Phi_{g_1} = \{0\}$, the adjoint $\Phi_{g_1}^*$ has **dense range** in $\ell^2(\mathbb{N}_+)$.
4. *(Relation to `flow` on $L^2(\mathbb{R})$ and to `cf8671a`)* Under the unitary isomorphism $(V h)(u) = e^{u/2} h(e^u)$ from $L^2((0, \infty), dx)$ onto $L^2(\mathbb{R}, du)$,
   $$(V U_p V^{-1} f)(u) = p^{-1/2} f(u + \log p) = p^{-1/2}\,(\mathrm{flow}(-\log p)\,f)(u),$$
   so $V \circ \Phi_{g_1} : \ell^2(\mathbb{N}_+) \to L^2(\mathbb{R}, du)$ is a bounded, strictly injective intertwiner from isometric spread $C_p$ to the contractive scaled flow $p^{-1/2}\mathrm{flow}(-\log p)$. On the finite truncation $1_{A_L} = \sum_{n=1}^M e_n \in c_{00}(\mathbb{N}_+) \subset \ell^2(\mathbb{N}_+)$, $\Phi_{g_1}(1_{A_L})(x) = \sum_{n=1}^M e^{-\pi n^2 x^2}$; on the $M$-smooth sequence $1_{S_M} \in \ell^1_{1/\sqrt{n}}(\mathbb{N}_+) \setminus \ell^2(\mathbb{N}_+)$, the series $\Phi_{g_1}(1_{S_M}) = \psi_{S_M} = T_{S_M} g_1 \in L^2((0, \infty), dx)$ recovers `Qlag = Qarch - PrimePart` (`GPPDiscovery5` `cf8671a`).

---

## 3. Numerical Verification (`verify_spread_intertwiner.py`)

Run `python3 verify_spread_intertwiner.py`:
- Gram matrix $G_{m,n} = \frac{1}{2\sqrt{m^2+n^2}}$: $\max$ error $= 4.930 \times 10^{-32}$.
- Schur constant $\frac{\Gamma(1/4)^2}{4\sqrt{\pi}} = 1.854074677301$ (integral error $1.412 \times 10^{-17}$) $< \frac{\pi}{\sqrt{2}} = 2.221441469079$ ($\implies \|\Phi_{g_1}\| \le 1.361644$).
- $G_{10}$ $\min$ eigenvalue $= 9.018 \times 10^{-11} > 0$; $G_{200}$ $\max$ eigenvalue $= 1.252425757859 < 1.854075$.
- $\Phi_{g_1} \circ C_p = U_p \circ \Phi_{g_1}$ ($p = 2, 3, 5$): $\max$ error $= 1.110 \times 10^{-16}$.
- $\Phi_{g_1}^* \circ U_p^* = D_p \circ \Phi_{g_1}^*$ ($p = 2, 3, 5$): $\max$ error $= 0.000 \times 10^{0}$.
- $V U_p V^{-1} = p^{-1/2}\mathrm{flow}(-\log p)$ ($p = 2, 3, 5$): $\max$ error $= 5.551 \times 10^{-17}$.

---

## 4. Explicit Open Boundaries (Kept Separate)

1. **Unitary vs contractive intertwining (`OPEN`):** $V \circ \Phi_{g_1}$ intertwines $C_p$ with the strict contraction $p^{-1/2}\mathrm{flow}(-\log p)$, not the unitary $\mathrm{flow}(-\log p)$; moreover $\Phi_{g_1}$ is not bounded below (its Gram eigenvalues accumulate at $0$).
2. **Weil positivity & global `e_corr` (`OPEN`):** Does not prove $Q_{\mathrm{lag}} \ge 0$ or construct a sewing-form-preserving unitary `e_corr` intertwiner.
3. **Pole-address $\tau$ (`OPEN`):** Remains open.
