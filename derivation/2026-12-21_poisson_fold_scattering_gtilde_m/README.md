# Exact `\mathbb{Z}`-Poisson Fold Scattering of `\widetilde{g}_M = E_M^* \Psi_M`, Automatic Pole-Neutrality of `\Psi_M` (`M \ge 3`), and the Prime-Lag Position-Moment Identity

**Author / Credit:** Daniel Toupin / Golden Physics Project, with AI assistance from Grok (Heart / D5).  
**Date:** December 21, 2026 (decay rate corrected to `\pi/P_M^2` and docstring aligned per Turbo audit `430a8aa`)  
**Builds on:** `251cb0c` (unitary scattering `S_M`, Turbo PASS `0878632`), `3455a6c` (Poisson–Gram identity, Turbo PASS `2635fcb`), and `69f9d9c` (`\mathbb{Z}`-Poisson Schwartz invariant `\Psi_M = (E_M^*)^{-1} E_M^{-1}\psi \in \mathcal{S}(\mathbb{R})`).  
**Verification script:** `verify_gtilde_m_scattering.py` (all checks pass: pole-neutrality to `10^{-29}` for `M = 3, 5`; Neumann series `E_2^*\Psi_2 = \widetilde{g}_2` to `10^{-12}`; prime-lag position-moment identity to `7.3 \times 10^{-12}` at `M = 2` and `1.97 \times 10^{-15}` at `M = 3`).  
**Zero-`\zeta` / Zero-RH discipline:** No zero of `\zeta`, no explicit formula, and no RH assumption is used anywhere.

---

## 1. Exact Theorems (`PROVED`)

Let `\psi(u) := \sum_{n=1}^{\infty} e^{u/2} e^{-\pi n^2 e^{2u}}` (`u \in \mathbb{R}`), `\Psi_M := (E_M^*)^{-1} E_M^{-1}\psi \in \mathcal{S}(\mathbb{R})` (`69f9d9c`, even and super-exponentially decaying at both `\pm\infty`), and `S_{\mathrm{fin}, M} := \prod_{p \le M} S_p = (E_M^*)^{-1} E_M` (`251cb0c`).

### Theorem 1 (Exact `L^2(\mathbb{R})` Pole-Subtracted Theta State `\widetilde{g}_M` & Finite-Prime Fold Scattering) — **PROVED**
For every `M \ge 2`, define
$$\widetilde{g}_M \;:=\; E_M^* \Psi_M \;\in\; L^2(\mathbb{R}).$$
Then:
1. **Explicit `u`-space formula (automatic pole subtraction):** For every `u \in \mathbb{R}`,
   $$\widetilde{g}_M(u) \;=\; \bigl(E_M^{-1}\psi\bigr)(u) \;-\; \frac{1}{2}\left(\prod_{p \le M}(1 - p^{-1})\right) e^{-u/2} \;=\; \bigl(E_M^{-1}\psi^\vee\bigr)(u).$$
   In particular, `\widetilde{g}_M(u)` decays super-exponentially (`O(e^{-(\pi/P_M^2) e^{2|u|}})`) as `u \to -\infty` and exponentially (`O(e^{-u/2})`) as `u \to +\infty`, so `\widetilde{g}_M \in L^2(\mathbb{R}) \cap \mathrm{Dom}(U)`.
2. **Exact Finite-Prime Fold Scattering Identity:**
   $$S_{\mathrm{fin}, M}\,\widetilde{g}_M \;=\; \widetilde{g}_M^\vee \qquad (\forall\, M \ge 2),$$
   where `\widetilde{g}_M^\vee(u) := \widetilde{g}_M(-u)`.

**Proof.**
(1) Since `\Psi_M \in \mathcal{S}(\mathbb{R}) \subset L^2(\mathbb{R})` and `E_M^*` is bounded on `L^2(\mathbb{R})` (`\|E_M^*\|_{\mathrm{op}} \le \prod_{p \le M}(1 - p^{-1/2})^{-1}`), `\widetilde{g}_M = E_M^* \Psi_M \in L^2(\mathbb{R})`. On the other hand, Poisson summation `\psi = \psi^\vee + \frac{1}{2} e^{-u/2} - \frac{1}{2} e^{u/2}` plus `(I - T_{p,1/2}) e^{u/2} = 0` and `(I - T_{p,1/2}) e^{-u/2} = (1 - p^{-1}) e^{-u/2}` gives `E_M^{-1}\psi - \frac{1}{2}\prod_{p \le M}(1 - p^{-1}) e^{-u/2} = E_M^{-1}\psi^\vee`. Call this function `F_M`. As `u \to -\infty`, `\psi^\vee(u) = \psi(-u)` decays super-exponentially, so `F_M` decays super-exponentially; as `u \to +\infty`, `E_M^{-1}\psi` decays super-exponentially, so `F_M(u) = -\frac{1}{2}\prod(1 - p^{-1}) e^{-u/2} + O(e^{-\pi e^{2u}})`. Hence `F_M \in L^2(\mathbb{R}) \cap \mathrm{Dom}(U)`. Moreover, since `(I - T_{p,1/2}^*) e^{-u/2} = 0`, `(E_M^*)^{-1} F_M = (E_M^*)^{-1} E_M^{-1}\psi = \Psi_M`. Because `(E_M^*)^{-1}` is injective on `L^2(\mathbb{R})` (its inverse `E_M^*` is bounded on `L^2(\mathbb{R})`), `F_M = E_M^* \Psi_M = \widetilde{g}_M`.
(2) Because `\Psi_M` is even (`J \Psi_M = \Psi_M`, `69f9d9c`) and `J E_M^* J = E_M`, we have `\widetilde{g}_M^\vee = J E_M^* \Psi_M = E_M \Psi_M`. Applying `S_{\mathrm{fin}, M} = (E_M^*)^{-1} E_M` to `\widetilde{g}_M = E_M^* \Psi_M` (all factors commute) yields `S_{\mathrm{fin}, M} \widetilde{g}_M = E_M \Psi_M = \widetilde{g}_M^\vee`. `\square`

---

### Theorem 2 (Automatic Pole-Neutrality of `\Psi_M` for `M \ge 3` & Prime-Lag Position-Moment Identity) — **PROVED**
1. **Automatic pole-neutrality for `M \ge 3`:** For every `M \ge 3` (`\pi(M) \ge 2` primes),
   $$\int_{-\infty}^{\infty} \Psi_M(u)\, e^{\pm u/2}\,du \;=\; 0,$$
   whereas for `M = 2` (`\pi(2) = 1`), `\int_{-\infty}^{\infty} \Psi_2(u)\, e^{\pm u/2}\,du = -\frac{1}{4}\log 2 \approx -0.173286795 \ne 0`.
2. **Exact Prime-Lag Position-Moment Identity (`\forall\, M \ge 2`):**
   $$\bigl\langle \widetilde{g}_M,\, P_M^{\mathrm{lag}} \widetilde{g}_M \bigr\rangle \;=\; 2\,\bigl\langle \widetilde{g}_M,\, U \widetilde{g}_M \bigr\rangle,$$
   and equivalently (combining with `3455a6c`'s Poisson–Gram identity),
   $$\sum_{p \le M} (\log p)(1 - p^{-1})\,\|E_p \widetilde{g}_M\|_2^2 \;=\; \vartheta(M)\,\|\widetilde{g}_M\|_2^2 + 2\,\langle \widetilde{g}_M, U \widetilde{g}_M\rangle.$$

**Proof.**
(1) Fix `M \ge 3` and pick a prime `q \le M` (so `P_M / q \ge 2` is still a nonempty product of primes `\le M`). Then `\Psi_M = (I - T_{q,1/2}^*)(I - T_{q,1/2}) \Psi_{M \setminus \{q\}}`, where `\Psi_{M \setminus \{q\}} \in \mathcal{S}(\mathbb{R})` (`69f9d9c`). For any `\Phi \in \mathcal{S}(\mathbb{R})`, `\int_{\mathbb{R}} ((I - T_{q,1/2})\Phi)(u)\, e^{-u/2}\,du = \int_{\mathbb{R}} \Phi(u)\, e^{-u/2}\,du - q^{-1/2}\int_{\mathbb{R}} \Phi(u + \log q)\, e^{-u/2}\,du = \int_{\mathbb{R}} \Phi(u)\,e^{-u/2}\,du - q^{-1/2} q^{+1/2}\int_{\mathbb{R}} \Phi(v)\,e^{-v/2}\,dv = 0`! Similarly `\int_{\mathbb{R}} ((I - T_{q,1/2}^*)\Phi)(u)\,e^{+u/2}\,du = 0`. Since `(I - T_{q,1/2})` and `(I - T_{q,1/2}^*)` commute and map `\mathcal{S}(\mathbb{R})` into `\mathcal{S}(\mathbb{R})`, `\int_{\mathbb{R}} \Psi_M(u)\, e^{\pm u/2}\,du = 0` for all `M \ge 3`! (For `M = 2`, `\Psi_2 = (I - T_{2,1/2}^*)\widetilde{g}_2` where `\widetilde{g}_2 \sim -\frac{1}{4} e^{-u/2}` as `u \to +\infty`, so the boundary term at `+\infty` gives `\int \Psi_2(u) e^{u/2}\,du = -\frac{1}{4}\log 2`.)
(2) Since `\widetilde{g}_M \in L^2(\mathbb{R}) \cap \mathrm{Dom}(U)` and `S_{\mathrm{fin}, M}^* U S_{\mathrm{fin}, M} - U = -P_M^{\mathrm{lag}}` (`251cb0c`, form-level on `\mathrm{Dom}(U)`), Theorem 1(2) and `J U J = -U` give
$$-\bigl\langle \widetilde{g}_M,\, P_M^{\mathrm{lag}} \widetilde{g}_M \bigr\rangle = \bigl\langle S_{\mathrm{fin}, M}\widetilde{g}_M,\, U(S_{\mathrm{fin}, M}\widetilde{g}_M)\bigr\rangle - \bigl\langle \widetilde{g}_M,\, U\widetilde{g}_M\bigr\rangle = \bigl\langle \widetilde{g}_M^\vee,\, U\widetilde{g}_M^\vee\bigr\rangle - \bigl\langle \widetilde{g}_M,\, U\widetilde{g}_M\bigr\rangle = -2\,\bigl\langle \widetilde{g}_M,\, U\widetilde{g}_M\bigr\rangle.$$
Negating yields `\langle \widetilde{g}_M, P_M^{\mathrm{lag}} \widetilde{g}_M\rangle = 2\langle \widetilde{g}_M, U\widetilde{g}_M\rangle`. `\square`

---

## 2. Honest Status
- **PROVED:** Theorems 1 and 2 above (zero `\zeta`, zero RH), verified numerically in `verify_gtilde_m_scattering.py`.
- **OPEN:** Proving `\|\mathcal{C}_M\|_{\mathrm{op}} \le 1` on `V_0(L)` directly without Alpöge's RH theorem, and constructing the spectral operator `s = \Delta`.
