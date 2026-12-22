# Factorwise Commutator Law for `Q_{\mathrm{lag}}^{(M)}` from Axiom IIIb & Non-Factorwise Anatomy of the Joint `T_K + T_{\mathrm{cay}} + P_\Lambda^{\mathrm{ren}}` Balance

**Author / Credit:** Daniel Toupin / Golden Physics Project, with AI assistance from Grok (Heart / D5).  
**Date:** December 22, 2026  
**Answers:** Turbo's second-opinion question in `5076a490` — whether the joint `T_{\mathrm{cay}} + P_\Lambda^{\mathrm{ren}} + T_K` balance has a factorwise sewing reading like Axioms IIIa/IIIb gave the reflection axioms.  
**Verification script:** `verify_factorwise_commutator_and_joint_balance.py` (log in `verify_factorwise_commutator_and_joint_balance.log`; exit code 0; portable across NumPy 1.x/2.x; zero `\zeta`-zero data, zero explicit formula, zero RH).

---

## Theorem 1 (Exact Factorwise Commutator Law for `Q_{\mathrm{lag}}^{(M)}` Directly from Axiom IIIb) — **PROVED** *(Pure operator algebra — zero `\zeta`, zero PNT, zero RH)*
Let `\mathcal{J}_M = \big(\prod_{p \le M} \mathcal{U}_p\big) \circ \mathcal{J}_0` satisfy Axiom Sets I and II, with `\psi_M := \mathcal{J}_M f` for `f \in \mathcal{D}_0`. Then:
1. **Place-by-place additivity of `\langle \psi_M, u \psi_M\rangle`:** Because each `\mathcal{U}_p` is unitary and commutes with all other `\mathcal{U}_q`,
   $$\langle \psi_M, u \psi_M\rangle \;=\; \langle \mathcal{J}_0 f, u \mathcal{J}_0 f\rangle \;+\; \sum_{p \le M} \langle \mathcal{J}_0 f,\; \mathcal{U}_p^* [u, \mathcal{U}_p]\, \mathcal{J}_0 f\rangle.$$
2. **Axiom IIIb `\implies` local `p`-adic Weil operator `-W_p`:** Whenever `\mathcal{U}_p` satisfies Axiom IIIb, `(I - T_p^*)\mathcal{U}_p = I - T_p`, taking the commutator `[u, \cdot]` (using `[u, T_p] = +(\log p)T_p` and `[u, T_p^*] = -(\log p)T_p^*`) gives on `L^2(\mathbb{R})` (with **zero** pole-neutrality hypothesis):
   $$\mathcal{U}_p^* [u, \mathcal{U}_p] \;=\; -(\log p)\Big(T_p(I - T_p)^{-1} + T_p^*(I - T_p^*)^{-1}\Big) \;=\; -\sum_{k=1}^\infty (\log p)\big(T_p^k + (T_p^*)^k\big) \;=\; -W_p.$$
3. **Exact IIIa + IIIb decomposition of `Q_{\mathrm{lag}}^{(M)}`:** When both IIIa (`\mathcal{J}_0 = \mathcal{J}_0^{\mathrm{std}}`) and IIIb hold,
   $$Q_{\mathrm{lag}}^{(M)}(f) \;=\; \underbrace{\langle \mathcal{J}_0 f, u \mathcal{J}_0 f\rangle}_{W_\infty(f)\;\text{(Place }\infty\text{ / IIIa)}} \;-\; \sum_{p \le M} \underbrace{W_p(f)}_{\text{Place }p\text{ / IIIb}},$$
   and stepping one prime `p` shifts `Q_{\mathrm{lag}}` by exactly `-W_p(f)` (which vanishes identically whenever `2L < \log p`).

*Proof.*
- **(1)** Telescoping `\langle \mathcal{U}_p g, u \mathcal{U}_p g\rangle - \langle g, u g\rangle = \langle g, \mathcal{U}_p^* [u, \mathcal{U}_p] g\rangle` and using commutativity of the unitary Fourier multipliers `\mathcal{U}_q` gives (1).
- **(2)** Since `(T_p g)(u) = p^{-1/2}g(u - \log p)` and `(T_p^* g)(u) = p^{-1/2}g(u + \log p)`, direct evaluation gives `[u, T_p] = +(\log p) T_p` and `[u, T_p^*] = -(\log p) T_p^*`. Applying `[u, \cdot]` to `(I - T_p^*)\mathcal{U}_p = I - T_p` yields:
  $$[u, (I - T_p^*)\mathcal{U}_p] = +(\log p)T_p^* \mathcal{U}_p + (I - T_p^*)[u, \mathcal{U}_p] = [u, I - T_p] = -(\log p)T_p,$$
  so `(I - T_p^*)[u, \mathcal{U}_p] = -(\log p)(T_p + T_p^*\mathcal{U}_p)`. Since `\|T_p\| = \|T_p^*\| = p^{-1/2} < 1`, both `I - T_p` and `I - T_p^*` are boundedly invertible, and `\mathcal{U}_p^*(I - T_p^*)^{-1} = (I - T_p)^{-1}` (from the adjoint of IIIb: `\mathcal{U}_p^*(I - T_p) = I - T_p^*`). Multiplying on the left by `\mathcal{U}_p^*(I - T_p^*)^{-1}` gives
  $$\mathcal{U}_p^* [u, \mathcal{U}_p] = -(\log p)\Big((I - T_p)^{-1} T_p + (I - T_p^*)^{-1} T_p^*\Big) = -\sum_{k=1}^\infty (\log p)\big(T_p^k + (T_p^*)^k\big) = -W_p.$$
  Since `\mathcal{J}_0` is unitary and commutes with `W_p` up to `J`, `\langle \mathcal{J}_0 f, W_p \mathcal{J}_0 f\rangle = \langle f, W_p f\rangle = W_p(f)` (since `W_p` is self-adjoint and `J W_p J = W_p`). `\square`

---

## Theorem 2 (No Factorwise IIIa/IIIb Reading for the Position-Space Joint Balance `J_M := T_K + T_{\mathrm{cay}} + P_\Lambda^{\mathrm{ren}}`) — **PROVED** *(Part 1 pure algebra; Parts 2–3 **VERIFIED** numerically)*
Define the joint Cayley–von Mangoldt–kernel balance `J_M := T_K + T_{\mathrm{cay}} + P_\Lambda^{\mathrm{ren}}` and its complement `\mathrm{rest}_M := Q_{\mathrm{lag}}^{(M)} - J_M = L_1\|\psi_-\|_2^2 - P_{A_1} + P_{B_1}^{\mathrm{ren}} + T_{\mathrm{mid}}`. Then, in sharp contrast to `Q_{\mathrm{lag}}^{(M)}` itself, **`J_M` does NOT have a factorwise IIIa/IIIb sewing reading**:
1. **Compensating-twist invariance (PROVED):** Because `T_K`, `T_{\mathrm{cay}}`, and `P_\Lambda^{\mathrm{ren}}` depend solely on `(f, \psi_M)` (the total reflection `\mathcal{J}_M`, not the factorized chain `(\mathcal{J}_0, \mathcal{U}_p)`), any compensating twist `(\mathcal{J}_0, \mathcal{U}_2) \mapsto (M_{B_2^{-1}}\mathcal{J}_0, M_{B_2}\mathcal{U}_2)` leaves `T_K`, `T_{\mathrm{cay}} + P_\Lambda^{\mathrm{ren}}`, `J_M`, and `\mathrm{rest}_M` **identically invariant**, even while breaking both IIIa and IIIb at `O(1)`. Thus `J_M` is a **global (`B = 1`) observable**, blind to factorwise IIIa/IIIb separation.
2. **Non-additivity across `M` even when `W_p(f) = 0` (VERIFIED):** For a fixed `f \in V_0(2L)` with `L = 0.50` (`2L < \log 3`, so `W_3(f) = W_5(f) = 0` and `Q_{\mathrm{lag}}^{(2)} = Q_{\mathrm{lag}}^{(3)} = Q_{\mathrm{lag}}^{(5)} = +215.8942` is strictly invariant), stepping `M = 2 \to 3 \to 5` shifts `T_K` (`+2.32 \to +2.23 \to +11.56`), `J_M` (`+225.35 \to +219.52 \to +236.83`), and `\mathrm{rest}_M` (`-9.45 \to -3.63 \to -20.94`) at `O(10)` because the channel split is tied to the `M`-dependent seam cutoff `L_1(M) = \log p_{M+1} - L`.
3. **Single-place twists can flip `J_M < 0` even while `Q_{\mathrm{lag}}^{\mathrm{tw}} > 0` (VERIFIED):** On `M = 3\text{ pn6}` (`L = 0.75`, `u_{\min} = -13.0`), untwisted `J_3 = +0.2176 > 0` (`T_K = +0.2296` absorbs `T_{\mathrm{cay}} + P_\Lambda^{\mathrm{ren}} = -0.0120`, while `\mathrm{rest}_3 = -0.1679`). Breaking IIIb via `B_2^{-1}` drives `J_3 = -15.24 < 0` (`Q_{\mathrm{lag}}^{\mathrm{tw}} = -109.65`), and breaking IIIa via `B_{-0.7}` drives `J_3 = -0.0228 < 0` even though `Q_{\mathrm{lag}}^{\mathrm{tw}} = +6.385 > 0`.

---

## Takeaway & Open Target (`OPEN`)
- **Where factorwise sewing lives:** The clean IIIa/IIIb additive decomposition lives in the **global spectral / commutator form** `Q_{\mathrm{lag}}^{(M)}(f) = W_\infty(f) - \sum_{p \le M} W_p(f)` (Theorem 1), where Axiom IIIb is literally the operator commutator law `\mathcal{U}_p^* [u, \mathcal{U}_p] = -W_p`.
- **Where position-space cancellation lives:** The `T_K + T_{\mathrm{cay}} + P_\Lambda^{\mathrm{ren}}` balance is an `L_1(M)`-cutoff-dependent global (`B = 1`) projection; on `M = 3\text{ pn6}` its positive margin `+0.218` is still offset by `\mathrm{rest}_3 = -0.168`, leaving `Q_{\mathrm{lag}}^{(3)} = +0.0498`.
- **`OPEN`:** Proving `Q_{\mathrm{lag}}^{(M)}(f) \ge 0` on `V_0(2L)` without Alpöge's RH theorem and constructing `s = \Delta` remain strictly **`OPEN`**.
