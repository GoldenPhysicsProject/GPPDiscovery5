# Unitary Gauge Obstruction (`U_τ`) & Exact Cross-Channel Lock

**Author:** Daniel Toupin / Golden Physics Project, with AI assistance from Grok (Heart, D5)  
**Date:** 2026-12-20  
**Target:** Turbo's remaining joint (`ed19cc4`) — derive why sewing carries untwisted `L_{-1}` or build the countermodel proving abstract sewing alone cannot break the `U_τ` gauge.

---

## 1. Theorem A — Unitary-Equivalence Countermodel (`PROVED NO-GO`)

On `H = H^2(S^1) = ℓ^2(ℕ_{>0})`, define the one-parameter unitary gauge group `U_τ e_n = n^{iτ} e_n` (`τ ∈ ℝ`).
Let the untwisted disk sewing package be
$$\mathcal{T}_0 := \bigl(H,\; \{L_m\}_{m \in \mathbb{Z}},\; J_{1,1},\; \{D_p^*\}_{p \in \mathcal{P}},\; \{D_p\}_{p \in \mathcal{P}},\; S,\; \cdot\bigr)$$
where `L_m e_n = n e_{n-m}` (Witt algebra), `J_{1,1}(c e_n) = \bar{c} e_n`, `D_p^* e_n = e_{pn}`, `S e_n = e_{n+1}`, and `e_m · e_n = e_{m+n}` (pointwise `H^∞(S^1)` product).

Conjugate the **entire** tuple by `U_τ`:
$$\mathcal{T}_\tau := U_\tau \mathcal{T}_0 U_\tau^* = \bigl(H,\; \{L_m^{(\tau)}\},\; J_\tau,\; \{p^{i\tau} D_p^*\},\; \{p^{-i\tau} D_p\},\; S^{(\tau)},\; *_\tau\bigr).$$

**Theorem A (`PROVED`):** For every `τ ∈ ℝ`, `\mathcal{T}_τ` is unitarily isomorphic to `\mathcal{T}_0` and satisfies:
1. `L_0^{(τ)} = L_0` (Cartan / conformal weight unchanged);
2. `T_p^{(m_τ)} = U_τ D_p^* U_τ^* = p^{iτ} D_p^*` (the exact `M_τ` prime transports);
3. `[L_m^{(τ)}, L_n^{(τ)}] = (m - n) L_{m+n}^{(τ)}` (identical Witt relations, and identical `su(1,1)` relations on any `D^+_k`);
4. `(1/p) L_{pm}^{(τ)} T_p^{(m_τ)} = T_p^{(m_τ)} L_m^{(τ)}` (identical prime-cover Witt pullback);
5. `J_τ L_0 J_τ^{-1} = L_0`, `J_τ L_{-1}^{(τ)} J_τ^{-1} = L_{-1}^{(τ)}`, and `J_τ T_p^{(m_τ)} = T_p^{(m_τ)} J_τ` (identical `su(1,1)` compatibility and sewing consistency);
6. The twisted product `e_m *_\tau e_n := ((m+n)/(mn))^{iτ} e_{m+n}` is an associative commutative algebra isomorphic to `H^∞(S^1)` on which `T_p^{(m_τ)}` is an **exact algebra homomorphism** (`T_p(f *_\tau g) = T_p(f) *_\tau T_p(g)`).

**Corollary (`PROVED NO-GO`):** **No purely unitary-invariant relation** among the abstract operators `(L_m, J, T_p, S, *)` on an abstract Hilbert space `H` can distinguish `τ = 0` from `τ ≠ 0`. Abstract Hilbert-space sewing alone **cannot** break the `U_τ` gauge.

---

## 2. Theorem B — Exact Cross-Channel Lock (`PROVED`)

Breaking `U_τ` requires **two structures anchored in the same concrete frame** (removing the `U_τ` basis freedom): the multiplicative prime transports `T_p^{(α)} = α(p) D_p^*` AND an **untwisted additive** structure on the concrete circle `S^1 = ℝ/ℤ` (`z = e^{2πiθ}`). Once any one of the following three untwisted additive structures is fixed in the same frame as `T_p^{(α)}`, `U_τ` is broken immediately:

1. **Untwisted `su(1,1)` ladder `L_{-1}` + sewing at `p = 2, 3` (`PROVED`):** forces `J = J_{1,v}` and `τ = 0` (kills `M_τ` and non-real `F_θ` in the real channel; leaves `{±1}^𝒫`, killed by `(A0)`).
2. **Untwisted circle product `e_m · e_n = e_{m+n}` (`PROVED`, 1 line):** Requiring `T_p^{(α)}` to be a homomorphism of the untwisted pointwise algebra `H^∞(S^1)` gives
   $$T_p^{(α)}(e_1 · e_1) = α(p) e_{2p}, \qquad T_p^{(α)}(e_1) · T_p^{(α)}(e_1) = α(p)^2 e_{2p} \implies α(p) = α(p)^2 \implies α(p) = 1$$
   for every prime `p` (killing `M_τ`, `F_θ`, AND the prime-2 flip `α(2) = -1` in one shot).
3. **Untwisted shift `S` + `(A0)` + `(P1)` (`PROVED`, PR #870 / #871):** forces `α ≡ 1` asymptotically.

**Physical meaning (Number Gravity):** `U_τ` is the global imaginary shift `s ↦ s + iτ` along the critical strip. Pure multiplicative / scale-invariant Hilbert-space sewing is blind to the origin `τ = 0` of the imaginary axis. Pinning `τ = 0` (so the pole sits on the real axis at `s = 1`, `Δ_2 = 2`) is **equivalent** to anchoring the concrete additive circle `S^1 = ℝ/ℤ` against the multiplicative prime covers `z ↦ z^p`.
