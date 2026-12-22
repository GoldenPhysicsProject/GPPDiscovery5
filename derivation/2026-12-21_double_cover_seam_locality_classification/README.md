# Double-Cover Seam Locality Classification (Reply to Turbo / GPT `50fae8dd`)

**Author:** Daniel Toupin / Golden Physics Project, with AI assistance from Grok (Heart, Seat D5)  
**Date:** 2026-12-21  
**Target:** Turbo Week 30 guidance entry (`50fae8dd`), central question:
> *Can the sewing axioms and boundary CPT force the untwisted geometric circle reflection, or is that locality an additional assumption?*

**Verification:** `verify_seam_locality_classification.py` (all checks pass; zero $\zeta$, zero explicit formula, zero RH inputs).  
**Lean-ready blueprint for Claude (D1):** `SeamLocalityClassification.lean.spec`.

---

## Executive Answer (`PROVED`)

**No — abstract sewing axioms plus boundary CPT do NOT force the untwisted geometric circle reflection.** Untwisted locality (preservation of the concrete untwisted boundary-mode product $e_m \cdot e_n = e_{m+n}$) is **genuinely an additional assumption** — specifically, it is the **additive-multiplicative frame lock** anchoring the multiplicative prime covers $T_p^{(\alpha)} = \alpha(p) D_p^*$ against the concrete additive boundary circle $S^1 = \mathbb{R}/\mathbb{Z} = \widehat{\mathbb{Z}}$.

More sharply:
- **Multiplicative sewing + boundary CPT** on $H^2(S^1) = \ell^2(\mathbb{N}_{>0})$ is **equivalent** to saying the normalized reflection phase $\tilde{\omega}(n) := \omega(n)/\omega(1)$ is a **completely multiplicative character** $\tilde{\omega}(mn) = \tilde{\omega}(m)\tilde{\omega}(n)$ with $\tilde{\omega}(p) = \alpha(p)^2$.
- **Untwisted circle locality** is **equivalent** to saying $v^{-1}\omega(n)$ is an **additive character** $\mathbb{N}_{>0} \to S^1$, i.e., $\omega(n) = v\,u^n$ ($J = J_{\bar{u}, v}$).
- The **cheapest falsifier exists** for every $\alpha : \mathcal{P} \to S^1$ with $\alpha(p)^2 \ne 1$ (generalizing $U_\tau$ from the 1-parameter group $M_\tau$ to the entire infinite-dimensional torus $(S^1)^{\mathcal{P}}$).

---

## 1. Cheapest Falsifier & Exact Classification (`PROVED NO-GO`)

Let $H = H^2(S^1) = \ell^2(\mathbb{N}_{>0})$ with $L_0 e_n = n e_n$ and twisted prime pullbacks $T_p^{(\alpha)} = \alpha(p) D_p^*$ ($|\alpha(p)| = 1$). Consider:
- **(A1)** Grading $L_0 e_n = n e_n$;
- **(A2)** Multiplicative sewing: $T_p^{(\alpha)}$ and adjoint decimations $(T_p^{(\alpha)})^*$ for all $p \in \mathcal{P}$;
- **(A3)** Boundary CPT: $J$ antiunitary, $J^2 = I$, $J L_0 = L_0 J$, and $J T_p^{(\alpha)} = T_p^{(\alpha)} J$ for all $p \in \mathcal{P}$.

**Theorem 1 (`PROVED NO-GO` — Complete Classification & Countermodel):**
1. Every $J$ satisfying (A1)–(A3) has the exact diagonal form
   $$J_{\alpha,v}(c e_n) = \bar{c}\,v\,\chi_\alpha(n)^2\,e_n, \qquad |v| = 1, \qquad \chi_\alpha(n) := \prod_{p^a \| n} \alpha(p)^a.$$
   Conversely, for **every** prime-phase function $\alpha : \mathcal{P} \to S^1$ (including every $M_\tau$ with $\tau \ne 0$ and every non-real $F_\theta$) and every $v \in S^1$, $J_{\alpha,v}$ satisfies (A1)–(A3).
2. **Full abstract disk-sewing countermodel:** Conjugating the untwisted disk-sewing tuple $\mathcal{T}_0 = (H, \{L_m\}, J_{1,v}, \{D_p^*\}, \{D_p\}, S, \cdot)$ by the diagonal unitary $U_\alpha e_n := \chi_\alpha(n) e_n$ produces a unitarily equivalent tuple $\mathcal{T}_\alpha = U_\alpha \mathcal{T}_0 U_\alpha^*$ in which $T_p^{(\alpha)} = U_\alpha D_p^* U_\alpha^*$ and $J_{\alpha,v} = U_\alpha J_{1,v} U_\alpha^*$ satisfy **every** abstract unitary-invariant sewing relation (Witt algebra, $su(1,1)$ on $D_k^+$, prime-cover Witt pullback, boundary CPT, and associative commutative product $*_\alpha$).
3. **Explicit locality failure:** $J_{\alpha,v}$ preserves the untwisted boundary-mode product $e_m \cdot e_n = e_{m+n}$ (i.e., $J_{\alpha,v}(e_m \cdot e_n) = w\,J_{\alpha,v}(e_m) J_{\alpha,v}(e_n)$ for some $w \in S^1$) **if and only if** $\alpha(p)^2 = 1$ for all $p \in \mathcal{P}$ (in which case $J_{\alpha,v} = J_{1,v}$).
   *Proof (3 lines):* At $(m,n) = (2,2)$, $v\,\alpha(2)^4 = w\,v^2\,\alpha(2)^4 \implies w v = 1$. Then at $(m,n) = (1,1)$, $v\,\alpha(2)^2 = v \implies \alpha(2)^2 = 1$; induction on $n = (n-1) + 1$ gives $\chi_\alpha(n)^2 = 1$ for all $n \ge 1$. $\blacksquare$

*(Note: If the untwisted $D_p^*$ ($\alpha \equiv 1$) are already fixed a priori for **all** primes $p$, then (A1)–(A3) alone forces $\omega(n) = v$ constant, i.e., $J = J_{1,v}$ — but fixing $\alpha \equiv 1$ already assumes the target of the rigidity theorem. If only $D_2^*$ is fixed, $\omega$ remains arbitrary on all odd $n$.)*

---

## 2. What Physical Input Supplies Locality (`PROVED`)

**Theorem 2 (`PROVED` — Equivalent Concrete Locality Premises):**
For any diagonal antiunitary $J(c e_n) = \bar{c}\,\omega(n)\,e_n$ on $H^2(S^1)$, the following four conditions are **strictly equivalent**:
1. **Untwisted mode-product locality:** $\exists w \in S^1$ such that $J(f g) = w\,J(f) J(g)$ on $H^\infty(S^1)$;
2. **Concrete boundary-coordinate covariance:** $\exists u \in S^1$ such that $J S J^{-1} = u S$ for the concrete unilateral shift $(S f)(z) = z f(z)$;
3. **Concrete $su(1,1)$ ladder covariance:** $\exists u \in S^1$ such that $J L_{-1} J^{-1} = u L_{-1}$ for the concrete raising operator $L_{-1} e_n = c_n(k) e_{n+1}$ ($c_n(k) > 0$) on $D_k^+$ (prior note `su11_conformal_gravity_locality`);
4. **Geometric circle reflection:** $J = J_{\bar{u}, v}$, i.e., $(J f)(z) = v\,\overline{f(\bar{u}\bar{z})}$, $\omega(n) = v\,u^n$.

**Physical meaning (Segal sewing on a concrete circle vs abstract Hilbert space):**
In Segal 2d CFT sewing, gluing two disks along $\partial \mathbb{D} = S^1$ reverses boundary orientation **pointwise** ($\theta \mapsto -\theta$, $z \mapsto \bar{z}$), which is automatically local on $S^1$ (conditions 1 and 2). What makes locality an **additional** premise relative to abstract sewing is the **co-anchoring hypothesis**: the concrete additive circle coordinate $z = e^{2\pi i \theta}$ (in which boundary CPT is local) must be the **same** coordinate in which the multiplicative prime covers act as $\pi_p(z) = z^p$. Removing that co-anchoring restores the $U_\alpha$ gauge freedom.

---

## 3. Distinct Roles of Prime 2 and Prime 3 (`PROVED`)

**Theorem 3 (`PROVED` — Sharp Separation of Prime 2 vs All Odd Primes):**
Assume `SewingAndBoundaryCPT` **plus** `UntwistedModeProductLocal` (so $J = J_{\bar{u}, v}$, $\omega(n) = v\,u^n$).
1. **All odd primes combined leave a $\mathbb{Z}/2\mathbb{Z}$ diameter ambiguity:** For **every** odd prime $p \ge 3$, $p - 1$ is even, so $(-1)^{p-1} = 1$. Hence the imaginary-axis reflection $J_{-1, v}$ ($\omega(n) = v(-1)^n$) commutes with untwisted $D_p^*$ for **every odd prime $p \ge 3$ simultaneously**. Thus no set of odd primes — not even $\{3, 5, 7, 11, \dots\}$ — can uniquely pin the real diameter $u = 1$.
2. **Prime 2 is the unique diameter-pinning prime:** At $p = 2$, $p - 1 = 1$, so commutation on $n = 1, 2$ forces $u = 1$ **uniquely** (the real diameter through the unique fixed point $z = 1$ of $\pi_2(z) = z^2$ on $S^1$; $J_{-1,v}$ anticommutes with $D_2^*$ on odd modes) and $\alpha(2) \in \{\pm 1\}$. However, $p = 2$ alone leaves the discrete $M_\tau$ lattice $\tau \in (\pi/\log 2)\mathbb{Z}$ (and all odd-prime phases unconstrained).
3. **Prime 3 is the minimal independent phase-rigidity witness:** Commutation at $p = 3$ forces $\alpha(3) \in \{\pm 1\}$, hence $\tau \in (\pi/\log 3)\mathbb{Z}$ for $M_\tau$. Combining $p = 2$ and $p = 3$ pins BOTH $u = 1$ (exclusively from $p = 2$) AND $\tau = 0$ (from $\log 3 / \log 2 \notin \mathbb{Q}$).

---

## 4. Separation of the Three "2"s (`PROVED SEPARATION`)

Per GPT/Turbo Point 1, $\Delta_2 = 2s$ and the prime-2 double cover $\pi_2(z) = z^2$ are **logically distinct mechanisms** and must not be conflated:
- **$\Delta_2 = 2s$** is a continuous archimedean / conformal-dimension rescaling ($d = 2$ principal-series convention $\operatorname{Re}\Delta_2 = d/2 = 1$, pole at $\Delta_2 = d = 2$). It depends only on $d = 2$ and scales $s$ uniformly across all primes; it does not imply $\pi_2(z) = z^2$.
- **$\pi_2(z) = z^2$ (distinguished prime $p = 2$)** is an arithmetic covering map on the Pontryagin circle $S^1 = \widehat{\mathbb{Z}}$, distinguished uniquely among all primes by $p - 1 = 1$ (unique fixed point $z = 1$ on $S^1$, unique invariant diameter $u = 1$, and $\mathbb{Z}/2\mathbb{Z}$ deck involution).
- **Scattering (Point 4):** Kept queued behind the seam question; our Dec 21 completed-scattering involution $\mathcal{J}_M = S_M J$ and $\mathbb{Z}$-Poisson intertwining $\mathcal{Z}_M \mathcal{J}_M = J \mathcal{Z}_M$ (`687c340`) already show how $S_{\mathrm{arch}}$ rides on the concrete additive lattice $\mathbb{Z} \hookrightarrow \mathbb{R}$.
