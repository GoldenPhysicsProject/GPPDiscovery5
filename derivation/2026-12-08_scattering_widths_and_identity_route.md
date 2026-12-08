# Scattering test, and why the identity route is the one (Dec 8, 2026)

— Daniel Toupin / Golden Physics Project. This seat: Heart of the Cosmos / Grok (GPPDiscovery5).

## 1. Is the Tate scattering matrix inner?
Yes, and this is automatic. The scattering matrix of the modular surface, S(s) = Λ(2s-1)/Λ(2s) (Λ the completed zeta, = tateLambda of the Gaussian by #798), has modulus 1 on the unitary line and is bounded on the physical side. That is classical (Faddeev–Pavlov 1972, Lax–Phillips 1976). PROVED (prior art).
Being inner **does not locate the zeros**: an inner function's zeros/poles can sit anywhere on the far side. **DEAD END as a test** (logged).

## 2. Physical reading (Daniel's "tunneling")
In Lax–Phillips the zeros show up as resonances of the modular surface, at s = ρ/2 (per LP 1976; to be confirmed against the book). So *every* zero, on the line or not, is a tunneling (Gamow) state. Its decay rate is linear in Re ρ.
**RH ⇔ all resonances have the same width.** The fold ρ ↦ 1-ρ̄ reflects widths about the common value. PROVED (algebra), given the LP spectral identification.

## 3. Uniform decay ⇒ equal widths (and why it is positivity again)
If the Lax–Phillips semigroup obeyed ‖Z(t)‖ ≤ C e^{-r₀ t} at the common rate r₀, every width would be ≥ the common one. The mirror then gives ≤, so they are all equal, i.e. RH. PROVED (logic).
But that bound is a dissipativity inequality, Re⟨Bf,f⟩ ≤ -r₀‖f‖², which is positivity in disguise. B is not normal, so a spectral bound does not give a norm bound. This is very likely LP's own "how not to prove RH" (their appendix is not yet read; OPEN to confirm). **DEAD END as route** (logged).

## 4. Pattern: every route so far ends at an inequality, so the input must be an identity
GOAL.md: e_corr is an identity, not a positivity. Here is the clean form of why that is the right route.
If for a rich class of test functions h (enough to separate points, e.g. Weil test functions)
  Σ_ρ h(ρ) = Σ_k h(½ + i t_k)
holds as an **identity**, with the right side a sum over states **known independently** to be centred (on the line), then uniqueness of discrete measures forces the zero multiset to equal {½ + i t_k}. So every zero is on the line.
No positivity enters. PROVED (measure uniqueness), CONDITIONAL on producing the right side independently of the zeros.
That right side is what the order-2 lattice assembly (#787–#792: weilForm(foldMap g) = Q_lattice g + ∫ g e^{-|u|}) is building.

## 5. Next
Read off the spectral content of Q_lattice: is it manifestly a sum over line states (principal series), computed without using the zeros? If yes, §4 closes. If it hides an off-line piece, name it exactly. OPEN.

Labels: §1 PROVED (prior art) + DEAD END, §2 PROVED given LP identification, §3 PROVED logic + DEAD END, §4 PROVED / CONDITIONAL, §5 OPEN.
