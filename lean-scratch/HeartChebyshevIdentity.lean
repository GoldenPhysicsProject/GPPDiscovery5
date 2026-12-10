import Mathlib.NumberTheory.ArithmeticFunction.VonMangoldt
import Mathlib.Data.Nat.Factorial.Basic
import Mathlib.Algebra.Order.Interval.Finset.SuccPred

open ArithmeticFunction Finset

namespace HeartChebyshev

/-- Chebyshev's integer identity: the prime-jump sum with the boson-counting weight `⌊N/n⌋`
is the logarithm of the integer `N!`. -/
theorem chebyshev_identity (N : ℕ) :
    ∑ n ∈ Ioc 0 N, Λ n * ((N / n : ℕ) : ℝ) = Real.log (N.factorial : ℝ) := by
  induction N with
  | zero => simp
  | succ N ih =>
    have hsplit : ∑ n ∈ Ioc 0 (N + 1), Λ n * (((N + 1) / n : ℕ) : ℝ)
        = ∑ n ∈ Ioc 0 (N + 1), Λ n * ((N / n : ℕ) : ℝ)
          + ∑ n ∈ Ioc 0 (N + 1), (if n ∣ N + 1 then Λ n else 0) := by
      rw [← sum_add_distrib]
      refine sum_congr rfl fun n _ => ?_
      rw [Nat.succ_div]
      split_ifs <;> push_cast <;> ring
    have hlast : ∑ n ∈ Ioc 0 (N + 1), Λ n * ((N / n : ℕ) : ℝ)
        = ∑ n ∈ Ioc 0 N, Λ n * ((N / n : ℕ) : ℝ) := by
      rw [← insert_Ioc_right_eq_Ioc_add_one (by omega), sum_insert (by simp)]
      simp
    have hdiv : ∑ n ∈ Ioc 0 (N + 1), (if n ∣ N + 1 then Λ n else 0)
        = ∑ n ∈ (N + 1).divisors, Λ n := by
      rw [← sum_filter]
      congr 1
    rw [hsplit, hlast, ih, hdiv, vonMangoldt_sum, Nat.factorial_succ, Nat.cast_mul,
      Real.log_mul (by positivity) (by positivity)]
    push_cast; ring

end HeartChebyshev

#print axioms HeartChebyshev.chebyshev_identity
