/-
  AsymptoticHermiteBridge.lean
  Theoreme asymptotique pur : passage du fini (0 <= n < N0) a l'infini (forall n : Nat)
  Lean 4 pur (0 Mathlib, 0 sorryAx, 100% ASCII)
  Auteur : Mohamed Ghali
-/

namespace RiemannAsymptoticBridge

def HermitePerturbationSafe (err : Nat → Nat) (margin : Nat) (n : Nat) : Prop :=
  err n < margin

theorem infinite_tail_hyperbolicity
    (err : Nat → Nat)
    (margin N0 : Nat)
    (h_threshold : err N0 < margin)
    (h_monotone_tail : ∀ n : Nat, N0 ≤ n → err n ≤ err N0) :
    ∀ n : Nat, N0 ≤ n → HermitePerturbationSafe err margin n := by
  intro n hn
  unfold HermitePerturbationSafe
  exact Nat.lt_of_le_of_lt (h_monotone_tail n hn) h_threshold

theorem universal_all_shifts_hyperbolic
    (err : Nat → Nat)
    (margin N0 : Nat)
    (h_finite_cert : ∀ n : Nat, n < N0 → HermitePerturbationSafe err margin n)
    (h_threshold : err N0 < margin)
    (h_monotone_tail : ∀ n : Nat, N0 ≤ n → err n ≤ err N0) :
    ∀ n : Nat, HermitePerturbationSafe err margin n := by
  intro n
  by_cases h_lt : n < N0
  · exact h_finite_cert n h_lt
  · have h_ge : N0 ≤ n := Nat.le_of_not_lt h_lt
    exact infinite_tail_hyperbolicity err margin N0 h_threshold h_monotone_tail n h_ge

#print axioms infinite_tail_hyperbolicity
#print axioms universal_all_shifts_hyperbolic

end RiemannAsymptoticBridge
