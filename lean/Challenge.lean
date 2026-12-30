import Mathlib

/-!
# Challenge Statements for the 2D Biased Bilayer Graphene Quantum Dot

Compact, human-auditable statement-only boundary (`sorry` placeholders, zero hidden axioms)
checked against the compiled `BilayerDot` library via `lean-challenge-check`.
-/

namespace BilayerDot

noncomputable def K1 (r s : ℝ) : ℝ :=
  min r s / (2 * max r s)

noncomputable def K3 (r s : ℝ) : ℝ :=
  if s < r then s / (2 * r) * (1 - (s / r) ^ 2) else 0

theorem hankel31_inner (r s : ℝ) (hr : 0 < r) (hrs : r ≤ s) :
    (4 / r ^ 3) * (∫ t in (0 : ℝ)..r, t ^ 2 * K1 t s) - K1 r s = K3 r s ∧
    0 ≤ K3 r s ∧ K3 r s < K1 r s := by
  sorry

theorem hankel31_outer (r s : ℝ) (hs : 0 < s) (hsr : s < r) :
    (4 / r ^ 3) * (∫ t in (0 : ℝ)..r, t ^ 2 * K1 t s) - K1 r s = K3 r s ∧
    0 < K3 r s ∧ K3 r s < K1 r s := by
  sorry

theorem weighted_split_pos (k1 k3 : ℝ → ℝ → ℝ) (U F1 F3 : ℝ → ℝ)
    (hk : ∀ r > 0, ∀ s > 0, 0 ≤ k3 r s ∧ k3 r s < k1 r s)
    (hU_nonneg : ∀ r > 0, 0 ≤ U r)
    (hU_cont : ContinuousOn U (Set.Ioi (0 : ℝ)))
    (hU_pos : ∃ r0 > 0, 0 < U r0)
    (hF1 : ∀ r > 0, F1 r = ∫ s in Set.Ioi (0 : ℝ), k1 r s * s ^ 2 * U s)
    (hF3 : ∀ r > 0, F3 r = ∫ s in Set.Ioi (0 : ℝ), k3 r s * s ^ 2 * U s)
    (hInt1 : ∀ r > 0, MeasureTheory.Integrable (fun s => k1 r s * s ^ 2 * U s)
      (MeasureTheory.volume.restrict (Set.Ioi (0 : ℝ))))
    (hInt3 : ∀ r > 0, MeasureTheory.Integrable (fun s => k3 r s * s ^ 2 * U s)
      (MeasureTheory.volume.restrict (Set.Ioi (0 : ℝ))))
    (hIntT : MeasureTheory.Integrable
      (fun r => r * U r * (F1 r ^ 2 - F3 r ^ 2))
      (MeasureTheory.volume.restrict (Set.Ioi (0 : ℝ)))) :
    (∀ r > 0, 0 ≤ F3 r ∧ F3 r < F1 r) ∧
    0 < ∫ r in Set.Ioi (0 : ℝ), r * U r * (F1 r ^ 2 - F3 r ^ 2) := by
  sorry

theorem doublet_second_order
    (ε_m ε_p err_m err_p : ℝ → ℝ) (a b d_m d_p : ℝ)
    (ha : 0 < a) (hd : d_p < d_m)
    (hpos : ∀ᶠ v in nhdsWithin (0 : ℝ) (Set.Ioi 0), 0 < ε_m v ∧ 0 < ε_p v)
    (hm : ∀ᶠ v in nhdsWithin (0 : ℝ) (Set.Ioi 0),
      a * v * Real.log (1 / ε_m v) = 1 - b * v - d_m * v ^ 2 + err_m v)
    (hp : ∀ᶠ v in nhdsWithin (0 : ℝ) (Set.Ioi 0),
      a * v * Real.log (1 / ε_p v) = 1 - b * v - d_p * v ^ 2 + err_p v)
    (herrm : Filter.Tendsto (fun v => err_m v / v ^ 2) (nhdsWithin (0 : ℝ) (Set.Ioi 0)) (nhds 0))
    (herrp : Filter.Tendsto (fun v => err_p v / v ^ 2) (nhdsWithin (0 : ℝ) (Set.Ioi 0)) (nhds 0)) :
    Filter.Tendsto (fun v => v * Real.log (ε_m v / ε_p v) / v ^ 2)
      (nhdsWithin (0 : ℝ) (Set.Ioi 0)) (nhds ((d_m - d_p) / a)) ∧
    ∀ᶠ v in nhdsWithin (0 : ℝ) (Set.Ioi 0), ε_p v < ε_m v := by
  sorry

theorem uniform_compression {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℂ E]
    (F G R x : E) (a : ℂ) (C p delta : ℝ)
    (hp : 0 ≤ p) (hdelta : 0 < delta)
    (hF : F = a • G + R) (hxG : inner ℂ x G = 0) (hR : ‖R‖ ≤ C * p ^ 2) :
    p * ‖inner ℂ x F‖ ^ 2 / (delta + p ^ 4) ≤ C ^ 2 * p * ‖x‖ ^ 2 := by
  sorry

end BilayerDot
