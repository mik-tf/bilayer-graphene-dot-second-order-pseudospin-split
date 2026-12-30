import Mathlib

/-!
# Core Analytic Lemmas for the 2D Biased Bilayer Graphene Quantum Dot

This module formalizes:
1. Off-diagonal Hankel kernel identity `K3 = (4/r^3) ∫_0^r t^2 K1(t, s) dt - K1(r, s)`
   in both the inner (`r ≤ s`) and outer (`s < r`) regimes, plus `0 ≤ K3(r, s) < K1(r, s)`.
2. Unconditional positivity of the weighted radial splitting integral `T > 0`.
3. Second-order logarithmic splitting `v * ln(ε_- / ε_+) / v^2 → (d_- - d_+) / a`
   and eventual deeper binding `ε_+ < ε_-`.
4. Uniform orthogonal-complement Birman-Schwinger compression bound in complex inner product spaces.
-/

namespace BilayerDot

noncomputable def K1 (r s : ℝ) : ℝ :=
  min r s / (2 * max r s)

noncomputable def K3 (r s : ℝ) : ℝ :=
  if s < r then s / (2 * r) * (1 - (s / r) ^ 2) else 0

private lemma K3_lt_K1 {r s : ℝ} (hr : 0 < r) (hs : 0 < s) :
    0 ≤ K3 r s ∧ K3 r s < K1 r s := by
  by_cases hsr : s < r
  · have hmin : min r s = s := min_eq_right hsr.le
    have hmax : max r s = r := max_eq_left hsr.le
    have hk1 : K1 r s = s / (2 * r) := by simp [K1, hmin, hmax]
    have hk3 : K3 r s = s / (2 * r) * (1 - (s / r) ^ 2) := by simp [K3, hsr]
    have hsr_lt : s / r < 1 := (div_lt_one hr).mpr hsr
    have hsr_pos : 0 < s / r := div_pos hs hr
    have hsq_pos : 0 < (s / r) ^ 2 := sq_pos_of_pos hsr_pos
    have hsq_lt : (s / r) ^ 2 < 1 := by nlinarith
    have hbase : 0 < s / (2 * r) := by positivity
    refine ⟨?_, ?_⟩
    · rw [hk3]
      exact mul_nonneg hbase.le (by linarith)
    · rw [hk3, hk1]
      nlinarith
  · have hrs : r ≤ s := not_lt.mp hsr
    have hmin : min r s = r := min_eq_left hrs
    have hmax : max r s = s := max_eq_right hrs
    have hk1 : K1 r s = r / (2 * s) := by simp [K1, hmin, hmax]
    have hk3 : K3 r s = 0 := by simp [K3, hsr]
    rw [hk3, hk1]
    exact ⟨le_rfl, by positivity⟩

theorem hankel31_inner (r s : ℝ) (hr : 0 < r) (hrs : r ≤ s) :
    (4 / r ^ 3) * (∫ t in (0 : ℝ)..r, t ^ 2 * K1 t s) - K1 r s = K3 r s ∧
    0 ≤ K3 r s ∧ K3 r s < K1 r s := by
  have hs : 0 < s := lt_of_lt_of_le hr hrs
  have hnot : ¬ (s < r) := not_lt.mpr hrs
  have hk3 : K3 r s = 0 := by simp [K3, hnot]
  have hk1 : K1 r s = r / (2 * s) := by
    simp [K1, min_eq_left hrs, max_eq_right hrs]
  have hint_congr : (∫ t in (0 : ℝ)..r, t ^ 2 * K1 t s) =
      ∫ t in (0 : ℝ)..r, (2 * s)⁻¹ * t ^ 3 := by
    refine intervalIntegral.integral_congr ?_
    intro t ht
    rw [Set.uIcc_of_le hr.le] at ht
    have hts : t ≤ s := ht.2.trans hrs
    simp only [K1, min_eq_left hts, max_eq_right hts]
    ring
  have hint_eval : (∫ t in (0 : ℝ)..r, t ^ 2 * K1 t s) = r ^ 4 / (8 * s) := by
    rw [hint_congr, intervalIntegral.integral_const_mul, integral_pow]
    ring
  have heq : (4 / r ^ 3) * (∫ t in (0 : ℝ)..r, t ^ 2 * K1 t s) - K1 r s = K3 r s := by
    rw [hint_eval, hk1, hk3]
    have hr_ne : r ≠ 0 := hr.ne'
    have hs_ne : s ≠ 0 := hs.ne'
    field_simp [hr_ne, hs_ne]
    ring
  exact ⟨heq, K3_lt_K1 hr hs⟩

theorem hankel31_outer (r s : ℝ) (hs : 0 < s) (hsr : s < r) :
    (4 / r ^ 3) * (∫ t in (0 : ℝ)..r, t ^ 2 * K1 t s) - K1 r s = K3 r s ∧
    0 < K3 r s ∧ K3 r s < K1 r s := by
  have hr : 0 < r := lt_trans hs hsr
  have hcont : Continuous (fun t : ℝ => t ^ 2 * K1 t s) := by
    refine (continuous_pow 2).mul ?_
    refine Continuous.div (continuous_id.min continuous_const)
      (continuous_const.mul (continuous_id.max continuous_const)) ?_
    intro t
    have hmax : 0 < max t s := lt_of_lt_of_le hs (le_max_right t s)
    exact mul_ne_zero two_ne_zero hmax.ne'
  have hi1 : IntervalIntegrable (fun t => t ^ 2 * K1 t s) MeasureTheory.volume 0 s :=
    hcont.intervalIntegrable 0 s
  have hi2 : IntervalIntegrable (fun t => t ^ 2 * K1 t s) MeasureTheory.volume s r :=
    hcont.intervalIntegrable s r
  have hsplit : (∫ t in (0 : ℝ)..r, t ^ 2 * K1 t s) =
      (∫ t in (0 : ℝ)..s, t ^ 2 * K1 t s) + (∫ t in s..r, t ^ 2 * K1 t s) :=
    (intervalIntegral.integral_add_adjacent_intervals hi1 hi2).symm
  have hp1 : (∫ t in (0 : ℝ)..s, t ^ 2 * K1 t s) = s ^ 3 / 8 := by
    have hcongr : (∫ t in (0 : ℝ)..s, t ^ 2 * K1 t s) =
        ∫ t in (0 : ℝ)..s, (2 * s)⁻¹ * t ^ 3 := by
      refine intervalIntegral.integral_congr ?_
      intro t ht
      rw [Set.uIcc_of_le hs.le] at ht
      simp only [K1, min_eq_left ht.2, max_eq_right ht.2]
      ring
    rw [hcongr, intervalIntegral.integral_const_mul, integral_pow]
    have hs_ne : s ≠ 0 := hs.ne'
    field_simp [hs_ne]
    ring
  have hp2 : (∫ t in s..r, t ^ 2 * K1 t s) = s * (r ^ 2 - s ^ 2) / 4 := by
    have hcongr : (∫ t in s..r, t ^ 2 * K1 t s) =
        ∫ t in s..r, (s / 2) * t ^ 1 := by
      refine intervalIntegral.integral_congr ?_
      intro t ht
      rw [Set.uIcc_of_le hsr.le] at ht
      have hst : s ≤ t := ht.1
      have hmin : min t s = s := min_eq_right hst
      have hmax : max t s = t := max_eq_left hst
      have ht_pos : 0 < t := lt_of_lt_of_le hs hst
      simp only [K1, hmin, hmax, pow_one]
      field_simp [ht_pos.ne']
    rw [hcongr, intervalIntegral.integral_const_mul, integral_pow]
    ring
  have hk1 : K1 r s = s / (2 * r) := by
    simp [K1, min_eq_right hsr.le, max_eq_left hsr.le]
  have hk3 : K3 r s = s / (2 * r) * (1 - (s / r) ^ 2) := by
    simp [K3, hsr]
  have heq : (4 / r ^ 3) * (∫ t in (0 : ℝ)..r, t ^ 2 * K1 t s) - K1 r s = K3 r s := by
    rw [hsplit, hp1, hp2, hk1, hk3]
    have hr_ne : r ≠ 0 := hr.ne'
    field_simp [hr_ne]
    ring
  have hsr_lt : s / r < 1 := (div_lt_one hr).mpr hsr
  have hsr_pos : 0 < s / r := div_pos hs hr
  have hsq_pos : 0 < (s / r) ^ 2 := sq_pos_of_pos hsr_pos
  have hsq_lt : (s / r) ^ 2 < 1 := by nlinarith
  have hk3_pos : 0 < K3 r s := by
    rw [hk3]
    exact mul_pos (by positivity) (by linarith)
  exact ⟨heq, hk3_pos, (K3_lt_K1 hr hs).2⟩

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
  have hF_prop : ∀ r > 0, 0 ≤ F3 r ∧ F3 r < F1 r := by
    intro r hr
    have hF3_nn : 0 ≤ ∫ s in Set.Ioi (0 : ℝ), k3 r s * s ^ 2 * U s := by
      refine MeasureTheory.setIntegral_nonneg measurableSet_Ioi ?_
      intro s hs
      have hk3 := (hk r hr s hs).1
      have hus := hU_nonneg s hs
      positivity
    have hdiff_int : MeasureTheory.IntegrableOn
        (fun s => (k1 r s - k3 r s) * s ^ 2 * U s) (Set.Ioi (0 : ℝ)) := by
      have hsub : MeasureTheory.IntegrableOn
          (fun s => k1 r s * s ^ 2 * U s - k3 r s * s ^ 2 * U s) (Set.Ioi (0 : ℝ)) :=
        (hInt1 r hr).sub (hInt3 r hr)
      refine hsub.congr_fun (fun s _ => ?_) measurableSet_Ioi
      dsimp
      ring
    have hdiff_pos : 0 < ∫ s in Set.Ioi (0 : ℝ), (k1 r s - k3 r s) * s ^ 2 * U s := by
      rcases hU_pos with ⟨r0, hr0, hUr0⟩
      have hcont_at : ContinuousAt U r0 :=
        (hU_cont.continuousWithinAt hr0).continuousAt (isOpen_Ioi.mem_nhds hr0)
      have hev : ∀ᶠ x in nhds r0, x ∈ Set.Ioi (0 : ℝ) ∧ 0 < U x :=
        (isOpen_Ioi.eventually_mem hr0).and (hcont_at.eventually (isOpen_Ioi.mem_nhds hUr0))
      rcases Metric.eventually_nhds_iff.mp hev with ⟨δ, hδ_pos, hball⟩
      have hsub : Metric.ball r0 δ ⊆
          Function.support (fun s => (k1 r s - k3 r s) * s ^ 2 * U s) ∩ Set.Ioi (0 : ℝ) := by
        intro s hs_ball
        have hm := hball hs_ball
        have hlt := (hk r hr s hm.1).2
        have hpos_val : 0 < (k1 r s - k3 r s) * s ^ 2 * U s := by
          have hs_pos : 0 < s := hm.1
          have h1 : 0 < k1 r s - k3 r s := sub_pos.mpr hlt
          have h2 : 0 < s ^ 2 := sq_pos_of_pos hs_pos
          exact mul_pos (mul_pos h1 h2) hm.2
        exact ⟨ne_of_gt hpos_val, hm.1⟩
      have hvol_pos : 0 < MeasureTheory.volume (Metric.ball r0 δ) :=
        Metric.isOpen_ball.measure_pos MeasureTheory.volume ⟨r0, Metric.mem_ball_self hδ_pos⟩
      have hsupp_pos : 0 < MeasureTheory.volume
          (Function.support (fun s => (k1 r s - k3 r s) * s ^ 2 * U s) ∩ Set.Ioi (0 : ℝ)) :=
        lt_of_lt_of_le hvol_pos (MeasureTheory.measure_mono hsub)
      have hae : ∀ᵐ s ∂(MeasureTheory.volume.restrict (Set.Ioi (0 : ℝ))),
          0 ≤ (k1 r s - k3 r s) * s ^ 2 * U s := by
        refine MeasureTheory.ae_restrict_of_forall_mem measurableSet_Ioi ?_
        intro s hs
        have hlt := (hk r hr s hs).2
        have hus := hU_nonneg s hs
        have h1 : 0 ≤ k1 r s - k3 r s := sub_nonneg.mpr hlt.le
        positivity
      exact (MeasureTheory.setIntegral_pos_iff_support_of_nonneg_ae hae hdiff_int).mpr hsupp_pos
    have hdiff_eq :
        (∫ s in Set.Ioi (0 : ℝ), (k1 r s - k3 r s) * s ^ 2 * U s) =
        (∫ s in Set.Ioi (0 : ℝ), k1 r s * s ^ 2 * U s) -
        (∫ s in Set.Ioi (0 : ℝ), k3 r s * s ^ 2 * U s) := by
      have heq_fn : (fun s => (k1 r s - k3 r s) * s ^ 2 * U s) =
          (fun s => k1 r s * s ^ 2 * U s - k3 r s * s ^ 2 * U s) := by
        ext s; ring
      rw [heq_fn, MeasureTheory.integral_sub (hInt1 r hr) (hInt3 r hr)]
    rw [hF1 r hr, hF3 r hr]
    exact ⟨hF3_nn, sub_pos.mp (hdiff_eq ▸ hdiff_pos)⟩
  refine ⟨hF_prop, ?_⟩
  rcases hU_pos with ⟨r0, hr0, hUr0⟩
  have hcont_at : ContinuousAt U r0 :=
    (hU_cont.continuousWithinAt hr0).continuousAt (isOpen_Ioi.mem_nhds hr0)
  have hev : ∀ᶠ x in nhds r0, x ∈ Set.Ioi (0 : ℝ) ∧ 0 < U x :=
    (isOpen_Ioi.eventually_mem hr0).and (hcont_at.eventually (isOpen_Ioi.mem_nhds hUr0))
  rcases Metric.eventually_nhds_iff.mp hev with ⟨δ, hδ_pos, hball⟩
  let g : ℝ → ℝ := fun r => r * U r * (F1 r ^ 2 - F3 r ^ 2)
  have hsub : Metric.ball r0 δ ⊆ Function.support g ∩ Set.Ioi (0 : ℝ) := by
    intro r hr_ball
    have hm := hball hr_ball
    have hF := hF_prop r hm.1
    have hsq_pos : 0 < F1 r ^ 2 - F3 r ^ 2 := by nlinarith [hF.1, hF.2]
    have hg_pos : 0 < g r := mul_pos (mul_pos hm.1 hm.2) hsq_pos
    exact ⟨ne_of_gt hg_pos, hm.1⟩
  have hvol_pos : 0 < MeasureTheory.volume (Metric.ball r0 δ) :=
    Metric.isOpen_ball.measure_pos MeasureTheory.volume ⟨r0, Metric.mem_ball_self hδ_pos⟩
  have hsupp_pos : 0 < MeasureTheory.volume (Function.support g ∩ Set.Ioi (0 : ℝ)) :=
    lt_of_lt_of_le hvol_pos (MeasureTheory.measure_mono hsub)
  have hae : ∀ᵐ r ∂(MeasureTheory.volume.restrict (Set.Ioi (0 : ℝ))), 0 ≤ g r := by
    refine MeasureTheory.ae_restrict_of_forall_mem measurableSet_Ioi ?_
    intro r hr
    have hF := hF_prop r hr
    have hsq_nn : 0 ≤ F1 r ^ 2 - F3 r ^ 2 := by nlinarith [hF.1, hF.2]
    exact mul_nonneg (mul_nonneg hr.le (hU_nonneg r hr)) hsq_nn
  exact (MeasureTheory.setIntegral_pos_iff_support_of_nonneg_ae hae hIntT).mpr hsupp_pos

theorem weighted_split_pos_K (U F1 F3 : ℝ → ℝ)
    (hU_nonneg : ∀ r > 0, 0 ≤ U r)
    (hU_cont : ContinuousOn U (Set.Ioi (0 : ℝ)))
    (hU_pos : ∃ r0 > 0, 0 < U r0)
    (hF1 : ∀ r > 0, F1 r = ∫ s in Set.Ioi (0 : ℝ), K1 r s * s ^ 2 * U s)
    (hF3 : ∀ r > 0, F3 r = ∫ s in Set.Ioi (0 : ℝ), K3 r s * s ^ 2 * U s)
    (hInt1 : ∀ r > 0, MeasureTheory.IntegrableOn (fun s => K1 r s * s ^ 2 * U s) (Set.Ioi (0 : ℝ)))
    (hInt3 : ∀ r > 0, MeasureTheory.IntegrableOn (fun s => K3 r s * s ^ 2 * U s) (Set.Ioi (0 : ℝ)))
    (hIntT : MeasureTheory.IntegrableOn
      (fun r => r * U r * (F1 r ^ 2 - F3 r ^ 2)) (Set.Ioi (0 : ℝ))) :
    (∀ r > 0, 0 ≤ F3 r ∧ F3 r < F1 r) ∧
    0 < ∫ r in Set.Ioi (0 : ℝ), r * U r * (F1 r ^ 2 - F3 r ^ 2) :=
  weighted_split_pos K1 K3 U F1 F3 (fun _ hr _ hs => K3_lt_K1 hr hs) hU_nonneg hU_cont hU_pos
    hF1 hF3 hInt1 hInt3 hIntT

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
  have hv_pos : ∀ᶠ v in nhdsWithin (0 : ℝ) (Set.Ioi 0), (0 : ℝ) < v := self_mem_nhdsWithin
  have hlim_rhs : Filter.Tendsto
      (fun v => (d_m - d_p) / a + (err_p v / v ^ 2 - err_m v / v ^ 2) / a)
      (nhdsWithin (0 : ℝ) (Set.Ioi 0)) (nhds ((d_m - d_p) / a)) := by
    have herr_diff : Filter.Tendsto (fun v => (err_p v / v ^ 2 - err_m v / v ^ 2) / a)
        (nhdsWithin (0 : ℝ) (Set.Ioi 0)) (nhds ((0 - 0) / a)) :=
      (herrp.sub herrm).div_const a
    have h0 : (d_m - d_p) / a + (0 - 0) / a = (d_m - d_p) / a := by ring
    simpa [h0] using tendsto_const_nhds.add herr_diff
  have heq_ev : ∀ᶠ v in nhdsWithin (0 : ℝ) (Set.Ioi 0),
      v * Real.log (ε_m v / ε_p v) / v ^ 2 =
      (d_m - d_p) / a + (err_p v / v ^ 2 - err_m v / v ^ 2) / a := by
    filter_upwards [hv_pos, hpos, hm, hp] with v hv ⟨hm_pos, hp_pos⟩ hmeq hpeq
    have hlog : Real.log (ε_m v / ε_p v) = Real.log (1 / ε_p v) - Real.log (1 / ε_m v) := by
      rw [Real.log_div hm_pos.ne' hp_pos.ne', one_div, one_div, Real.log_inv, Real.log_inv]
      ring
    have hmul : a * v * Real.log (ε_m v / ε_p v) =
        (d_m - d_p) * v ^ 2 + (err_p v - err_m v) := by
      rw [hlog]
      linarith
    have ha_ne : a ≠ 0 := ha.ne'
    have hv_ne : v ≠ 0 := hv.ne'
    field_simp [ha_ne, hv_ne]
    nlinarith [hmul]
  have hlim : Filter.Tendsto (fun v => v * Real.log (ε_m v / ε_p v) / v ^ 2)
      (nhdsWithin (0 : ℝ) (Set.Ioi 0)) (nhds ((d_m - d_p) / a)) :=
    hlim_rhs.congr' (heq_ev.mono fun _ h => h.symm)
  have hev_gt : ∀ᶠ v in nhdsWithin (0 : ℝ) (Set.Ioi 0), ε_p v < ε_m v := by
    have hpos_lim : (0 : ℝ) < (d_m - d_p) / a := div_pos (sub_pos.mpr hd) ha
    have hev_pos := hlim.eventually (Ioi_mem_nhds hpos_lim)
    filter_upwards [hv_pos, hpos, hev_pos] with v hv ⟨hm_pos, hp_pos⟩ hratio
    have hv2_pos : 0 < v ^ 2 := sq_pos_of_pos hv
    have hlog_pos : 0 < Real.log (ε_m v / ε_p v) := by
      have h1 : 0 < v * Real.log (ε_m v / ε_p v) := (div_pos_iff_of_pos_right hv2_pos).mp hratio
      exact (mul_pos_iff_of_pos_left hv).mp h1
    have hdiv_gt : 1 < ε_m v / ε_p v := (Real.log_pos_iff (div_pos hm_pos hp_pos).le).mp hlog_pos
    exact (one_lt_div hp_pos).mp hdiv_gt
  exact ⟨hlim, hev_gt⟩

theorem uniform_compression {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℂ E]
    (F G R x : E) (a : ℂ) (C p delta : ℝ)
    (hp : 0 ≤ p) (hdelta : 0 < delta)
    (hF : F = a • G + R) (hxG : inner ℂ x G = 0) (hR : ‖R‖ ≤ C * p ^ 2) :
    p * ‖inner ℂ x F‖ ^ 2 / (delta + p ^ 4) ≤ C ^ 2 * p * ‖x‖ ^ 2 := by
  rcases eq_or_lt_of_le hp with rfl | hp_pos
  · simp
  · have h_inner : inner ℂ x F = inner ℂ x R := by
      rw [hF, inner_add_right, inner_smul_right, hxG, mul_zero, zero_add]
    have h_cs : ‖inner ℂ x R‖ ≤ ‖x‖ * ‖R‖ := norm_inner_le_norm x R
    have h_cs2 : ‖inner ℂ x F‖ ≤ ‖x‖ * (C * p ^ 2) := by
      rw [h_inner]
      exact h_cs.trans (mul_le_mul_of_nonneg_left hR (norm_nonneg x))
    have h_sq : ‖inner ℂ x F‖ ^ 2 ≤ (‖x‖ * (C * p ^ 2)) ^ 2 := by
      have h1 : 0 ≤ ‖inner ℂ x F‖ := norm_nonneg _
      have h2 : 0 ≤ ‖x‖ * (C * p ^ 2) := h1.trans h_cs2
      nlinarith
    have hp4_pos : 0 < p ^ 4 := pow_pos hp_pos 4
    have hden_lb : p ^ 4 < delta + p ^ 4 := by linarith
    have hnum_nn : 0 ≤ p * ‖inner ℂ x F‖ ^ 2 := by positivity
    have hstep1 : p * ‖inner ℂ x F‖ ^ 2 / (delta + p ^ 4) ≤ p * ‖inner ℂ x F‖ ^ 2 / p ^ 4 :=
      div_le_div_of_nonneg_left hnum_nn hp4_pos hden_lb.le
    have hstep2 : p * ‖inner ℂ x F‖ ^ 2 / p ^ 4 ≤ p * (‖x‖ * (C * p ^ 2)) ^ 2 / p ^ 4 := by
      refine div_le_div_of_nonneg_right ?_ hp4_pos.le
      exact mul_le_mul_of_nonneg_left h_sq hp
    have h_eq : p * (‖x‖ * (C * p ^ 2)) ^ 2 / p ^ 4 = C ^ 2 * p * ‖x‖ ^ 2 := by
      have hp_ne : p ≠ 0 := hp_pos.ne'
      field_simp [hp_ne]
    exact hstep1.trans (hstep2.trans_eq h_eq)

end BilayerDot
