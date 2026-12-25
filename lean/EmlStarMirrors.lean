/-
Third-party material
====================
Adapted from A. Odrzywołek's Lean development in https://github.com/VA00/SymbolicRegressionPackage,
revision c3d890ee844146b48bf951261ac5a3fc8a51bfae, directory EML_toolkit/EML_lean_proofs:
* EML/Complex/Semantics.lean: `XC`, `EMLop`, `evalX`;
* EML/Basic.lean: `Term`, and the strict evaluation that `strictE` follows.
Changes: shortened comments, a new namespace, no dependency on the rest of that development.
`TermS`, `conjX`, `evalS` and `strictS` are eml★ variants modelled on these definitions.

New in this file: the 53- and 101-symbol eml★ trees and all the theorems and proofs.

The adapted portions are distributed under this licence:

The MIT License (MIT)

Copyright (c) 2016 VA00

Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction, including without limitation the rights
to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
copies of the Software, and to permit persons to whom the Software is
furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in all
copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
SOFTWARE.
-/

/-
eml★ mirrors and the eml-only obstruction: a self-contained certificate (Lean 4 + Mathlib only).

eml(x, y) = exp x − Log y            (A. Odrzywołek, arXiv:2603.21852)
eml★(x, y) = exp x − Log(conj y)     (A. Monnerot)

Log is the principal logarithm (imaginary part in (−π, π]). Trees are counted fully expanded:
one symbol per leaf and one per gate.

Two evaluations are kept apart.
* Strict: every node is a finite complex number; Log 0 is refused (`none`).
* Extended: two extra values ∞₋, ∞₊, with exp ∞₋ = 0, exp ∞₊ = ∞₊, Log 0 = ∞₋,
  Log ∞₋ = Log ∞₊ = ∞₊, and ∞₊ − ∞₊ refused. These are the conventions of Table A.1 of
  arXiv:2603.21852v3, restated here. conj fixes ∞₋ and ∞₊.

Not claimed: minimality of 53 or 101, or numerical stability.
-/
import Mathlib

namespace EmlStarMirrors
open Complex ComplexConjugate

/-- Extended values. -/
inductive XC | num : ℂ → XC | ninf : XC | pinf : XC
open XC

/-- The extended gate `exp u − Log v`. -/
noncomputable def EMLop : XC → XC → Option XC
  | num z, num w => if w = 0 then some pinf else some (num (exp z - log w))
  | num _, ninf => some ninf
  | num _, pinf => some ninf
  | ninf, num w => if w = 0 then some pinf else some (num (-log w))
  | ninf, ninf => some ninf
  | ninf, pinf => some ninf
  | pinf, num _ => some pinf
  | pinf, ninf => none
  | pinf, pinf => none

noncomputable def conjX : XC → XC
  | num z => num (conj z)
  | ninf => ninf
  | pinf => pinf

/-- Trees over eml only, leaves 1 and variables. -/
inductive Term (n : ℕ) : Type | one : Term n | var : Fin n → Term n | eml : Term n → Term n → Term n
/-- Trees over eml★ only, leaves 1 and variables. -/
inductive TermS (n : ℕ) : Type | one : TermS n | var : Fin n → TermS n | star : TermS n → TermS n → TermS n

/-- Extended evaluation, eml only. -/
noncomputable def evalX {n : ℕ} : Term n → (Fin n → ℂ) → Option XC
  | .one, _ => some (num 1)
  | .var j, a => some (num (a j))
  | .eml s t, a => match evalX s a, evalX t a with
    | some u, some v => EMLop u v
    | _, _ => none

/-- Strict evaluation, eml only. -/
noncomputable def strictE {n : ℕ} : Term n → (Fin n → ℂ) → Option ℂ
  | .one, _ => some 1
  | .var j, a => some (a j)
  | .eml s t, a => match strictE s a, strictE t a with
    | some u, some v => if v = 0 then none else some (exp u - log v)
    | _, _ => none

def pt (z : ℂ) : Fin 1 → ℂ := fun _ => z

namespace TermS
variable {n : ℕ} {a : Fin n → ℂ} {s t : TermS n} {u v : XC} {z w : ℂ}

/-- Extended evaluation, eml★ only. -/
noncomputable def evalS : TermS n → (Fin n → ℂ) → Option XC
  | one, _ => some (num 1)
  | var j, a => some (num (a j))
  | star s t, a => match evalS s a, evalS t a with
    | some u, some v => EMLop u (conjX v)
    | _, _ => none

/-- Strict evaluation, eml★ only. -/
noncomputable def strictS : TermS n → (Fin n → ℂ) → Option ℂ
  | one, _ => some 1
  | var j, a => some (a j)
  | star s t, a => match strictS s a, strictS t a with
    | some u, some v => if v = 0 then none else some (exp u - log (conj v))
    | _, _ => none

theorem ev (hs : evalS s a = some u) (ht : evalS t a = some v) :
    evalS (star s t) a = EMLop u (conjX v) := by simp [evalS, hs, ht]

def X (t : TermS n) : TermS n := star t one
def L (t : TermS n) : TermS n := star one (X (star one t))
def cz : TermS n := star one (X (X one))
def cp : TermS n := star one cz
def cm : TermS n := star one cp
def m1 : TermS n := star cm (X one)
def A : TermS n := L (star one m1)
def P (w : TermS n) : TermS n := X (star A (X (star one w)))
/-- The 53-symbol eml★-only mirror. -/
def J (z : TermS n) : TermS n := X (star one (X (P (star cm (X (star one z))))))

def size : TermS n → ℕ
  | one => 1
  | var _ => 1
  | star s t => size s + size t + 1
example : size (J (var 0 : TermS 1)) = 53 := by decide

theorem one_ev : evalS (one : TermS n) a = some (num 1) := rfl
theorem X_num (h : evalS t a = some (num z)) : evalS (X t) a = some (num (exp z)) := by
  rw [X, ev h one_ev]; simp [conjX, EMLop]
theorem X_m (h : evalS t a = some ninf) : evalS (X t) a = some (num 0) := by
  rw [X, ev h one_ev]; simp [conjX, EMLop]
theorem X_p (h : evalS t a = some pinf) : evalS (X t) a = some pinf := by
  rw [X, ev h one_ev]; simp [conjX, EMLop]
theorem st_num (hs : evalS s a = some (num z)) (ht : evalS t a = some (num w)) (hw : w ≠ 0) :
    evalS (star s t) a = some (num (exp z - log (conj w))) := by
  rw [ev hs ht]; simp [conjX, EMLop, hw]
theorem st_z (hs : evalS s a = some u) (ht : evalS t a = some (num 0)) :
    evalS (star s t) a = some pinf := by
  rw [ev hs ht]; cases u <;> simp [conjX, EMLop]
theorem st_np (hs : evalS s a = some (num z)) (ht : evalS t a = some pinf) :
    evalS (star s t) a = some ninf := by rw [ev hs ht]; simp [conjX, EMLop]
theorem st_nm (hs : evalS s a = some (num z)) (ht : evalS t a = some ninf) :
    evalS (star s t) a = some ninf := by rw [ev hs ht]; simp [conjX, EMLop]
theorem st_mn (hs : evalS s a = some ninf) (ht : evalS t a = some (num w)) (hw : w ≠ 0) :
    evalS (star s t) a = some (num (-log (conj w))) := by
  rw [ev hs ht]; simp [conjX, EMLop, hw]
theorem st_mp (hs : evalS s a = some ninf) (ht : evalS t a = some pinf) :
    evalS (star s t) a = some ninf := by rw [ev hs ht]; simp [conjX, EMLop]

theorem eec : exp (conj (exp 1)) ≠ 0 := exp_ne_zero _
theorem ce1 : conj (exp 1 : ℂ) = exp 1 := by rw [← exp_conj, map_one]

theorem cz_ev : evalS (cz : TermS n) a = some (num 0) := by
  rw [cz, st_num one_ev (X_num (X_num one_ev)) (exp_ne_zero _), ← exp_conj, ce1]
  have : (exp 1 : ℂ).im = 0 := by simp [exp_im]
  rw [log_exp (by rw [this]; linarith [Real.pi_pos]) (by rw [this]; exact Real.pi_pos.le), sub_self]
theorem cp_ev : evalS (cp : TermS n) a = some pinf := st_z one_ev cz_ev
theorem cm_ev : evalS (cm : TermS n) a = some ninf := st_np one_ev cp_ev
theorem m1_ev : evalS (m1 : TermS n) a = some (num (-1)) := by
  rw [m1, st_mn cm_ev (X_num one_ev) (exp_ne_zero _), ce1, log_exp (by simp [Real.pi_pos]) (by simp [Real.pi_pos.le])]

/-- exp(c − Log(conj w)) = exp c / conj w. -/
theorem core (hw : w ≠ 0) (c : ℂ) : exp (c - log (conj w)) = exp c / conj w := by
  rw [exp_sub, exp_log (by simpa using hw)]

theorem L_num (h : evalS t a = some (num z)) (hz : z ≠ 0) :
    ∃ l, evalS (L t) a = some (num l) ∧ exp l = z := by
  have h1 := X_num (st_num one_ev h hz)
  refine ⟨_, st_num one_ev h1 (exp_ne_zero _), ?_⟩
  rw [core (exp_ne_zero _), core hz, map_div₀, conj_conj, ← exp_conj, ce1]
  field_simp
theorem L_z (h : evalS t a = some (num 0)) : evalS (L t) a = some ninf :=
  st_np one_ev (X_p (st_z one_ev h))
theorem L_p (h : evalS t a = some pinf) : evalS (L t) a = some pinf :=
  st_z one_ev (X_m (st_np one_ev h))
theorem L_m (h : evalS t a = some ninf) : evalS (L t) a = some pinf :=
  st_z one_ev (X_m (st_nm one_ev h))

theorem A_ev : ∃ l, evalS (A : TermS n) a = some (num l) ∧ exp l = exp 1 - Real.pi * I := by
  have h := st_num (a := a) (one_ev (n := n)) m1_ev (by norm_num)
  rw [show conj (-1 : ℂ) = -1 by simp, log_neg_one] at h
  refine L_num h (fun h0 => ?_)
  have := congrArg im h0
  simp [exp_im, Real.pi_ne_zero] at this

theorem P_num (h : evalS t a = some (num z)) : evalS (P t) a = some (num (-z)) := by
  obtain ⟨l, hl, hel⟩ := A_ev (n := n) (a := a)
  by_cases hz : z = 0
  · subst hz
    rw [neg_zero]
    exact X_m (st_np hl (X_p (st_z one_ev h)))
  · have h1 := X_num (st_num hl (X_num (st_num one_ev h hz)) (exp_ne_zero _))
    rw [P, h1, core (exp_ne_zero _), core hz, map_div₀, conj_conj, ← exp_conj, ce1, hel, exp_sub,
      exp_pi_mul_I]
    congr 2
    field_simp
theorem P_m (h : evalS t a = some ninf) : evalS (P t) a = some pinf := by
  obtain ⟨l, hl, -⟩ := A_ev (n := n) (a := a)
  exact X_p (st_z hl (X_m (st_nm one_ev h)))
theorem P_p (h : evalS t a = some pinf) : evalS (P t) a = some pinf := by
  obtain ⟨l, hl, -⟩ := A_ev (n := n) (a := a)
  exact X_p (st_z hl (X_m (st_np one_ev h)))

/-- One eml★ tree equals conj z at every finite z, zero included. -/
theorem J_num (h : evalS t a = some (num z)) : evalS (J t) a = some (num (conj z)) := by
  by_cases hz : z = 0
  · subst hz
    rw [map_zero]
    exact X_m (st_np one_ev (X_p (P_m (st_mp cm_ev (X_p (st_z one_ev h))))))
  · have h1 := P_num (st_mn cm_ev (X_num (st_num one_ev h hz)) (exp_ne_zero _))
    have h2 := X_num (st_num one_ev (X_num h1) (exp_ne_zero _))
    rw [J, h2, core (exp_ne_zero _), neg_neg, exp_log (by simp [exp_ne_zero]), core hz, map_div₀,
      conj_conj, ← exp_conj, ce1, map_div₀, ← exp_conj, ce1]
    have : conj z ≠ 0 := by simpa using hz
    congr 2
    field_simp

/-! ### The 101-symbol mirror, strict evaluation -/
theorem S_ev {p q : ℂ} (hs : strictS s a = some p) (ht : strictS t a = some q) (hq : q ≠ 0) :
    strictS (star s t) a = some (exp p - log (conj q)) := by simp [strictS, hs, ht, hq]
theorem S_X (h : strictS t a = some z) : strictS (X t) a = some (exp z) := by
  rw [X, S_ev h (q := 1) rfl one_ne_zero]; simp
def Q (t : TermS n) : TermS n := X (star one t)
theorem S_Q (h : strictS t a = some z) (hz : z ≠ 0) :
    strictS (Q t) a = some (exp (exp 1) / conj z) := by
  rw [Q, S_X (S_ev (s := one) (p := 1) rfl h hz), core hz]
theorem S_L (h : strictS t a = some z) (hz : z ≠ 0) :
    ∃ l, strictS (L t) a = some l ∧ exp l = z := by
  have h1 := S_X (S_ev (s := one) (p := 1) rfl h hz)
  refine ⟨_, S_ev (s := one) (p := 1) rfl h1 (exp_ne_zero _), ?_⟩
  rw [core (exp_ne_zero _), core hz, map_div₀, conj_conj, ← exp_conj, ce1]
  field_simp
/-- `t − r` for nonzero `t` and real `r`. -/
def D (t r : TermS n) : TermS n := star (L t) (X r)
theorem S_D {r : ℝ} (h : strictS t a = some z) (hz : z ≠ 0) (hr : strictS s a = some (r : ℂ)) :
    strictS (D t s) a = some (z - r) := by
  obtain ⟨l, hl, hel⟩ := S_L h hz
  rw [D, S_ev hl (S_X hr) (exp_ne_zero _), hel, ← exp_conj, conj_ofReal,
    log_exp (by simp [Real.pi_pos]) (by simp [Real.pi_pos.le])]
def e1 : TermS n := X one
def O : TermS n := star one (X (X one))
def N : TermS n := D (star one e1) e1
def K : TermS n := D (star O N) one
def H : TermS n := star (L K) N
def B : TermS n := L H
def A' : TermS n := L (star one N)
def P' (t : TermS n) : TermS n := X (star A' (Q t))
/-- The 101-symbol eml★-only mirror. -/
def J101 (t : TermS n) : TermS n := X (P' (star B t))
example : size (J101 (var 0 : TermS 1)) = 101 := by decide
theorem e1_ev : strictS (e1 : TermS n) a = some ((Real.exp 1 : ℝ) : ℂ) := by
  rw [e1, S_X (t := one) (z := 1) rfl]; simp
theorem O_ev : strictS (O : TermS n) a = some 0 := by
  rw [O, S_ev (s := one) (p := 1) rfl (S_X (S_X (t := one) (z := 1) rfl)) (exp_ne_zero _), ← exp_conj, ce1]
  have : (exp 1 : ℂ).im = 0 := by simp [exp_im]
  rw [log_exp (by rw [this]; linarith [Real.pi_pos]) (by rw [this]; exact Real.pi_pos.le), sub_self]
theorem N_ev : strictS (N : TermS n) a = some (-1) := by
  have h := S_ev (s := one) (p := 1) (n := n) (a := a) rfl (S_X (z := 1) (t := one) rfl) (exp_ne_zero _)
  rw [ce1, log_exp (by simp [Real.pi_pos]) (by simp [Real.pi_pos.le])] at h
  have hne : (exp 1 - 1 : ℂ) ≠ 0 := by
    have : (1 : ℝ) < Real.exp 1 := by simpa using Real.one_lt_exp_iff.mpr one_pos
    intro h0
    have := congrArg re h0
    simp [exp_re] at this
    linarith
  rw [N, S_D (t := star one e1) h hne e1_ev]; push_cast; ring_nf
theorem K_ev : strictS (K : TermS n) a = some (-(Real.pi * I)) := by
  have h := S_ev (O_ev (n := n) (a := a)) N_ev (by norm_num)
  rw [show conj (-1 : ℂ) = -1 by simp, log_neg_one, exp_zero] at h
  have hne : (1 - Real.pi * I : ℂ) ≠ 0 := by
    intro h0; have := congrArg re h0; simp at this
  rw [K, S_D (r := 1) h hne (by simp [strictS])]; push_cast; ring_nf
theorem H_ev : strictS (H : TermS n) a = some (-(2 * Real.pi * I)) := by
  obtain ⟨l, hl, hel⟩ := S_L (K_ev (n := n) (a := a)) (by simp [Real.pi_ne_zero])
  rw [H, S_ev hl N_ev (by norm_num), hel, show conj (-1 : ℂ) = -1 by simp, log_neg_one]; ring_nf
theorem B_ev : ∃ l, strictS (B : TermS n) a = some l ∧ exp l = -(2 * Real.pi * I) :=
  S_L H_ev (by simp [Real.pi_ne_zero])
theorem A'_ev : ∃ l, strictS (A' : TermS n) a = some l ∧ exp l = exp 1 - Real.pi * I := by
  have h := S_ev (s := one) (p := 1) (n := n) (a := a) rfl N_ev (by norm_num)
  rw [show conj (-1 : ℂ) = -1 by simp, log_neg_one] at h
  refine S_L h (fun h0 => ?_)
  have := congrArg im h0
  simp [exp_im, Real.pi_ne_zero] at this
theorem P'_ev (h : strictS t a = some z) (hz : z ≠ 0) : strictS (P' t) a = some (-z) := by
  obtain ⟨l, hl, hel⟩ := A'_ev (n := n) (a := a)
  have hc : exp (exp 1) / conj z ≠ 0 := div_ne_zero (exp_ne_zero _) (by simpa using hz)
  rw [P', S_X (S_ev hl (S_Q h hz) hc), core hc, map_div₀, conj_conj, ← exp_conj, ce1, hel, exp_sub,
    exp_pi_mul_I]
  congr 1
  field_simp
/-- **101 symbols, strict: conj z for every z ≠ 0.** No intermediate value is infinite. -/
theorem mirror101_strict (hz : z ≠ 0) :
    strictS (J101 (var 0)) (pt z) = some (conj z) := by
  obtain ⟨l, hl, hel⟩ := B_ev (n := 1) (a := pt z)
  have h := S_ev hl (show strictS (var 0) (pt z) = some z from rfl) hz
  have hne : exp l - log (conj z) ≠ 0 := by
    rw [hel]; intro h0
    have := congrArg im h0
    simp only [sub_im, neg_im, mul_im, log_im, zero_im] at this
    simp at this
    linarith [neg_pi_lt_arg (conj z), Real.pi_pos]
  rw [J101, S_X (P'_ev h hne), hel]
  have : -(-(2 * Real.pi * I) - log (conj z)) = log (conj z) + 2 * Real.pi * I := by ring
  rw [this, exp_add, exp_two_pi_mul_I, mul_one, exp_log (by simpa using hz)]
/-- At `z = 0` the same tree is refused. -/
theorem mirror101_zero : strictS (J101 (var 0)) (pt 0) = none := by
  have : strictS (star B (var 0)) (pt 0) = none := by
    obtain ⟨l, hl, -⟩ := B_ev (n := 1) (a := pt 0)
    simp [strictS, hl, pt]
  have hs : ∀ s t : TermS 1, strictS t (pt 0) = none → strictS (star s t) (pt 0) = none := by
    intro s t h; cases hs : strictS s (pt 0) <;> simp [strictS, hs, h]
  have hl : ∀ s t : TermS 1, strictS s (pt 0) = none → strictS (star s t) (pt 0) = none := by
    intro s t h; simp [strictS, h]
  exact hl _ _ (hl _ _ (hs _ _ (hl _ _ (hs _ _ this))))
/-- **53 symbols, extended: conj z for every z in ℂ, zero included.** -/
theorem mirror53_extended (z : ℂ) : evalS (J (var 0)) (pt z) = some (num (conj z)) := J_num rfl
end TermS

/-! ### eml alone: the obstruction -/
section
open Term

/-- On `V` the tree is ℂ-differentiable, or constantly infinite, or nowhere defined. -/
def Tame (T : Term 1) (V : Set ℂ) : Prop :=
  (∃ f : ℂ → ℂ, DifferentiableOn ℂ f V ∧ ∀ z ∈ V, evalX T (pt z) = some (num (f z))) ∨
  (∀ z ∈ V, evalX T (pt z) = some ninf) ∨ (∀ z ∈ V, evalX T (pt z) = some pinf) ∨
  (∀ z ∈ V, evalX T (pt z) = none)

theorem Tame.mono {T : Term 1} {V W : Set ℂ} (h : Tame T V) (hW : W ⊆ V) : Tame T W := by
  rcases h with ⟨f, hf, h⟩ | h | h | h
  · exact Or.inl ⟨f, hf.mono hW, fun z hz => h z (hW hz)⟩
  · exact Or.inr (Or.inl fun z hz => h z (hW hz))
  · exact Or.inr (Or.inr (Or.inl fun z hz => h z (hW hz)))
  · exact Or.inr (Or.inr (Or.inr fun z hz => h z (hW hz)))

/-- A ℂ-differentiable function on an open set is zero there, or it is nonzero and has a
differentiable principal logarithm on a smaller open set. -/
theorem log_local {g : ℂ → ℂ} {V : Set ℂ} (hV : IsOpen V) (hg : DifferentiableOn ℂ g V) :
    (∀ z ∈ V, g z = 0) ∨ ∃ W ⊆ V, IsOpen W ∧ W.Nonempty ∧ (∀ z ∈ W, g z ≠ 0) ∧
      ∃ l : ℂ → ℂ, DifferentiableOn ℂ l W ∧ ∀ z ∈ W, log (g z) = l z := by
  by_cases h0 : ∀ z ∈ V, g z = 0
  · exact Or.inl h0
  right
  push Not at h0
  obtain ⟨z0, hz0, hne⟩ := h0
  have hV' : IsOpen (V ∩ g ⁻¹' {0}ᶜ) := hg.continuousOn.isOpen_inter_preimage hV isOpen_compl_singleton
  by_cases hs : ∃ z ∈ V ∩ g ⁻¹' {0}ᶜ, g z ∈ slitPlane
  · obtain ⟨z1, hz1, hsl⟩ := hs
    refine ⟨V ∩ g ⁻¹' slitPlane, Set.inter_subset_left,
      hg.continuousOn.isOpen_inter_preimage hV isOpen_slitPlane, ⟨z1, hz1.1, hsl⟩,
      fun z hz => slitPlane_ne_zero hz.2, fun z => log (g z), ?_, fun z _ => rfl⟩
    exact (hg.mono Set.inter_subset_left).clog fun z hz => hz.2
  · push Not at hs
    have hneg : ∀ z ∈ V ∩ g ⁻¹' {0}ᶜ, (g z).re < 0 ∧ (g z).im = 0 := by
      intro z hz
      have h1 := hs z hz
      rw [mem_slitPlane_iff] at h1
      push Not at h1
      refine ⟨lt_of_le_of_ne h1.1 fun h => hz.2 ?_, h1.2⟩
      exact Complex.ext h h1.2
    refine ⟨_, Set.inter_subset_left, hV', ⟨z0, hz0, hne⟩, fun z hz => hz.2,
      fun z => log (-g z) + Real.pi * I, ?_, ?_⟩
    · refine DifferentiableOn.add_const _ ?_
      refine ((hg.mono Set.inter_subset_left).neg).clog fun z hz => ?_
      exact mem_slitPlane_iff.mpr (Or.inl (by simpa using (hneg z hz).1))
    · intro z hz
      obtain ⟨hr, hi⟩ := hneg z hz
      have hx : g z = ((g z).re : ℂ) := Complex.ext (by simp) (by simp [hi])
      apply Complex.ext
      · simp [log_re]
      · have hp : arg (g z) = Real.pi := arg_eq_pi_iff.mpr ⟨hr, hi⟩
        have hq : arg (-g z) = 0 := by
          rw [arg_eq_zero_iff]; simp [hi, hr.le]
        simp [log_im, hp, hq]

/-- Every nonempty open set contains a nonempty open set on which the eml tree is tame. -/
theorem tame_local (T : Term 1) : ∀ U : Set ℂ, IsOpen U → U.Nonempty →
    ∃ V ⊆ U, IsOpen V ∧ V.Nonempty ∧ Tame T V := by
  induction T with
  | one =>
    exact fun U hU hn => ⟨U, subset_rfl, hU, hn, Or.inl ⟨fun _ => 1, differentiableOn_const _, fun _ _ => rfl⟩⟩
  | var j =>
    exact fun U hU hn => ⟨U, subset_rfl, hU, hn, Or.inl ⟨id, differentiableOn_id, fun _ _ => rfl⟩⟩
  | eml s t hs ht =>
    intro U hU hn
    obtain ⟨V₁, hV₁, ho₁, hn₁, h₁⟩ := hs U hU hn
    obtain ⟨V, hV, ho, hn₂, h₂⟩ := ht V₁ ho₁ hn₁
    replace h₁ := h₁.mono hV
    have hVU := hV.trans hV₁
    rcases h₂ with ⟨g, hg, h₂⟩ | h₂ | h₂ | h₂
    · rcases log_local ho hg with h0 | ⟨W, hW, hoW, hnW, hne, l, hl, hlog⟩
      · refine ⟨V, hVU, ho, hn₂, ?_⟩
        rcases h₁ with ⟨f, hf, h₁⟩ | h₁ | h₁ | h₁
        · exact Or.inr (Or.inr (Or.inl fun z hz => by simp [evalX, h₁ z hz, h₂ z hz, h0 z hz, EMLop]))
        · exact Or.inr (Or.inr (Or.inl fun z hz => by simp [evalX, h₁ z hz, h₂ z hz, h0 z hz, EMLop]))
        · exact Or.inr (Or.inr (Or.inl fun z hz => by simp [evalX, h₁ z hz, h₂ z hz, EMLop]))
        · exact Or.inr (Or.inr (Or.inr fun z hz => by simp [evalX, h₁ z hz]))
      · refine ⟨W, hW.trans hVU, hoW, hnW, ?_⟩
        rcases h₁ with ⟨f, hf, h₁⟩ | h₁ | h₁ | h₁
        · refine Or.inl ⟨fun z => exp (f z) - l z, (hf.mono hW).cexp.sub hl, fun z hz => ?_⟩
          simp [evalX, h₁ z (hW hz), h₂ z (hW hz), EMLop, hne z hz, hlog z hz]
        · refine Or.inl ⟨fun z => -l z, hl.neg, fun z hz => ?_⟩
          simp [evalX, h₁ z (hW hz), h₂ z (hW hz), EMLop, hne z hz, hlog z hz]
        · exact Or.inr (Or.inr (Or.inl fun z hz => by simp [evalX, h₁ z (hW hz), h₂ z (hW hz), EMLop]))
        · exact Or.inr (Or.inr (Or.inr fun z hz => by simp [evalX, h₁ z (hW hz)]))
    all_goals
      refine ⟨V, hVU, ho, hn₂, ?_⟩
      rcases h₁ with ⟨f, hf, h₁⟩ | h₁ | h₁ | h₁
    · exact Or.inr (Or.inl fun z hz => by simp [evalX, h₁ z hz, h₂ z hz, EMLop])
    · exact Or.inr (Or.inl fun z hz => by simp [evalX, h₁ z hz, h₂ z hz, EMLop])
    · exact Or.inr (Or.inr (Or.inr fun z hz => by simp [evalX, h₁ z hz, h₂ z hz, EMLop]))
    · exact Or.inr (Or.inr (Or.inr fun z hz => by simp [evalX, h₁ z hz]))
    · exact Or.inr (Or.inl fun z hz => by simp [evalX, h₁ z hz, h₂ z hz, EMLop])
    · exact Or.inr (Or.inl fun z hz => by simp [evalX, h₁ z hz, h₂ z hz, EMLop])
    · exact Or.inr (Or.inr (Or.inr fun z hz => by simp [evalX, h₁ z hz, h₂ z hz, EMLop]))
    · exact Or.inr (Or.inr (Or.inr fun z hz => by simp [evalX, h₁ z hz]))
    all_goals exact Or.inr (Or.inr (Or.inr fun z hz => by simp [evalX, h₁ z hz, h₂ z hz]))

/-- If an eml tree equals an ℝ-linear map `m` on a nonempty open set, then `m I = I * m 1`. -/
theorem of_linear {T : Term 1} (m : ℂ →L[ℝ] ℂ) {U : Set ℂ} (hU : IsOpen U) (hn : U.Nonempty)
    (h : ∀ z ∈ U, evalX T (pt z) = some (num (m z))) : m I = I * m 1 := by
  obtain ⟨V, hV, ho, ⟨z, hz⟩, hs⟩ := tame_local T U hU hn
  have hv := h z (hV hz)
  rcases hs with ⟨f, hf, hs⟩ | hs | hs | hs
  · have hd := ((hf z hz).differentiableAt (ho.mem_nhds hz)).hasFDerivAt
    have hd' := hd.restrictScalars ℝ
    have he : f =ᶠ[nhds z] m := by
      filter_upwards [ho.mem_nhds hz] with w hw
      have := (hs w hw).symm.trans (h w (hV hw))
      simpa using this
    have hu := hd'.unique (m.hasFDerivAt.congr_of_eventuallyEq he)
    rw [← hu]
    have := (fderiv ℂ f z).map_smul I 1
    simpa using this
  all_goals rw [hs z hz] at hv; simp at hv

/-- Strict values are extended values. -/
theorem strict_ext {T : Term 1} {a : Fin 1 → ℂ} : ∀ {z : ℂ}, strictE T a = some z → evalX T a = some (num z) := by
  induction T with
  | one => intro z h; simpa [strictE, evalX] using h
  | var j => intro z h; simpa [strictE, evalX] using h
  | eml s t hs ht =>
    intro z h
    simp only [strictE] at h
    split at h
    · rename_i u v hu hv
      split_ifs at h with h0
      simp only [Option.some.injEq] at h
      simp [evalX, hs hu, ht hv, EMLop, h0, h]
    · simp at h

/-- **eml alone, extended or strict: no tree equals conj z on any nonempty open set.** -/
theorem eml_only_no_conj {U : Set ℂ} (hU : IsOpen U) (hn : U.Nonempty) :
    ¬ ∃ T : Term 1, ∀ z ∈ U, evalX T (pt z) = some (num (conj z)) := by
  rintro ⟨T, h⟩
  have := of_linear (conjCLE : ℂ →L[ℝ] ℂ) hU hn (by simpa using h)
  have := congrArg Complex.im this
  norm_num at this
theorem eml_only_no_conj_strict {U : Set ℂ} (hU : IsOpen U) (hn : U.Nonempty) :
    ¬ ∃ T : Term 1, ∀ z ∈ U, strictE T (pt z) = some (conj z) :=
  fun ⟨T, h⟩ => eml_only_no_conj hU hn ⟨T, fun z hz => strict_ext (h z hz)⟩
theorem eml_only_no_re {U : Set ℂ} (hU : IsOpen U) (hn : U.Nonempty) :
    ¬ ∃ T : Term 1, ∀ z ∈ U, evalX T (pt z) = some (num (z.re : ℂ)) := by
  rintro ⟨T, h⟩
  have := of_linear (ofRealCLM.comp reCLM) hU hn (by simpa using h)
  have := congrArg Complex.im this
  simp at this
theorem eml_only_no_im {U : Set ℂ} (hU : IsOpen U) (hn : U.Nonempty) :
    ¬ ∃ T : Term 1, ∀ z ∈ U, evalX T (pt z) = some (num (z.im : ℂ)) := by
  rintro ⟨T, h⟩
  have := of_linear (ofRealCLM.comp imCLM) hU hn (by simpa using h)
  simp at this
end
end EmlStarMirrors

#print axioms EmlStarMirrors.TermS.mirror53_extended
#print axioms EmlStarMirrors.TermS.mirror101_strict
#print axioms EmlStarMirrors.TermS.mirror101_zero
#print axioms EmlStarMirrors.eml_only_no_conj_strict
#print axioms EmlStarMirrors.eml_only_no_re
#print axioms EmlStarMirrors.eml_only_no_im
