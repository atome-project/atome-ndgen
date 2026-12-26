(* SPDX-License-Identifier: MIT *)
(* AtomeNdgen -- Layer 1 proofs: ENDF-6 interpolation & linearization
 *
 * Toolchain: Rocq 9.3.1 + Flocq 4.2.2 (shared switch atome-rocq).
 * Style: 80 columns (scripts/check_rocq_style.sh).
 * OxCaml targets: endf_tab.ml, reconr.ml (doc/NJOY-MVP-SPEC.md).
 *)

From Stdlib Require Import Reals Lra Psatz ZArith List Bool.
From Flocq Require Import Core.Core IEEE754.BinarySingleNaN.
From Flocq.Prop Require Import Relative.
Import ListNotations.
Open Scope R_scope.

(* - specification section                                                  - *)

(** Linear-linear (ENDF-6 INT=2) interpolation on [(x0, y0), (x1, y1)]. *)
Definition interp_linlin (x0 y0 x1 y1 x : R) : R :=
  y0 + (y1 - y0) * (x - x0) / (x1 - x0).

(** Helper for piecewise-linear evaluation once [x >= x0]. *)
Fixpoint eval_pwl_aux (x0 y0 : R) (rest : list (R * R)) (x : R) : R :=
  match rest with
  | [] => y0
  | (x1, y1) :: tl =>
      if Rle_dec x x1 then interp_linlin x0 y0 x1 y1 x
      else eval_pwl_aux x1 y1 tl x
  end.

(** Piecewise-linear evaluation matching [Reconr.eval_linear] clamping. *)
Definition eval_pwl (pts : list (R * R)) (x : R) : R :=
  match pts with
  | [] => 0
  | (x0, y0) :: rest =>
      if Rlt_dec x x0 then y0 else eval_pwl_aux x0 y0 rest x
  end.

(* - bounds section                                                         - *)

Lemma interp_linlin_convex :
  forall x0 y0 x1 y1 x : R,
    x0 < x1 ->
    let t := (x - x0) / (x1 - x0) in
    interp_linlin x0 y0 x1 y1 x = (1 - t) * y0 + t * y1.
Proof.
  intros x0 y0 x1 y1 x Hlt t.
  unfold interp_linlin, t.
  field. lra.
Qed.

Lemma interp_linlin_left :
  forall x0 y0 x1 y1 : R,
    x0 < x1 ->
    interp_linlin x0 y0 x1 y1 x0 = y0.
Proof.
  intros x0 y0 x1 y1 Hlt.
  unfold interp_linlin.
  field. lra.
Qed.

Lemma interp_linlin_right :
  forall x0 y0 x1 y1 : R,
    x0 < x1 ->
    interp_linlin x0 y0 x1 y1 x1 = y1.
Proof.
  intros x0 y0 x1 y1 Hlt.
  unfold interp_linlin.
  field. lra.
Qed.

Lemma my_Rdiv_le_0 : forall a b : R, 0 <= a -> 0 < b -> 0 <= a / b.
Proof.
  intros a b Ha Hb. unfold Rdiv.
  apply Rmult_le_pos; [exact Ha | apply Rlt_le, Rinv_0_lt_compat, Hb].
Qed.

Theorem interp_linlin_bounds :
  forall x0 y0 x1 y1 x : R,
    x0 < x1 ->
    x0 <= x <= x1 ->
    Rmin y0 y1 <= interp_linlin x0 y0 x1 y1 x <= Rmax y0 y1.
Proof.
  intros x0 y0 x1 y1 x Hlt [Hlo Hhi].
  rewrite (interp_linlin_convex x0 y0 x1 y1 x Hlt).
  set (t := (x - x0) / (x1 - x0)).
  assert (Ht0 : 0 <= t).
  { unfold t. apply my_Rdiv_le_0; lra. }
  assert (Ht1 : t <= 1).
  { unfold t. apply (Rmult_le_reg_r (x1 - x0)); [lra|].
    unfold Rdiv. rewrite Rmult_assoc, Rinv_l; lra. }
  assert (Hmin0 : Rmin y0 y1 <= y0) by apply Rmin_l.
  assert (Hmin1 : Rmin y0 y1 <= y1) by apply Rmin_r.
  assert (Hmax0 : y0 <= Rmax y0 y1) by apply Rmax_l.
  assert (Hmax1 : y1 <= Rmax y0 y1) by apply Rmax_r.
  split; nra.
Qed.

(* - binary64 rounding section                                              - *)

Definition b64_prec : Z := 53%Z.
Definition b64_emax : Z := 1024%Z.
Definition b64_emin : Z := (3 - b64_emax - b64_prec)%Z.
Definition b64_fexp : Z -> Z := FLT_exp b64_emin b64_prec.
Definition b64_u : R := / 2 * bpow radix2 (- b64_prec + 1).
Definition b64_eta : R := / 2 * bpow radix2 b64_emin.
Definition binary64 : Type := binary_float b64_prec b64_emax.
Definition b64_rnd (x : R) : R := round radix2 b64_fexp ZnearestE x.

Global Instance b64_prec_gt_0 : Prec_gt_0 b64_prec.
Proof. unfold Prec_gt_0, b64_prec. lia. Qed.

Global Instance b64_prec_lt_emax : Prec_lt_emax b64_prec b64_emax.
Proof. unfold Prec_lt_emax, b64_prec, b64_emax. lia. Qed.

Lemma b64_emin_val : b64_emin = (-1074)%Z.
Proof. reflexivity. Qed.

Lemma b64_u_pos : 0 < b64_u.
Proof.
  unfold b64_u.
  apply Rmult_lt_0_compat; [lra | apply bpow_gt_0].
Qed.

Lemma b64_u_le_inv16 : b64_u <= / 16.
Proof.
  unfold b64_u, b64_prec.
  replace (- 53 + 1)%Z with (-52)%Z by lia.
  assert (H : bpow radix2 (-52) <= bpow radix2 (-3)).
  { apply bpow_le. lia. }
  assert (H3 : bpow radix2 (-3) = / 8).
  { unfold bpow. simpl. change (Z.pow_pos 2 3) with 8%Z. reflexivity. }
  rewrite H3 in H.
  eapply Rle_trans.
  - apply Rmult_le_compat_l; [lra | exact H].
  - right. field.
Qed.

(** Full IEEE-754 binary64 rounding error directly from Flocq [error_N_FLT]. *)
Lemma b64_rnd_error_N_FLT :
  forall v : R,
    exists eps eta : R,
      Rabs eps <= b64_u /\
      Rabs eta <= b64_eta /\
      eps * eta = 0 /\
      b64_rnd v = v * (1 + eps) + eta.
Proof.
  intro v.
  exact (error_N_FLT radix2 b64_emin b64_prec b64_prec_gt_0
           (fun x : Z => negb (Z.even x)) v).
Qed.

(** Exact non-subnormal (or zero) range condition for relative error bound. *)
Definition flt_normal_or_zero (v : R) : Prop :=
  v = 0 \/ bpow radix2 (b64_emin + b64_prec - 1) <= Rabs v.

Lemma b64_rnd_normal_rel_error :
  forall v : R,
    flt_normal_or_zero v ->
    exists eps : R,
      Rabs eps <= b64_u /\
      b64_rnd v = v * (1 + eps).
Proof.
  intros v [Hz | Hnorm].
  - subst v. exists 0. split.
    + rewrite Rabs_R0. apply Rlt_le, b64_u_pos.
    + unfold b64_rnd. rewrite round_0.
      * ring.
      * apply valid_rnd_N.
  - destruct (relative_error_N_FLT_ex radix2 b64_emin b64_prec
                b64_prec_gt_0 (fun x : Z => negb (Z.even x)) v Hnorm)
      as [eps [Heps Hrnd]].
    exists eps. split; [exact Heps | exact Hrnd].
Qed.

(** IEEE-754 RN evaluation of linear-linear interpolation (no FMA). *)
Definition interp_linlin_flt (x0 y0 x1 y1 x : binary64) : binary64 :=
  let dy := Bminus mode_NE y1 y0 in
  let dx := Bminus mode_NE x x0 in
  let span := Bminus mode_NE x1 x0 in
  let prod := Bmult mode_NE dy dx in
  let quot := Bdiv mode_NE prod span in
  Bplus mode_NE y0 quot.

(** Non-subnormal, non-overflowing bracket preconditions on all 6 ops. *)
Record interp_linlin_flt_ok (x0 y0 x1 y1 x : binary64) : Prop := {
  flt_ok_dy_norm : flt_normal_or_zero (B2R y1 - B2R y0);
  flt_ok_dy_ovf : Rabs (b64_rnd (B2R y1 - B2R y0)) < bpow radix2 b64_emax;
  flt_ok_dx_norm : flt_normal_or_zero (B2R x - B2R x0);
  flt_ok_dx_ovf : Rabs (b64_rnd (B2R x - B2R x0)) < bpow radix2 b64_emax;
  flt_ok_sp_norm : flt_normal_or_zero (B2R x1 - B2R x0);
  flt_ok_sp_ovf : Rabs (b64_rnd (B2R x1 - B2R x0)) < bpow radix2 b64_emax;
  flt_ok_pr_norm :
    flt_normal_or_zero (b64_rnd (B2R y1 - B2R y0) *
                        b64_rnd (B2R x - B2R x0));
  flt_ok_pr_ovf :
    Rabs (b64_rnd (b64_rnd (B2R y1 - B2R y0) *
                   b64_rnd (B2R x - B2R x0))) < bpow radix2 b64_emax;
  flt_ok_qt_norm :
    flt_normal_or_zero (b64_rnd (b64_rnd (B2R y1 - B2R y0) *
                                 b64_rnd (B2R x - B2R x0)) /
                        b64_rnd (B2R x1 - B2R x0));
  flt_ok_qt_ovf :
    Rabs (b64_rnd (b64_rnd (b64_rnd (B2R y1 - B2R y0) *
                            b64_rnd (B2R x - B2R x0)) /
                   b64_rnd (B2R x1 - B2R x0))) < bpow radix2 b64_emax;
  flt_ok_rs_norm :
    flt_normal_or_zero
      (B2R y0 +
       b64_rnd (b64_rnd (b64_rnd (B2R y1 - B2R y0) *
                         b64_rnd (B2R x - B2R x0)) /
                b64_rnd (B2R x1 - B2R x0)));
  flt_ok_rs_ovf :
    Rabs (b64_rnd
            (B2R y0 +
             b64_rnd (b64_rnd (b64_rnd (B2R y1 - B2R y0) *
                               b64_rnd (B2R x - B2R x0)) /
                      b64_rnd (B2R x1 - B2R x0)))) < bpow radix2 b64_emax
}.

Lemma flt_factor_bound :
  forall u e1 e2 e3 e4 e5 : R,
    0 <= u <= / 16 ->
    Rabs e1 <= u -> Rabs e2 <= u -> Rabs e3 <= u ->
    Rabs e4 <= u -> Rabs e5 <= u ->
    Rabs ((1 + e1) * (1 + e2) * (1 + e4) * (1 + e5) / (1 + e3) - 1) <= 6 * u.
Proof.
  intros u e1 e2 e3 e4 e5 [Hu0 Hu1] He1 He2 He3 He4 He5.
  apply Rabs_le_inv in He1. apply Rabs_le_inv in He2. apply Rabs_le_inv in He3.
  apply Rabs_le_inv in He4. apply Rabs_le_inv in He5.
  assert (Hp1 : 0 < 1 + e1) by lra.
  assert (Hp2 : 0 < 1 + e2) by lra.
  assert (Hp3 : 0 < 1 + e3) by lra.
  assert (Hp4 : 0 < 1 + e4) by lra.
  assert (Hp5 : 0 < 1 + e5) by lra.
  assert (Hnum_hi : (1 + e1) * (1 + e2) * (1 + e4) * (1 + e5) <= (1 + u)^4).
  { simpl.
    assert (H12 : (1 + e1) * (1 + e2) <= (1 + u) * (1 + u)) by nra.
    assert (H45 : (1 + e4) * (1 + e5) <= (1 + u) * (1 + u)) by nra.
    replace ((1 + e1) * (1 + e2) * (1 + e4) * (1 + e5))
      with (((1 + e1) * (1 + e2)) * ((1 + e4) * (1 + e5))) by ring.
    replace ((1 + u) * ((1 + u) * ((1 + u) * ((1 + u) * 1))))
      with (((1 + u) * (1 + u)) * ((1 + u) * (1 + u))) by ring.
    apply Rmult_le_compat; nra. }
  assert (Hnum_lo : (1 - u)^4 <= (1 + e1) * (1 + e2) * (1 + e4) * (1 + e5)).
  { simpl.
    assert (H12 : (1 - u) * (1 - u) <= (1 + e1) * (1 + e2)) by nra.
    assert (H45 : (1 - u) * (1 - u) <= (1 + e4) * (1 + e5)) by nra.
    replace ((1 + e1) * (1 + e2) * (1 + e4) * (1 + e5))
      with (((1 + e1) * (1 + e2)) * ((1 + e4) * (1 + e5))) by ring.
    replace ((1 - u) * ((1 - u) * ((1 - u) * ((1 - u) * 1))))
      with (((1 - u) * (1 - u)) * ((1 - u) * (1 - u))) by ring.
    apply Rmult_le_compat; nra. }
  assert (Hu2 : u * u <= / 16 * u) by nra.
  assert (Hu3 : u * u * u <= / 256 * u) by nra.
  assert (Hu4 : u * u * u * u <= / 4096 * u) by nra.
  assert (Hu2p : 0 <= u * u) by nra.
  assert (Hu3p : 0 <= u * u * u) by nra.
  assert (Hu4p : 0 <= u * u * u * u) by nra.
  apply Rabs_le. split.
  - assert (H : (1 - u)^4 / (1 + u) <=
                (1 + e1) * (1 + e2) * (1 + e4) * (1 + e5) / (1 + e3)).
    { apply Rle_trans with ((1 - u)^4 / (1 + e3)).
      - unfold Rdiv. apply Rmult_le_compat_l.
        + apply pow_le. lra.
        + apply Rinv_le_contravar; lra.
      - unfold Rdiv. apply Rmult_le_compat_r;
          [apply Rlt_le, Rinv_0_lt_compat; lra | exact Hnum_lo]. }
    assert (Hlow : 1 - 6 * u <= (1 - u)^4 / (1 + u)).
    { apply (Rmult_le_reg_r (1 + u)); [lra|].
      unfold Rdiv. rewrite Rmult_assoc, Rinv_l; [|lra].
      replace ((1 - u) ^ 4 * 1)
        with (1 - 4 * u + 6 * (u * u) - 4 * (u * u * u) + u * u * u * u)
        by (simpl; ring).
      replace ((1 - 6 * u) * (1 + u))
        with (1 - 5 * u - 6 * (u * u)) by ring.
      lra. }
    lra.
  - assert (H : (1 + e1) * (1 + e2) * (1 + e4) * (1 + e5) / (1 + e3) <=
                (1 + u)^4 / (1 - u)).
    { apply Rle_trans with ((1 + u)^4 / (1 + e3)).
      - unfold Rdiv. apply Rmult_le_compat_r;
          [apply Rlt_le, Rinv_0_lt_compat; lra | exact Hnum_hi].
      - unfold Rdiv. apply Rmult_le_compat_l.
        + apply pow_le. lra.
        + apply Rinv_le_contravar; lra. }
    assert (Hup : (1 + u)^4 / (1 - u) <= 1 + 6 * u).
    { apply (Rmult_le_reg_r (1 - u)); [lra|].
      unfold Rdiv. rewrite Rmult_assoc, Rinv_l; [|lra].
      replace ((1 + u) ^ 4 * 1)
        with (1 + 4 * u + 6 * (u * u) + 4 * (u * u * u) + u * u * u * u)
        by (simpl; ring).
      replace ((1 + 6 * u) * (1 - u))
        with (1 + 5 * u - 6 * (u * u)) by ring.
      lra. }
    lra.
Qed.

Theorem interp_linlin_error_flt :
  forall x0 y0 x1 y1 x : binary64,
    is_finite x0 = true ->
    is_finite y0 = true ->
    is_finite x1 = true ->
    is_finite y1 = true ->
    is_finite x = true ->
    B2R x0 < B2R x1 ->
    B2R x0 <= B2R x <= B2R x1 ->
    interp_linlin_flt_ok x0 y0 x1 y1 x ->
    is_finite (interp_linlin_flt x0 y0 x1 y1 x) = true /\
    Rabs (B2R (interp_linlin_flt x0 y0 x1 y1 x) -
          interp_linlin (B2R x0) (B2R y0) (B2R x1) (B2R y1) (B2R x))
    <= 8 * b64_u * (Rabs (B2R y0) + Rabs (B2R y1 - B2R y0)).
Proof.
  intros x0 y0 x1 y1 x Fx0 Fy0 Fx1 Fy1 Fx Hlt [Hlo Hhi] Hok.
  unfold interp_linlin_flt.
  set (dy := Bminus mode_NE y1 y0).
  set (dx := Bminus mode_NE x x0).
  set (span := Bminus mode_NE x1 x0).
  set (prod := Bmult mode_NE dy dx).
  set (quot := Bdiv mode_NE prod span).
  set (res := Bplus mode_NE y0 quot).
  (* Step 1: dy *)
  assert (Hdy : B2R dy = b64_rnd (B2R y1 - B2R y0) /\ is_finite dy = true).
  { unfold dy.
    pose proof (Bminus_correct b64_prec b64_emax b64_prec_gt_0 b64_prec_lt_emax
                  mode_NE y1 y0 Fy1 Fy0) as H.
    fold b64_fexp in H.
    rewrite Rlt_bool_true in H by exact (flt_ok_dy_ovf _ _ _ _ _ Hok).
    tauto. }
  destruct Hdy as [HdyR HdyF].
  (* Step 2: dx *)
  assert (Hdx : B2R dx = b64_rnd (B2R x - B2R x0) /\ is_finite dx = true).
  { unfold dx.
    pose proof (Bminus_correct b64_prec b64_emax b64_prec_gt_0 b64_prec_lt_emax
                  mode_NE x x0 Fx Fx0) as H.
    fold b64_fexp in H.
    rewrite Rlt_bool_true in H by exact (flt_ok_dx_ovf _ _ _ _ _ Hok).
    tauto. }
  destruct Hdx as [HdxR HdxF].
  (* Step 3: span *)
  assert (Hsp : B2R span = b64_rnd (B2R x1 - B2R x0) /\ is_finite span = true).
  { unfold span.
    pose proof (Bminus_correct b64_prec b64_emax b64_prec_gt_0 b64_prec_lt_emax
                  mode_NE x1 x0 Fx1 Fx0) as H.
    fold b64_fexp in H.
    rewrite Rlt_bool_true in H by exact (flt_ok_sp_ovf _ _ _ _ _ Hok).
    tauto. }
  destruct Hsp as [HspR HspF].
  (* Step 4: prod *)
  assert (Hpr : B2R prod = b64_rnd (B2R dy * B2R dx) /\ is_finite prod = true).
  { unfold prod.
    pose proof (Bmult_correct b64_prec b64_emax b64_prec_gt_0 b64_prec_lt_emax
                  mode_NE dy dx) as H.
    fold b64_fexp in H.
    rewrite HdyR, HdxR in H.
    rewrite Rlt_bool_true in H by exact (flt_ok_pr_ovf _ _ _ _ _ Hok).
    rewrite HdyR, HdxR. rewrite HdyF, HdxF in H.
    tauto. }
  destruct Hpr as [HprR HprF].
  (* Relative errors e1..e6 *)
  destruct (b64_rnd_normal_rel_error _ (flt_ok_dy_norm _ _ _ _ _ Hok))
    as [e1 [He1 Hre1]].
  destruct (b64_rnd_normal_rel_error _ (flt_ok_dx_norm _ _ _ _ _ Hok))
    as [e2 [He2 Hre2]].
  destruct (b64_rnd_normal_rel_error _ (flt_ok_sp_norm _ _ _ _ _ Hok))
    as [e3 [He3 Hre3]].
  destruct (b64_rnd_normal_rel_error _ (flt_ok_pr_norm _ _ _ _ _ Hok))
    as [e4 [He4 Hre4]].
  destruct (b64_rnd_normal_rel_error _ (flt_ok_qt_norm _ _ _ _ _ Hok))
    as [e5 [He5 Hre5]].
  destruct (b64_rnd_normal_rel_error _ (flt_ok_rs_norm _ _ _ _ _ Hok))
    as [e6 [He6 Hre6]].
  assert (Hu0 : 0 <= b64_u) by (apply Rlt_le, b64_u_pos).
  assert (Hu1 : b64_u <= / 16) by exact b64_u_le_inv16.
  assert (H1e3 : 0 < 1 + e3).
  { apply Rabs_le_inv in He3. lra. }
  assert (Hsp_pos : 0 < B2R span).
  { rewrite HspR. fold b64_rnd in Hre3. rewrite Hre3. nra. }
  assert (Hsp_nz : B2R span <> 0) by lra.
  (* Step 5: quot *)
  assert (Hqt : B2R quot = b64_rnd (B2R prod / B2R span) /\
                is_finite quot = true).
  { unfold quot.
    pose proof (Bdiv_correct b64_prec b64_emax b64_prec_gt_0 b64_prec_lt_emax
                  mode_NE prod span Hsp_nz) as H.
    fold b64_fexp in H.
    rewrite HprR, HdyR, HdxR, HspR in H.
    rewrite Rlt_bool_true in H by exact (flt_ok_qt_ovf _ _ _ _ _ Hok).
    rewrite HprR, HdyR, HdxR, HspR. rewrite HprF in H.
    tauto. }
  destruct Hqt as [HqtR HqtF].
  (* Step 6: res *)
  assert (Hrs : B2R res = b64_rnd (B2R y0 + B2R quot) /\
                is_finite res = true).
  { unfold res.
    pose proof (Bplus_correct b64_prec b64_emax b64_prec_gt_0 b64_prec_lt_emax
                  mode_NE y0 quot Fy0 HqtF) as H.
    fold b64_fexp in H.
    rewrite HqtR, HprR, HdyR, HdxR, HspR in H.
    rewrite Rlt_bool_true in H by exact (flt_ok_rs_ovf _ _ _ _ _ Hok).
    rewrite HqtR, HprR, HdyR, HdxR, HspR.
    tauto. }
  destruct Hrs as [HrsR HrsF].
  split; [exact HrsF|].
  (* Algebraic error bound *)
  fold b64_rnd in Hre1, Hre2, Hre3, Hre4, Hre5, Hre6.
  set (ry0 := B2R y0).
  set (dy0 := B2R y1 - B2R y0).
  set (dx0 := B2R x - B2R x0).
  set (sp0 := B2R x1 - B2R x0).
  set (qex := dy0 * dx0 / sp0).
  set (fac := (1 + e1) * (1 + e2) * (1 + e4) * (1 + e5) / (1 + e3)).
  set (del := fac - 1).
  assert (Hqt_eq : B2R quot = qex * fac).
  { rewrite HqtR, HprR, HdyR, HdxR, HspR, Hre5, Hre4, Hre1, Hre2, Hre3.
    unfold qex, fac, dy0, dx0, sp0. field. split; lra. }
  assert (Hrs_eq : B2R res = (ry0 + qex * (1 + del)) * (1 + e6)).
  { rewrite HrsR.
    rewrite <- HspR, <- HdxR, <- HdyR, <- HprR, <- HqtR in Hre6.
    rewrite Hre6, Hqt_eq. unfold del, ry0. ring. }
  assert (Hdel : Rabs del <= 6 * b64_u).
  { unfold del, fac.
    apply flt_factor_bound; try lra; assumption. }
  assert (Hdiff_eq : B2R res - interp_linlin (B2R x0) (B2R y0) (B2R x1) (B2R y1)
                       (B2R x) =
                     ry0 * e6 + qex * (del + e6 + del * e6)).
  { rewrite Hrs_eq. unfold interp_linlin, ry0, qex, dy0, dx0, sp0. ring. }
  fold dy dx span prod quot res.
  fold ry0 in Hdiff_eq.
  rewrite Hdiff_eq.
  assert (Hqex_le : Rabs qex <= Rabs dy0).
  { unfold qex.
    replace (dy0 * dx0 / sp0) with (dy0 * (dx0 / sp0))
      by (field; unfold sp0; lra).
    rewrite Rabs_mult.
    assert (Hfrac_pos : 0 <= dx0 / sp0).
    { apply my_Rdiv_le_0; unfold dx0, sp0; lra. }
    assert (Hfrac_le : dx0 / sp0 <= 1).
    { apply (Rmult_le_reg_r sp0); [unfold sp0; lra|].
      unfold Rdiv. rewrite Rmult_assoc, Rinv_l; unfold dx0, sp0; lra. }
    rewrite (Rabs_right (dx0 / sp0)) by (apply Rle_ge, Hfrac_pos).
    rewrite <- (Rmult_1_r (Rabs dy0)) at 2.
    apply Rmult_le_compat_l; [apply Rabs_pos | exact Hfrac_le]. }
  assert (Htri : Rabs (ry0 * e6 + qex * (del + e6 + del * e6)) <=
                 Rabs ry0 * Rabs e6 + Rabs qex * Rabs (del + e6 + del * e6)).
  { eapply Rle_trans; [apply Rabs_triang|].
    rewrite 2!Rabs_mult. lra. }
  assert (Hcomb : Rabs (del + e6 + del * e6) <= 8 * b64_u).
  { eapply Rle_trans; [apply Rabs_triang|].
    eapply Rle_trans.
    - apply Rplus_le_compat_r. apply Rabs_triang.
    - rewrite Rabs_mult.
      assert (Hmul : Rabs del * Rabs e6 <= (6 * b64_u) * b64_u).
      { apply Rmult_le_compat; try apply Rabs_pos; assumption. }
      assert (Hsq : 6 * b64_u * b64_u <= b64_u) by nra.
      lra. }
  eapply Rle_trans; [exact Htri|].
  fold ry0 dy0.
  assert (Ht1 : Rabs ry0 * Rabs e6 <= 8 * b64_u * Rabs ry0).
  { rewrite Rmult_comm. apply Rmult_le_compat_r; [apply Rabs_pos | lra]. }
  assert (Ht2 : Rabs qex * Rabs (del + e6 + del * e6) <= 8 * b64_u * Rabs dy0).
  { eapply Rle_trans.
    - apply Rmult_le_compat_l; [apply Rabs_pos | exact Hcomb].
    - rewrite Rmult_comm. apply Rmult_le_compat_l; [lra | exact Hqex_le]. }
  rewrite Rmult_plus_distr_l. unfold dy0 in Ht2. unfold ry0 in *. lra.
Qed.

(* - adaptive thinning section                                              - *)

(** Per-knot tolerance condition for dropping an interior knot [(xk, yk)]. *)
Definition knot_tol_ok (err err_floor x0 y0 x1 y1 xk yk : R) : Prop :=
  x0 < xk < x1 /\
  Rabs (yk - interp_linlin x0 y0 x1 y1 xk) <= err * Rabs yk + err_floor.

(** Inductive thinning relation relating a raw grid to a thinned grid. *)
Inductive thin_rel (err err_floor : R) :
  list (R * R) -> list (R * R) -> Prop :=
| thin_nil : thin_rel err err_floor [] []
| thin_single : forall p, thin_rel err err_floor [p] [p]
| thin_step : forall x0 y0 x1 y1 mid raw_tl thin_tl,
    x0 < x1 ->
    Forall (fun pk => knot_tol_ok err err_floor x0 y0 x1 y1 (fst pk) (snd pk))
      mid ->
    thin_rel err err_floor ((x1, y1) :: raw_tl) ((x1, y1) :: thin_tl) ->
    thin_rel err err_floor
      ((x0, y0) :: mid ++ (x1, y1) :: raw_tl)
      ((x0, y0) :: (x1, y1) :: thin_tl).

Lemma thin_rel_x_ge :
  forall err err_floor x0 y0 raw_tl thin_tl pk,
    thin_rel err err_floor ((x0, y0) :: raw_tl) ((x0, y0) :: thin_tl) ->
    In pk ((x0, y0) :: raw_tl) ->
    x0 <= fst pk /\ (fst pk = x0 -> snd pk = y0).
Proof.
  intros err err_floor x0 y0 raw_tl thin_tl pk Hrel.
  remember ((x0, y0) :: raw_tl) as raw eqn:Hraw.
  remember ((x0, y0) :: thin_tl) as th eqn:Hth.
  revert x0 y0 raw_tl thin_tl Hraw Hth pk.
  induction Hrel; intros ax ay art att Hraw Hth pk Hin.
  - discriminate.
  - inversion Hraw; subst. simpl in Hin.
    destruct Hin as [Heq | []]. subst pk. simpl. split; [lra | reflexivity].
  - inversion Hraw; subst. inversion Hth; subst.
    simpl in Hin. destruct Hin as [Heq | Hin].
    + subst pk. simpl. split; [lra | reflexivity].
    + apply in_app_or in Hin. destruct Hin as [Hmid | Htail].
      * rewrite Forall_forall in H0.
        specialize (H0 pk Hmid). destruct H0 as [[Hlo _] _].
        split; lra.
      * specialize (IHHrel x1 y1 raw_tl thin_tl eq_refl eq_refl pk Htail).
        destruct IHHrel as [Hge _].
        split; lra.
Qed.

Theorem adaptive_thinning_error_bound :
  forall raw thinned err err_floor xk yk,
    thin_rel err err_floor raw thinned ->
    err >= 0 ->
    err_floor >= 0 ->
    In (xk, yk) raw ->
    Rabs (yk - eval_pwl thinned xk) <= err * Rabs yk + err_floor.
Proof.
  intros raw thinned err err_floor xk yk Hrel Herr Hfloor.
  induction Hrel; intro Hin.
  - inversion Hin.
  - simpl in Hin. destruct Hin as [Heq | []]. subst p.
    unfold eval_pwl. destruct (Rlt_dec xk xk); [lra|].
    simpl. replace (yk - yk) with 0 by ring.
    rewrite Rabs_R0. pose proof (Rabs_pos yk). nra.
  - assert (Hrhs : 0 <= err * Rabs yk + err_floor)
      by (pose proof (Rabs_pos yk); nra).
    simpl in Hin. destruct Hin as [Heq | Hin].
    + inversion Heq; subst x0 y0.
      unfold eval_pwl. destruct (Rlt_dec xk xk); [lra|].
      simpl. destruct (Rle_dec xk x1); [|lra].
      rewrite interp_linlin_left by exact H.
      replace (yk - yk) with 0 by ring. rewrite Rabs_R0. exact Hrhs.
    + apply in_app_or in Hin. destruct Hin as [Hmid | Htail].
      * rewrite Forall_forall in H0.
        specialize (H0 (xk, yk) Hmid).
        simpl in H0. destruct H0 as [[Hlo Hhi] Hbound].
        unfold eval_pwl. destruct (Rlt_dec xk x0); [lra|].
        simpl. destruct (Rle_dec xk x1); [exact Hbound | lra].
      * pose proof (thin_rel_x_ge _ _ _ _ _ _ (xk, yk) Hrel Htail)
          as [Hxge Heqy].
        simpl in Hxge, Heqy.
        destruct (Req_dec xk x1) as [Hx1 | Hx1].
        -- subst xk. assert (yk = y1) by (apply Heqy; reflexivity). subst yk.
           unfold eval_pwl. destruct (Rlt_dec x1 x0); [lra|].
           simpl. destruct (Rle_dec x1 x1); [|lra].
           rewrite interp_linlin_right by exact H.
           replace (y1 - y1) with 0 by ring. rewrite Rabs_R0. exact Hrhs.
        -- assert (Hgt1 : x1 < xk) by lra.
           assert (Heval : eval_pwl ((x0, y0) :: (x1, y1) :: thin_tl) xk =
                           eval_pwl ((x1, y1) :: thin_tl) xk).
           { unfold eval_pwl.
             destruct (Rlt_dec xk x0); [lra|].
             destruct (Rlt_dec xk x1); [lra|].
             simpl. destruct (Rle_dec xk x1); [lra | reflexivity]. }
           rewrite Heval. apply IHHrel, Htail.
Qed.

Corollary adaptive_thinning_total_error :
  forall f raw thinned err1 err2 err_floor xk yk,
    thin_rel err2 err_floor raw thinned ->
    err1 >= 0 -> err2 >= 0 -> err_floor >= 0 ->
    In (xk, yk) raw ->
    Rabs (f xk - yk) <= err1 ->
    Rabs (f xk - eval_pwl thinned xk) <= err1 + err2 * Rabs yk + err_floor.
Proof.
  intros f raw thinned err1 err2 err_floor xk yk Hrel He1 He2 Hf Hin Hraw.
  pose proof (adaptive_thinning_error_bound raw thinned err2 err_floor xk yk
                Hrel He2 Hf Hin) as Hth.
  replace (f xk - eval_pwl thinned xk)
    with ((f xk - yk) + (yk - eval_pwl thinned xk)) by ring.
  eapply Rle_trans; [apply Rabs_triang | lra].
Qed.

(* - witnesses section                                                      - *)

(** Concrete 3-point ENDF-6 INT=2 segment: [(1, 2); (2, 5); (3, 4)]. *)
Definition witness_raw : list (R * R) := [(1, 2); (2, 5); (3, 4)].
Definition witness_thinned : list (R * R) := [(1, 2); (3, 4)].

Lemma witness_interp_midpoint :
  interp_linlin 1 2 2 5 (3 / 2) = 7 / 2.
Proof.
  unfold interp_linlin. field.
Qed.

Lemma witness_interp_midpoint_bounds :
  Rmin 2 5 <= interp_linlin 1 2 2 5 (3 / 2) <= Rmax 2 5.
Proof.
  apply interp_linlin_bounds; lra.
Qed.

Lemma witness_eval_pwl_midpoint :
  eval_pwl witness_raw (3 / 2) = 7 / 2.
Proof.
  unfold witness_raw, eval_pwl.
  destruct (Rlt_dec (3 / 2) 1); [lra|].
  simpl. destruct (Rle_dec (3 / 2) 2); [|lra].
  apply witness_interp_midpoint.
Qed.

Lemma witness_thin_rel :
  thin_rel (2 / 5) 0 witness_raw witness_thinned.
Proof.
  unfold witness_raw, witness_thinned.
  change ([(1, 2); (2, 5); (3, 4)]) with ((1, 2) :: [(2, 5)] ++ [(3, 4)]).
  apply thin_step.
  - lra.
  - constructor; [|constructor].
    unfold knot_tol_ok, interp_linlin. simpl.
    split; [lra|].
    replace (5 - (2 + (4 - 2) * (2 - 1) / (3 - 1))) with 2 by field.
    rewrite Rabs_right by lra.
    rewrite Rabs_right by lra.
    lra.
  - apply thin_single.
Qed.

Lemma witness_thinning_at_mid :
  Rabs (5 - eval_pwl witness_thinned 2) <= (2 / 5) * Rabs 5 + 0.
Proof.
  apply (adaptive_thinning_error_bound witness_raw witness_thinned
           (2 / 5) 0 2 5 witness_thin_rel); try lra.
  simpl. right. left. reflexivity.
Qed.

(** Helper constructing exact normal binary64 floats from integers/halves. *)
Lemma b64_f2r_normal :
  forall v : R,
    1 / 2 <= Rabs v ->
    flt_normal_or_zero v.
Proof.
  intros v Hv. right.
  unfold b64_emin, b64_prec.
  replace (-1074 + 53 - 1)%Z with (-1022)%Z by lia.
  eapply Rle_trans; [|exact Hv].
  assert (H : bpow radix2 (-1022) <= bpow radix2 (-1)).
  { apply bpow_le. lia. }
  assert (Hm1 : bpow radix2 (-1) = / 2).
  { unfold bpow. simpl. change (Z.pow_pos 2 1) with 2%Z. reflexivity. }
  rewrite Hm1 in H.
  eapply Rle_trans; [exact H | right; field].
Qed.

(** Helper: round-trips any small dyadic [m * 2^e] with [|e| <= 10]. *)
Lemma b64_rnd_exact_dyadic :
  forall (m e : Z),
    (Z.abs m < 100)%Z ->
    (-10 <= e <= 10)%Z ->
    b64_rnd (F2R (Float radix2 m e)) = F2R (Float radix2 m e).
Proof.
  intros m e Hm He.
  apply round_generic; [apply valid_rnd_N|].
  apply (generic_format_F2R' radix2 b64_fexp (F2R (Float radix2 m e))
           (Float radix2 m e)).
  - reflexivity.
  - intro Hnz_r. unfold cexp, b64_fexp, FLT_exp, b64_emin, b64_emax, b64_prec.
    simpl. apply Z.max_lub; [|lia].
    assert (Hmag : (Z.abs m < 2 ^ 7)%Z) by lia.
    assert (Hbound : Rabs (F2R (Float radix2 m e)) < bpow radix2 (e + 7)).
    { rewrite <- F2R_Zabs.
      replace (e + 7)%Z with (7 + e)%Z by lia.
      rewrite bpow_plus. unfold F2R. simpl.
      apply Rmult_lt_compat_r; [apply bpow_gt_0|].
      replace (bpow radix2 7) with (IZR (2 ^ 7))
        by (unfold bpow; simpl; reflexivity).
      apply IZR_lt. exact Hmag. }
    assert (Hmag_le : (mag radix2 (F2R (Float radix2 m e)) <= e + 7)%Z).
    { apply mag_le_bpow; [exact Hnz_r | exact Hbound]. }
    lia.
Qed.

(** Exact binary64 value of [interp_linlin] at [(1, 2); (2, 5)], [x = 1.5]. *)
Lemma b64_witness_exact_err :
  let m52 := Pos.shiftl 1 52 in
  let m51 := (3 * Pos.shiftl 1 51)%positive in
  let m50 := (5 * Pos.shiftl 1 50)%positive in
  let x0 : binary64 :=
    @B754_finite b64_prec b64_emax false m52 (-52)%Z eq_refl in
  let y0 : binary64 :=
    @B754_finite b64_prec b64_emax false m52 (-51)%Z eq_refl in
  let x1 : binary64 :=
    @B754_finite b64_prec b64_emax false m52 (-51)%Z eq_refl in
  let y1 : binary64 :=
    @B754_finite b64_prec b64_emax false m50 (-50)%Z eq_refl in
  let x : binary64 :=
    @B754_finite b64_prec b64_emax false m51 (-52)%Z eq_refl in
  B2R x0 = 1 /\ B2R y0 = 2 /\ B2R x1 = 2 /\ B2R y1 = 5 /\ B2R x = 3 / 2 /\
  is_finite (interp_linlin_flt x0 y0 x1 y1 x) = true /\
  Rabs (B2R (interp_linlin_flt x0 y0 x1 y1 x) -
        interp_linlin (B2R x0) (B2R y0) (B2R x1) (B2R y1) (B2R x))
  <= 8 * b64_u * (Rabs (B2R y0) + Rabs (B2R y1 - B2R y0)).
Proof.
  intros m52 m51 m50 x0 y0 x1 y1 x.
  assert (Hp52 : IZR (Z.pos m52) = bpow radix2 52).
  { change (bpow radix2 52) with (IZR (2 ^ 52)). f_equal. }
  assert (Hp51 : IZR (Z.pos m51) = 3 * bpow radix2 51).
  { unfold m51. rewrite Pos2Z.inj_mul, mult_IZR.
    change (IZR (Z.pos 3)) with 3. f_equal. }
  assert (Hp50 : IZR (Z.pos m50) = 5 * bpow radix2 50).
  { unfold m50. rewrite Pos2Z.inj_mul, mult_IZR.
    change (IZR (Z.pos 5)) with 5. f_equal. }
  assert (Hx0 : B2R x0 = 1).
  { unfold x0. simpl B2R. unfold F2R. simpl Fnum. simpl Fexp.
    rewrite Hp52, <- bpow_plus. reflexivity. }
  assert (Hy0 : B2R y0 = 2).
  { unfold y0. simpl B2R. unfold F2R. simpl Fnum. simpl Fexp.
    rewrite Hp52, <- bpow_plus.
    replace (52 + -51)%Z with 1%Z by lia. reflexivity. }
  assert (Hx1 : B2R x1 = 2) by exact Hy0.
  assert (Hy1 : B2R y1 = 5).
  { unfold y1. simpl B2R. unfold F2R. simpl Fnum. simpl Fexp.
    rewrite Hp50, Rmult_assoc, <- bpow_plus.
    replace (50 + -50)%Z with 0%Z by lia.
    simpl. ring. }
  assert (Hx : B2R x = 3 / 2).
  { unfold x. simpl B2R. unfold F2R. simpl Fnum. simpl Fexp.
    rewrite Hp51, Rmult_assoc, <- bpow_plus.
    replace (51 + -52)%Z with (-1)%Z by lia.
    unfold bpow. simpl. change (Z.pow_pos 2 1) with 2%Z. field. }
  repeat split; try assumption.
  assert (Hdy : b64_rnd (B2R y1 - B2R y0) = 3).
  { rewrite Hy1, Hy0.
    assert (Heq : 5 - 2 = F2R (Float radix2 3 0)) by (unfold F2R; simpl; ring).
    rewrite Heq, b64_rnd_exact_dyadic by lia. unfold F2R; simpl; ring. }
  assert (Hdx : b64_rnd (B2R x - B2R x0) = 1 / 2).
  { rewrite Hx, Hx0.
    assert (Heq : 3 / 2 - 1 = F2R (Float radix2 1 (-1)))
      by (unfold F2R, bpow; simpl; change (Z.pow_pos 2 1) with 2%Z; field).
    rewrite Heq, b64_rnd_exact_dyadic by lia.
    unfold F2R, bpow; simpl; change (Z.pow_pos 2 1) with 2%Z; field. }
  assert (Hsp : b64_rnd (B2R x1 - B2R x0) = 1).
  { rewrite Hx1, Hx0.
    assert (Heq : 2 - 1 = F2R (Float radix2 1 0)) by (unfold F2R; simpl; ring).
    rewrite Heq, b64_rnd_exact_dyadic by lia. unfold F2R; simpl; ring. }
  assert (Hpr : b64_rnd (3 * (1 / 2)) = 3 / 2).
  { assert (Heq : 3 * (1 / 2) = F2R (Float radix2 3 (-1)))
      by (unfold F2R, bpow; simpl; change (Z.pow_pos 2 1) with 2%Z; field).
    rewrite Heq, b64_rnd_exact_dyadic by lia.
    unfold F2R, bpow; simpl; change (Z.pow_pos 2 1) with 2%Z; field. }
  assert (Hqt : b64_rnd ((3 / 2) / 1) = 3 / 2).
  { assert (Heq : (3 / 2) / 1 = F2R (Float radix2 3 (-1)))
      by (unfold F2R, bpow; simpl; change (Z.pow_pos 2 1) with 2%Z; field).
    rewrite Heq, b64_rnd_exact_dyadic by lia.
    unfold F2R, bpow; simpl; change (Z.pow_pos 2 1) with 2%Z; field. }
  assert (Hrs : b64_rnd (2 + 3 / 2) = 7 / 2).
  { assert (Heq : 2 + 3 / 2 = F2R (Float radix2 7 (-1)))
      by (unfold F2R, bpow; simpl; change (Z.pow_pos 2 1) with 2%Z; field).
    rewrite Heq, b64_rnd_exact_dyadic by lia.
    unfold F2R, bpow; simpl; change (Z.pow_pos 2 1) with 2%Z; field. }
  assert (Hovf_small : forall v : R, Rabs v < 10 -> v < bpow radix2 b64_emax).
  { intros v Hv. eapply Rlt_trans; [apply Rle_lt_trans with (Rabs v);
      [apply Rle_abs | exact Hv]|].
    apply Rlt_le_trans with (bpow radix2 4).
    - unfold bpow. simpl. lra.
    - apply bpow_le. unfold b64_emax. lia. }
  assert (Hok : interp_linlin_flt_ok x0 y0 x1 y1 x).
  { constructor.
    - apply b64_f2r_normal. rewrite Hy1, Hy0. rewrite Rabs_right; lra.
    - rewrite Hdy, Rabs_right by lra. apply Hovf_small. rewrite Rabs_right; lra.
    - apply b64_f2r_normal. rewrite Hx, Hx0. rewrite Rabs_right; lra.
    - rewrite Hdx, Rabs_right by lra. apply Hovf_small. rewrite Rabs_right; lra.
    - apply b64_f2r_normal. rewrite Hx1, Hx0. rewrite Rabs_right; lra.
    - rewrite Hsp, Rabs_right by lra. apply Hovf_small. rewrite Rabs_right; lra.
    - rewrite Hdy, Hdx. apply b64_f2r_normal. rewrite Rabs_right; lra.
    - rewrite Hdy, Hdx, Hpr, Rabs_right by lra.
      apply Hovf_small. rewrite Rabs_right; lra.
    - rewrite Hdy, Hdx, Hpr, Hsp. apply b64_f2r_normal.
      rewrite Rabs_right; lra.
    - rewrite Hdy, Hdx, Hpr, Hsp, Hqt, Rabs_right by lra.
      apply Hovf_small. rewrite Rabs_right; lra.
    - rewrite Hdy, Hdx, Hpr, Hsp, Hqt, Hy0. apply b64_f2r_normal.
      rewrite Rabs_right; lra.
    - rewrite Hdy, Hdx, Hpr, Hsp, Hqt, Hy0, Hrs, Rabs_right by lra.
      apply Hovf_small. rewrite Rabs_right; lra. }
  apply interp_linlin_error_flt; try reflexivity; try lra; assumption.
Qed.
