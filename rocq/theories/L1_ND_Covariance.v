(* SPDX-License-Identifier: MIT *)
(* AtomeNdgen -- Layer 1 proofs: covariance PSD clip & Cholesky
 *
 * Toolchain: Rocq 9.3.1 + Flocq 4.2.2 (shared switch atome-rocq).
 * Style: 80 columns (scripts/check_rocq_style.sh).
 * OxCaml targets: lib/atome_bundle/covariance.ml, lib/atome_endf/errorr.ml.
 *)

From Stdlib Require Import ZArith Reals List Lra Lia.
From Flocq.Core Require Import Core.
From Flocq.Prop Require Import Relative.
Import ListNotations.
Open Scope R_scope.

(* - matrix symmetry section                                                - *)

Definition mat := nat -> nat -> R.

Definition sym_matrix (n : nat) (M : mat) : Prop :=
  forall i j, (i < n)%nat -> (j < n)%nat -> M i j = M j i.

Definition transpose (M : mat) : mat :=
  fun i j => M j i.

Definition diag (d : nat -> R) : mat :=
  fun i j => if Nat.eqb i j then d i else 0.

Fixpoint sum_n (n : nat) (f : nat -> R) : R :=
  match n with
  | O => 0
  | S k => sum_n k f + f k
  end.

Definition mat_mul (n : nat) (A B : mat) : mat :=
  fun i j => sum_n n (fun k => A i k * B k j).

Lemma sum_n_ext :
  forall n f g,
    (forall k, (k < n)%nat -> f k = g k) ->
    sum_n n f = sum_n n g.
Proof.
  induction n as [|k IH]; intros f g H; simpl; [reflexivity|].
  rewrite (IH f g) by (intros j Hj; apply H; lia).
  rewrite H by lia.
  reflexivity.
Qed.

Lemma sum_n_zero :
  forall n f,
    (forall k, (k < n)%nat -> f k = 0) ->
    sum_n n f = 0.
Proof.
  induction n as [|k IH]; intros f H; simpl; [reflexivity|].
  rewrite IH by (intros j Hj; apply H; lia).
  rewrite H by lia.
  lra.
Qed.

Lemma sum_n_le :
  forall n f g,
    (forall k, (k < n)%nat -> f k <= g k) ->
    sum_n n f <= sum_n n g.
Proof.
  induction n as [|k IH]; intros f g H; simpl; [lra|].
  assert (Htail : sum_n k f <= sum_n k g)
    by (apply IH; intros j Hj; apply H; lia).
  assert (Hlast : f k <= g k) by (apply H; lia).
  lra.
Qed.

Lemma sum_n_const :
  forall n c, sum_n n (fun _ => c) = INR n * c.
Proof.
  induction n as [|k IH]; intro c; cbn [sum_n]; [simpl; lra|].
  rewrite IH, S_INR. ring.
Qed.

Lemma sum_n_diag_r :
  forall n (f d : nat -> R) k,
    (k < n)%nat ->
    sum_n n (fun l => f l * (if Nat.eqb l k then d l else 0)) = f k * d k.
Proof.
  induction n as [|m IH]; intros f d k Hk; [lia|].
  simpl.
  destruct (Nat.eq_dec k m) as [-> | Hne].
  - rewrite Nat.eqb_refl.
    rewrite sum_n_zero; [lra|].
    intros l Hl.
    assert (Hlm : Nat.eqb l m = false) by (apply Nat.eqb_neq; lia).
    rewrite Hlm. ring.
  - assert (Hkm : Nat.eqb m k = false) by (apply Nat.eqb_neq; lia).
    rewrite Hkm, Rmult_0_r, Rplus_0_r.
    apply IH. lia.
Qed.

Theorem cov_symmetry_preserved :
  forall n Q d,
    let C := mat_mul n (mat_mul n Q (diag d)) (transpose Q) in
    sym_matrix n C.
Proof.
  intros n Q d C i j Hi Hj.
  unfold C, mat_mul, transpose, diag.
  apply sum_n_ext. intros k Hk.
  rewrite (sum_n_diag_r n (fun l => Q i l) d k Hk).
  rewrite (sum_n_diag_r n (fun l => Q j l) d k Hk).
  ring.
Qed.

(* - psd clip optimality section                                            - *)

Definition psd_clip_diag (lam : list R) : list R :=
  map (fun x => Rmax 0 x) lam.

Fixpoint frob_dist_sq (a b : list R) : R :=
  match a, b with
  | x :: xs, y :: ys => (x - y) * (x - y) + frob_dist_sq xs ys
  | _, _ => 0
  end.

Lemma scalar_psd_clip_optimal :
  forall l m,
    m >= 0 ->
    (l - Rmax 0 l) * (l - Rmax 0 l) <= (l - m) * (l - m).
Proof.
  intros l m Hm.
  destruct (Rle_dec 0 l) as [Hpos | Hneg].
  - rewrite Rmax_right by exact Hpos.
    assert (Hsq : 0 <= (l - m) * (l - m)) by (apply (Rle_0_sqr (l - m))).
    replace ((l - l) * (l - l)) with 0 by ring.
    exact Hsq.
  - rewrite Rmax_left by lra.
    assert (Hpos_prod : 0 <= m * (m - 2 * l)).
    { apply Rmult_le_pos; lra. }
    replace ((l - m) * (l - m)) with (l * l + m * (m - 2 * l)) by ring.
    replace ((l - 0) * (l - 0)) with (l * l) by ring.
    lra.
Qed.

Theorem psd_clip_frobenius_optimal :
  forall lam mu,
    length lam = length mu ->
    Forall (fun x => x >= 0) mu ->
    frob_dist_sq lam (psd_clip_diag lam) <= frob_dist_sq lam mu.
Proof.
  induction lam as [|l ls IH]; intros [|m ms] Hlen Hpos; simpl in *; try lia.
  - lra.
  - inversion Hlen as [Hlen'].
    inversion Hpos as [|? ? Hm Hms]; subst.
    specialize (IH ms Hlen' Hms).
    pose proof (scalar_psd_clip_optimal l m Hm).
    lra.
Qed.

(* - cholesky reconstruction bound section                                  - *)

Definition is_lower_tri (n : nat) (L : mat) : Prop :=
  forall i j, (i < n)%nat -> (j < n)%nat -> (i < j)%nat -> L i j = 0.

Definition mat_frob_sq (n : nat) (A : mat) : R :=
  sum_n n (fun i => sum_n n (fun j => A i j * A i j)).

Definition frob_norm_diff (n : nat) (A B : mat) : R :=
  sqrt (mat_frob_sq n (fun i j => A i j - B i j)).

Definition round_flt64 (x : R) : R :=
  round radix2 (FLT_exp (-1074) 53) (Znearest (fun _ => false)) x.

Lemma flt64_round_error_bound :
  forall x,
    Rabs (round_flt64 x - x) <=
    Rmax (bpow radix2 (-1075)) (Rabs x * bpow radix2 (-53)).
Proof.
  intro x.
  unfold round_flt64.
  destruct (error_N_FLT radix2 (-1074) 53 ltac:(lia) (fun _ => false) x)
    as [eps [eta [Heps [Heta [Hprod Hrnd]]]]].
  rewrite Hrnd.
  replace (x * (1 + eps) + eta - x) with (x * eps + eta) by ring.
  assert (Heps' : Rabs eps <= bpow radix2 (-53)).
  { eapply Rle_trans; [exact Heps|].
    change (/ 2) with (bpow radix2 (-1)).
    rewrite <- bpow_plus.
    apply Req_le. reflexivity. }
  assert (Heta' : Rabs eta <= bpow radix2 (-1075)).
  { eapply Rle_trans; [exact Heta|].
    change (/ 2) with (bpow radix2 (-1)).
    rewrite <- bpow_plus.
    apply Req_le. reflexivity. }
  apply Rmult_integral in Hprod as [-> | ->].
  - rewrite Rmult_0_r, Rplus_0_l.
    eapply Rle_trans; [exact Heta'|apply Rmax_l].
  - rewrite Rplus_0_r, Rabs_mult.
    eapply Rle_trans.
    + apply Rmult_le_compat_l; [apply Rabs_pos|exact Heps'].
    + apply Rmax_r.
Qed.

Lemma rabs_le_sq_le :
  forall x e, 0 <= e -> Rabs x <= e -> x * x <= e * e.
Proof.
  intros x e He Hle.
  apply Rabs_le_inv in Hle.
  nra.
Qed.

Theorem cholesky_reconstruction_bound :
  forall n C L eps,
    is_lower_tri n L ->
    0 <= eps ->
    (forall i j, (i < n)%nat -> (j < n)%nat ->
       Rabs (C i j - mat_mul n L (transpose L) i j) <= eps) ->
    frob_norm_diff n C (mat_mul n L (transpose L)) <= INR n * eps.
Proof.
  intros n C L eps _ Heps Hentry.
  unfold frob_norm_diff, mat_frob_sq.
  assert (Hnn : 0 <= INR n * eps).
  { apply Rmult_le_pos; [apply pos_INR|exact Heps]. }
  rewrite <- (sqrt_square (INR n * eps) Hnn).
  apply sqrt_le_1_alt.
  assert (Hrow : forall i, (i < n)%nat ->
    sum_n n (fun j =>
      (C i j - mat_mul n L (transpose L) i j) *
      (C i j - mat_mul n L (transpose L) i j)) <= INR n * (eps * eps)).
  { intros i Hi.
    rewrite <- (sum_n_const n (eps * eps)).
    apply sum_n_le. intros j Hj.
    apply rabs_le_sq_le; [exact Heps|apply Hentry; assumption]. }
  eapply Rle_trans.
  - apply sum_n_le. exact Hrow.
  - rewrite sum_n_const. lra.
Qed.

Corollary cholesky_reconstruction_flt64_bound :
  forall n C L M,
    is_lower_tri n L ->
    0 <= M ->
    (forall i j, (i < n)%nat -> (j < n)%nat ->
       C i j = round_flt64 (mat_mul n L (transpose L) i j) /\
       Rabs (mat_mul n L (transpose L) i j) <= M) ->
    frob_norm_diff n C (mat_mul n L (transpose L)) <=
    INR n * Rmax (bpow radix2 (-1075)) (M * bpow radix2 (-53)).
Proof.
  intros n C L M Htri HM Hflt.
  set (eps := Rmax (bpow radix2 (-1075)) (M * bpow radix2 (-53))).
  assert (Heps : 0 <= eps).
  { eapply Rle_trans; [|apply Rmax_l]. apply Rlt_le. apply bpow_gt_0. }
  apply (cholesky_reconstruction_bound n C L eps Htri Heps).
  intros i j Hi Hj.
  destruct (Hflt i j Hi Hj) as [Heq Hbound].
  rewrite Heq.
  eapply Rle_trans; [apply flt64_round_error_bound|].
  apply Rmax_lub; [apply Rmax_l|].
  eapply Rle_trans; [|apply Rmax_r].
  apply Rmult_le_compat_r; [apply Rlt_le; apply bpow_gt_0|exact Hbound].
Qed.

(* - non vacuity witnesses section                                          - *)

Definition mat_2x2 (a b c d : R) : mat :=
  fun i j =>
    match i, j with
    | O, O => a
    | O, S O => b
    | S O, O => c
    | S O, S O => d
    | _, _ => 0
    end.

Definition eig_q2 : mat :=
  let s := / sqrt 2 in
  mat_2x2 s s s (- s).

Definition eig_d2 (i : nat) : R :=
  match i with
  | O => 3
  | S O => -1
  | _ => 0
  end.

Definition eig_d2_clipped (i : nat) : R :=
  match i with
  | O => 3
  | _ => 0
  end.

Lemma witness_indefinite_2x2_psd_clip :
  let C := mat_2x2 1 2 2 1 in
  let C_psd := mat_2x2 (3 / 2) (3 / 2) (3 / 2) (3 / 2) in
  let L := mat_2x2 (sqrt (3 / 2)) 0 (sqrt (3 / 2)) 0 in
  sym_matrix 2 C /\
  (forall i j, (i < 2)%nat -> (j < 2)%nat ->
     mat_mul 2 (mat_mul 2 eig_q2 (diag eig_d2)) (transpose eig_q2) i j =
     C i j) /\
  (forall i j, (i < 2)%nat -> (j < 2)%nat ->
     mat_mul 2 (mat_mul 2 eig_q2 (diag eig_d2_clipped))
             (transpose eig_q2) i j = C_psd i j) /\
  psd_clip_diag [3; -1] = [3; 0] /\
  frob_dist_sq [3; -1] (psd_clip_diag [3; -1]) = 1 /\
  frob_dist_sq [3; -1] (psd_clip_diag [3; -1]) <=
    frob_dist_sq [3; -1] [2; 1] /\
  mat_frob_sq 2 (fun i j => C i j - C_psd i j) = 1 /\
  is_lower_tri 2 L /\
  frob_norm_diff 2 C_psd (mat_mul 2 L (transpose L)) <= 0.
Proof.
  intros C C_psd L.
  assert (Hsq2 : sqrt 2 * sqrt 2 = 2) by (apply sqrt_sqrt; lra).
  assert (Hne2 : sqrt 2 <> 0) by (apply Rgt_not_eq; apply sqrt_lt_R0; lra).
  assert (Hs2 : / sqrt 2 * / sqrt 2 = / 2).
  { field_simplify; try exact Hne2.
    change (sqrt 2 ^ 2) with (sqrt 2 * (sqrt 2 * 1)).
    rewrite Rmult_1_r, Hsq2. reflexivity. }
  assert (Hsq32 : sqrt (3 / 2) * sqrt (3 / 2) = 3 / 2)
    by (apply sqrt_sqrt; lra).
  split.
  { intros i j Hi Hj.
    destruct i as [|[|i']]; try lia; destruct j as [|[|j']]; try lia;
      simpl; lra. }
  split.
  { intros i j Hi Hj.
    unfold mat_mul, transpose, diag, eig_q2, eig_d2, C.
    destruct i as [|[|i']]; try lia; destruct j as [|[|j']]; try lia;
      simpl; field_simplify; try exact Hne2;
      change (sqrt 2 ^ 2) with (sqrt 2 * (sqrt 2 * 1));
      rewrite Rmult_1_r, Hsq2; lra. }
  split.
  { intros i j Hi Hj.
    unfold mat_mul, transpose, diag, eig_q2, eig_d2_clipped, C_psd.
    destruct i as [|[|i']]; try lia; destruct j as [|[|j']]; try lia;
      simpl; field_simplify; try exact Hne2;
      change (sqrt 2 ^ 2) with (sqrt 2 * (sqrt 2 * 1));
      rewrite Rmult_1_r, Hsq2; lra. }
  assert (Hclip : psd_clip_diag [3; -1] = [3; 0]).
  { unfold psd_clip_diag. simpl.
    rewrite Rmax_right by lra.
    rewrite Rmax_left by lra.
    reflexivity. }
  split; [exact Hclip|].
  split; [rewrite Hclip; simpl; lra|].
  split.
  { apply psd_clip_frobenius_optimal.
    - reflexivity.
    - repeat (constructor; try lra). }
  split; [unfold mat_frob_sq, C, C_psd; simpl; lra|].
  split.
  { intros i j Hi Hj Hij.
    destruct i as [|[|i']]; try lia; destruct j as [|[|j']]; try lia;
      reflexivity. }
  { rewrite <- (Rmult_0_r (INR 2)).
    apply (cholesky_reconstruction_bound 2 C_psd L 0).
    - intros i j Hi Hj Hij.
      destruct i as [|[|i']]; try lia; destruct j as [|[|j']]; try lia;
        reflexivity.
    - lra.
    - intros i j Hi Hj.
      unfold mat_mul, transpose, C_psd, L.
      destruct i as [|[|i']]; try lia; destruct j as [|[|j']]; try lia;
        simpl; rewrite Hsq32;
        replace (3 / 2 - (0 + 3 / 2 + 0 * 0)) with 0 by ring;
        rewrite Rabs_R0; lra. }
Qed.
