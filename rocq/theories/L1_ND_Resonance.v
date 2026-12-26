(* SPDX-License-Identifier: MIT *)
(* AtomeNdgen -- Layer 1 proofs: resolved-resonance reconstruction
 *
 * Toolchain: Rocq 9.3.1 + Flocq 4.2.2 (shared switch atome-rocq).
 * Style: 80 columns (scripts/check_rocq_style.sh).
 * OxCaml targets: mf2_resonance.ml, reconr.ml (doc/NJOY-MVP-SPEC.md).
 *)

From Stdlib Require Import Reals Lra Psatz List.
Import ListNotations.
Open Scope R_scope.

(* - complex algebra section                                                - *)

Record C : Type := mkC { cre : R; cim : R }.

Definition c0 : C := mkC 0 0.
Definition c1 : C := mkC 1 0.
Definition ci : C := mkC 0 1.

Definition cadd (a b : C) : C := mkC (cre a + cre b) (cim a + cim b).
Definition csub (a b : C) : C := mkC (cre a - cre b) (cim a - cim b).

Definition cmul (a b : C) : C :=
  mkC (cre a * cre b - cim a * cim b) (cre a * cim b + cim a * cre b).

Definition cconj (a : C) : C := mkC (cre a) (- cim a).
Definition cnorm2 (a : C) : R := cre a * cre a + cim a * cim a.

Definition cinv (a : C) : C :=
  mkC (cre a / cnorm2 a) (- cim a / cnorm2 a).

Definition cexp_i (theta : R) : C := mkC (cos theta) (sin theta).

Lemma cnorm2_nonneg : forall a : C, 0 <= cnorm2 a.
Proof. intros [ar ai]. unfold cnorm2. simpl. nra. Qed.

Lemma cnorm2_cmul :
  forall a b : C, cnorm2 (cmul a b) = cnorm2 a * cnorm2 b.
Proof. intros [ar ai] [br bi]. unfold cnorm2, cmul. simpl. ring. Qed.

Lemma cnorm2_cexp_i : forall theta : R, cnorm2 (cexp_i theta) = 1.
Proof.
  intro theta. unfold cnorm2, cexp_i. simpl.
  pose proof (sin2_cos2 theta) as H. unfold Rsqr in H. lra.
Qed.

Lemma my_Rdiv_le_0 : forall a b : R, 0 <= a -> 0 < b -> 0 <= a / b.
Proof.
  intros a b Ha Hb. unfold Rdiv.
  apply Rmult_le_pos; [exact Ha | apply Rlt_le, Rinv_0_lt_compat, Hb].
Qed.

Lemma cnorm2_cinv :
  forall a : C, 0 < cnorm2 a -> cnorm2 (cinv a) = / cnorm2 a.
Proof.
  intros [ar ai] Hpos. unfold cinv, cnorm2 in *. simpl in *.
  field. lra.
Qed.

Lemma c_eq :
  forall a b : C, cre a = cre b -> cim a = cim b -> a = b.
Proof. intros [ar ai] [br bi] H1 H2. simpl in *. subst. reflexivity. Qed.

Lemma cmul_cinv_r :
  forall a : C, 0 < cnorm2 a -> cmul a (cinv a) = c1.
Proof.
  intros [ar ai] Hpos. apply c_eq;
    unfold cmul, cinv, c1, cnorm2 in *; simpl in *;
    field; lra.
Qed.

(* - specification section                                                  - *)

(** Single Breit-Wigner resonance record for SLBW/MLBW (LRF=1, 2). *)
Record bw_res : Type := mkBwRes {
  br_er : R;
  br_gj : R;
  br_gn : R;
  br_gg : R;
  br_gf : R
}.

(** One MLBW spin group J containing all resonances sharing (l, J). *)
Record spin_group : Type := mkSpinGroup {
  sg_gj : R;
  sg_res : list bw_res
}.

(** Resolved-resonance parameters for SLBW (LRF=1) and MLBW (LRF=2). *)
Record res_params : Type := mkResParams {
  rp_l : nat;
  rp_k : R;
  rp_a : R;
  rp_phi : R;
  rp_res : list bw_res;
  rp_groups : list spin_group
}.

Definition sum_res_gj (rs : list bw_res) : R :=
  fold_right (fun r acc => br_gj r + acc) 0 rs.

Definition sum_grp_gj (gs : list spin_group) : R :=
  fold_right (fun g acc => sg_gj g + acc) 0 gs.

Definition valid_bw_res (r : bw_res) : Prop :=
  0 <= br_gj r /\ 0 <= br_gn r /\ 0 <= br_gg r /\ 0 <= br_gf r.

Definition valid_spin_group (g : spin_group) : Prop :=
  0 <= sg_gj g /\ Forall valid_bw_res (sg_res g).

Definition valid_resonance_params (p : res_params) : Prop :=
  0 < rp_k p /\
  0 < rp_a p /\
  Forall valid_bw_res (rp_res p) /\
  Forall valid_spin_group (rp_groups p) /\
  sum_res_gj (rp_res p) <= INR (2 * rp_l p + 1) /\
  sum_grp_gj (rp_groups p) <= INR (2 * rp_l p + 1).

(** SLBW per-resonance elastic, fission, and capture terms. *)
Definition bw_denom (r : bw_res) (E : R) : R :=
  let gt := br_gn r + br_gg r + br_gf r in
  (E - br_er r) * (E - br_er r) + (1 / 4) * gt * gt.

Definition slbw_res_el (phi E : R) (r : bw_res) : R :=
  let gt := br_gn r + br_gg r + br_gf r in
  let d := bw_denom r E in
  let diff := E - br_er r in
  if Req_EM_T d 0 then 0
  else
    let num :=
      4 * (sin phi * sin phi) * d +
      br_gn r * br_gn r -
      2 * br_gn r * gt * (sin phi * sin phi) +
      2 * br_gn r * diff * sin (2 * phi)
    in
    br_gj r * (num / d).

Definition bw_res_fis (E : R) (r : bw_res) : R :=
  let d := bw_denom r E in
  if Req_EM_T d 0 then 0 else br_gj r * (br_gn r * br_gf r / d).

Definition bw_res_cap (E : R) (r : bw_res) : R :=
  let d := bw_denom r E in
  if Req_EM_T d 0 then 0 else br_gj r * (br_gn r * br_gg r / d).

Definition slbw_xs (p : res_params) (E : R) : R * R * R * R :=
  let pi_k2 := PI / (rp_k p * rp_k p) in
  let s_phi := sin (rp_phi p) in
  let rem := INR (2 * rp_l p + 1) - sum_res_gj (rp_res p) in
  let pot := rem * (4 * s_phi * s_phi) in
  let s_el :=
    pi_k2 * (pot + fold_right (fun r a => slbw_res_el (rp_phi p) E r + a)
                     0 (rp_res p)) in
  let s_fis :=
    pi_k2 * fold_right (fun r a => bw_res_fis E r + a) 0 (rp_res p) in
  let s_cap :=
    pi_k2 * fold_right (fun r a => bw_res_cap E r + a) 0 (rp_res p) in
  (s_el + s_fis + s_cap, s_el, s_fis, s_cap).

(** MLBW spin-group G_J and H_J amplitudes (ENDF-6 Appendix D.1.2). *)
Definition mlbw_G (rs : list bw_res) (E : R) : R :=
  fold_right
    (fun r acc =>
       let gt := br_gn r + br_gg r + br_gf r in
       let d := bw_denom r E in
       (if Req_EM_T d 0 then 0 else (1 / 2) * br_gn r * gt / d) + acc)
    0 rs.

Definition mlbw_H (rs : list bw_res) (E : R) : R :=
  fold_right
    (fun r acc =>
       let d := bw_denom r E in
       (if Req_EM_T d 0 then 0 else br_gn r * (E - br_er r) / d) + acc)
    0 rs.

Definition mlbw_grp_el (phi E : R) (g : spin_group) : R :=
  let s_phi := sin phi in
  let re := mlbw_G (sg_res g) E - 2 * s_phi * s_phi in
  let im := mlbw_H (sg_res g) E + sin (2 * phi) in
  sg_gj g * (re * re + im * im).

Definition mlbw_grp_fis (E : R) (g : spin_group) : R :=
  sg_gj g *
  fold_right
    (fun r acc =>
       let d := bw_denom r E in
       (if Req_EM_T d 0 then 0 else br_gn r * br_gf r / d) + acc)
    0 (sg_res g).

Definition mlbw_grp_cap (E : R) (g : spin_group) : R :=
  sg_gj g *
  fold_right
    (fun r acc =>
       let d := bw_denom r E in
       (if Req_EM_T d 0 then 0 else br_gn r * br_gg r / d) + acc)
    0 (sg_res g).

Definition mlbw_xs (p : res_params) (E : R) : R * R * R * R :=
  let pi_k2 := PI / (rp_k p * rp_k p) in
  let s_phi := sin (rp_phi p) in
  let rem := INR (2 * rp_l p + 1) - sum_grp_gj (rp_groups p) in
  let pot := rem * (4 * s_phi * s_phi) in
  let s_el :=
    pi_k2 * (pot + fold_right (fun g a => mlbw_grp_el (rp_phi p) E g + a)
                     0 (rp_groups p)) in
  let s_fis :=
    pi_k2 * fold_right (fun g a => mlbw_grp_fis E g + a) 0 (rp_groups p) in
  let s_cap :=
    pi_k2 * fold_right (fun g a => mlbw_grp_cap E g + a) 0 (rp_groups p) in
  (s_el + s_fis + s_cap, s_el, s_fis, s_cap).

(* - nonnegativity section                                                  - *)

Lemma bw_denom_nonneg : forall (r : bw_res) (E : R), 0 <= bw_denom r E.
Proof.
  intros r E. unfold bw_denom. cbv zeta.
  set (d := E - br_er r). set (gt := br_gn r + br_gg r + br_gf r).
  assert (H1 : 0 <= d * d) by nra.
  assert (H2 : 0 <= gt * gt) by nra.
  replace (1 / 4 * gt * gt) with ((1 / 4) * (gt * gt)) by ring.
  nra.
Qed.

(** Exact sum-of-squares identity for the SLBW elastic numerator. *)
Lemma slbw_numerator_is_sos :
  forall phi diff gn gg gf : R,
    let gt := gn + gg + gf in
    let d := diff * diff + (1 / 4) * gt * gt in
    4 * (sin phi * sin phi) * d +
      gn * gn -
      2 * gn * gt * (sin phi * sin phi) +
      2 * gn * diff * sin (2 * phi) =
    (2 * diff * sin phi + gn * cos phi) *
      (2 * diff * sin phi + gn * cos phi) +
    ((gg + gf) * sin phi) * ((gg + gf) * sin phi).
Proof.
  intros phi diff gn gg gf gt d.
  rewrite sin_2a.
  pose proof (sin2_cos2 phi) as Hsc.
  unfold Rsqr in Hsc. unfold d, gt.
  transitivity
    ((2 * diff * sin phi + gn * cos phi) *
       (2 * diff * sin phi + gn * cos phi) +
     ((gg + gf) * sin phi) * ((gg + gf) * sin phi) +
     gn * gn * (1 - (sin phi * sin phi + cos phi * cos phi))).
  - field.
  - rewrite Hsc. ring.
Qed.

Lemma slbw_res_el_nonneg :
  forall phi E r, valid_bw_res r -> 0 <= slbw_res_el phi E r.
Proof.
  intros phi E r [Hgj [Hgn [Hgg Hgf]]].
  unfold slbw_res_el.
  destruct (Req_EM_T (bw_denom r E) 0) as [Hz | Hnz]; [lra|].
  assert (Hdpos : 0 < bw_denom r E).
  { pose proof (bw_denom_nonneg r E). lra. }
  apply Rmult_le_pos; [exact Hgj|].
  apply my_Rdiv_le_0; [|lra].
  pose proof (slbw_numerator_is_sos phi (E - br_er r) (br_gn r) (br_gg r)
                (br_gf r)) as Hsos.
  unfold bw_denom in *.
  change (E - br_er r) with (E - br_er r).
  cbv zeta in Hsos. rewrite Hsos.
  apply Rplus_le_le_0_compat; apply Rle_0_sqr || nra.
Qed.

Lemma bw_res_fis_nonneg :
  forall E r, valid_bw_res r -> 0 <= bw_res_fis E r.
Proof.
  intros E r [Hgj [Hgn [_ Hgf]]]. unfold bw_res_fis.
  destruct (Req_EM_T (bw_denom r E) 0); [lra|].
  assert (0 < bw_denom r E) by (pose proof (bw_denom_nonneg r E); lra).
  apply Rmult_le_pos; [exact Hgj|].
  apply my_Rdiv_le_0; nra.
Qed.

Lemma bw_res_cap_nonneg :
  forall E r, valid_bw_res r -> 0 <= bw_res_cap E r.
Proof.
  intros E r [Hgj [Hgn [Hgg _]]]. unfold bw_res_cap.
  destruct (Req_EM_T (bw_denom r E) 0); [lra|].
  assert (0 < bw_denom r E) by (pose proof (bw_denom_nonneg r E); lra).
  apply Rmult_le_pos; [exact Hgj|].
  apply my_Rdiv_le_0; nra.
Qed.

Lemma fold_nonneg :
  forall {A : Type} (f : A -> R) (xs : list A),
    Forall (fun x => 0 <= f x) xs ->
    0 <= fold_right (fun x a => f x + a) 0 xs.
Proof.
  intros A f xs H. induction H; simpl; lra.
Qed.

Lemma mlbw_grp_el_nonneg :
  forall phi E g, valid_spin_group g -> 0 <= mlbw_grp_el phi E g.
Proof.
  intros phi E g [Hgj _]. unfold mlbw_grp_el. cbv zeta.
  apply Rmult_le_pos; [exact Hgj|].
  apply Rplus_le_le_0_compat; apply Rle_0_sqr.
Qed.

Lemma mlbw_grp_fis_nonneg :
  forall E g, valid_spin_group g -> 0 <= mlbw_grp_fis E g.
Proof.
  intros E g [Hgj Hres]. unfold mlbw_grp_fis.
  apply Rmult_le_pos; [exact Hgj|].
  apply fold_nonneg. rewrite Forall_forall in *.
  intros r Hr. destruct (Hres r Hr) as [_ [Hgn [_ Hgf]]].
  destruct (Req_EM_T (bw_denom r E) 0); [lra|].
  assert (0 < bw_denom r E) by (pose proof (bw_denom_nonneg r E); lra).
  apply my_Rdiv_le_0; nra.
Qed.

Lemma mlbw_grp_cap_nonneg :
  forall E g, valid_spin_group g -> 0 <= mlbw_grp_cap E g.
Proof.
  intros E g [Hgj Hres]. unfold mlbw_grp_cap.
  apply Rmult_le_pos; [exact Hgj|].
  apply fold_nonneg. rewrite Forall_forall in *.
  intros r Hr. destruct (Hres r Hr) as [_ [Hgn [Hgg _]]].
  destruct (Req_EM_T (bw_denom r E) 0); [lra|].
  assert (0 < bw_denom r E) by (pose proof (bw_denom_nonneg r E); lra).
  apply my_Rdiv_le_0; nra.
Qed.

Theorem slbw_mlbw_nonneg :
  forall p E,
    valid_resonance_params p -> E > 0 ->
    let '(_, sl_el, sl_fis, sl_cap) := slbw_xs p E in
    let '(_, ml_el, ml_fis, ml_cap) := mlbw_xs p E in
    sl_el >= 0 /\ sl_fis >= 0 /\ sl_cap >= 0 /\
    ml_el >= 0 /\ ml_fis >= 0 /\ ml_cap >= 0.
Proof.
  intros p E [Hk [_ [Hres [Hgrps [Hsumr Hsumg]]]]] HE.
  unfold slbw_xs, mlbw_xs.
  assert (Hpi : 0 < PI / (rp_k p * rp_k p)).
  { apply Rdiv_lt_0_compat; [exact PI_RGT_0 | nra]. }
  assert (Hsl_el : 0 <= fold_right (fun r a => slbw_res_el (rp_phi p) E r + a)
                          0 (rp_res p)).
  { apply fold_nonneg. rewrite Forall_forall in *.
    intros r Hr. apply slbw_res_el_nonneg, Hres, Hr. }
  assert (Hsl_fis : 0 <= fold_right (fun r a => bw_res_fis E r + a)
                           0 (rp_res p)).
  { apply fold_nonneg. rewrite Forall_forall in *.
    intros r Hr. apply bw_res_fis_nonneg, Hres, Hr. }
  assert (Hsl_cap : 0 <= fold_right (fun r a => bw_res_cap E r + a)
                           0 (rp_res p)).
  { apply fold_nonneg. rewrite Forall_forall in *.
    intros r Hr. apply bw_res_cap_nonneg, Hres, Hr. }
  assert (Hml_el : 0 <= fold_right (fun g a => mlbw_grp_el (rp_phi p) E g + a)
                          0 (rp_groups p)).
  { apply fold_nonneg. rewrite Forall_forall in *.
    intros g Hg. apply mlbw_grp_el_nonneg, Hgrps, Hg. }
  assert (Hml_fis : 0 <= fold_right (fun g a => mlbw_grp_fis E g + a)
                           0 (rp_groups p)).
  { apply fold_nonneg. rewrite Forall_forall in *.
    intros g Hg. apply mlbw_grp_fis_nonneg, Hgrps, Hg. }
  assert (Hml_cap : 0 <= fold_right (fun g a => mlbw_grp_cap E g + a)
                           0 (rp_groups p)).
  { apply fold_nonneg. rewrite Forall_forall in *.
    intros g Hg. apply mlbw_grp_cap_nonneg, Hgrps, Hg. }
  assert (Hpot_r : 0 <= (INR (2 * rp_l p + 1) - sum_res_gj (rp_res p)) *
                        (4 * sin (rp_phi p) * sin (rp_phi p))) by nra.
  assert (Hpot_g : 0 <= (INR (2 * rp_l p + 1) - sum_grp_gj (rp_groups p)) *
                        (4 * sin (rp_phi p) * sin (rp_phi p))) by nra.
  repeat split; apply Rle_ge; nra.
Qed.

Theorem resonance_channel_closure :
  forall p E,
    valid_resonance_params p -> E > 0 ->
    let '(s_t, s_el, s_fis, s_cap) := mlbw_xs p E in
    s_t = s_el + s_fis + s_cap.
Proof.
  intros p E _ _. unfold mlbw_xs. reflexivity.
Qed.

(* - reich moore unitarity section                                          - *)

(** Reich-Moore single-channel reduced R-matrix resonance record. *)
Record rm_res : Type := mkRmRes {
  rm_er : R;
  rm_gn : R;
  rm_gg : R
}.

Record rm_params : Type := mkRmParams {
  rm_pen : R;
  rm_phi : R;
  rm_res_list : list rm_res
}.

Definition valid_rm_res (r : rm_res) : Prop :=
  0 <= rm_gn r /\ 0 <= rm_gg r.

Definition valid_rm_params (p : rm_params) : Prop :=
  0 <= rm_pen p /\ Forall valid_rm_res (rm_res_list p).

(** Single resonance term: (1/2) * P * Gn / ((Er - E) - (i/2) * Gg). *)
Definition rm_term (P E : R) (r : rm_res) : C :=
  let diff := rm_er r - E in
  let hgg := (1 / 2) * rm_gg r in
  let d := diff * diff + hgg * hgg in
  if Req_EM_T d 0 then c0
  else
    let num := (1 / 2) * P * rm_gn r in
    mkC (num * diff / d) (num * hgg / d).

(** Reduced Reich-Moore R-function summing over all resonances. *)
Definition rm_R (p : rm_params) (E : R) : C :=
  fold_right (fun r acc => cadd (rm_term (rm_pen p) E r) acc)
    c0 (rm_res_list p).

(** Cayley transform U = e^{-i phi}(1+iR)(1-iR)^{-1}e^{-i phi}. *)
Definition rm_collision_matrix (p : rm_params) (E : R) : C :=
  let Rval := rm_R p E in
  let phase := cexp_i (- rm_phi p) in
  let num := cadd c1 (cmul ci Rval) in
  let den := csub c1 (cmul ci Rval) in
  cmul phase (cmul (cmul num (cinv den)) phase).

Lemma rm_term_im_nonneg :
  forall P E r, 0 <= P -> valid_rm_res r -> 0 <= cim (rm_term P E r).
Proof.
  intros P E r HP [Hgn Hgg]. unfold rm_term.
  destruct (Req_EM_T _ 0) as [_ | Hnz]; [simpl; lra|].
  simpl.
  assert (Hd : 0 < (rm_er r - E) * (rm_er r - E) +
                   (1 / 2 * rm_gg r) * (1 / 2 * rm_gg r)).
  { assert (H1 : 0 <= (rm_er r - E) * (rm_er r - E)) by apply Rle_0_sqr.
    assert (H2 : 0 <= (1 / 2 * rm_gg r) * (1 / 2 * rm_gg r)) by apply Rle_0_sqr.
    lra. }
  apply my_Rdiv_le_0; [|exact Hd].
  apply Rmult_le_pos; [|lra].
  apply Rmult_le_pos; [|exact Hgn].
  lra.
Qed.

Lemma rm_R_im_nonneg_list :
  forall P E rs,
    0 <= P ->
    Forall valid_rm_res rs ->
    0 <= cim (fold_right (fun r acc => cadd (rm_term P E r) acc) c0 rs).
Proof.
  intros P E rs HP Hrs.
  induction Hrs; simpl; [unfold c0; simpl; lra|].
  apply Rplus_le_le_0_compat;
    [apply rm_term_im_nonneg; assumption | exact IHHrs].
Qed.

Lemma rm_R_im_nonneg :
  forall p E, valid_rm_params p -> 0 <= cim (rm_R p E).
Proof.
  intros p E [HP Hrs]. apply rm_R_im_nonneg_list; assumption.
Qed.

Lemma rm_R_im_zero_lossless :
  forall p E,
    Forall (fun r => rm_gg r = 0) (rm_res_list p) ->
    cim (rm_R p E) = 0.
Proof.
  intros p E Hzero. unfold rm_R.
  induction Hzero; simpl; [reflexivity|].
  rewrite IHHzero, Rplus_0_r.
  unfold rm_term. rewrite H.
  destruct (Req_EM_T _ 0); simpl; [reflexivity|].
  unfold Rdiv. ring.
Qed.

(** Exact Cayley denominator lower bound: |1 - i R|^2 >= 1 when Im(R) >= 0. *)
Lemma cayley_den_ge_1 :
  forall z : C, 0 <= cim z -> 1 <= cnorm2 (csub c1 (cmul ci z)).
Proof.
  intros [zr zi] Hzi. unfold cnorm2, csub, cmul, c1, ci. simpl in *. nra.
Qed.

(** Exact Cayley unitarity defect: 1 - |U|^2 = 4 Im(R) / |1 - i R|^2. *)
Lemma cayley_unitarity_defect :
  forall phi : R, forall z : C,
    0 <= cim z ->
    let U := cmul (cexp_i (- phi))
               (cmul (cmul (cadd c1 (cmul ci z))
                           (cinv (csub c1 (cmul ci z))))
                     (cexp_i (- phi))) in
    1 - cnorm2 U = 4 * cim z / cnorm2 (csub c1 (cmul ci z)).
Proof.
  intros phi [zr zi] Hzi U.
  assert (Hden_pos : 0 < cnorm2 (csub c1 (cmul ci (mkC zr zi)))).
  { pose proof (cayley_den_ge_1 (mkC zr zi) Hzi). lra. }
  unfold U.
  rewrite 3!cnorm2_cmul.
  rewrite cnorm2_cexp_i.
  rewrite cnorm2_cinv by exact Hden_pos.
  unfold cnorm2, cadd, csub, cmul, c1, ci in *. simpl in *.
  field. lra.
Qed.

Theorem reich_moore_unitarity :
  forall p E,
    valid_rm_params p ->
    let Rval := rm_R p E in
    let U := rm_collision_matrix p E in
    let den := csub c1 (cmul ci Rval) in
    0 < cnorm2 den /\
    1 - cnorm2 U = 4 * cim Rval / cnorm2 den /\
    0 <= cnorm2 U <= 1 /\
    (Forall (fun r => rm_gg r = 0) (rm_res_list p) -> cnorm2 U = 1).
Proof.
  intros p E Hp Rval U den.
  assert (Him : 0 <= cim Rval) by (apply rm_R_im_nonneg, Hp).
  assert (Hden1 : 1 <= cnorm2 den) by (apply cayley_den_ge_1, Him).
  assert (Hden_pos : 0 < cnorm2 den) by lra.
  assert (Hdef : 1 - cnorm2 U = 4 * cim Rval / cnorm2 den).
  { exact (cayley_unitarity_defect (rm_phi p) Rval Him). }
  repeat split.
  - exact Hden_pos.
  - exact Hdef.
  - apply cnorm2_nonneg.
  - assert (0 <= 4 * cim Rval / cnorm2 den) by (apply my_Rdiv_le_0; lra).
    lra.
  - intro Hgg0.
    assert (Hz : cim Rval = 0) by (apply rm_R_im_zero_lossless, Hgg0).
    rewrite Hz in Hdef.
    replace (4 * 0 / cnorm2 den) with 0 in Hdef by (field; lra).
    lra.
Qed.

(* - witnesses section                                                      - *)

(** Concrete single s-wave (l=0) resonance witness at E = E_r = 10. *)
Definition witness_bw_res : bw_res :=
  mkBwRes 10 (1 / 2) (1 / 10) (1 / 20) (1 / 50).

Definition witness_res_params : res_params :=
  mkResParams 0%nat 1 1 1 [witness_bw_res]
    [mkSpinGroup (1 / 2) [witness_bw_res]].

Lemma witness_res_valid : valid_resonance_params witness_res_params.
Proof.
  unfold valid_resonance_params, witness_res_params, witness_bw_res.
  repeat split; simpl; try lra;
    repeat (constructor; [repeat split; simpl; try lra|]); try constructor.
  all: unfold valid_spin_group, valid_bw_res; simpl; repeat split; try lra.
  all: constructor; [repeat split; simpl; try lra | constructor].
Qed.

Lemma witness_slbw_mlbw_nonneg_at_er :
  let '(_, sl_el, sl_fis, sl_cap) := slbw_xs witness_res_params 10 in
  let '(_, ml_el, ml_fis, ml_cap) := mlbw_xs witness_res_params 10 in
  sl_el >= 0 /\ sl_fis >= 0 /\ sl_cap >= 0 /\
  ml_el >= 0 /\ ml_fis >= 0 /\ ml_cap >= 0.
Proof.
  apply slbw_mlbw_nonneg; [exact witness_res_valid | lra].
Qed.

Lemma witness_closure_at_er :
  let '(s_t, s_el, s_fis, s_cap) := mlbw_xs witness_res_params 10 in
  s_t = s_el + s_fis + s_cap.
Proof.
  apply resonance_channel_closure; [exact witness_res_valid | lra].
Qed.

(** Concrete Reich-Moore s-wave witness: Gn=1/10, Gg=1/20, P=1 at E=Er=10. *)
Definition witness_rm_params : rm_params :=
  mkRmParams 1 1 [mkRmRes 10 (1 / 10) (1 / 20)].

Definition witness_rm_lossless : rm_params :=
  mkRmParams 1 1 [mkRmRes 10 (1 / 10) 0].

Lemma witness_rm_R_at_er :
  rm_R witness_rm_params 10 = mkC 0 2.
Proof.
  unfold rm_R, witness_rm_params. simpl.
  unfold rm_term. simpl.
  destruct (Req_EM_T _ 0) as [Hz | Hnz]; [lra|].
  apply c_eq; unfold cadd, c0; simpl; field.
Qed.

Lemma witness_rm_U_norm2_at_er :
  cnorm2 (rm_collision_matrix witness_rm_params 10) = 1 / 9.
Proof.
  pose proof (cayley_unitarity_defect 1 (mkC 0 2)
                (ltac:(simpl; lra) : 0 <= cim (mkC 0 2))) as Hdef.
  cbv zeta in Hdef.
  assert (Hden : cnorm2 (csub c1 (cmul ci (mkC 0 2))) = 9).
  { unfold cnorm2, csub, cmul, c1, ci. simpl. field. }
  rewrite Hden in Hdef. simpl in Hdef.
  unfold rm_collision_matrix. simpl. rewrite witness_rm_R_at_er.
  lra.
Qed.

Lemma witness_rm_lossless_unitary :
  cnorm2 (rm_collision_matrix witness_rm_lossless 10) = 1.
Proof.
  pose proof (reich_moore_unitarity witness_rm_lossless 10) as H.
  assert (Hv : valid_rm_params witness_rm_lossless).
  { unfold valid_rm_params, witness_rm_lossless. split; [simpl; lra|].
    constructor; [unfold valid_rm_res; simpl; split; lra | constructor]. }
  destruct (H Hv) as [_ [_ [_ Hloss]]].
  apply Hloss. constructor; [reflexivity | constructor].
Qed.
