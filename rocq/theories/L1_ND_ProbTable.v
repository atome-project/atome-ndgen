(* SPDX-License-Identifier: MIT *)
(* AtomeNdgen -- Layer 1 verified spec: URR probability tables & Bondarenko.
 *
 * Toolchain: Rocq 9.3.1 + Stdlib Reals (switch atome-rocq).
 * Style: 80 columns, exact lowercase unique banners, ASCII <= / >= only.
 * OxCaml target: lib/atome_endf/purr.ml (doc/BRIDGE-MAP.md rows ND-PT-1..3).
 *)

From Stdlib Require Import Reals List Sorting.Sorted Sorting.Permutation Lra.
Import ListNotations.
Open Scope R_scope.

(* - list sum and normalization section                                     - *)

Fixpoint list_sum (l : list R) : R :=
  match l with
  | [] => 0
  | x :: xs => x + list_sum xs
  end.

Lemma list_sum_app :
  forall l1 l2,
    list_sum (l1 ++ l2) = list_sum l1 + list_sum l2.
Proof.
  induction l1 as [| x xs IH]; intros l2; simpl.
  - ring.
  - rewrite IH. ring.
Qed.

Lemma list_sum_perm :
  forall l1 l2,
    Permutation l1 l2 ->
    list_sum l1 = list_sum l2.
Proof.
  intros l1 l2 Hperm.
  induction Hperm; simpl; lra.
Qed.

Lemma list_sum_map_scal :
  forall c l,
    list_sum (map (fun x => x * c) l) = list_sum l * c.
Proof.
  intros c l. induction l as [| x xs IH]; simpl.
  - ring.
  - rewrite IH. ring.
Qed.

Lemma list_sum_map_plus :
  forall (A : Type) (f g : A -> R) l,
    list_sum (map (fun x => f x + g x) l) =
    list_sum (map f l) + list_sum (map g l).
Proof.
  intros A f g l. induction l as [| x xs IH]; simpl.
  - ring.
  - rewrite IH. ring.
Qed.

Lemma list_sum_nonneg :
  forall l,
    Forall (fun x => x >= 0) l ->
    list_sum l >= 0.
Proof.
  intros l Hall. induction Hall; simpl; lra.
Qed.

Lemma list_sum_pos_exists :
  forall l,
    Forall (fun x => x >= 0) l ->
    list_sum l > 0 ->
    exists x, In x l /\ x > 0.
Proof.
  intros l Hall. induction Hall as [| x xs Hx Hxs IH]; simpl; intro Hpos.
  - lra.
  - destruct (Rgt_dec x 0) as [Hxg | Hxle].
    + exists x. split; [left; reflexivity | exact Hxg].
    + assert (Hxs_pos : list_sum xs > 0) by lra.
      destruct (IH Hxs_pos) as [y [Hyin Hypos]].
      exists y. split; [right; exact Hyin | exact Hypos].
Qed.

Definition normalize_weights (weights : list R) : list R :=
  let s := list_sum weights in
  map (fun w => w / s) weights.

Theorem prob_table_normalized :
  forall weights,
    Forall (fun w => w >= 0) weights ->
    list_sum weights > 0 ->
    list_sum (normalize_weights weights) = 1.
Proof.
  intros weights _ Hpos.
  unfold normalize_weights.
  change (list_sum (map (fun w => w * / list_sum weights) weights) = 1).
  rewrite list_sum_map_scal.
  apply Rinv_r.
  lra.
Qed.

Lemma normalize_weights_nonneg :
  forall weights,
    Forall (fun w => w >= 0) weights ->
    list_sum weights > 0 ->
    Forall (fun w => w >= 0) (normalize_weights weights).
Proof.
  intros weights Hall Hpos.
  unfold normalize_weights.
  apply Forall_map.
  eapply Forall_impl; [| exact Hall].
  intros w Hw. simpl.
  unfold Rdiv.
  apply Rle_ge, Rmult_le_pos; [lra |].
  left. apply Rinv_0_lt_compat. lra.
Qed.

(* - probability table definitions section                                  - *)

Record prob_band : Type := mk_prob_band {
  p_b : R;
  s_tot : R;
  s_ela : R;
  s_fis : R;
  s_cap : R
}.

Definition s_tot_le (a b : prob_band) : Prop :=
  a.(s_tot) <= b.(s_tot).

Definition prob_band_valid (b : prob_band) : Prop :=
  b.(p_b) >= 0 /\
  b.(s_ela) >= 0 /\
  b.(s_fis) >= 0 /\
  b.(s_cap) >= 0 /\
  b.(s_tot) = b.(s_ela) + b.(s_fis) + b.(s_cap).

Lemma prob_band_s_tot_nonneg :
  forall b, prob_band_valid b -> b.(s_tot) >= 0.
Proof.
  intros b [_ [He [Hf [Hc Ht]]]]. lra.
Qed.

Definition prob_table_raw_valid (bands : list prob_band) : Prop :=
  Forall prob_band_valid bands /\
  list_sum (map p_b bands) = 1.

Definition prob_table_valid (bands : list prob_band) : Prop :=
  Forall prob_band_valid bands /\
  list_sum (map p_b bands) = 1 /\
  StronglySorted s_tot_le bands.

Lemma prob_table_valid_nonempty :
  forall bands,
    prob_table_raw_valid bands ->
    bands <> [].
Proof.
  intros bands [_ Hsum] Heq.
  subst bands. simpl in Hsum. lra.
Qed.

(* - constructive sorting and monotonicity section                          - *)

Fixpoint insert_prob_band (b : prob_band) (l : list prob_band)
  : list prob_band :=
  match l with
  | [] => [b]
  | h :: t =>
    if Rle_dec b.(s_tot) h.(s_tot)
    then b :: h :: t
    else h :: insert_prob_band b t
  end.

Fixpoint sort_prob_bands (l : list prob_band) : list prob_band :=
  match l with
  | [] => []
  | h :: t => insert_prob_band h (sort_prob_bands t)
  end.

Lemma insert_prob_band_perm :
  forall b l,
    Permutation (insert_prob_band b l) (b :: l).
Proof.
  intros b l. induction l as [| h t IH]; simpl.
  - apply Permutation_refl.
  - destruct (Rle_dec b.(s_tot) h.(s_tot)) as [Hle | Hgt].
    + apply Permutation_refl.
    + eapply perm_trans.
      * apply perm_skip. exact IH.
      * apply perm_swap.
Qed.

Lemma sort_prob_bands_perm :
  forall l,
    Permutation (sort_prob_bands l) l.
Proof.
  induction l as [| h t IH]; simpl.
  - apply Permutation_refl.
  - eapply perm_trans.
    + apply insert_prob_band_perm.
    + apply perm_skip. exact IH.
Qed.

Lemma insert_prob_band_in :
  forall b x l,
    In x (insert_prob_band b l) <-> x = b \/ In x l.
Proof.
  intros b x l. split; intro Hin.
  - apply (Permutation_in x (insert_prob_band_perm b l)) in Hin.
    simpl in Hin. destruct Hin as [-> | Hl]; auto.
  - apply (Permutation_in x (Permutation_sym (insert_prob_band_perm b l))).
    simpl. destruct Hin as [-> | Hl]; auto.
Qed.

Lemma insert_prob_band_sorted :
  forall b l,
    StronglySorted s_tot_le l ->
    StronglySorted s_tot_le (insert_prob_band b l).
Proof.
  intros b l Hsort.
  induction Hsort as [| h t Hst IH Hall]; simpl.
  - constructor; [constructor | constructor].
  - destruct (Rle_dec b.(s_tot) h.(s_tot)) as [Hle | Hgt].
    + constructor.
      * constructor; [exact Hst | exact Hall].
      * constructor.
        -- exact Hle.
        -- eapply Forall_impl; [| exact Hall].
           intros x Hhx. unfold s_tot_le in *. lra.
    + constructor.
      * exact IH.
      * apply Forall_forall. intros x Hxin.
        apply insert_prob_band_in in Hxin.
        destruct Hxin as [-> | Hxt].
        -- unfold s_tot_le. lra.
        -- rewrite Forall_forall in Hall. exact (Hall x Hxt).
Qed.

Lemma sort_prob_bands_sorted :
  forall l,
    StronglySorted s_tot_le (sort_prob_bands l).
Proof.
  induction l as [| h t IH]; simpl.
  - constructor.
  - apply insert_prob_band_sorted. exact IH.
Qed.

Theorem prob_table_monotone_bands :
  forall bands,
    prob_table_raw_valid bands ->
    prob_table_valid (sort_prob_bands bands) /\
    StronglySorted (fun a b => a.(s_tot) <= b.(s_tot)) (sort_prob_bands bands).
Proof.
  intros bands [Hvalid Hsum].
  assert (Hperm : Permutation (sort_prob_bands bands) bands)
    by apply sort_prob_bands_perm.
  assert (Hsort : StronglySorted s_tot_le (sort_prob_bands bands))
    by apply sort_prob_bands_sorted.
  split.
  - refine (conj _ (conj _ Hsort)).
    + apply Forall_forall. intros x Hxin.
      rewrite Forall_forall in Hvalid.
      apply Hvalid.
      exact (Permutation_in _ Hperm Hxin).
    + rewrite <- Hsum.
      apply list_sum_perm.
      apply Permutation_map. exact Hperm.
  - exact Hsort.
Qed.

(* - bondarenko effective cross section section                             - *)

Fixpoint min_xs_aux (acc : R) (l : list R) : R :=
  match l with
  | [] => acc
  | x :: xs => min_xs_aux (Rmin acc x) xs
  end.

Fixpoint max_xs_aux (acc : R) (l : list R) : R :=
  match l with
  | [] => acc
  | x :: xs => max_xs_aux (Rmax acc x) xs
  end.

Definition min_xs (proj : prob_band -> R) (bands : list prob_band) : R :=
  match map proj bands with
  | [] => 0
  | x :: xs => min_xs_aux x xs
  end.

Definition max_xs (proj : prob_band -> R) (bands : list prob_band) : R :=
  match map proj bands with
  | [] => 0
  | x :: xs => max_xs_aux x xs
  end.

Lemma min_xs_aux_le_acc :
  forall l acc, min_xs_aux acc l <= acc.
Proof.
  induction l as [| x xs IH]; simpl; intro acc.
  - lra.
  - eapply Rle_trans; [apply IH | apply Rmin_l].
Qed.

Lemma min_xs_aux_le_in :
  forall l acc y, In y l -> min_xs_aux acc l <= y.
Proof.
  induction l as [| x xs IH]; simpl; intros acc y Hin.
  - contradiction.
  - destruct Hin as [-> | Hxs].
    + eapply Rle_trans; [apply min_xs_aux_le_acc | apply Rmin_r].
    + apply IH. exact Hxs.
Qed.

Lemma max_xs_aux_ge_acc :
  forall l acc, acc <= max_xs_aux acc l.
Proof.
  induction l as [| x xs IH]; simpl; intro acc.
  - lra.
  - eapply Rle_trans; [apply Rmax_l | apply IH].
Qed.

Lemma max_xs_aux_ge_in :
  forall l acc y, In y l -> y <= max_xs_aux acc l.
Proof.
  induction l as [| x xs IH]; simpl; intros acc y Hin.
  - contradiction.
  - destruct Hin as [-> | Hxs].
    + eapply Rle_trans; [apply Rmax_r | apply max_xs_aux_ge_acc].
    + apply IH. exact Hxs.
Qed.

Lemma min_xs_le_in :
  forall proj bands b,
    In b bands ->
    min_xs proj bands <= proj b.
Proof.
  intros proj bands b Hin.
  unfold min_xs.
  destruct bands as [| b0 bs]; simpl in *.
  - contradiction.
  - destruct Hin as [-> | Hbs].
    + apply min_xs_aux_le_acc.
    + apply min_xs_aux_le_in. apply in_map. exact Hbs.
Qed.

Lemma max_xs_ge_in :
  forall proj bands b,
    In b bands ->
    proj b <= max_xs proj bands.
Proof.
  intros proj bands b Hin.
  unfold max_xs.
  destruct bands as [| b0 bs]; simpl in *.
  - contradiction.
  - destruct Hin as [-> | Hbs].
    + apply max_xs_aux_ge_acc.
    + apply max_xs_aux_ge_in. apply in_map. exact Hbs.
Qed.

Definition bondarenko_weight (s0 : R) (b : prob_band) : R :=
  b.(p_b) / (b.(s_tot) + s0).

Definition bondarenko_num (proj : prob_band -> R)
  (bands : list prob_band) (s0 : R) : R :=
  list_sum (map (fun b => bondarenko_weight s0 b * proj b) bands).

Definition bondarenko_den (bands : list prob_band) (s0 : R) : R :=
  list_sum (map (bondarenko_weight s0) bands).

Definition bondarenko_eff (proj : prob_band -> R)
  (bands : list prob_band) (s0 : R) : R :=
  bondarenko_num proj bands s0 / bondarenko_den bands s0.

Lemma bondarenko_weight_nonneg :
  forall s0 b,
    prob_band_valid b ->
    s0 > 0 ->
    bondarenko_weight s0 b >= 0.
Proof.
  intros s0 b Hval Hs0.
  assert (Hpb : b.(p_b) >= 0) by (destruct Hval as [? _]; lra).
  assert (Hst : b.(s_tot) >= 0) by exact (prob_band_s_tot_nonneg b Hval).
  unfold bondarenko_weight, Rdiv.
  apply Rle_ge, Rmult_le_pos; [lra |].
  left. apply Rinv_0_lt_compat. lra.
Qed.

Lemma bondarenko_den_pos :
  forall bands s0,
    prob_table_valid bands ->
    s0 > 0 ->
    bondarenko_den bands s0 > 0.
Proof.
  intros bands s0 [Hval [Hsum _]] Hs0.
  assert (Hpb_nn : Forall (fun x => x >= 0) (map p_b bands)).
  { apply Forall_map. eapply Forall_impl; [| exact Hval].
    intros b [Hpb _]. exact Hpb. }
  assert (Hpb_pos : list_sum (map p_b bands) > 0) by lra.
  destruct (list_sum_pos_exists _ Hpb_nn Hpb_pos) as [p [Hpin Hppos]].
  apply in_map_iff in Hpin.
  destruct Hpin as [b [Hpb_eq Hbin]].
  subst p.
  unfold bondarenko_den.
  clear Hpb_nn Hpb_pos Hsum.
  induction bands as [| h t IH]; simpl in *.
  - contradiction.
  - inversion Hval as [| ? ? Hvh Hvt]; subst.
    assert (Hwh : bondarenko_weight s0 h >= 0)
      by exact (bondarenko_weight_nonneg s0 h Hvh Hs0).
    destruct Hbin as [-> | Hbt].
    + assert (Hwt : list_sum (map (bondarenko_weight s0) t) >= 0).
      { apply list_sum_nonneg. apply Forall_map.
        eapply Forall_impl; [| exact Hvt].
        intros x Hvx. exact (bondarenko_weight_nonneg s0 x Hvx Hs0). }
      assert (Hst : b.(s_tot) >= 0) by exact (prob_band_s_tot_nonneg b Hvh).
      assert (Hwpos : bondarenko_weight s0 b > 0).
      { unfold bondarenko_weight, Rdiv.
        apply Rmult_lt_0_compat; [exact Hppos |].
        apply Rinv_0_lt_compat. lra. }
      lra.
    + assert (Htail : list_sum (map (bondarenko_weight s0) t) > 0)
        by exact (IH Hvt Hbt).
      lra.
Qed.

Lemma list_sum_weighted_le :
  forall (A : Type) (w f : A -> R) (M : R) (l : list A),
    (forall x, In x l -> w x >= 0 /\ f x <= M) ->
    list_sum (map (fun x => w x * f x) l) <= list_sum (map w l) * M.
Proof.
  intros A w f M l H.
  induction l as [| x xs IH]; simpl.
  - lra.
  - destruct (H x (or_introl eq_refl)) as [Hwx Hfx].
    assert (Hxs : list_sum (map (fun y => w y * f y) xs) <=
                  list_sum (map w xs) * M).
    { apply IH. intros y Hy. apply H. right. exact Hy. }
    nra.
Qed.

Lemma list_sum_weighted_ge :
  forall (A : Type) (w f : A -> R) (m : R) (l : list A),
    (forall x, In x l -> w x >= 0 /\ m <= f x) ->
    list_sum (map w l) * m <= list_sum (map (fun x => w x * f x) l).
Proof.
  intros A w f m l H.
  induction l as [| x xs IH]; simpl.
  - lra.
  - destruct (H x (or_introl eq_refl)) as [Hwx Hfx].
    assert (Hxs : list_sum (map w xs) * m <=
                  list_sum (map (fun y => w y * f y) xs)).
    { apply IH. intros y Hy. apply H. right. exact Hy. }
    nra.
Qed.

Theorem bondarenko_moment_bounds :
  forall proj bands s0,
    prob_table_valid bands ->
    s0 > 0 ->
    min_xs proj bands <= bondarenko_eff proj bands s0 /\
    bondarenko_eff proj bands s0 <= max_xs proj bands.
Proof.
  intros proj bands s0 Htab Hs0.
  assert (Hden : bondarenko_den bands s0 > 0)
    by exact (bondarenko_den_pos bands s0 Htab Hs0).
  destruct Htab as [Hval _].
  rewrite Forall_forall in Hval.
  unfold bondarenko_eff.
  split.
  - apply (Rmult_le_reg_r (bondarenko_den bands s0)); [exact Hden |].
    unfold Rdiv. rewrite Rmult_assoc, Rinv_l, Rmult_1_r by lra.
    rewrite Rmult_comm.
    unfold bondarenko_num, bondarenko_den.
    apply list_sum_weighted_ge.
    intros b Hb. split.
    + exact (bondarenko_weight_nonneg s0 b (Hval b Hb) Hs0).
    + exact (min_xs_le_in proj bands b Hb).
  - apply (Rmult_le_reg_r (bondarenko_den bands s0)); [exact Hden |].
    unfold Rdiv. rewrite Rmult_assoc, Rinv_l, Rmult_1_r by lra.
    rewrite Rmult_comm.
    unfold bondarenko_num, bondarenko_den.
    apply list_sum_weighted_le.
    intros b Hb. split.
    + exact (bondarenko_weight_nonneg s0 b (Hval b Hb) Hs0).
    + exact (max_xs_ge_in proj bands b Hb).
Qed.

Corollary bondarenko_channel_closure :
  forall bands s0,
    prob_table_valid bands ->
    s0 > 0 ->
    bondarenko_eff s_tot bands s0 =
    bondarenko_eff s_ela bands s0 +
    bondarenko_eff s_fis bands s0 +
    bondarenko_eff s_cap bands s0.
Proof.
  intros bands s0 Htab Hs0.
  assert (Hden : bondarenko_den bands s0 > 0)
    by exact (bondarenko_den_pos bands s0 Htab Hs0).
  destruct Htab as [Hval _].
  unfold bondarenko_eff, bondarenko_num.
  assert (Hnum :
    list_sum (map (fun b => bondarenko_weight s0 b * s_tot b) bands) =
    list_sum (map (fun b => bondarenko_weight s0 b * s_ela b) bands) +
    list_sum (map (fun b => bondarenko_weight s0 b * s_fis b) bands) +
    list_sum (map (fun b => bondarenko_weight s0 b * s_cap b) bands)).
  { clear Hden. induction Hval as [| h t Hvh Hvt IH]; simpl.
    - ring.
    - destruct Hvh as [_ [_ [_ [_ Ht]]]].
      rewrite Ht, IH. ring.
  }
  rewrite Hnum. field. lra.
Qed.

(* - concrete 4 band witness section                                        - *)

Definition w_band_1 : prob_band := mk_prob_band (1 / 10) 10 8 1 1.
Definition w_band_2 : prob_band := mk_prob_band (2 / 10) 20 15 3 2.
Definition w_band_3 : prob_band := mk_prob_band (4 / 10) 50 35 8 7.
Definition w_band_4 : prob_band := mk_prob_band (3 / 10) 100 70 15 15.

Definition witness_unsorted_4 : list prob_band :=
  [w_band_3; w_band_1; w_band_4; w_band_2].

Definition witness_sorted_4 : list prob_band :=
  sort_prob_bands witness_unsorted_4.

Lemma witness_unsorted_4_raw_valid :
  prob_table_raw_valid witness_unsorted_4.
Proof.
  unfold prob_table_raw_valid, witness_unsorted_4.
  split.
  - repeat constructor; unfold prob_band_valid,
      w_band_1, w_band_2, w_band_3, w_band_4; simpl; lra.
  - simpl. unfold w_band_1, w_band_2, w_band_3, w_band_4; simpl. lra.
Qed.

Lemma witness_sorted_4_valid :
  prob_table_valid witness_sorted_4 /\
  StronglySorted (fun a b => a.(s_tot) <= b.(s_tot)) witness_sorted_4.
Proof.
  exact (prob_table_monotone_bands
           witness_unsorted_4 witness_unsorted_4_raw_valid).
Qed.

Lemma witness_bondarenko_s0_100 :
  min_xs s_tot witness_sorted_4 = 10 /\
  max_xs s_tot witness_sorted_4 = 100 /\
  bondarenko_eff s_tot witness_sorted_4 100 = 4300 / 89 /\
  45 <= bondarenko_eff s_tot witness_sorted_4 100 /\
  bondarenko_eff s_tot witness_sorted_4 100 <= 50.
Proof.
  assert (Hsort_eq :
    witness_sorted_4 = [w_band_1; w_band_2; w_band_3; w_band_4]).
  { unfold witness_sorted_4, witness_unsorted_4.
    repeat (simpl;
            match goal with
            | |- context [Rle_dec ?a ?b] => destruct (Rle_dec a b)
            end; unfold w_band_1, w_band_2, w_band_3, w_band_4 in *;
            simpl in *; try lra).
    reflexivity. }
  assert (Heff : bondarenko_eff s_tot witness_sorted_4 100 = 4300 / 89).
  { rewrite Hsort_eq.
    unfold bondarenko_eff, bondarenko_num, bondarenko_den, bondarenko_weight.
    simpl. unfold w_band_1, w_band_2, w_band_3, w_band_4. simpl.
    field. }
  rewrite Heff, Hsort_eq.
  repeat split.
  - unfold min_xs. simpl.
    unfold w_band_1, w_band_2, w_band_3, w_band_4. simpl.
    unfold Rmin. repeat (destruct (Rle_dec _ _); try lra).
  - unfold max_xs. simpl.
    unfold w_band_1, w_band_2, w_band_3, w_band_4. simpl.
    unfold Rmax. repeat (destruct (Rle_dec _ _); try lra).
  - lra.
  - lra.
Qed.

Lemma witness_normalize_4 :
  list_sum (normalize_weights [1; 2; 4; 3]) = 1.
Proof.
  apply prob_table_normalized.
  - repeat constructor; lra.
  - simpl. lra.
Qed.
