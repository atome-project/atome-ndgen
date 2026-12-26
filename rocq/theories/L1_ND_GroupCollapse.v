(* SPDX-License-Identifier: MIT *)
(* AtomeNdgen -- Layer 1 proofs: multigroup & Bondarenko collapse
 *
 * Toolchain: Rocq 9.3.1 (shared switch atome-rocq).
 * Style: 80 columns (scripts/check_rocq_style.sh).
 * OxCaml targets: lib/atome_bundle/collapse.ml, atg_compress.ml, validate.ml.
 *)

From Stdlib Require Import Reals List Permutation Lra Lia.
Import ListNotations.
Open Scope R_scope.

(* - flux weighted collapse section                                         - *)

Fixpoint list_sum (xs : list R) : R :=
  match xs with
  | [] => 0
  | x :: rest => x + list_sum rest
  end.

Lemma list_sum_app :
  forall a b, list_sum (a ++ b) = list_sum a + list_sum b.
Proof.
  induction a as [|x xs IH]; intro b; simpl; [lra|rewrite IH; lra].
Qed.

Lemma list_sum_pos :
  forall xs, Forall (fun x => x > 0) xs -> xs <> [] -> list_sum xs > 0.
Proof.
  induction xs as [|x rest IH]; intros Hpos Hne; [contradiction|].
  inversion Hpos as [|? ? Hx Hrest]; subst.
  simpl. destruct rest as [|y ys].
  - simpl. lra.
  - assert (Htail : list_sum (y :: ys) > 0)
      by (apply IH; [exact Hrest|discriminate]).
    lra.
Qed.

Lemma list_sum_nonneg :
  forall xs, Forall (fun x => x >= 0) xs -> list_sum xs >= 0.
Proof.
  intros xs H. induction H as [|x rest Hx Hrest IH]; simpl; lra.
Qed.

Lemma list_sum_perm :
  forall a b, Permutation a b -> list_sum a = list_sum b.
Proof.
  intros a b H. induction H; simpl; lra.
Qed.

Definition collapse_xs (pairs : list (R * R)) : R :=
  list_sum (map (fun p => fst p * snd p) pairs) / list_sum (map fst pairs).

Theorem group_collapse_rate_conserved :
  forall pairs,
    Forall (fun p => fst p > 0) pairs ->
    pairs <> [] ->
    collapse_xs pairs * list_sum (map fst pairs) =
    list_sum (map (fun p => fst p * snd p) pairs).
Proof.
  intros pairs Hpos Hne.
  unfold collapse_xs.
  assert (Hflux : list_sum (map fst pairs) > 0).
  { apply list_sum_pos.
    - apply Forall_map. exact Hpos.
    - intro Hnil. apply Hne. destruct pairs; [reflexivity|discriminate]. }
  field. lra.
Qed.

(* - scattering matrix closure section                                      - *)

Definition p0_scatter_sum_ok (mat : list (list R)) (sig_s : list R) : Prop :=
  Forall2 (fun row s => list_sum row = s) mat sig_s.

Fixpoint vec_add (u v : list R) : list R :=
  match u, v with
  | x :: xs, y :: ys => (x + y) :: vec_add xs ys
  | [], v => v
  | u, [] => u
  end.

Fixpoint vec_scale (c : R) (u : list R) : list R :=
  match u with
  | [] => []
  | x :: xs => (c * x) :: vec_scale c xs
  end.

Lemma list_sum_vec_add :
  forall u v, list_sum (vec_add u v) = list_sum u + list_sum v.
Proof.
  induction u as [|x xs IH]; intros [|y ys]; simpl; try lra.
  rewrite IH. lra.
Qed.

Lemma list_sum_vec_scale :
  forall c u, list_sum (vec_scale c u) = c * list_sum u.
Proof.
  intros c u. induction u as [|x xs IH]; simpl; [ring|rewrite IH; ring].
Qed.

Definition collapse_row (wrows : list (R * list R)) : list R :=
  let num :=
    fold_right (fun p acc => vec_add (vec_scale (fst p) (snd p)) acc)
               [] wrows in
  vec_scale (/ list_sum (map fst wrows)) num.

Lemma list_sum_collapse_row_num :
  forall wrows,
    list_sum
      (fold_right (fun p acc => vec_add (vec_scale (fst p) (snd p)) acc)
                  [] wrows) =
    list_sum (map (fun p => fst p * list_sum (snd p)) wrows).
Proof.
  induction wrows as [|p rest IH]; simpl; [reflexivity|].
  rewrite list_sum_vec_add, list_sum_vec_scale, IH. reflexivity.
Qed.

Lemma collapse_row_preserves_sum :
  forall (grp : list (R * list R * R)),
    Forall (fun t => list_sum (snd (fst t)) = snd t) grp ->
    list_sum (collapse_row (map (fun t => (fst (fst t), snd (fst t))) grp)) =
    collapse_xs (map (fun t => (fst (fst t), snd t)) grp).
Proof.
  intros grp Hrow.
  unfold collapse_row, collapse_xs.
  rewrite list_sum_vec_scale, list_sum_collapse_row_num.
  rewrite !map_map. simpl.
  assert (Hnum :
    list_sum (map (fun t => fst (fst t) * list_sum (snd (fst t))) grp) =
    list_sum (map (fun t => fst (fst t) * snd t) grp)).
  { f_equal. apply map_ext_in. intros t Ht.
    rewrite Forall_forall in Hrow. rewrite (Hrow t Ht). reflexivity. }
  rewrite Hnum. unfold Rdiv. ring.
Qed.

Lemma col_sum_partition_conserved :
  forall (cols : list R) (parts : list (list nat)),
    Permutation (concat parts) (seq 0 (length cols)) ->
    list_sum
      (map (fun idxs => list_sum (map (fun j => nth j cols 0) idxs)) parts) =
    list_sum cols.
Proof.
  intros cols parts Hperm.
  assert (Hflat :
    list_sum
      (map (fun idxs => list_sum (map (fun j => nth j cols 0) idxs)) parts) =
    list_sum (map (fun j => nth j cols 0) (concat parts))).
  { clear Hperm.
    induction parts as [|p rest IH]; [reflexivity|].
    simpl. rewrite map_app, list_sum_app, IH. reflexivity. }
  rewrite Hflat.
  rewrite (list_sum_perm _ _ (Permutation_map (fun j => nth j cols 0) Hperm)).
  assert (Hseq : forall l k,
    map (fun j => nth (j - k) l 0) (seq k (length l)) = l).
  { induction l as [|x xs IH]; intro k; simpl; [reflexivity|].
    rewrite Nat.sub_diag. simpl. f_equal.
    transitivity (map (fun j => nth (j - S k) xs 0) (seq (S k) (length xs))).
    - apply map_ext_in. intros j Hj. apply in_seq in Hj.
      replace (j - k)%nat with (S (j - S k))%nat by lia. reflexivity.
    - exact (IH (S k)). }
  assert (H0 := Hseq cols O).
  replace (map (fun j => nth j cols 0) (seq 0 (length cols)))
    with (map (fun j => nth (j - 0) cols 0) (seq 0 (length cols))).
  - rewrite H0. reflexivity.
  - apply map_ext. intro j. rewrite Nat.sub_0_r. reflexivity.
Qed.

Theorem scatter_p0_sum_closure :
  forall (mat : list (list R)) (sig_s : list R)
         (groups : list (list (R * list R * R))),
    p0_scatter_sum_ok mat sig_s ->
    Forall (fun grp =>
      grp <> [] /\
      Forall (fun t => fst (fst t) > 0) grp /\
      Forall (fun t => list_sum (snd (fst t)) = snd t) grp) groups ->
    let coarse_mat :=
      map (fun grp =>
        collapse_row (map (fun t => (fst (fst t), snd (fst t))) grp)) groups in
    let coarse_sig :=
      map (fun grp =>
        collapse_xs (map (fun t => (fst (fst t), snd t)) grp)) groups in
    let coarse_phi :=
      map (fun grp =>
        list_sum (map (fun t => fst (fst t)) grp)) groups in
    p0_scatter_sum_ok coarse_mat coarse_sig /\
    list_sum (map (fun p => fst p * list_sum (snd p))
                  (combine coarse_phi coarse_mat)) =
    list_sum (map (fun t => fst (fst t) * snd t) (concat groups)).
Proof.
  intros mat sig_s groups _ Hgrps coarse_mat coarse_sig coarse_phi.
  split.
  - unfold p0_scatter_sum_ok, coarse_mat, coarse_sig.
    induction Hgrps as [|grp rest [_ [_ Hrow]] _ IH]; simpl; constructor.
    + apply collapse_row_preserves_sum. exact Hrow.
    + exact IH.
  - unfold coarse_phi, coarse_mat.
    induction Hgrps as [|grp rest [Hne [Hpos Hrow]] _ IH]; simpl; [lra|].
    rewrite map_app, list_sum_app, IH.
    f_equal.
    rewrite collapse_row_preserves_sum by exact Hrow.
    pose proof (group_collapse_rate_conserved
      (map (fun t => (fst (fst t), snd t)) grp)) as Hrate.
    rewrite map_map in Hrate. simpl in Hrate.
    rewrite map_map in Hrate. simpl in Hrate.
    rewrite Rmult_comm.
    apply Hrate.
    + apply Forall_map. exact Hpos.
    + intro Hnil. apply Hne. destruct grp; [reflexivity|discriminate].
Qed.

(* - bondarenko pav blocks section                                          - *)

Fixpoint w_sum (ws : list R) : R :=
  match ws with
  | [] => 0
  | w :: rest => w + w_sum rest
  end.

Fixpoint w_weighted_sum (xs ws : list R) : R :=
  match xs, ws with
  | x :: xrest, w :: wrest => w * x + w_weighted_sum xrest wrest
  | _, _ => 0
  end.

Inductive pav_nondecreasing : list R -> Prop :=
  | pav_nd_nil : pav_nondecreasing []
  | pav_nd_single : forall x, pav_nondecreasing [x]
  | pav_nd_cons : forall x y rest,
      x <= y -> pav_nondecreasing (y :: rest) ->
      pav_nondecreasing (x :: y :: rest).

Lemma pav_nondecreasing_repeat :
  forall (v : R) (n : nat), pav_nondecreasing (repeat v n).
Proof.
  intros v n. induction n as [|n' IH]; simpl; [constructor|].
  destruct n' as [|n'']; simpl in *; [constructor|].
  constructor; [lra|exact IH].
Qed.

Lemma pav_nondecreasing_app_connect :
  forall a b v1 v2,
    pav_nondecreasing a ->
    pav_nondecreasing b ->
    (forall x, In x a -> x <= v1) ->
    (forall y, In y b -> v2 <= y) ->
    v1 <= v2 ->
    pav_nondecreasing (a ++ b).
Proof.
  induction a as [|x xs IH]; intros b v1 v2 Ha Hb Hle1 Hle2 H12.
  - simpl. exact Hb.
  - destruct xs as [|x' xs'].
    + simpl. destruct b as [|y ys]; [constructor|].
      constructor; [|exact Hb].
      specialize (Hle1 x (or_introl eq_refl)).
      specialize (Hle2 y (or_introl eq_refl)).
      lra.
    + simpl. inversion Ha as [| |? ? ? Hxx' Htail]; subst.
      constructor; [exact Hxx'|].
      apply (IH b v1 v2 Htail Hb).
      * intros z Hz. apply Hle1. right. exact Hz.
      * exact Hle2.
      * exact H12.
Qed.

Lemma w_sum_pos :
  forall ws, ws <> [] -> Forall (fun wi => wi > 0) ws -> 0 < w_sum ws.
Proof.
  induction ws as [|w rest IH]; intros Hne Hpos; [contradiction|].
  inversion Hpos; subst. simpl.
  destruct rest as [|w' rest'].
  - simpl. lra.
  - assert (0 < w_sum (w' :: rest')) by (apply IH; [discriminate|assumption]).
    lra.
Qed.

Lemma w_sum_app :
  forall a b, w_sum (a ++ b) = w_sum a + w_sum b.
Proof.
  induction a as [|x xs IH]; intro b; simpl; [lra|rewrite IH; lra].
Qed.

Lemma w_weighted_sum_app :
  forall x1 x2 w1 w2,
    length x1 = length w1 ->
    w_weighted_sum (x1 ++ x2) (w1 ++ w2) =
    w_weighted_sum x1 w1 + w_weighted_sum x2 w2.
Proof.
  induction x1 as [|x xs IH]; intros x2 [|w ws] w2 Hlen; simpl in *; try lia.
  - lra.
  - inversion Hlen as [Hlen']. rewrite (IH x2 ws w2 Hlen'). lra.
Qed.

Record pav_block := mkBlock {
  blk_xs : list R;
  blk_ws : list R;
}.

Definition blk_wtot (b : pav_block) : R := w_sum (blk_ws b).
Definition blk_wsum (b : pav_block) : R :=
  w_weighted_sum (blk_xs b) (blk_ws b).
Definition blk_val (b : pav_block) : R := blk_wsum b / blk_wtot b.

Definition block_ok (b : pav_block) : Prop :=
  blk_xs b <> [] /\
  length (blk_xs b) = length (blk_ws b) /\
  Forall (fun wi => wi > 0) (blk_ws b).

Definition merge_block (a b : pav_block) : pav_block :=
  mkBlock (blk_xs a ++ blk_xs b) (blk_ws a ++ blk_ws b).

Lemma block_wtot_pos :
  forall b, block_ok b -> 0 < blk_wtot b.
Proof.
  intros b [Hne [Hlen Hpos]].
  apply w_sum_pos; [|exact Hpos].
  intro Hw. apply Hne. apply length_zero_iff_nil. rewrite Hlen, Hw.
  reflexivity.
Qed.

Lemma merge_block_ok :
  forall a b, block_ok a -> block_ok b -> block_ok (merge_block a b).
Proof.
  intros a b [Hnea [Hla Hpa]] [Hneb [Hlb Hpb]].
  split; [simpl; intro H; apply app_eq_nil in H; tauto|].
  split; [simpl; rewrite !length_app, Hla, Hlb; reflexivity|].
  simpl. apply Forall_app. split; assumption.
Qed.

Lemma singleton_block_ok :
  forall x w, w > 0 -> block_ok (mkBlock [x] [w]).
Proof.
  intros x w Hw.
  split; [discriminate|].
  split; [reflexivity|].
  constructor; [exact Hw|constructor].
Qed.

(* - bondarenko pav algorithm section                                       - *)

Fixpoint pav_stack_ok (st : list pav_block) : Prop :=
  match st with
  | [] => True
  | b :: rest =>
    block_ok b /\
    pav_stack_ok rest /\
    match rest with
    | [] => True
    | prev :: _ => blk_val prev < blk_val b
    end
  end.

Fixpoint pav_collapse (top : pav_block) (rest : list pav_block)
  : list pav_block :=
  match rest with
  | [] => [top]
  | prev :: rest' =>
    if Rle_dec (blk_val top) (blk_val prev)
    then pav_collapse (merge_block prev top) rest'
    else top :: prev :: rest'
  end.

Fixpoint pav_run (xs ws : list R) (st : list pav_block) : list pav_block :=
  match xs, ws with
  | x :: xrest, w :: wrest =>
    pav_run xrest wrest (pav_collapse (mkBlock [x] [w]) st)
  | _, _ => st
  end.

Fixpoint blocks_xs (bs : list pav_block) : list R :=
  match bs with
  | [] => []
  | b :: rest => blk_xs b ++ blocks_xs rest
  end.

Fixpoint blocks_ws (bs : list pav_block) : list R :=
  match bs with
  | [] => []
  | b :: rest => blk_ws b ++ blocks_ws rest
  end.

Fixpoint blocks_expand (bs : list pav_block) : list R :=
  match bs with
  | [] => []
  | b :: rest =>
    repeat (blk_val b) (length (blk_xs b)) ++ blocks_expand rest
  end.

Definition pav_fit (y w : list R) : list R :=
  blocks_expand (rev (pav_run y w [])).

Lemma blocks_xs_app :
  forall a b, blocks_xs (a ++ b) = blocks_xs a ++ blocks_xs b.
Proof.
  induction a as [|x xs IH]; intro b; simpl;
    [reflexivity|rewrite IH, app_assoc; reflexivity].
Qed.

Lemma blocks_ws_app :
  forall a b, blocks_ws (a ++ b) = blocks_ws a ++ blocks_ws b.
Proof.
  induction a as [|x xs IH]; intro b; simpl;
    [reflexivity|rewrite IH, app_assoc; reflexivity].
Qed.

Lemma blocks_expand_length :
  forall bs, length (blocks_expand bs) = length (blocks_xs bs).
Proof.
  induction bs as [|b rest IH]; simpl; [reflexivity|].
  rewrite !length_app, repeat_length, IH. reflexivity.
Qed.

Lemma pav_collapse_ok :
  forall rest top,
    block_ok top ->
    pav_stack_ok rest ->
    pav_stack_ok (pav_collapse top rest).
Proof.
  induction rest as [|prev rest' IH]; intros top Htop Hst; simpl.
  - split; [exact Htop|split; exact I].
  - destruct Hst as [Hprev [Hrest' Hprev_lt]].
    destruct (Rle_dec (blk_val top) (blk_val prev)) as [Hle|Hgt].
    + apply IH; [apply merge_block_ok; assumption|exact Hrest'].
    + simpl. split; [exact Htop|].
      split; [split; [exact Hprev|split; [exact Hrest'|exact Hprev_lt]]|lra].
Qed.

Lemma pav_collapse_xs_ws :
  forall rest top,
    blocks_xs (rev (pav_collapse top rest)) =
      blocks_xs (rev rest) ++ blk_xs top /\
    blocks_ws (rev (pav_collapse top rest)) =
      blocks_ws (rev rest) ++ blk_ws top.
Proof.
  induction rest as [|prev rest' IH]; intros top; simpl.
  - split; rewrite app_nil_r; reflexivity.
  - destruct (Rle_dec (blk_val top) (blk_val prev)).
    + destruct (IH (merge_block prev top)) as [Hx Hw].
      split.
      * rewrite Hx. simpl. rewrite blocks_xs_app. simpl.
        rewrite app_nil_r, app_assoc. reflexivity.
      * rewrite Hw. simpl. rewrite blocks_ws_app. simpl.
        rewrite app_nil_r, app_assoc. reflexivity.
    + simpl. rewrite !blocks_xs_app, !blocks_ws_app. simpl.
      split; rewrite !app_nil_r; reflexivity.
Qed.

Lemma pav_run_ok :
  forall xs ws st,
    length xs = length ws ->
    Forall (fun wi => wi > 0) ws ->
    pav_stack_ok st ->
    pav_stack_ok (pav_run xs ws st).
Proof.
  induction xs as [|x xrest IH]; intros [|w wrest] st Hlen Hpos Hst;
    simpl in *; try lia; try exact Hst.
  inversion Hpos; subst. inversion Hlen.
  apply IH; [assumption|assumption|].
  apply pav_collapse_ok; [apply singleton_block_ok; assumption|exact Hst].
Qed.

Lemma pav_run_xs_ws :
  forall xs ws st,
    length xs = length ws ->
    blocks_xs (rev (pav_run xs ws st)) = blocks_xs (rev st) ++ xs /\
    blocks_ws (rev (pav_run xs ws st)) = blocks_ws (rev st) ++ ws.
Proof.
  induction xs as [|x xrest IH]; intros [|w wrest] st Hlen; simpl in *; try lia.
  - split; rewrite app_nil_r; reflexivity.
  - inversion Hlen as [Hlen'].
    destruct (IH wrest (pav_collapse (mkBlock [x] [w]) st) Hlen') as [Hx Hw].
    destruct (pav_collapse_xs_ws st (mkBlock [x] [w])) as [Cxs Cws].
    split.
    + rewrite Hx, Cxs. simpl. rewrite <- app_assoc. reflexivity.
    + rewrite Hw, Cws. simpl. rewrite <- app_assoc. reflexivity.
Qed.

Fixpoint blocks_inc (bs : list pav_block) : Prop :=
  match bs with
  | [] => True
  | b :: rest =>
    block_ok b /\
    blocks_inc rest /\
    match rest with
    | [] => True
    | nxt :: _ => blk_val b < blk_val nxt
    end
  end.

Lemma blocks_inc_snoc :
  forall bs b,
    blocks_inc bs ->
    block_ok b ->
    (forall prev, last bs (mkBlock [] []) = prev -> bs <> [] ->
       blk_val prev < blk_val b) ->
    blocks_inc (bs ++ [b]).
Proof.
  induction bs as [|a rest IH]; intros b Hinc Hb Hlast; simpl.
  - split; [exact Hb|split; exact I].
  - destruct Hinc as [Ha [Hrest Hpair]].
    destruct rest as [|a' rest'].
    + simpl in *.
      split; [exact Ha|].
      split; [split; [exact Hb|split; exact I]|].
      apply (Hlast a); [reflexivity|discriminate].
    + simpl. split; [exact Ha|split; [|exact Hpair]].
      apply IH; try assumption.
      intros prev Hp _. apply (Hlast prev); [exact Hp|discriminate].
Qed.

Lemma pav_stack_ok_to_blocks_inc :
  forall st, pav_stack_ok st -> blocks_inc (rev st).
Proof.
  induction st as [|b rest IH]; intro H; simpl; [exact I|].
  destruct H as [Hb [Hrest Hlt]].
  apply blocks_inc_snoc; [apply IH; exact Hrest|exact Hb|].
  intros prev Hp Hne.
  destruct rest as [|p rest']; [simpl in Hne; contradiction|].
  simpl in Hp. rewrite last_last in Hp. subst prev. exact Hlt.
Qed.

Lemma blocks_inc_first_lt_all :
  forall b rest,
    blocks_inc (b :: rest) ->
    forall c, In c rest -> blk_val b < blk_val c.
Proof.
  intros b rest. revert b.
  induction rest as [|a rest' IH]; intros b Hinc c Hc; [contradiction|].
  destruct Hinc as [_ [Hrest Hlt]].
  destruct Hc as [<-|Hc']; [exact Hlt|].
  eapply Rlt_trans; [exact Hlt|].
  apply (IH a Hrest c Hc').
Qed.

Lemma blocks_expand_monotone :
  forall bs, blocks_inc bs -> pav_nondecreasing (blocks_expand bs).
Proof.
  induction bs as [|b rest IH]; intro Hinc; simpl; [constructor|].
  destruct Hinc as [Hb [Hrest Hlt]].
  apply pav_nondecreasing_app_connect with (v1 := blk_val b) (v2 := blk_val b).
  - apply pav_nondecreasing_repeat.
  - apply IH. exact Hrest.
  - intros x Hx. apply repeat_spec in Hx. lra.
  - intros y Hy.
    destruct rest as [|nxt rest']; [simpl in Hy; contradiction|].
    assert (Hall : forall c, In c (nxt :: rest') -> blk_val b < blk_val c).
    { intros c Hc. apply (blocks_inc_first_lt_all b (nxt :: rest'));
        [split; [exact Hb|split; [exact Hrest|exact Hlt]]|exact Hc]. }
    assert (Hmem : exists c, In c (nxt :: rest') /\ y = blk_val c).
    { clear -Hy. induction (nxt :: rest') as [|h t IHt]; [contradiction|].
      simpl in Hy. apply in_app_or in Hy as [Hh|Ht].
      - exists h. split; [left; reflexivity|apply repeat_spec in Hh; exact Hh].
      - destruct (IHt Ht) as [c [Hct ->]].
        exists c. split; [right; exact Hct|reflexivity]. }
    destruct Hmem as [c [Hc ->]].
    specialize (Hall c Hc). lra.
  - lra.
Qed.

Theorem bondarenko_pav_monotone :
  forall y w,
    Forall (fun wi => wi > 0) w ->
    length y = length w ->
    pav_nondecreasing (pav_fit y w).
Proof.
  intros y w Hpos Hlen.
  unfold pav_fit.
  apply blocks_expand_monotone.
  apply pav_stack_ok_to_blocks_inc.
  apply pav_run_ok; [exact Hlen|exact Hpos|exact I].
Qed.

Lemma w_weighted_sum_repeat :
  forall v ws, w_weighted_sum (repeat v (length ws)) ws = v * w_sum ws.
Proof.
  intros v ws. induction ws as [|w rest IH]; simpl; [ring|rewrite IH; ring].
Qed.

Lemma pav_fit_weighted_sum_conserved :
  forall y w,
    Forall (fun wi => wi > 0) w ->
    length y = length w ->
    w_weighted_sum (pav_fit y w) w = w_weighted_sum y w.
Proof.
  intros y w Hpos Hlen.
  unfold pav_fit.
  set (bs := rev (pav_run y w [])).
  assert (Hinc : blocks_inc bs).
  { apply pav_stack_ok_to_blocks_inc, pav_run_ok;
      [exact Hlen|exact Hpos|exact I]. }
  destruct (pav_run_xs_ws y w [] Hlen) as [Hxs Hws].
  simpl in Hxs, Hws.
  fold bs in Hxs, Hws.
  change (w_weighted_sum (blocks_expand bs) w = w_weighted_sum y w).
  rewrite <- Hxs, <- Hws.
  clearbody bs.
  clear y w Hlen Hpos Hxs Hws.
  induction bs as [|b rest IH]; simpl; [reflexivity|].
  destruct Hinc as [Hb [Hrest _]].
  pose proof (block_wtot_pos b Hb) as Hwt.
  destruct Hb as [_ [Hbl _]].
  rewrite Hbl.
  rewrite (w_weighted_sum_app _ _ _ _ (repeat_length (blk_val b) _)).
  rewrite (w_weighted_sum_app _ _ _ _ Hbl).
  rewrite w_weighted_sum_repeat, IH by exact Hrest.
  f_equal.
  unfold blk_val, blk_wsum, blk_wtot in *. field. lra.
Qed.

(* - non vacuity witnesses section                                          - *)

Lemma witness_collapse_4_to_2 :
  let g1 := [(10, 2); (20, 5)] in
  let g2 := [(5, 8); (15, 4)] in
  collapse_xs g1 = 4 /\
  collapse_xs g2 = 5 /\
  collapse_xs g1 * list_sum (map fst g1) +
  collapse_xs g2 * list_sum (map fst g2) = 220.
Proof.
  simpl. unfold collapse_xs. simpl.
  repeat split; lra.
Qed.

Lemma witness_p0_4_to_2 :
  let r0 := [1; 2; 0; 1] in
  let r1 := [0; 1; 2; 1] in
  let r2 := [2; 0; 1; 1] in
  let r3 := [1; 1; 1; 1] in
  let groups :=
    [[(1, r0, 4); (3, r1, 4)];
     [(2, r2, 4); (2, r3, 4)]] in
  p0_scatter_sum_ok [r0; r1; r2; r3] [4; 4; 4; 4] /\
  let coarse_mat :=
    map (fun grp =>
      collapse_row (map (fun t => (fst (fst t), snd (fst t))) grp)) groups in
  let coarse_sig :=
    map (fun grp =>
      collapse_xs (map (fun t => (fst (fst t), snd t)) grp)) groups in
  p0_scatter_sum_ok coarse_mat coarse_sig.
Proof.
  intros r0 r1 r2 r3 groups.
  assert (Hfine : p0_scatter_sum_ok [r0; r1; r2; r3] [4; 4; 4; 4]).
  { unfold p0_scatter_sum_ok, r0, r1, r2, r3.
    repeat (constructor; try (simpl; lra)). }
  assert (Hgrps : Forall (fun grp =>
    grp <> [] /\
    Forall (fun t => fst (fst t) > 0) grp /\
    Forall (fun t => list_sum (snd (fst t)) = snd t) grp) groups).
  { unfold groups, r0, r1, r2, r3.
    constructor.
    - repeat split; try discriminate; repeat (constructor; try (simpl; lra)).
    - constructor.
      + repeat split; try discriminate; repeat (constructor; try (simpl; lra)).
      + constructor. }
  split; [exact Hfine|].
  exact (proj1 (scatter_p0_sum_closure [r0; r1; r2; r3] [4; 4; 4; 4]
                  groups Hfine Hgrps)).
Qed.

Lemma witness_pav_4pt :
  pav_fit [4; 2; 6; 1] [1; 1; 1; 1] = [3; 3; 7 / 2; 7 / 2] /\
  pav_nondecreasing (pav_fit [4; 2; 6; 1] [1; 1; 1; 1]) /\
  w_weighted_sum (pav_fit [4; 2; 6; 1] [1; 1; 1; 1]) [1; 1; 1; 1] = 13.
Proof.
  assert (Hout : pav_fit [4; 2; 6; 1] [1; 1; 1; 1] = [3; 3; 7 / 2; 7 / 2]).
  { unfold pav_fit. simpl.
    destruct (Rle_dec (blk_val (mkBlock [2] [1]))
                      (blk_val (mkBlock [4] [1]))) as [_ | Hc1].
    2:{ exfalso. unfold blk_val, blk_wsum, blk_wtot in Hc1. simpl in Hc1. lra. }
    simpl.
    destruct (Rle_dec (blk_val (mkBlock [6] [1]))
                      (blk_val (merge_block (mkBlock [4] [1])
                                            (mkBlock [2] [1])))) as [Hc2 | _].
    { exfalso. unfold blk_val, blk_wsum, blk_wtot, merge_block in Hc2.
      simpl in Hc2. lra. }
    simpl.
    destruct (Rle_dec (blk_val (mkBlock [1] [1]))
                      (blk_val (mkBlock [6] [1]))) as [_ | Hc3].
    2:{ exfalso. unfold blk_val, blk_wsum, blk_wtot in Hc3. simpl in Hc3. lra. }
    simpl.
    destruct (Rle_dec (blk_val (merge_block (mkBlock [6] [1])
                                            (mkBlock [1] [1])))
                      (blk_val (merge_block (mkBlock [4] [1])
                                            (mkBlock [2] [1])))) as [Hc4 | _].
    { exfalso. unfold blk_val, blk_wsum, blk_wtot, merge_block in Hc4.
      simpl in Hc4. lra. }
    simpl. unfold blk_val, blk_wsum, blk_wtot. simpl.
    repeat f_equal; lra. }
  split; [exact Hout|].
  split.
  - apply bondarenko_pav_monotone.
    + repeat (constructor; try lra).
    + reflexivity.
  - rewrite Hout. simpl. lra.
Qed.
