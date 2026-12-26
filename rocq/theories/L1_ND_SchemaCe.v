(* SPDX-License-Identifier: MIT *)
(* AtomeNdgen -- Layer 1 proofs: canonical ZAI & Schema 3.x-CE invariants
 *
 * Toolchain: Rocq 9.3.1 (shared switch atome-rocq).
 * Style: 80 columns (scripts/check_rocq_style.sh).
 * OxCaml targets: lib/atome_units/atome_units.ml, lib/atome_bundle/types.ml.
 *)

From Stdlib Require Import ZArith Reals List Sorting.Sorted Lra Lia.
Import ListNotations.

(* - canonical zai encoding section                                         - *)

Definition zai_encode (z a m : Z) : Z :=
  (z * 10000 + a * 10 + m)%Z.

Definition zai_decode (zai : Z) : Z * Z * Z :=
  ((zai / 10000)%Z, ((zai mod 10000) / 10)%Z, (zai mod 10)%Z).

Theorem zai_encode_decode_bijective :
  forall z a m : Z,
    (0 <= z <= 118)%Z ->
    (0 <= a <= 300)%Z ->
    (0 <= m <= 9)%Z ->
    zai_decode (zai_encode z a m) = (z, a, m).
Proof.
  intros z a m Hz Ha Hm.
  unfold zai_decode, zai_encode.
  assert (Hz_div : ((z * 10000 + a * 10 + m) / 10000 = z)%Z).
  { symmetry. apply (Z.div_unique _ _ z (a * 10 + m)); lia. }
  assert (Hmod10000 : ((z * 10000 + a * 10 + m) mod 10000 = a * 10 + m)%Z).
  { symmetry. apply (Z.mod_unique _ _ z (a * 10 + m)); lia. }
  assert (Ha_div : ((a * 10 + m) / 10 = a)%Z).
  { symmetry. apply (Z.div_unique _ _ a m); lia. }
  assert (Hm_mod : ((z * 10000 + a * 10 + m) mod 10 = m)%Z).
  { symmetry. apply (Z.mod_unique _ _ (z * 1000 + a) m); lia. }
  rewrite Hz_div, Hmod10000, Ha_div, Hm_mod.
  reflexivity.
Qed.

(* - union energy grid merge section                                        - *)

Open Scope R_scope.

Fixpoint merge_sorted_unique (g1 : list R) : list R -> list R :=
  match g1 with
  | [] => fun g2 => g2
  | x :: xs =>
    fix inner (g2 : list R) : list R :=
      match g2 with
      | [] => x :: xs
      | y :: ys =>
        match total_order_T x y with
        | inleft (left _) => x :: merge_sorted_unique xs g2
        | inleft (right _) => x :: merge_sorted_unique xs ys
        | inright _ => y :: inner ys
        end
      end
  end.

Lemma merge_sorted_unique_in :
  forall g1 g2 e,
    In e (merge_sorted_unique g1 g2) <-> In e g1 \/ In e g2.
Proof.
  induction g1 as [|x xs IH1].
  - intros g2 e. simpl. tauto.
  - induction g2 as [|y ys IH2].
    + intro e. simpl. tauto.
    + intro e. simpl.
      destruct (total_order_T x y) as [[Hlt | Heq] | Hgt].
      * simpl. rewrite IH1. simpl. tauto.
      * subst y. simpl. rewrite IH1. simpl. tauto.
      * simpl. rewrite IH2. simpl. tauto.
Qed.

Theorem union_grid_monotone_superset :
  forall g1 g2,
    StronglySorted Rlt g1 ->
    StronglySorted Rlt g2 ->
    StronglySorted Rlt (merge_sorted_unique g1 g2) /\
    (forall e, In e g1 \/ In e g2 <-> In e (merge_sorted_unique g1 g2)).
Proof.
  intros g1 g2 Hg1 Hg2.
  split.
  - revert g2 Hg2.
    induction g1 as [|x xs IH1]; intros g2 Hg2.
    + simpl. exact Hg2.
    + induction g2 as [|y ys IH2].
      * simpl. exact Hg1.
      * simpl.
        inversion Hg1 as [|? ? Hsxs Hfx]; subst.
        inversion Hg2 as [|? ? Hsys Hfy]; subst.
        destruct (total_order_T x y) as [[Hlt | Heq] | Hgt].
        -- constructor.
           ++ apply IH1; assumption.
           ++ apply Forall_forall. intros e He.
              apply merge_sorted_unique_in in He.
              destruct He as [Hex | [<- | Hey]].
              ** rewrite Forall_forall in Hfx. exact (Hfx e Hex).
              ** exact Hlt.
              ** rewrite Forall_forall in Hfy.
                 specialize (Hfy e Hey). lra.
        -- subst y. constructor.
           ++ apply IH1; assumption.
           ++ apply Forall_forall. intros e He.
              apply merge_sorted_unique_in in He.
              destruct He as [Hex | Hey].
              ** rewrite Forall_forall in Hfx. exact (Hfx e Hex).
              ** rewrite Forall_forall in Hfy. exact (Hfy e Hey).
        -- constructor.
           ++ apply IH2; assumption.
           ++ apply Forall_forall. intros e He.
              assert (He' : In e (merge_sorted_unique (x :: xs) ys))
                by exact He.
              apply merge_sorted_unique_in in He'.
              destruct He' as [[<- | Hex] | Hey].
              ** exact Hgt.
              ** rewrite Forall_forall in Hfx.
                 specialize (Hfx e Hex). lra.
              ** rewrite Forall_forall in Hfy. exact (Hfy e Hey).
  - intro e. symmetry. apply merge_sorted_unique_in.
Qed.

(* - reaction sum soundness section                                         - *)

Fixpoint list_sum (xs : list R) : R :=
  match xs with
  | [] => 0
  | x :: rest => x + list_sum rest
  end.

Lemma list_sum_nonneg :
  forall xs, Forall (fun s => s >= 0) xs -> list_sum xs >= 0.
Proof.
  intros xs H.
  induction H as [|x rest Hx Hrest IH]; simpl; lra.
Qed.

Lemma in_le_list_sum :
  forall xs s,
    Forall (fun x => x >= 0) xs ->
    In s xs ->
    s <= list_sum xs.
Proof.
  intros xs s Hpos Hin.
  induction xs as [|x rest IH]; [contradiction|].
  inversion Hpos as [|? ? Hx Hrest]; subst.
  simpl in *.
  destruct Hin as [<- | Hrest_in].
  - pose proof (list_sum_nonneg rest Hrest). lra.
  - specialize (IH Hrest Hrest_in). lra.
Qed.

Theorem ce_reaction_sum_sound :
  forall partials total,
    Forall (fun s => s >= 0) partials ->
    total = list_sum partials ->
    total >= 0 /\ (forall s, In s partials -> s <= total).
Proof.
  intros partials total Hpos Heq.
  subst total.
  split.
  - apply list_sum_nonneg. exact Hpos.
  - intros s Hin. apply in_le_list_sum; assumption.
Qed.

(* - non vacuity witnesses section                                          - *)

Lemma witness_u238_zai :
  zai_encode 92 238 0 = 922380%Z /\
  zai_decode (zai_encode 92 238 0) = (92%Z, 238%Z, 0%Z).
Proof.
  split.
  - reflexivity.
  - apply zai_encode_decode_bijective; lia.
Qed.

Lemma witness_union_grid_merge :
  merge_sorted_unique [1; 5; 10] [2; 5; 20] = [1; 2; 5; 10; 20] /\
  StronglySorted Rlt (merge_sorted_unique [1; 5; 10] [2; 5; 20]).
Proof.
  assert (Hmerg : merge_sorted_unique [1; 5; 10] [2; 5; 20] =
                  [1; 2; 5; 10; 20]).
  { simpl.
    destruct (total_order_T 1 2) as [[_ | ?] | ?]; try lra.
    simpl.
    destruct (total_order_T 5 2) as [[? | ?] | _]; try lra.
    simpl.
    destruct (total_order_T 5 5) as [[? | _] | ?]; try lra.
    simpl.
    destruct (total_order_T 10 20) as [[_ | ?] | ?]; try lra.
    reflexivity. }
  split; [exact Hmerg|].
  rewrite Hmerg.
  repeat (constructor; try (simpl; lra)).
Qed.

Lemma witness_ce_reaction_sum :
  list_sum [2.5; 0.5; 1.2] = 4.2 /\
  (forall s, In s [2.5; 0.5; 1.2] -> s <= 4.2).
Proof.
  assert (Hsum : 4.2 = list_sum [2.5; 0.5; 1.2]) by (simpl; lra).
  assert (Hnn : Forall (fun s => s >= 0) [2.5; 0.5; 1.2])
    by repeat (constructor; try lra).
  split; [symmetry; exact Hsum|].
  exact (proj2 (ce_reaction_sum_sound [2.5; 0.5; 1.2] 4.2 Hnn Hsum)).
Qed.
