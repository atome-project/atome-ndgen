(* SPDX-License-Identifier: MIT *)
(* AtomeNdgen -- Layer 1 verified spec: exact SIGMA1 Doppler broadening.
 *
 * Toolchain: Rocq 9.3.1 + Coquelicot 3.4.5 (switch atome-rocq).
 * Style: 80 columns, exact lowercase unique banners, ASCII <= / >= only.
 * OxCaml target: lib/atome_endf/broadr.ml (doc/BRIDGE-MAP.md rows ND-DOP-1..3).
 *
 * Note on kernel normalization:
 *   The Cullen-Weisbin (1976) SIGMA1 kernel in reduced speeds
 *   y = sqrt(alpha * E), x = sqrt(alpha * E') is
 *     K(y, x) = (x^2 / (y^2 * sqrt PI)) * (exp(-(x-y)^2) - exp(-(x+y)^2)).
 *   This is the exact kernel implemented via moments H_0..H_4 in broadr.ml,
 *   and is required for exact 1/v invariance and the heat-kernel semigroup.
 *)

From Stdlib Require Import Reals Lra Lia Field Wf_nat.
From Coquelicot Require Import Coquelicot.
Open Scope R_scope.

(* - kernel and operator definitions section                                - *)

Definition doppler_kernel (y x : R) : R :=
  (x * x / (y * y * sqrt PI)) *
  (exp (- (x - y) * (x - y)) - exp (- (x + y) * (x + y))).

Definition gaussian_kernel (alpha t : R) : R :=
  sqrt (alpha / PI) * exp (- alpha * t * t).

Definition sigma1_broaden (alpha : R) (sigma : R -> R) (E : R) : R :=
  let y := sqrt (alpha * E) in
  RInt_gen (fun x => doppler_kernel y x * sigma (x * x / alpha))
           (at_point 0) (Rbar_locally p_infty).

Definition odd_rate (sigma : R -> R) (u : R) : R :=
  if Rlt_dec 0 u then u * u * sigma (u * u)
  else if Rlt_dec u 0 then - (u * u * sigma (u * u))
  else 0.

Definition gaussian_conv (alpha : R) (f : R -> R) (v : R) : R :=
  RInt_gen (fun u => gaussian_kernel alpha (v - u) * f u)
           (Rbar_locally m_infty) (Rbar_locally p_infty).

Definition sigma_admissible (sigma : R -> R) : Prop :=
  (forall E, E > 0 -> continuous sigma E) /\
  exists M, M >= 0 /\
    forall E, E > 0 -> Rabs (sigma E) <= M * (1 + / sqrt E).

(* - kernel positivity section                                              - *)

Lemma continuous_Rmult :
  forall (f g : R -> R) x,
    continuous f x -> continuous g x ->
    continuous (fun t => f t * g t) x.
Proof.
  intros f g x Hf Hg.
  exact (@continuous_scal R_UniformSpace R_AbsRing R_NormedModule f g x Hf Hg).
Qed.

Lemma continuous_Rplus :
  forall (f g : R -> R) x,
    continuous f x -> continuous g x ->
    continuous (fun t => f t + g t) x.
Proof.
  intros f g x Hf Hg.
  exact (@continuous_plus R_UniformSpace R_AbsRing R_NormedModule f g x Hf Hg).
Qed.

Lemma continuous_Rminus :
  forall (f g : R -> R) x,
    continuous f x -> continuous g x ->
    continuous (fun t => f t - g t) x.
Proof.
  intros f g x Hf Hg.
  exact (@continuous_minus R_UniformSpace R_AbsRing R_NormedModule f g x Hf Hg).
Qed.

Lemma continuous_pow_R :
  forall (f : R -> R) k x,
    continuous f x -> continuous (fun t => (f t) ^ k) x.
Proof.
  intros f k x Hf. induction k as [| k IH]; simpl.
  - apply continuous_const.
  - apply continuous_Rmult; [exact Hf | exact IH].
Qed.

Lemma continuous_poly_quad :
  forall (s c : R) x,
    continuous (fun t => 1 + s * (t * t / c)) x.
Proof.
  intros s c x.
  apply continuous_Rplus; [apply continuous_const |].
  apply continuous_Rmult; [apply continuous_const |].
  apply continuous_Rmult;
    [apply continuous_Rmult; apply continuous_id | apply continuous_const].
Qed.

Lemma sqrt_PI_pos : 0 < sqrt PI.
Proof.
  apply sqrt_lt_R0. exact PI_RGT_0.
Qed.

Lemma exp_le_compat : forall x y, x <= y -> exp x <= exp y.
Proof.
  intros x y [Hlt | ->].
  - left. apply exp_increasing. exact Hlt.
  - apply Rle_refl.
Qed.

Lemma doppler_kernel_nonneg :
  forall y x,
    y > 0 ->
    x >= 0 ->
    doppler_kernel y x >= 0.
Proof.
  intros y x Hy Hx.
  unfold doppler_kernel.
  apply Rle_ge, Rmult_le_pos.
  - unfold Rdiv. apply Rmult_le_pos; [nra |].
    left. apply Rinv_0_lt_compat.
    apply Rmult_lt_0_compat; [nra | exact sqrt_PI_pos].
  - assert (Hdiff : exp (- (x + y) * (x + y)) <= exp (- (x - y) * (x - y))).
    { apply exp_le_compat. nra. }
    lra.
Qed.

Lemma gaussian_kernel_pos :
  forall alpha t,
    alpha > 0 ->
    gaussian_kernel alpha t > 0.
Proof.
  intros alpha t Ha.
  unfold gaussian_kernel.
  apply Rmult_lt_0_compat.
  - apply sqrt_lt_R0. unfold Rdiv.
    apply Rmult_lt_0_compat; [exact Ha | apply Rinv_0_lt_compat, PI_RGT_0].
  - apply exp_pos.
Qed.

Lemma is_RInt_gen_pos_open :
  forall f l,
    (forall x, x > 0 -> f x >= 0) ->
    is_RInt_gen f (at_point 0) (Rbar_locally p_infty) l ->
    l >= 0.
Proof.
  intros f l Hf Hint.
  apply Rle_ge.
  destruct (Rlt_le_dec l 0) as [Hneg | Hnn]; [exfalso | exact Hnn].
  assert (Heps : 0 < - l) by lra.
  assert (Hball : locally l (fun y => Rabs (y - l) < - l)).
  { exists (mkposreal (- l) Heps). intros y Hy. exact Hy. }
  destruct (Hint (fun y => Rabs (y - l) < - l) Hball) as [P Q HP HQ HPQ].
  destruct HQ as [M HM].
  set (B := Rmax 1 M + 1).
  assert (HB_gt0 : 0 < B).
  { unfold B. pose proof (Rmax_l 1 M). lra. }
  assert (HB_M : M < B).
  { unfold B. pose proof (Rmax_r 1 M). lra. }
  destruct (HPQ 0 B HP (HM B HB_M)) as [y [Hy Habs]].
  assert (Hf_ge0 : 0 <= y).
  { apply (is_RInt_ge_0 f 0 B y); [lra | exact Hy |].
    intros x [Hx0 _]. apply Rge_le, Hf. exact Hx0. }
  apply Rabs_def2 in Habs. lra.
Qed.

Theorem sigma1_positivity :
  forall alpha sigma E,
    alpha > 0 ->
    E > 0 ->
    (forall E', E' > 0 -> sigma E' >= 0) ->
    ex_RInt_gen (fun x => doppler_kernel (sqrt (alpha * E)) x *
                          sigma (x * x / alpha))
                (at_point 0) (Rbar_locally p_infty) ->
    sigma1_broaden alpha sigma E >= 0.
Proof.
  intros alpha sigma E Ha HE Hsig Hex.
  unfold sigma1_broaden.
  apply is_RInt_gen_pos_open with
    (f := fun x => doppler_kernel (sqrt (alpha * E)) x *
                   sigma (x * x / alpha)).
  - intros x Hx.
    apply Rle_ge, Rmult_le_pos.
    + apply Rge_le, doppler_kernel_nonneg.
      * apply sqrt_lt_R0. nra.
      * lra.
    + apply Rge_le, Hsig. unfold Rdiv.
      apply Rmult_lt_0_compat; [nra | apply Rinv_0_lt_compat, Ha].
  - exact (RInt_gen_correct _ Hex).
Qed.

(* - basic improper integral helpers section                                - *)

Lemma is_RInt_gen_lin_shift_full :
  forall (f : R -> R) (c l : R),
    is_RInt_gen f (Rbar_locally m_infty) (Rbar_locally p_infty) l ->
    is_RInt_gen (fun x => f (x + c))
                (Rbar_locally m_infty) (Rbar_locally p_infty) l.
Proof.
  intros f c l Hint U HU.
  destruct (Hint U HU) as [P Q HP HQ HPQ].
  destruct HP as [A HA]. destruct HQ as [B HB].
  exists (fun a => a + c < A) (fun b => B < b + c).
  - exists (A - c). intros x Hx. lra.
  - exists (B - c). intros x Hx. lra.
  - intros a b Ha Hb. simpl.
    destruct (HPQ (a + c) (b + c) (HA _ Ha) (HB _ Hb)) as [y [Hy HUy]].
    exists y. split; [| exact HUy].
    assert (H := is_RInt_comp_lin f 1 c a b y).
    replace (1 * a + c) with (a + c) in H by ring.
    replace (1 * b + c) with (b + c) in H by ring.
    specialize (H Hy).
    eapply is_RInt_ext; [| exact H].
    intros x _. unfold scal; simpl. rewrite Rmult_1_l. f_equal. ring.
Qed.

Lemma is_RInt_gen_scale_full :
  forall (f : R -> R) (u l : R),
    u > 0 ->
    is_RInt_gen f (Rbar_locally m_infty) (Rbar_locally p_infty) l ->
    is_RInt_gen (fun x => f (u * x))
                (Rbar_locally m_infty) (Rbar_locally p_infty) (l / u).
Proof.
  intros f u l Hu Hint U HU.
  assert (Hcont : locally l (fun y => U (y / u))).
  { destruct HU as [eps HU].
    assert (Heps : 0 < u * eps)
      by (apply Rmult_lt_0_compat; [exact Hu | exact (cond_pos eps)]).
    exists (mkposreal (u * eps) Heps).
    intros y Hy. apply HU.
    change (Rabs (y / u - l / u) < eps).
    replace (y / u - l / u) with ((y - l) / u) by (field; lra).
    unfold Rdiv.
    rewrite Rabs_mult, (Rabs_right (/ u))
      by (left; apply Rinv_0_lt_compat, Hu).
    apply (Rmult_lt_reg_r u); [exact Hu |].
    field_simplify; [| lra].
    change (Rabs (y - l) < u * eps) in Hy. lra. }
  destruct (Hint (fun y => U (y / u)) Hcont) as [P Q HP HQ HPQ].
  destruct HP as [A HA]. destruct HQ as [B HB].
  exists (fun a => u * a < A) (fun b => B < u * b).
  - exists (A / u). intros x Hx.
    apply (Rmult_lt_reg_r (/ u)); [apply Rinv_0_lt_compat, Hu |].
    field_simplify; lra.
  - exists (B / u). intros x Hx.
    apply (Rmult_lt_reg_r (/ u)); [apply Rinv_0_lt_compat, Hu |].
    field_simplify; lra.
  - intros a b Ha Hb. simpl.
    destruct (HPQ (u * a) (u * b) (HA _ Ha) (HB _ Hb)) as [y [Hy HUy]].
    exists (y / u). split; [| exact HUy].
    assert (H := is_RInt_comp_lin f u 0 a b y).
    replace (u * a + 0) with (u * a) in H by ring.
    replace (u * b + 0) with (u * b) in H by ring.
    specialize (H Hy).
    apply is_RInt_scal with (k := / u) in H.
    replace (scal (/ u) y) with (y / u) in H
      by (change (y * / u = / u * y); ring).
    eapply is_RInt_ext; [| exact H].
    intros x _. change (/ u * (u * f (u * x + 0)) = f (u * x)).
    replace (u * x + 0) with (u * x) by ring.
    field. lra.
Qed.

Lemma scal_neg1_opp :
  forall z : R,
    Ropp (@mult (AbsRing.Ring R_AbsRing) (-1) z) = z.
Proof.
  intro z. change (Ropp (Rmult (-1) z) = z). ring.
Qed.

Lemma is_RInt_gen_neg_arg_pos_to_neg :
  forall (f : R -> R) (c l : R),
    is_RInt_gen f (at_point c) (Rbar_locally p_infty) l ->
    is_RInt_gen (fun x => f (- x)) (Rbar_locally m_infty) (at_point (- c)) l.
Proof.
  intros f c l Hint U HU.
  destruct (Hint U HU) as [P Q HP HQ HPQ].
  destruct HQ as [B HB].
  exists (fun a => B < - a) (fun b => b = - c).
  - exists (- B). intros x Hx. lra.
  - reflexivity.
  - intros a b Ha Hb. subst b. simpl.
    destruct (HPQ c (- a) HP (HB _ Ha)) as [y [Hy HUy]].
    exists y. split; [| exact HUy].
    assert (Hsw : is_RInt f (- a) c (- y)) by exact (is_RInt_swap _ _ _ _ Hy).
    assert (Hopp : is_RInt (fun z => scal (-1) (f ((-1) * z + 0)))
                           a (- c) (- y)).
    { apply (is_RInt_comp_lin f (-1) 0 a (- c) (- y)).
      replace ((-1) * a + 0) with (- a) by ring.
      replace ((-1) * (- c) + 0) with c by ring.
      exact Hsw. }
    apply is_RInt_opp in Hopp.
    rewrite Ropp_involutive in Hopp.
    eapply is_RInt_ext; [| exact Hopp].
    intros x _.
    eapply eq_trans; [exact (scal_neg1_opp _) | f_equal; ring].
Qed.

Lemma is_RInt_gen_pos_to_full_even :
  forall (f : R -> R) (l : R),
    (forall x, f (- x) = f x) ->
    is_RInt_gen f (at_point 0) (Rbar_locally p_infty) l ->
    is_RInt_gen f (Rbar_locally m_infty) (Rbar_locally p_infty) (2 * l).
Proof.
  intros f l Heven Hpos.
  assert (Hneg : is_RInt_gen f (Rbar_locally m_infty) (at_point 0) l).
  { assert (H := is_RInt_gen_neg_arg_pos_to_neg f 0 l Hpos).
    replace (- 0) with 0 in H by ring.
    eapply is_RInt_gen_ext; [| exact H].
    apply filter_forall. intros ab x _. exact (Heven x). }
  replace (2 * l) with (plus l l) by (unfold plus; simpl; ring).
  exact (is_RInt_gen_Chasles f 0 l l Hneg Hpos).
Qed.

Lemma is_RInt_gen_lin_shift_pos :
  forall (f : R -> R) (c a l : R),
    is_RInt_gen f (at_point (a + c)) (Rbar_locally p_infty) l ->
    is_RInt_gen (fun x => f (x + c)) (at_point a) (Rbar_locally p_infty) l.
Proof.
  intros f c a l Hint U HU.
  destruct (Hint U HU) as [P Q HP HQ HPQ].
  destruct HQ as [B HB].
  exists (fun x => x = a) (fun b => B < b + c).
  - reflexivity.
  - exists (B - c). intros x Hx. lra.
  - intros x b Hx Hb. subst x. simpl.
    destruct (HPQ (a + c) (b + c) HP (HB _ Hb)) as [y [Hy HUy]].
    exists y. split; [| exact HUy].
    assert (H := is_RInt_comp_lin f 1 c a b y).
    replace (1 * a + c) with (a + c) in H by ring.
    replace (1 * b + c) with (b + c) in H by ring.
    specialize (H Hy).
    eapply is_RInt_ext; [| exact H].
    intros t _. unfold scal; simpl. rewrite Rmult_1_l. f_equal. ring.
Qed.

(* - wallis integrals and gaussian integral section                         - *)

Definition wallis (n : nat) : R :=
  RInt (fun t => (cos t) ^ n) 0 (PI / 2).

Lemma ex_RInt_cont_R :
  forall (f : R -> R) a b,
    (forall x, Rmin a b <= x <= Rmax a b -> continuous f x) ->
    ex_RInt f a b.
Proof.
  intros f a b Hf.
  exact (@ex_RInt_continuous R_CompleteNormedModule f a b Hf).
Qed.

Lemma RInt_correct_R :
  forall (f : R -> R) a b,
    ex_RInt f a b ->
    is_RInt f a b (RInt f a b).
Proof.
  intros f a b Hex.
  exact (@RInt_correct R_CompleteNormedModule f a b Hex).
Qed.

Lemma continuous_cos_pow :
  forall n x, continuous (fun t => (cos t) ^ n) x.
Proof.
  intros n x. induction n as [| n IH].
  - simpl. apply continuous_const.
  - simpl. apply continuous_Rmult; [apply continuous_cos | exact IH].
Qed.

Lemma is_RInt_wallis :
  forall n, is_RInt (fun t => (cos t) ^ n) 0 (PI / 2) (wallis n).
Proof.
  intro n. unfold wallis. apply RInt_correct_R.
  apply ex_RInt_cont_R. intros x _. exact (continuous_cos_pow n x).
Qed.

Lemma wallis_0 : wallis 0 = PI / 2.
Proof.
  unfold wallis. simpl.
  rewrite RInt_const. change ((PI / 2 - 0) * 1 = PI / 2). ring.
Qed.

Lemma wallis_1 : wallis 1 = 1.
Proof.
  assert (H : is_RInt (fun t => cos t * 1) 0 (PI / 2) 1).
  { eapply is_RInt_ext.
    - intros x _. symmetry. apply Rmult_1_r.
    - replace 1 with (sin (PI / 2) - sin 0) by (rewrite sin_PI2, sin_0; ring).
      apply is_RInt_derive with (f := sin).
      + intros x _. apply is_derive_sin.
      + intros x _. apply continuous_cos. }
  exact (is_RInt_unique _ _ _ _ H).
Qed.

Lemma wallis_rec :
  forall n,
    wallis (S (S n)) = INR (S n) / INR (S (S n)) * wallis n.
Proof.
  intro n.
  set (u := fun t => (cos t) ^ (S n)).
  set (du := fun t => - INR (S n) * (cos t) ^ n * sin t).
  set (v := sin).
  set (dv := cos).
  assert (Hubp :
    is_RInt (fun t => scal (du t) (v t)) 0 (PI / 2)
            (minus (minus (scal (u (PI / 2)) (v (PI / 2)))
                          (scal (u 0) (v 0)))
                   (wallis (S (S n))))).
  { apply is_RInt_scal_derive_l
      with (f := u) (g := v) (f' := du) (g' := dv).
    - intros x _. unfold u, du.
      auto_derive; auto. simpl. ring.
    - intros x _. exact (is_derive_sin x).
    - intros x _. unfold du.
      apply continuous_Rmult.
      + apply continuous_Rmult.
        * apply continuous_const.
        * apply continuous_cos_pow.
      + apply continuous_sin.
    - intros x _. apply continuous_cos.
    - eapply is_RInt_ext; [| exact (is_RInt_wallis (S (S n)))].
      intros x _. unfold u, dv.
      change (cos x ^ S (S n) = cos x ^ S n * cos x).
      simpl. ring. }
  assert (Hbd :
    minus (minus (scal (u (PI / 2)) (v (PI / 2))) (scal (u 0) (v 0)))
          (wallis (S (S n))) = - wallis (S (S n))).
  { unfold u, v. simpl. rewrite cos_PI2, cos_0, sin_0.
    change ((0 * 0 ^ n * sin (PI / 2) - 1 * 1 ^ n * 0) - wallis (S (S n)) =
            - wallis (S (S n))).
    ring. }
  rewrite Hbd in Hubp.
  assert (Hduv :
    is_RInt (fun t => scal (du t) (v t)) 0 (PI / 2)
            (- INR (S n) * (wallis n - wallis (S (S n))))).
  { apply is_RInt_ext
      with (f := fun t => - INR (S n) * ((cos t) ^ n - (cos t) ^ (S (S n)))).
    - intros x _. unfold du, v.
      change (- INR (S n) * (cos x ^ n - cos x ^ S (S n)) =
              - INR (S n) * cos x ^ n * sin x * sin x).
      assert (Hpyth : sin x * sin x = 1 - cos x * cos x).
      { assert (H := sin2_cos2 x). unfold Rsqr in H. lra. }
      replace (- INR (S n) * cos x ^ n * sin x * sin x)
        with (- INR (S n) * cos x ^ n * (sin x * sin x)) by ring.
      rewrite Hpyth. simpl. ring.
    - apply (is_RInt_scal (V := R_NormedModule)
               (fun t => (cos t) ^ n - (cos t) ^ (S (S n)))
               0 (PI / 2) (- INR (S n)) (wallis n - wallis (S (S n)))).
      exact (is_RInt_minus _ _ _ _ _ _
               (is_RInt_wallis n) (is_RInt_wallis (S (S n)))). }
  assert (Heq := is_RInt_unique _ _ _ _ Hubp).
  assert (Heq2 := is_RInt_unique _ _ _ _ Hduv).
  assert (Hrel : - wallis (S (S n)) =
                 - INR (S n) * (wallis n - wallis (S (S n)))) by lra.
  assert (Hpos : 0 < INR (S (S n))) by (apply lt_0_INR; lia).
  apply (Rmult_eq_reg_l (INR (S (S n)))); [| lra].
  field_simplify; [| lra].
  rewrite S_INR in Hrel |- *.
  lra.
Qed.

Lemma wallis_pos : forall n, 0 < wallis n.
Proof.
  induction n as [n IH] using lt_wf_ind.
  destruct n as [| [| n']].
  - rewrite wallis_0. pose proof PI_RGT_0. lra.
  - rewrite wallis_1. lra.
  - rewrite wallis_rec.
    apply Rmult_lt_0_compat.
    + unfold Rdiv. apply Rmult_lt_0_compat.
      * apply lt_0_INR; lia.
      * apply Rinv_0_lt_compat, lt_0_INR; lia.
    + apply IH. lia.
Qed.

Lemma wallis_decr : forall n, wallis (S n) <= wallis n.
Proof.
  intro n. unfold wallis.
  apply RInt_le.
  - pose proof PI_RGT_0. lra.
  - apply ex_RInt_cont_R. intros x _. exact (continuous_cos_pow (S n) x).
  - apply ex_RInt_cont_R. intros x _. exact (continuous_cos_pow n x).
  - intros x [Hx0 Hx1].
    assert (Hc0 : 0 <= cos x) by (apply cos_ge_0; lra).
    assert (Hc1 : cos x <= 1) by (exact (proj2 (COS_bound x))).
    assert (Hp : 0 <= (cos x) ^ n) by (apply pow_le; exact Hc0).
    simpl. nra.
Qed.

Lemma wallis_prod :
  forall n,
    INR (S n) * wallis n * wallis (S n) = PI / 2.
Proof.
  induction n as [| n IH].
  - rewrite wallis_0, wallis_1. simpl. ring.
  - rewrite wallis_rec.
    assert (Hpos : INR (S (S n)) <> 0) by (apply not_0_INR; lia).
    field_simplify; [rewrite <- IH; ring | exact Hpos].
Qed.

Lemma exp_neg_lower :
  forall t, 0 <= t <= 1 -> 0 <= 1 - t /\ 1 - t <= exp (- t).
Proof.
  intros t [Ht0 Ht1]. split; [lra |].
  pose proof (exp_ineq1_le (- t)). lra.
Qed.

Lemma exp_neg_upper :
  forall t, 0 <= t -> exp (- t) <= / (1 + t).
Proof.
  intros t Ht.
  rewrite exp_Ropp.
  apply Rinv_le_contravar; [lra |].
  pose proof (exp_ineq1_le t). lra.
Qed.

Lemma pow_exp_neg :
  forall x m, (exp (- x)) ^ m = exp (- INR m * x).
Proof.
  intros x m. induction m as [| m IH].
  - simpl. replace (- 0 * x) with 0 by ring. exact (eq_sym exp_0).
  - rewrite S_INR. change (exp (- x) * exp (- x) ^ m = exp (- (INR m + 1) * x)).
    rewrite IH, <- exp_plus. f_equal. ring.
Qed.

Lemma is_RInt_one_minus_sq_pow :
  forall n,
    is_RInt (fun x => (1 - x * x / INR (S n)) ^ (S n))
            0 (sqrt (INR (S n)))
            (sqrt (INR (S n)) * wallis (2 * S n + 1)).
Proof.
  intro n.
  set (m := S n).
  set (rm := sqrt (INR m)).
  assert (Hm_pos : 0 < INR m) by (apply lt_0_INR; unfold m; lia).
  assert (Hrm_pos : 0 < rm) by (apply sqrt_lt_R0; exact Hm_pos).
  set (f := fun x => (1 - x * x / INR m) ^ m).
  set (g := fun t => rm * sin t).
  set (dg := fun t => rm * cos t).
  assert (Hcv := is_RInt_comp f g dg 0 (PI / 2)).
  assert (H1 : forall t, Rmin 0 (PI / 2) <= t <= Rmax 0 (PI / 2) ->
                         continuous f (g t)).
  { intros t _. unfold f. apply continuous_pow_R.
    apply continuous_Rminus; [apply continuous_const |].
    apply continuous_Rmult;
      [apply continuous_Rmult; apply continuous_id | apply continuous_const]. }
  assert (H2 : forall t, Rmin 0 (PI / 2) <= t <= Rmax 0 (PI / 2) ->
                         is_derive g t (dg t) /\ continuous dg t).
  { intros t _. split.
    - unfold g, dg. apply is_derive_scal, is_derive_sin.
    - unfold dg.
      apply continuous_Rmult; [apply continuous_const | apply continuous_cos]. }
  specialize (Hcv H1 H2).
  assert (Hsub :
    is_RInt (fun t => scal (dg t) (f (g t))) 0 (PI / 2)
            (rm * wallis (2 * m + 1))).
  { apply is_RInt_ext with (f := fun t => rm * (cos t) ^ (2 * m + 1)).
    - intros t _. unfold f, g, dg.
      change (rm * cos t ^ (2 * m + 1) =
              rm * cos t * (1 - rm * sin t * (rm * sin t) / INR m) ^ m).
      assert (Hrm_sq : rm * rm = INR m) by (apply sqrt_sqrt; lra).
      assert (H1ms : 1 - rm * sin t * (rm * sin t) / INR m = cos t * cos t).
      { assert (H := sin2_cos2 t). unfold Rsqr in H.
        replace (rm * sin t * (rm * sin t) / INR m)
          with (sin t * sin t).
        - lra.
        - replace (rm * sin t * (rm * sin t))
            with ((rm * rm) * (sin t * sin t)) by ring.
          rewrite Hrm_sq. field. lra. }
      rewrite H1ms.
      replace ((cos t * cos t) ^ m) with ((cos t) ^ (2 * m)).
      + replace (2 * m + 1)%nat with (S (2 * m)) by lia. simpl. ring.
      + replace (cos t * cos t) with ((cos t) ^ 2) by ring.
        rewrite <- pow_mult. reflexivity.
    - apply (is_RInt_scal (V := R_NormedModule)
               (fun t => (cos t) ^ (2 * m + 1)) 0 (PI / 2) rm
               (wallis (2 * m + 1))).
      exact (is_RInt_wallis (2 * m + 1)). }
  assert (Heq : RInt f (g 0) (g (PI / 2)) = rm * wallis (2 * m + 1)).
  { exact (eq_trans (eq_sym (is_RInt_unique _ _ _ _ Hcv))
                    (is_RInt_unique _ _ _ _ Hsub)). }
  replace (g 0) with 0 in Heq by (unfold g; rewrite sin_0; ring).
  replace (g (PI / 2)) with rm in Heq by (unfold g; rewrite sin_PI2; ring).
  rewrite <- Heq. apply RInt_correct_R.
  apply ex_RInt_cont_R. intros x _. unfold f.
  apply continuous_pow_R.
  apply continuous_Rminus; [apply continuous_const |].
  apply continuous_Rmult;
    [apply continuous_Rmult; apply continuous_id | apply continuous_const].
Qed.

Lemma is_RInt_one_plus_sq_inv_pow :
  forall n B,
    0 <= B ->
    RInt (fun x => / (1 + x * x / INR (S (S n))) ^ (S (S n))) 0 B <=
    sqrt (INR (S (S n))) * wallis (2 * S n).
Proof.
  intros n B HB.
  set (m := S (S n)).
  set (rm := sqrt (INR m)).
  assert (Hm_pos : 0 < INR m) by (apply lt_0_INR; unfold m; lia).
  assert (Hrm_pos : 0 < rm) by (apply sqrt_lt_R0; exact Hm_pos).
  set (A := atan (B / rm)).
  assert (HA_ge0 : 0 <= A).
  { unfold A. rewrite <- atan_0.
    assert (Hq : 0 <= B / rm).
    { unfold Rdiv. apply Rmult_le_pos; [exact HB |].
      left. apply Rinv_0_lt_compat, Hrm_pos. }
    destruct Hq as [Hlt | Heq].
    - left. apply atan_increasing. exact Hlt.
    - rewrite <- Heq. apply Rle_refl. }
  assert (HA_lt : A < PI / 2) by exact (proj2 (atan_bound (B / rm))).
  set (f := fun x => / (1 + x * x / INR m) ^ m).
  set (g := fun t => rm * tan t).
  set (dg := fun t => rm * (tan t ^ 2 + 1)).
  assert (Hcos_pos : forall t, 0 <= t <= A -> 0 < cos t).
  { intros t [Ht0 Ht1]. apply cos_gt_0; lra. }
  assert (Hcv := is_RInt_comp f g dg 0 A).
  assert (H1 : forall t, Rmin 0 A <= t <= Rmax 0 A -> continuous f (g t)).
  { intros t _. unfold f.
    apply (continuous_comp (fun x => (1 + x * x / INR m) ^ m) Rinv (g t)).
    - apply continuous_pow_R.
      apply continuous_Rplus; [apply continuous_const |].
      apply continuous_Rmult;
        [apply continuous_Rmult; apply continuous_id | apply continuous_const].
    - apply continuous_Rinv. apply pow_nonzero.
      assert (Hsq : 0 <= g t * g t / INR m).
      { unfold Rdiv. apply Rmult_le_pos; [nra |].
        left. apply Rinv_0_lt_compat, Hm_pos. }
      lra. }
  assert (H2 : forall t, Rmin 0 A <= t <= Rmax 0 A ->
                         is_derive g t (dg t) /\ continuous dg t).
  { intros t Ht.
    rewrite Rmin_left, Rmax_right in Ht by exact HA_ge0.
    assert (Hcne : cos t <> 0) by (pose proof (Hcos_pos t Ht); lra).
    split.
    - unfold g, dg. apply is_derive_scal, is_derive_tan, Hcne.
    - unfold dg. apply continuous_Rmult; [apply continuous_const |].
      apply continuous_Rplus; [| apply continuous_const].
      apply continuous_Rmult; [| apply continuous_Rmult].
      + exact (continuous_tan t Hcne).
      + exact (continuous_tan t Hcne).
      + apply continuous_const. }
  specialize (Hcv H1 H2).
  replace (g 0) with 0 in Hcv by (unfold g; rewrite tan_0; ring).
  replace (g A) with B in Hcv
    by (unfold g, A; rewrite tan_atan; field; lra).
  assert (Hsub :
    is_RInt (fun t => scal (dg t) (f (g t))) 0 A
            (rm * RInt (fun t => (cos t) ^ (2 * S n)) 0 A)).
  { assert (Hext : forall t, Rmin 0 A <= t <= Rmax 0 A ->
                   rm * (cos t) ^ (2 * S n) = scal (dg t) (f (g t))).
    { intros t Ht.
      rewrite Rmin_left, Rmax_right in Ht by exact HA_ge0.
      assert (Hcpos : 0 < cos t) by exact (Hcos_pos t Ht).
      assert (Hcne : cos t <> 0) by lra.
      assert (Hrm_sq : rm * rm = INR m) by (apply sqrt_sqrt; lra).
      assert (Htan : tan t ^ 2 + 1 = / (cos t * cos t)).
      { unfold tan. assert (H := sin2_cos2 t). unfold Rsqr in H.
        replace ((sin t / cos t) ^ 2 + 1)
          with ((sin t * sin t + cos t * cos t) / (cos t * cos t))
          by (simpl; field; lra).
        rewrite H. field. lra. }
      unfold f, g, dg.
      change (rm * cos t ^ (2 * S n) =
              rm * (tan t ^ 2 + 1) *
              / (1 + rm * tan t * (rm * tan t) / INR m) ^ m).
      assert (Hden : 1 + rm * tan t * (rm * tan t) / INR m =
                     / (cos t * cos t)).
      { replace (rm * tan t * (rm * tan t) / INR m)
          with (tan t * tan t).
        - replace (1 + tan t * tan t) with (tan t ^ 2 + 1) by ring.
          exact Htan.
        - replace (rm * tan t * (rm * tan t))
            with ((rm * rm) * (tan t * tan t)) by ring.
          rewrite Hrm_sq. field. lra. }
      rewrite Hden, Htan, <- pow_inv.
      rewrite Rinv_inv.
      replace ((cos t * cos t) ^ m) with ((cos t) ^ (2 * m)).
      - replace (2 * m)%nat with (S (S (2 * S n))) by (unfold m; lia).
        simpl. field. exact Hcne.
      - replace (cos t * cos t) with ((cos t) ^ 2) by ring.
        rewrite <- pow_mult. reflexivity. }
    eapply is_RInt_ext; [intros t Ht; apply Hext; lra |].
    apply (is_RInt_scal (V := R_NormedModule)
             (fun t => (cos t) ^ (2 * S n)) 0 A rm _).
    apply RInt_correct_R.
    apply ex_RInt_cont_R. intros t _. apply continuous_cos_pow. }
  assert (Heq : RInt f 0 B = rm * RInt (fun t => (cos t) ^ (2 * S n)) 0 A).
  { exact (eq_trans (eq_sym (is_RInt_unique _ _ _ _ Hcv))
                    (is_RInt_unique _ _ _ _ Hsub)). }
  change (RInt f 0 B <= rm * wallis (2 * S n)).
  rewrite Heq.
  apply Rmult_le_compat_l; [lra |].
  unfold wallis.
  assert (Htail :
    0 <= RInt (fun t => (cos t) ^ (2 * S n)) A (PI / 2)).
  { apply RInt_ge_0.
    - lra.
    - apply ex_RInt_cont_R. intros t _. apply continuous_cos_pow.
    - intros t [Ht0 Ht1]. apply pow_le, cos_ge_0; lra. }
  assert (Hch :
    RInt (fun t => (cos t) ^ (2 * S n)) 0 A +
    RInt (fun t => (cos t) ^ (2 * S n)) A (PI / 2) =
    RInt (fun t => (cos t) ^ (2 * S n)) 0 (PI / 2)).
  { apply (RInt_Chasles (V := R_CompleteNormedModule)
             (fun t => (cos t) ^ (2 * S n)) 0 A (PI / 2)).
    - apply ex_RInt_cont_R. intros t _. apply continuous_cos_pow.
    - apply ex_RInt_cont_R. intros t _. apply continuous_cos_pow. }
  lra.
Qed.

Lemma continuous_Ropp :
  forall (f : R -> R) x,
    continuous f x ->
    continuous (fun t => - f t) x.
Proof.
  intros f x Hf.
  exact (@continuous_opp R_UniformSpace R_AbsRing R_NormedModule f x Hf).
Qed.

Lemma continuous_exp_neg_sq :
  forall x, continuous (fun t => exp (- t * t)) x.
Proof.
  intro x. apply (continuous_comp (fun t : R => - t * t) exp x).
  - apply continuous_Rmult;
      [apply continuous_Ropp, continuous_id | apply continuous_id].
  - apply continuous_exp.
Qed.

Lemma is_RInt_gen_exp_neg_sq_pos :
  is_RInt_gen (fun x => exp (- x * x))
              (at_point 0) (Rbar_locally p_infty) (sqrt PI / 2).
Proof.
  intros U HU.
  destruct HU as [eps HU].
  set (L := sqrt PI / 2).
  assert (HL_pos : 0 < L).
  { unfold L. pose proof sqrt_PI_pos. lra. }
  set (e := Rmin (pos eps) (L / 2)).
  assert (He_pos : 0 < e).
  { apply Rmin_glb_lt; [exact (cond_pos eps) | lra]. }
  assert (He_eps : e <= eps) by apply Rmin_l.
  assert (He_L : e < L) by (eapply Rle_lt_trans; [apply Rmin_r | lra]).
  assert (HL_sq : L * L = PI / 4).
  { unfold L. pose proof PI_RGT_0.
    replace (sqrt PI / 2 * (sqrt PI / 2)) with (sqrt PI * sqrt PI / 4)
      by (field; lra).
    rewrite sqrt_sqrt by lra. reflexivity. }
  assert (Hup_gap : 0 < (L + e) * (L + e) - PI / 4) by nra.
  destruct (nfloor_ex (PI / (4 * ((L + e) * (L + e) - PI / 4)) + 2))
    as [m Hm].
  { pose proof PI_RGT_0.
    assert (Hden : 0 < 4 * ((L + e) * (L + e) - PI / 4)) by lra.
    assert (Hfr : 0 < PI / (4 * ((L + e) * (L + e) - PI / 4))).
    { unfold Rdiv. apply Rmult_lt_0_compat;
        [exact PI_RGT_0 | apply Rinv_0_lt_compat, Hden]. }
    lra. }
  assert (Hlo_gap : 0 < PI / 4 - (L - e) * (L - e)) by nra.
  destruct (nfloor_ex (PI / (4 * (PI / 4 - (L - e) * (L - e))) + 1))
    as [n Hn].
  { pose proof PI_RGT_0.
    assert (Hden : 0 < 4 * (PI / 4 - (L - e) * (L - e))) by lra.
    assert (Hfr : 0 < PI / (4 * (PI / 4 - (L - e) * (L - e)))).
    { unfold Rdiv. apply Rmult_lt_0_compat;
        [exact PI_RGT_0 | apply Rinv_0_lt_compat, Hden]. }
    lra. }
  set (n1 := S n).
  set (m2 := S (S m)).
  exists (fun a => a = 0) (fun b => sqrt (INR n1) < b).
  - reflexivity.
  - exists (sqrt (INR n1)). intros b Hb. exact Hb.
  - intros a b Ha Hb. subst a. simpl.
    assert (Hb_le : sqrt (INR n1) <= b) by lra.
    exists (RInt (fun x => exp (- x * x)) 0 b). split.
    + apply RInt_correct_R. apply ex_RInt_cont_R.
      intros x _. apply continuous_exp_neg_sq.
    + apply HU.
      change (Rabs (RInt (fun x => exp (- x * x)) 0 b - L) < eps).
      assert (Hn1_pos : 0 < INR n1) by (apply lt_0_INR; unfold n1; lia).
      assert (Hm2_gt1 : 1 < INR m2) by (apply lt_1_INR; unfold m2; lia).
      assert (Hlo_val :
        sqrt (INR n1) * wallis (2 * n1 + 1) <=
        RInt (fun x => exp (- x * x)) 0 b).
      { assert (H1 : sqrt (INR n1) * wallis (2 * n1 + 1) =
                     RInt (fun x => (1 - x * x / INR n1) ^ n1)
                          0 (sqrt (INR n1))).
        { symmetry. apply is_RInt_unique.
          exact (is_RInt_one_minus_sq_pow n). }
        rewrite H1.
        assert (H2 :
          RInt (fun x => (1 - x * x / INR n1) ^ n1) 0 (sqrt (INR n1)) <=
          RInt (fun x => exp (- x * x)) 0 (sqrt (INR n1))).
        { apply RInt_le.
          - apply sqrt_pos.
          - apply ex_RInt_cont_R. intros x _.
            apply continuous_pow_R.
            apply continuous_Rminus; [apply continuous_const |].
            apply continuous_Rmult;
              [apply continuous_Rmult; apply continuous_id
              | apply continuous_const].
          - apply ex_RInt_cont_R. intros x _.
            apply continuous_exp_neg_sq.
          - intros x [Hx0 Hx1].
            assert (Hsq : x * x <= INR n1).
            { replace (INR n1) with (sqrt (INR n1) * sqrt (INR n1))
                by (apply sqrt_sqrt; lra).
              nra. }
            assert (Ht : 0 <= x * x / INR n1 <= 1).
            { split.
              - unfold Rdiv. apply Rmult_le_pos;
                  [nra | left; apply Rinv_0_lt_compat, Hn1_pos].
              - apply (Rmult_le_reg_r (INR n1)); [exact Hn1_pos |].
                field_simplify; lra. }
            destruct (exp_neg_lower _ Ht) as [Hl0 Hl1].
            eapply Rle_trans.
            + apply pow_incr. split; [exact Hl0 | exact Hl1].
            + rewrite pow_exp_neg. right. f_equal. field. lra. }
        assert (H3 :
          0 <= RInt (fun x => exp (- x * x)) (sqrt (INR n1)) b).
        { apply RInt_ge_0; [exact Hb_le | |].
          - apply ex_RInt_cont_R. intros x _.
            apply continuous_exp_neg_sq.
          - intros x _. left. apply exp_pos. }
        assert (Hch :
          RInt (fun x => exp (- x * x)) 0 (sqrt (INR n1)) +
          RInt (fun x => exp (- x * x)) (sqrt (INR n1)) b =
          RInt (fun x => exp (- x * x)) 0 b).
        { apply (RInt_Chasles (V := R_CompleteNormedModule)
                   (fun x => exp (- x * x)) 0 (sqrt (INR n1)) b);
            apply ex_RInt_cont_R; intros x _;
            apply continuous_exp_neg_sq. }
        lra. }
      assert (Hup_val :
        RInt (fun x => exp (- x * x)) 0 b <=
        sqrt (INR m2) * wallis (2 * S m)).
      { eapply Rle_trans; [| exact (is_RInt_one_plus_sq_inv_pow m b
                                      (Rle_trans _ _ _ (sqrt_pos _) Hb_le))].
        apply RInt_le.
        - eapply Rle_trans; [apply sqrt_pos | exact Hb_le].
        - apply ex_RInt_cont_R. intros x _. apply continuous_exp_neg_sq.
        - apply ex_RInt_cont_R. intros x _.
          apply (continuous_comp (fun t => (1 + t * t / INR m2) ^ m2) Rinv x).
          + apply continuous_pow_R.
            apply continuous_Rplus; [apply continuous_const |].
            apply continuous_Rmult;
              [apply continuous_Rmult; apply continuous_id
              | apply continuous_const].
          + apply continuous_Rinv. apply pow_nonzero.
            assert (Ht : 0 <= x * x / INR m2).
            { unfold Rdiv. apply Rmult_le_pos;
                [nra | left; apply Rinv_0_lt_compat; lra]. }
            lra.
        - intros x _.
          assert (Ht : 0 <= x * x / INR m2).
          { unfold Rdiv. apply Rmult_le_pos;
              [nra | left; apply Rinv_0_lt_compat; lra]. }
          assert (Hup := exp_neg_upper _ Ht).
          eapply Rle_trans.
          + replace (- x * x) with (- INR m2 * (x * x / INR m2))
              by (field; lra).
            rewrite <- pow_exp_neg.
            apply pow_incr. split; [left; apply exp_pos | exact Hup].
          + rewrite pow_inv. apply Rle_refl. }
      assert (Hwlo : L - e < sqrt (INR n1) * wallis (2 * n1 + 1)).
      { assert (Hwp := wallis_prod (2 * n1 + 1)).
        assert (Hwd := wallis_decr (2 * n1 + 1)).
        assert (Hwpos := wallis_pos (2 * n1 + 1)).
        assert (Hwpos2 := wallis_pos (S (2 * n1 + 1))).
        assert (Hsq :
          PI / 2 <= INR (S (2 * n1 + 1)) *
                    (wallis (2 * n1 + 1) * wallis (2 * n1 + 1))).
        { rewrite <- Hwp. nra. }
        assert (Hrhs_sq :
          INR n1 * PI / (2 * INR (S (2 * n1 + 1))) <=
          (sqrt (INR n1) * wallis (2 * n1 + 1)) *
          (sqrt (INR n1) * wallis (2 * n1 + 1))).
        { replace ((sqrt (INR n1) * wallis (2 * n1 + 1)) *
                   (sqrt (INR n1) * wallis (2 * n1 + 1)))
            with (INR n1 * (wallis (2 * n1 + 1) * wallis (2 * n1 + 1))).
          - assert (Hdn : 0 < INR (S (2 * n1 + 1))) by (apply lt_0_INR; lia).
            apply (Rmult_le_reg_r (INR (S (2 * n1 + 1)))); [exact Hdn |].
            replace (INR n1 * PI / (2 * INR (S (2 * n1 + 1))) *
                     INR (S (2 * n1 + 1)))
              with (INR n1 * (PI / 2)) by (field; lra).
            nra.
          - replace ((sqrt (INR n1) * wallis (2 * n1 + 1)) *
                     (sqrt (INR n1) * wallis (2 * n1 + 1)))
              with ((sqrt (INR n1) * sqrt (INR n1)) *
                    (wallis (2 * n1 + 1) * wallis (2 * n1 + 1))) by ring.
            rewrite sqrt_sqrt by lra. reflexivity. }
        assert (Hsq_lt : (L - e) * (L - e) <
                         INR n1 * PI / (2 * INR (S (2 * n1 + 1)))).
        { replace (INR (S (2 * n1 + 1))) with (2 * (INR n1 + 1)).
          - assert (Hbound : PI / (4 * (PI / 4 - (L - e) * (L - e))) <
                             INR n1).
            { unfold n1. rewrite S_INR. lra. }
            assert (Hden1 : 0 < 4 * (INR n1 + 1)) by lra.
            apply (Rmult_lt_reg_r (4 * (INR n1 + 1))); [exact Hden1 |].
            replace (INR n1 * PI / (2 * (2 * (INR n1 + 1))) *
                     (4 * (INR n1 + 1)))
              with (INR n1 * PI) by (field; lra).
            assert (H4 : PI < 4 * INR n1 * (PI / 4 - (L - e) * (L - e))).
            { apply (Rmult_lt_reg_l (/ (4 * (PI / 4 - (L - e) * (L - e)))));
                [apply Rinv_0_lt_compat; lra |].
              replace (/ (4 * (PI / 4 - (L - e) * (L - e))) *
                       (4 * INR n1 * (PI / 4 - (L - e) * (L - e))))
                with (INR n1) by (field; lra).
              replace (/ (4 * (PI / 4 - (L - e) * (L - e))) * PI)
                with (PI / (4 * (PI / 4 - (L - e) * (L - e)))) by (field; lra).
              exact Hbound. }
            nra.
          - change (2 * (INR n1 + 1))
              with (INR 2 * (INR n1 + INR 1)).
            rewrite <- plus_INR, <- mult_INR. f_equal. lia. }
        assert (Hpos_p : 0 < sqrt (INR n1) * wallis (2 * n1 + 1)).
        { apply Rmult_lt_0_compat; [apply sqrt_lt_R0; exact Hn1_pos
          | exact Hwpos]. }
        nra. }
      assert (Hwup : sqrt (INR m2) * wallis (2 * S m) < L + e).
      { assert (Hwp := wallis_prod (2 * m + 1)).
        assert (Hwd := wallis_decr (2 * m + 1)).
        assert (Hwpos := wallis_pos (2 * S m)).
        assert (Hwpos2 := wallis_pos (2 * m + 1)).
        replace (S (2 * m + 1)) with (2 * S m)%nat in Hwp, Hwd by lia.
        assert (Hsq :
          INR (2 * S m) * (wallis (2 * S m) * wallis (2 * S m)) <= PI / 2).
        { rewrite <- Hwp. nra. }
        assert (Hlhs_sq :
          (sqrt (INR m2) * wallis (2 * S m)) *
          (sqrt (INR m2) * wallis (2 * S m)) <=
          INR m2 * PI / (2 * INR (2 * S m))).
        { replace ((sqrt (INR m2) * wallis (2 * S m)) *
                   (sqrt (INR m2) * wallis (2 * S m)))
            with (INR m2 * (wallis (2 * S m) * wallis (2 * S m))).
          - assert (Hdm : 0 < INR (2 * S m)) by (apply lt_0_INR; lia).
            apply (Rmult_le_reg_r (INR (2 * S m))); [exact Hdm |].
            replace (INR m2 * PI / (2 * INR (2 * S m)) * INR (2 * S m))
              with (INR m2 * (PI / 2)) by (field; lra).
            nra.
          - replace ((sqrt (INR m2) * wallis (2 * S m)) *
                     (sqrt (INR m2) * wallis (2 * S m)))
              with ((sqrt (INR m2) * sqrt (INR m2)) *
                    (wallis (2 * S m) * wallis (2 * S m))) by ring.
            rewrite sqrt_sqrt by lra. reflexivity. }
        assert (Hsq_lt : INR m2 * PI / (2 * INR (2 * S m)) <
                         (L + e) * (L + e)).
        { replace (INR (2 * S m)) with (2 * (INR m2 - 1)).
          - assert (Hbound : PI / (4 * ((L + e) * (L + e) - PI / 4)) <
                             INR m2 - 1).
            { unfold m2. rewrite !S_INR. lra. }
            assert (Hden1 : 0 < 4 * (INR m2 - 1)) by lra.
            apply (Rmult_lt_reg_r (4 * (INR m2 - 1))); [exact Hden1 |].
            replace (INR m2 * PI / (2 * (2 * (INR m2 - 1))) *
                     (4 * (INR m2 - 1)))
              with (INR m2 * PI) by (field; lra).
            assert (H4 : PI < 4 * (INR m2 - 1) * ((L + e) * (L + e) - PI / 4)).
            { apply (Rmult_lt_reg_l (/ (4 * ((L + e) * (L + e) - PI / 4))));
                [apply Rinv_0_lt_compat; lra |].
              replace (/ (4 * ((L + e) * (L + e) - PI / 4)) *
                       (4 * (INR m2 - 1) * ((L + e) * (L + e) - PI / 4)))
                with (INR m2 - 1) by (field; lra).
              replace (/ (4 * ((L + e) * (L + e) - PI / 4)) * PI)
                with (PI / (4 * ((L + e) * (L + e) - PI / 4))) by (field; lra).
              exact Hbound. }
            nra.
          - unfold m2. rewrite mult_INR, !S_INR.
            replace (INR 0) with 0 by reflexivity.
            replace (INR 1) with 1 by reflexivity.
            replace (INR 2) with 2 by (unfold INR; ring). lra. }
        assert (Hpos_p : 0 < sqrt (INR m2) * wallis (2 * S m)).
        { apply Rmult_lt_0_compat; [apply sqrt_lt_R0; lra | exact Hwpos]. }
        nra. }
      apply Rabs_def1; lra.
Qed.

Lemma is_RInt_gen_exp_neg_sq_full :
  is_RInt_gen (fun x => exp (- x * x))
              (Rbar_locally m_infty) (Rbar_locally p_infty) (sqrt PI).
Proof.
  replace (sqrt PI) with (2 * (sqrt PI / 2)) by field.
  apply is_RInt_gen_pos_to_full_even.
  - intro x. f_equal. ring.
  - exact is_RInt_gen_exp_neg_sq_pos.
Qed.

Lemma is_RInt_gen_exp_neg_alpha_sq :
  forall alpha m,
    alpha > 0 ->
    is_RInt_gen (fun x => exp (- alpha * (x - m) * (x - m)))
                (Rbar_locally m_infty) (Rbar_locally p_infty)
                (sqrt (PI / alpha)).
Proof.
  intros alpha m Ha.
  assert (Hsc := is_RInt_gen_scale_full
                   (fun x => exp (- x * x)) (sqrt alpha) (sqrt PI)
                   (sqrt_lt_R0 alpha Ha) is_RInt_gen_exp_neg_sq_full).
  assert (Hsh := is_RInt_gen_lin_shift_full _ (- m) _ Hsc).
  replace (sqrt PI / sqrt alpha) with (sqrt (PI / alpha)) in Hsh.
  - eapply is_RInt_gen_ext; [| exact Hsh].
    apply filter_forall. intros ab x _.
    f_equal.
    replace (- (sqrt alpha * (x + - m)) * (sqrt alpha * (x + - m)))
      with (- (sqrt alpha * sqrt alpha) * (x - m) * (x - m)) by ring.
    rewrite sqrt_sqrt by lra. reflexivity.
  - rewrite sqrt_div; [reflexivity | left; exact PI_RGT_0 | exact Ha].
Qed.

Lemma is_RInt_gen_gaussian_norm :
  forall alpha v,
    alpha > 0 ->
    is_RInt_gen (fun u => gaussian_kernel alpha (v - u))
                (Rbar_locally m_infty) (Rbar_locally p_infty) 1.
Proof.
  intros alpha v Ha.
  assert (H := is_RInt_gen_exp_neg_alpha_sq alpha v Ha).
  apply (is_RInt_gen_scal (V := R_NormedModule)
           (fun x => exp (- alpha * (x - v) * (x - v)))
           (sqrt (alpha / PI))
           (sqrt (PI / alpha))) in H.
  change (is_RInt_gen
            (fun y => sqrt (alpha / PI) * exp (- alpha * (y - v) * (y - v)))
            (Rbar_locally m_infty) (Rbar_locally p_infty)
            (sqrt (alpha / PI) * sqrt (PI / alpha))) in H.
  assert (Hone : sqrt (alpha / PI) * sqrt (PI / alpha) = 1).
  { rewrite <- sqrt_mult.
    - replace (alpha / PI * (PI / alpha)) with 1
        by (pose proof PI_RGT_0; field; lra).
      exact sqrt_1.
    - unfold Rdiv. apply Rmult_le_pos;
        [lra | left; apply Rinv_0_lt_compat, PI_RGT_0].
    - unfold Rdiv. apply Rmult_le_pos;
        [left; exact PI_RGT_0 | left; apply Rinv_0_lt_compat, Ha]. }
  rewrite Hone in H.
  eapply is_RInt_gen_ext; [| exact H].
  apply filter_forall. intros ab u _.
  unfold gaussian_kernel. f_equal. f_equal. ring.
Qed.

Lemma filterlim_exp_neg_sq_pinfty :
  filterlim (fun x => exp (- x * x)) (Rbar_locally p_infty) (locally 0).
Proof.
  intros U HU. destruct HU as [eps HU].
  assert (He : 0 < eps) by exact (cond_pos eps).
  exists (Rmax 1 (/ eps)).
  intros x Hx. apply HU.
  change (Rabs (exp (- x * x) - 0) < eps).
  rewrite Rminus_0_r, Rabs_right by (left; apply exp_pos).
  assert (Hx1 : 1 <= x)
    by (eapply Rle_trans; [apply Rmax_l | left; exact Hx]).
  assert (Hxe : / eps <= x)
    by (eapply Rle_trans; [apply Rmax_r | left; exact Hx]).
  assert (Hup := exp_neg_upper (x * x) ltac:(nra)).
  replace (- x * x) with (- (x * x)) by ring.
  eapply Rle_lt_trans; [exact Hup |].
  apply (Rmult_lt_reg_r (1 + x * x)); [nra |].
  rewrite Rinv_l by nra.
  apply (Rmult_lt_reg_r (/ eps)); [apply Rinv_0_lt_compat, He |].
  replace (eps * (1 + x * x) * / eps) with (1 + x * x) by (field; lra).
  rewrite Rmult_1_l.
  assert (Hx_sq : / eps <= x * x) by nra.
  lra.
Qed.

Lemma filterlim_exp_neg_sq_minfty :
  filterlim (fun x => exp (- x * x)) (Rbar_locally m_infty) (locally 0).
Proof.
  intros U HU.
  destruct (filterlim_exp_neg_sq_pinfty U HU) as [M HM].
  exists (- M). intros x Hx.
  replace (- x * x) with (- (- x) * (- x)) by ring.
  apply HM. lra.
Qed.

Lemma is_RInt_gen_x_exp_neg_sq :
  is_RInt_gen (fun x => x * exp (- x * x))
              (Rbar_locally m_infty) (Rbar_locally p_infty) 0.
Proof.
  set (F := fun x => - / 2 * exp (- x * x)).
  assert (HFlim_p : filterlim F (Rbar_locally p_infty) (locally 0)).
  { replace 0 with (- / 2 * 0) by ring.
    apply filterlim_comp with (f := fun x => exp (- x * x)) (G := locally 0).
    - exact filterlim_exp_neg_sq_pinfty.
    - change (continuous (fun y => - / 2 * y) 0).
      apply continuous_Rmult; [apply continuous_const | apply continuous_id]. }
  assert (HFlim_m : filterlim F (Rbar_locally m_infty) (locally 0)).
  { replace 0 with (- / 2 * 0) by ring.
    apply filterlim_comp with (f := fun x => exp (- x * x)) (G := locally 0).
    - exact filterlim_exp_neg_sq_minfty.
    - change (continuous (fun y => - / 2 * y) 0).
      apply continuous_Rmult; [apply continuous_const | apply continuous_id]. }
  assert (HD : forall x, is_derive F x (x * exp (- x * x))).
  { intro x. unfold F. auto_derive; auto. simpl. field. }
  assert (H := is_RInt_gen_Derive
                 (Fa := Rbar_locally m_infty) (Fb := Rbar_locally p_infty)
                 F 0 0).
  specialize (H (ltac:(apply filter_forall; intros ab x _;
                        exact (ex_intro _ _ (HD x))))).
  specialize (H (ltac:(apply filter_forall; intros ab x _;
                        exact (continuous_ext
                                 (fun t => t * exp (- t * t)) (Derive F) x
                                 (fun t => eq_sym
                                    (is_derive_unique _ _ _ (HD t)))
                                 (continuous_Rmult _ _ x (continuous_id x)
                                    (continuous_exp_neg_sq x)))))).
  specialize (H HFlim_m HFlim_p).
  replace (0 - 0) with 0 in H by ring.
  eapply is_RInt_gen_ext; [| exact H].
  apply filter_forall. intros ab x _. exact (is_derive_unique _ _ _ (HD x)).
Qed.

Lemma is_RInt_gen_x_exp_neg_alpha_sq :
  forall alpha m,
    alpha > 0 ->
    is_RInt_gen (fun x => (x - m) * exp (- alpha * (x - m) * (x - m)))
                (Rbar_locally m_infty) (Rbar_locally p_infty) 0.
Proof.
  intros alpha m Ha.
  assert (Hsc := is_RInt_gen_scale_full
                   (fun x => x * exp (- x * x)) (sqrt alpha) 0
                   (sqrt_lt_R0 alpha Ha) is_RInt_gen_x_exp_neg_sq).
  assert (Hsh := is_RInt_gen_lin_shift_full _ (- m) _ Hsc).
  apply (is_RInt_gen_scal (V := R_NormedModule)
           _ (/ sqrt alpha) (0 / sqrt alpha)) in Hsh.
  change (is_RInt_gen
            (fun x => / sqrt alpha *
                      (sqrt alpha * (x + - m) *
                       exp (- (sqrt alpha * (x + - m)) *
                            (sqrt alpha * (x + - m)))))
            (Rbar_locally m_infty) (Rbar_locally p_infty)
            (/ sqrt alpha * (0 / sqrt alpha))) in Hsh.
  replace (/ sqrt alpha * (0 / sqrt alpha)) with 0 in Hsh
    by (unfold Rdiv; ring).
  eapply is_RInt_gen_ext; [| exact Hsh].
  apply filter_forall. intros ab x _.
  replace (- (sqrt alpha * (x + - m)) * (sqrt alpha * (x + - m)))
    with (- (sqrt alpha * sqrt alpha) * (x - m) * (x - m)) by ring.
  rewrite sqrt_sqrt by lra.
  assert (Hsa : sqrt alpha <> 0) by (pose proof (sqrt_lt_R0 alpha Ha); lra).
  replace (- alpha * (x - m) * (x - m)) with (- alpha * (x - m) * (x - m))
    by reflexivity.
  replace (/ sqrt alpha * (sqrt alpha * (x + - m) *
           exp (- alpha * (x - m) * (x - m))))
    with ((/ sqrt alpha * sqrt alpha) * (x - m) *
          exp (- alpha * (x - m) * (x - m))) by ring.
  rewrite Rinv_l by exact Hsa. rewrite Rmult_1_l. reflexivity.
Qed.

(* - inv v conservation section                                             - *)

Lemma is_RInt_odd_fold :
  forall (g : R -> R) (B l1 l2 : R),
    is_RInt g (- B) 0 l1 ->
    is_RInt g 0 B l2 ->
    is_RInt (fun x => g x + g (- x)) 0 B (l1 + l2).
Proof.
  intros g B l1 l2 H1 H2.
  assert (Hneg : is_RInt (fun x => g (- x)) 0 B l1).
  { assert (Hsw : is_RInt g 0 (- B) (- l1)) by exact (is_RInt_swap _ _ _ _ H1).
    assert (H := is_RInt_comp_lin g (-1) 0 0 B (- l1)).
    replace ((-1) * 0 + 0) with 0 in H by ring.
    replace ((-1) * B + 0) with (- B) in H by ring.
    specialize (H Hsw).
    apply is_RInt_opp in H.
    rewrite Ropp_involutive in H.
    eapply is_RInt_ext; [| exact H].
    intros x _.
    eapply eq_trans; [exact (scal_neg1_opp _) | f_equal; ring]. }
  assert (Hsum := is_RInt_plus _ _ _ _ _ _ H2 Hneg).
  change (is_RInt (fun y => g y + g (- y)) 0 B (l2 + l1)) in Hsum.
  rewrite (Rplus_comm l2 l1) in Hsum.
  exact Hsum.
Qed.

Lemma is_RInt_gen_odd_fold :
  forall (g : R -> R) (l : R),
    (forall x, continuous g x) ->
    is_RInt_gen g (Rbar_locally m_infty) (Rbar_locally p_infty) l ->
    is_RInt_gen (fun x => g x + g (- x))
                (at_point 0) (Rbar_locally p_infty) l.
Proof.
  intros g l Hg Hint U HU.
  destruct (Hint U HU) as [P Q HP HQ HPQ].
  destruct HP as [A HA]. destruct HQ as [B HB].
  set (M := Rmax (- A) B).
  exists (fun a => a = 0) (fun b => M < b).
  - reflexivity.
  - exists M. intros b Hb. exact Hb.
  - intros a b Ha Hb. subst a. simpl.
    assert (Ha' : - b < A).
    { assert (HM : - A <= M) by apply Rmax_l. lra. }
    assert (Hb' : B < b).
    { assert (HM : B <= M) by apply Rmax_r. lra. }
    destruct (HPQ (- b) b (HA _ Ha') (HB _ Hb')) as [y [Hy HUy]].
    exists y. split; [| exact HUy].
    assert (H1 : ex_RInt g (- b) 0)
      by (apply ex_RInt_cont_R; intros x _; exact (Hg x)).
    assert (H2 : ex_RInt g 0 b)
      by (apply ex_RInt_cont_R; intros x _; exact (Hg x)).
    assert (Hfold := is_RInt_odd_fold g b _ _
                       (RInt_correct_R _ _ _ H1) (RInt_correct_R _ _ _ H2)).
    replace (RInt g (- b) 0 + RInt g 0 b) with (RInt g (- b) b) in Hfold
      by (symmetry; exact (RInt_Chasles (V := R_CompleteNormedModule)
                             g (- b) 0 b H1 H2)).
    simpl in Hy.
    rewrite (is_RInt_unique _ _ _ _ Hy) in Hfold.
    exact Hfold.
Qed.

Theorem sigma1_inv_v_conservation :
  forall alpha c E,
    alpha > 0 ->
    c >= 0 ->
    E > 0 ->
    sigma1_broaden alpha (fun E' => c / sqrt E') E = c / sqrt E.
Proof.
  intros alpha c E Ha Hc HE.
  set (y := sqrt (alpha * E)).
  assert (Hy_pos : 0 < y) by (apply sqrt_lt_R0; nra).
  assert (Hsa_pos : 0 < sqrt alpha) by (apply sqrt_lt_R0; exact Ha).
  assert (Hse_pos : 0 < sqrt E) by (apply sqrt_lt_R0; exact HE).
  assert (Hy_eq : y = sqrt alpha * sqrt E).
  { unfold y. apply sqrt_mult; lra. }
  set (g := fun x => x * exp (- (x - y) * (x - y))).
  assert (Hg_full :
    is_RInt_gen g (Rbar_locally m_infty) (Rbar_locally p_infty)
                (y * sqrt PI)).
  { assert (H1 := is_RInt_gen_x_exp_neg_alpha_sq 1 y Rlt_0_1).
    assert (H2 := is_RInt_gen_exp_neg_alpha_sq 1 y Rlt_0_1).
    replace (PI / 1) with PI in H2 by field.
    apply (is_RInt_gen_scal (V := R_NormedModule)
             _ y (sqrt PI)) in H2.
    assert (Hsum := is_RInt_gen_plus (V := R_NormedModule) _ _ _ _ H1 H2).
    change (is_RInt_gen
              (fun x => (x - y) * exp (- 1 * (x - y) * (x - y)) +
                        y * exp (- 1 * (x - y) * (x - y)))
              (Rbar_locally m_infty) (Rbar_locally p_infty)
              (0 + y * sqrt PI)) in Hsum.
    rewrite Rplus_0_l in Hsum.
    eapply is_RInt_gen_ext; [| exact Hsum].
    apply filter_forall. intros ab x _.
    unfold g.
    replace (- 1 * (x - y) * (x - y)) with (- (x - y) * (x - y)) by ring.
    rewrite <- Rmult_plus_distr_r. f_equal. ring. }
  assert (Hg_fold :
    is_RInt_gen (fun x => g x + g (- x))
                (at_point 0) (Rbar_locally p_infty) (y * sqrt PI)).
  { apply is_RInt_gen_odd_fold; [| exact Hg_full].
    intro x. unfold g.
    apply continuous_Rmult; [apply continuous_id |].
    apply (continuous_comp (fun t : R => - (t - y) * (t - y)) exp x).
    - apply continuous_Rmult.
      + apply continuous_Ropp, continuous_Rminus;
          [apply continuous_id | apply continuous_const].
      + apply continuous_Rminus;
          [apply continuous_id | apply continuous_const].
    - apply continuous_exp. }
  assert (Hsc := is_RInt_gen_scal (V := R_NormedModule)
                   (fun x => g x + g (- x))
                   (c * sqrt alpha / (y * y * sqrt PI))
                   (y * sqrt PI) Hg_fold).
  assert (Hval :
    c * sqrt alpha / (y * y * sqrt PI) * (y * sqrt PI) = c / sqrt E).
  { rewrite Hy_eq.
    assert (Hsp : sqrt PI <> 0) by (pose proof sqrt_PI_pos; lra).
    field. repeat split; lra. }
  change (is_RInt_gen
            (fun x => c * sqrt alpha / (y * y * sqrt PI) * (g x + g (- x)))
            (at_point 0) (Rbar_locally p_infty)
            (c * sqrt alpha / (y * y * sqrt PI) * (y * sqrt PI))) in Hsc.
  rewrite Hval in Hsc.
  assert (Hfin :
    is_RInt_gen (fun x => doppler_kernel y x * (c / sqrt (x * x / alpha)))
                (at_point 0) (Rbar_locally p_infty) (c / sqrt E)).
  { eapply is_RInt_gen_ext; [| exact Hsc].
    exists (fun a => a = 0) (fun b => 0 < b).
    - reflexivity.
    - exists 0. intros b Hb. exact Hb.
    - intros a b Ha0 Hb x Hx. subst a. simpl in Hx.
      rewrite Rmin_left, Rmax_right in Hx by lra.
      assert (Hxpos : 0 < x) by lra.
      unfold doppler_kernel, g.
      change (c * sqrt alpha / (y * y * sqrt PI) *
              (x * exp (- (x - y) * (x - y)) +
               - x * exp (- (- x - y) * (- x - y))) =
              x * x / (y * y * sqrt PI) *
              (exp (- (x - y) * (x - y)) - exp (- (x + y) * (x + y))) *
              (c / sqrt (x * x / alpha))).
      assert (Hsq : sqrt (x * x / alpha) = x / sqrt alpha).
      { rewrite sqrt_div by (try (apply Rle_0_sqr); try lra).
        rewrite sqrt_square by lra. reflexivity. }
      rewrite Hsq.
      assert (Hsp : sqrt PI <> 0) by (pose proof sqrt_PI_pos; lra).
      replace (- (- x - y) * (- x - y)) with (- (x + y) * (x + y)) by ring.
      assert (Hsa_ne : sqrt alpha <> 0) by lra.
      assert (Hx_ne : x <> 0) by lra.
      assert (Hy_ne : y <> 0) by lra.
      field. split; [exact Hsa_ne | split; [exact Hx_ne | split; [exact Hsp
        | exact Hy_ne]]]. }
  unfold sigma1_broaden.
  exact (@is_RInt_gen_unique R_CompleteNormedModule _ _ _ _ _ _ Hfin).
Qed.

(* - gaussian convolution semigroup section                                 - *)

Lemma filterlim_x_exp_neg_sq_pinfty :
  filterlim (fun x => x * exp (- x * x)) (Rbar_locally p_infty) (locally 0).
Proof.
  intros U HU. destruct HU as [eps HU].
  assert (He : 0 < eps) by exact (cond_pos eps).
  exists (Rmax 1 (/ eps)).
  intros x Hx. apply HU.
  change (Rabs (x * exp (- x * x) - 0) < eps).
  assert (Hx1 : 1 <= x)
    by (eapply Rle_trans; [apply Rmax_l | left; exact Hx]).
  assert (Hxe : / eps <= x)
    by (eapply Rle_trans; [apply Rmax_r | left; exact Hx]).
  rewrite Rminus_0_r, Rabs_right
    by (left; apply Rmult_lt_0_compat; [lra | apply exp_pos]).
  assert (Hup := exp_neg_upper (x * x) ltac:(nra)).
  replace (- x * x) with (- (x * x)) by ring.
  eapply Rle_lt_trans.
  - apply Rmult_le_compat_l; [lra | exact Hup].
  - apply (Rmult_lt_reg_r (1 + x * x)); [nra |].
    replace (x * / (1 + x * x) * (1 + x * x)) with x by (field; nra).
    apply (Rmult_lt_reg_r (/ eps)); [apply Rinv_0_lt_compat, He |].
    replace (eps * (1 + x * x) * / eps) with (1 + x * x) by (field; lra).
    assert (Hx_ge : / eps < x) by (eapply Rle_lt_trans; [apply Rmax_r
      | exact Hx]).
    assert (H1 : x * / eps <= x * x) by nra.
    nra.
Qed.

Lemma filterlim_x_exp_neg_sq_minfty :
  filterlim (fun x => x * exp (- x * x)) (Rbar_locally m_infty) (locally 0).
Proof.
  intros U HU. destruct HU as [eps HU].
  assert (He : 0 < eps) by exact (cond_pos eps).
  assert (Hball : locally 0 (fun y => Rabs (y - 0) < eps)).
  { exists (mkposreal eps He). intros y Hy. exact Hy. }
  destruct (filterlim_x_exp_neg_sq_pinfty _ Hball) as [M HM].
  exists (- M). intros x Hx. apply HU.
  change (Rabs (x * exp (- x * x) - 0) < eps).
  assert (Heq_abs :
    Rabs (x * exp (- x * x) - 0) = Rabs ((- x) * exp (- (- x) * (- x)) - 0)).
  { rewrite !Rminus_0_r.
    replace (- (- x) * (- x)) with (- x * x) by ring.
    replace (- x * exp (- x * x)) with (- (x * exp (- x * x))) by ring.
    rewrite Rabs_Ropp. reflexivity. }
  rewrite Heq_abs. apply HM. lra.
Qed.

Lemma is_RInt_gen_x2_exp_neg_sq :
  is_RInt_gen (fun x => x * x * exp (- x * x))
              (Rbar_locally m_infty) (Rbar_locally p_infty)
              (sqrt PI / 2).
Proof.
  set (F := fun x => - / 2 * (x * exp (- x * x))).
  assert (HFlim_p : filterlim F (Rbar_locally p_infty) (locally 0)).
  { replace 0 with (- / 2 * 0) by ring.
    apply filterlim_comp with (f := fun x => x * exp (- x * x)) (G
      := locally 0).
    - exact filterlim_x_exp_neg_sq_pinfty.
    - change (continuous (fun y => - / 2 * y) 0).
      apply continuous_Rmult; [apply continuous_const | apply continuous_id]. }
  assert (HFlim_m : filterlim F (Rbar_locally m_infty) (locally 0)).
  { replace 0 with (- / 2 * 0) by ring.
    apply filterlim_comp with (f := fun x => x * exp (- x * x)) (G
      := locally 0).
    - exact filterlim_x_exp_neg_sq_minfty.
    - change (continuous (fun y => - / 2 * y) 0).
      apply continuous_Rmult; [apply continuous_const | apply continuous_id]. }
  set (df := fun x => x * x * exp (- x * x) - / 2 * exp (- x * x)).
  assert (HD : forall x, is_derive F x (df x)).
  { intro x. unfold F, df. auto_derive; auto. simpl. field. }
  assert (Hcont_df : forall x, continuous df x).
  { intro x. unfold df. apply continuous_Rminus.
    - apply continuous_Rmult;
        [apply continuous_Rmult; apply continuous_id
          | apply continuous_exp_neg_sq].
    - apply continuous_Rmult; [apply continuous_const
      | apply continuous_exp_neg_sq]. }
  assert (H0 := is_RInt_gen_Derive
                  (Fa := Rbar_locally m_infty) (Fb := Rbar_locally p_infty)
                  F 0 0).
  specialize (H0 (ltac:(apply filter_forall; intros ab x _;
                         exact (ex_intro _ _ (HD x))))).
  specialize (H0 (ltac:(apply filter_forall; intros ab x _;
                         exact (continuous_ext df (Derive F) x
                                  (fun t => eq_sym
                                     (is_derive_unique _ _ _ (HD t)))
                                  (Hcont_df x))))).
  specialize (H0 HFlim_m HFlim_p).
  replace (0 - 0) with 0 in H0 by ring.
  assert (Hdf : is_RInt_gen df (Rbar_locally m_infty) (Rbar_locally p_infty) 0).
  { eapply is_RInt_gen_ext; [| exact H0].
    apply filter_forall. intros ab x _. exact (is_derive_unique _ _ _ (HD x)). }
  assert (Hhalf := is_RInt_gen_scal (V := R_NormedModule)
                     (fun x => exp (- x * x)) (/ 2) (sqrt PI)
                     is_RInt_gen_exp_neg_sq_full).
  assert (Hsum := is_RInt_gen_plus (V := R_NormedModule) _ _ _ _ Hdf Hhalf).
  change (is_RInt_gen
            (fun x => df x + / 2 * exp (- x * x))
            (Rbar_locally m_infty) (Rbar_locally p_infty)
            (0 + / 2 * sqrt PI)) in Hsum.
  replace (0 + / 2 * sqrt PI) with (sqrt PI / 2) in Hsum
    by (unfold Rdiv; ring).
  eapply is_RInt_gen_ext; [| exact Hsum].
  apply filter_forall. intros ab x _. unfold df.
  change (x * x * exp (- x * x) - / 2 * exp (- x * x) + / 2 * exp (- x * x) =
          x * x * exp (- x * x)).
  ring.
Qed.

Lemma is_RInt_gen_x2_exp_neg_alpha_sq :
  forall alpha m,
    alpha > 0 ->
    is_RInt_gen (fun x => (x - m) * (x - m) *
                          exp (- alpha * (x - m) * (x - m)))
                (Rbar_locally m_infty) (Rbar_locally p_infty)
                (sqrt (PI / alpha) / (2 * alpha)).
Proof.
  intros alpha m Ha.
  assert (Hsa_pos : 0 < sqrt alpha) by (apply sqrt_lt_R0; exact Ha).
  assert (Hsc := is_RInt_gen_scale_full
                   (fun x => x * x * exp (- x * x)) (sqrt alpha)
                   (sqrt PI / 2) Hsa_pos is_RInt_gen_x2_exp_neg_sq).
  assert (Hsh := is_RInt_gen_lin_shift_full _ (- m) _ Hsc).
  apply (is_RInt_gen_scal (V := R_NormedModule)
           _ (/ alpha) (sqrt PI / 2 / sqrt alpha)) in Hsh.
  change (is_RInt_gen
            (fun x => / alpha *
                      (sqrt alpha * (x + - m) * (sqrt alpha * (x + - m)) *
                       exp (- (sqrt alpha * (x + - m)) *
                            (sqrt alpha * (x + - m)))))
            (Rbar_locally m_infty) (Rbar_locally p_infty)
            (/ alpha * (sqrt PI / 2 / sqrt alpha))) in Hsh.
  replace (/ alpha * (sqrt PI / 2 / sqrt alpha))
    with (sqrt (PI / alpha) / (2 * alpha)) in Hsh.
  - eapply is_RInt_gen_ext; [| exact Hsh].
    apply filter_forall. intros ab x _.
    replace (- (sqrt alpha * (x + - m)) * (sqrt alpha * (x + - m)))
      with (- (sqrt alpha * sqrt alpha) * (x - m) * (x - m)) by ring.
    replace (sqrt alpha * (x + - m) * (sqrt alpha * (x + - m)))
      with ((sqrt alpha * sqrt alpha) * ((x - m) * (x - m))) by ring.
    rewrite sqrt_sqrt by lra.
    replace (/ alpha * (alpha * ((x - m) * (x - m)) *
             exp (- alpha * (x - m) * (x - m))))
      with ((/ alpha * alpha) * ((x - m) * (x - m) *
            exp (- alpha * (x - m) * (x - m)))) by ring.
    rewrite Rinv_l by lra. rewrite Rmult_1_l. reflexivity.
  - rewrite sqrt_div by (try (left; exact PI_RGT_0); exact Ha).
    field. split; lra.
Qed.

Lemma is_RInt_gen_gaussian_second_moment :
  forall alpha w,
    alpha > 0 ->
    is_RInt_gen (fun u => gaussian_kernel alpha (w - u) * (1 + u * u))
                (Rbar_locally m_infty) (Rbar_locally p_infty)
                (1 + w * w + / (2 * alpha)).
Proof.
  intros alpha w Ha.
  assert (H0 := is_RInt_gen_exp_neg_alpha_sq alpha w Ha).
  assert (H1 := is_RInt_gen_x_exp_neg_alpha_sq alpha w Ha).
  assert (H2 := is_RInt_gen_x2_exp_neg_alpha_sq alpha w Ha).
  assert (H0' := is_RInt_gen_scal (V := R_NormedModule)
                   _ (1 + w * w) (sqrt (PI / alpha)) H0).
  assert (H1' := is_RInt_gen_scal (V := R_NormedModule)
                   _ (2 * w) 0 H1).
  assert (H01 := is_RInt_gen_plus (V := R_NormedModule) _ _ _ _ H0' H1').
  assert (H012 := is_RInt_gen_plus (V := R_NormedModule) _ _ _ _ H01 H2).
  assert (Hfin := is_RInt_gen_scal (V := R_NormedModule)
                    _ (sqrt (alpha / PI)) _ H012).
  assert (Hprod : sqrt (alpha / PI) * sqrt (PI / alpha) = 1).
  { rewrite <- sqrt_mult.
    - replace (alpha / PI * (PI / alpha)) with 1
        by (pose proof PI_RGT_0; field; lra).
      exact sqrt_1.
    - unfold Rdiv. apply Rmult_le_pos;
        [lra | left; apply Rinv_0_lt_compat, PI_RGT_0].
    - unfold Rdiv. apply Rmult_le_pos;
        [left; exact PI_RGT_0 | left; apply Rinv_0_lt_compat, Ha]. }
  assert (Hval :
    sqrt (alpha / PI) *
    ((1 + w * w) * sqrt (PI / alpha) + 2 * w * 0 +
     sqrt (PI / alpha) / (2 * alpha)) =
    1 + w * w + / (2 * alpha)).
  { replace (sqrt (alpha / PI) *
             ((1 + w * w) * sqrt (PI / alpha) + 2 * w * 0 +
              sqrt (PI / alpha) / (2 * alpha)))
      with ((sqrt (alpha / PI) * sqrt (PI / alpha)) *
            (1 + w * w + / (2 * alpha))) by (field; lra).
    rewrite Hprod. ring. }
  change (is_RInt_gen
            (fun u => sqrt (alpha / PI) *
                      ((1 + w * w) * exp (- alpha * (u - w) * (u - w)) +
                       2 * w * ((u - w) * exp (- alpha * (u - w) * (u - w))) +
                       (u - w) * (u - w) * exp (- alpha * (u - w) * (u - w))))
            (Rbar_locally m_infty) (Rbar_locally p_infty)
            (sqrt (alpha / PI) *
             ((1 + w * w) * sqrt (PI / alpha) + 2 * w * 0 +
              sqrt (PI / alpha) / (2 * alpha)))) in Hfin.
  rewrite Hval in Hfin.
  eapply is_RInt_gen_ext; [| exact Hfin].
  apply filter_forall. intros ab u _.
  unfold gaussian_kernel.
  replace (- alpha * (u - w) * (u - w)) with (- alpha * (w - u) * (w - u))
    by ring.
  set (E0 := exp (- alpha * (w - u) * (w - u))).
  set (S0 := sqrt (alpha / PI)).
  change (S0 * ((1 + w * w) * E0 + 2 * w * ((u - w) * E0) +
                (u - w) * (u - w) * E0) = S0 * E0 * (1 + u * u)).
  ring.
Qed.

Theorem gaussian_kernel_semigroup :
  forall a1 a2 t,
    a1 > 0 ->
    a2 > 0 ->
    is_RInt_gen
      (fun w => gaussian_kernel a2 (t - w) * gaussian_kernel a1 w)
      (Rbar_locally m_infty) (Rbar_locally p_infty)
      (gaussian_kernel (1 / (1 / a1 + 1 / a2)) t).
Proof.
  intros a1 a2 t Ha1 Ha2.
  set (aeff := 1 / (1 / a1 + 1 / a2)).
  set (w0 := a2 * t / (a1 + a2)).
  assert (Hsum_pos : 0 < a1 + a2) by lra.
  assert (Haeff_eq : aeff = a1 * a2 / (a1 + a2)).
  { unfold aeff. field. repeat split; lra. }
  assert (Haeff_pos : 0 < aeff).
  { rewrite Haeff_eq. unfold Rdiv. apply Rmult_lt_0_compat;
      [nra | apply Rinv_0_lt_compat, Hsum_pos]. }
  assert (Hbase := is_RInt_gen_exp_neg_alpha_sq (a1 + a2) w0 Hsum_pos).
  set (k := sqrt (a2 / PI) * sqrt (a1 / PI) * exp (- aeff * t * t)).
  assert (Hsc := is_RInt_gen_scal (V := R_NormedModule)
                   _ k (sqrt (PI / (a1 + a2))) Hbase).
  assert (Hpi_pos : 0 < PI) by exact PI_RGT_0.
  assert (Hval : k * sqrt (PI / (a1 + a2)) = gaussian_kernel aeff t).
  { unfold k, gaussian_kernel.
    replace (sqrt (a2 / PI) * sqrt (a1 / PI) * exp (- aeff * t * t) *
             sqrt (PI / (a1 + a2)))
      with (sqrt (a2 / PI) * sqrt (a1 / PI) * sqrt (PI / (a1 + a2)) *
            exp (- aeff * t * t)) by ring.
    f_equal.
    rewrite <- sqrt_mult
      by (unfold Rdiv; apply Rmult_le_pos;
          [lra | left; apply Rinv_0_lt_compat, Hpi_pos]).
    rewrite <- sqrt_mult.
    - f_equal. rewrite Haeff_eq. field. repeat split; lra.
    - apply Rmult_le_pos; unfold Rdiv; apply Rmult_le_pos;
        try lra; left; apply Rinv_0_lt_compat, Hpi_pos.
    - unfold Rdiv. apply Rmult_le_pos;
        [left; exact Hpi_pos | left; apply Rinv_0_lt_compat, Hsum_pos]. }
  change (is_RInt_gen
            (fun w => k * exp (- (a1 + a2) * (w - w0) * (w - w0)))
            (Rbar_locally m_infty) (Rbar_locally p_infty)
            (k * sqrt (PI / (a1 + a2)))) in Hsc.
  rewrite Hval in Hsc.
  eapply is_RInt_gen_ext; [| exact Hsc].
  apply filter_forall. intros ab w _.
  unfold k, gaussian_kernel.
  replace (sqrt (a2 / PI) * sqrt (a1 / PI) * exp (- aeff * t * t) *
           exp (- (a1 + a2) * (w - w0) * (w - w0)))
    with (sqrt (a2 / PI) * sqrt (a1 / PI) *
          (exp (- aeff * t * t) * exp (- (a1 + a2) * (w - w0) * (w - w0))))
    by ring.
  replace (sqrt (a2 / PI) * exp (- a2 * (t - w) * (t - w)) *
           (sqrt (a1 / PI) * exp (- a1 * w * w)))
    with (sqrt (a2 / PI) * sqrt (a1 / PI) *
          (exp (- a2 * (t - w) * (t - w)) * exp (- a1 * w * w)))
    by ring.
  f_equal. rewrite <- !exp_plus. f_equal.
  rewrite Haeff_eq. unfold w0. field. lra.
Qed.

Lemma gaussian_kernel_lip_bound :
  forall alpha a b c d w1 w2 u,
    alpha > 0 ->
    a <= w1 <= b ->
    a <= w2 <= b ->
    c <= u <= d ->
    Rabs (gaussian_kernel alpha (w1 - u) - gaussian_kernel alpha (w2 - u)) <=
    (2 * alpha * (Rmax (Rabs a) (Rabs b) + Rmax (Rabs c) (Rabs d)) *
     sqrt (alpha / PI)) * Rabs (w1 - w2).
Proof.
  intros alpha a b c d w1 w2 u Ha Hw1 Hw2 Hu.
  set (f := fun w => gaussian_kernel alpha (w - u)).
  set (df := fun w => - 2 * alpha * (w - u) * gaussian_kernel alpha (w - u)).
  assert (HD : forall w, is_derive f w (df w)).
  { intro w. unfold f, df, gaussian_kernel.
    auto_derive; auto. simpl.
    replace (w + - u) with (w - u) by ring.
    set (E0 := exp (- alpha * (w - u) * (w - u))).
    set (S0 := sqrt (alpha / PI)).
    change (S0 * ((- alpha * 1 * (w - u) + - alpha * (w - u) * 1) * E0) =
            - 2 * alpha * (w - u) * (S0 * E0)).
    ring. }
  assert (Hcont : forall w, continuity_pt f w).
  { intro w. apply derivable_continuous_pt.
    exists (df w). apply is_derive_Reals. exact (HD w). }
  destruct (MVT_gen f w2 w1 df (fun w _ => HD w) (fun w _ => Hcont w))
    as [xi [Hxi Heq]].
  change (Rabs (f w1 - f w2) <=
          (2 * alpha * (Rmax (Rabs a) (Rabs b) + Rmax (Rabs c) (Rabs d)) *
           sqrt (alpha / PI)) * Rabs (w1 - w2)).
  rewrite Heq, Rabs_mult.
  apply Rmult_le_compat_r; [apply Rabs_pos |].
  assert (Hxi_ab : a <= xi <= b).
  { split.
    - eapply Rle_trans; [| exact (proj1 Hxi)]. apply Rmin_glb; lra.
    - eapply Rle_trans; [exact (proj2 Hxi) |]. apply Rmax_lub; lra. }
  assert (Hxi_abs : Rabs xi <= Rmax (Rabs a) (Rabs b)).
  { apply Rabs_le.
    pose proof (Rle_abs a). pose proof (Rle_abs b).
    pose proof (Rle_abs (- a)). pose proof (Rle_abs (- b)).
    rewrite Rabs_Ropp in *.
    pose proof (Rmax_l (Rabs a) (Rabs b)).
    pose proof (Rmax_r (Rabs a) (Rabs b)). lra. }
  assert (Hu_abs : Rabs u <= Rmax (Rabs c) (Rabs d)).
  { apply Rabs_le.
    pose proof (Rle_abs c). pose proof (Rle_abs d).
    pose proof (Rle_abs (- c)). pose proof (Rle_abs (- d)).
    rewrite Rabs_Ropp in *.
    pose proof (Rmax_l (Rabs c) (Rabs d)).
    pose proof (Rmax_r (Rabs c) (Rabs d)). lra. }
  assert (Hdiff_abs :
    Rabs (xi - u) <= Rmax (Rabs a) (Rabs b) + Rmax (Rabs c) (Rabs d)).
  { eapply Rle_trans; [apply Rabs_triang |].
    rewrite Rabs_Ropp. lra. }
  assert (Hg_le : gaussian_kernel alpha (xi - u) <= sqrt (alpha / PI)).
  { unfold gaussian_kernel.
    assert (Hexp1 : exp (- alpha * (xi - u) * (xi - u)) <= 1).
    { rewrite <- exp_0. apply exp_le_compat.
      pose proof (Rle_0_sqr (xi - u)). unfold Rsqr in H. nra. }
    assert (Hs : 0 <= sqrt (alpha / PI)) by apply sqrt_pos.
    nra. }
  unfold df.
  rewrite !Rabs_mult.
  rewrite (Rabs_right (gaussian_kernel alpha (xi - u)))
    by (left; exact (gaussian_kernel_pos alpha (xi - u) Ha)).
  assert (H2 : Rabs (- 2) = 2) by (rewrite Rabs_left by lra; ring).
  assert (Ha_abs : Rabs alpha = alpha) by (rewrite Rabs_right by lra; ring).
  rewrite H2, Ha_abs.
  apply Rmult_le_compat;
    [apply Rmult_le_pos; [lra | apply Rabs_pos]
    | left; exact (gaussian_kernel_pos alpha (xi - u) Ha)
    | apply Rmult_le_compat_l; [lra | exact Hdiff_abs]
    | exact Hg_le].
Qed.

Lemma continuous_gaussian_kernel :
  forall alpha t, continuous (gaussian_kernel alpha) t.
Proof.
  intros alpha t. unfold gaussian_kernel.
  apply continuous_Rmult; [apply continuous_const |].
  apply (continuous_comp (fun x : R => - alpha * x * x) exp t).
  - apply continuous_Rmult.
    + apply continuous_Rmult; [apply continuous_const | apply continuous_id].
    + apply continuous_id.
  - apply continuous_exp.
Qed.

Lemma gaussian_kernel_le_peak :
  forall alpha t,
    alpha > 0 ->
    Rabs (gaussian_kernel alpha t) <= sqrt (alpha / PI).
Proof.
  intros alpha t Ha. unfold gaussian_kernel.
  rewrite Rabs_right by (left; apply Rmult_lt_0_compat;
    [apply sqrt_lt_R0; unfold Rdiv; apply Rmult_lt_0_compat;
     [exact Ha | apply Rinv_0_lt_compat, PI_RGT_0] | apply exp_pos]).
  assert (He : exp (- alpha * t * t) <= 1).
  { rewrite <- exp_0. apply exp_le_compat.
    pose proof (Rle_0_sqr t). unfold Rsqr in H. nra. }
  pose proof (sqrt_pos (alpha / PI)). nra.
Qed.

Lemma rmin_le_rmax : forall x y, Rmin x y <= Rmax x y.
Proof.
  intros x y. eapply Rle_trans; [apply Rmin_l | apply Rmax_l].
Qed.

Lemma rmax_rabs_nonneg : forall x y, 0 <= Rmax (Rabs x) (Rabs y).
Proof.
  intros x y. eapply Rle_trans; [apply Rabs_pos | apply Rmax_l].
Qed.

Lemma RInt_swap_R :
  forall (f : R -> R) a b,
    ex_RInt f a b ->
    RInt f b a = - RInt f a b.
Proof.
  intros f a b Hex.
  exact (is_RInt_unique _ _ _ _
           (is_RInt_swap f b a _ (RInt_correct_R f a b Hex))).
Qed.

Lemma fubini_gaussian_compact :
  forall a1 a2 v (f : R -> R) a b c d,
    a1 > 0 ->
    a2 > 0 ->
    a <= b ->
    c <= d ->
    (forall u, continuous f u) ->
    RInt (fun w => RInt (fun u => gaussian_kernel a2 (v - w) *
                                  gaussian_kernel a1 (w - u) * f u) c d) a b =
    RInt (fun u => RInt (fun w => gaussian_kernel a2 (v - w) *
                                  gaussian_kernel a1 (w - u) * f u) a b) c d.
Proof.
  intros a1 a2 v f a b c d Ha1 Ha2 Hab Hcd Hf.
  set (p := fun w u => gaussian_kernel a2 (v - w) *
                       gaussian_kernel a1 (w - u)).
  set (L := 2 * a2 * (Rmax (Rabs (v - b)) (Rabs (v - a)) +
                      Rmax (Rabs 0) (Rabs 0)) * sqrt (a2 / PI) *
            sqrt (a1 / PI) +
            sqrt (a2 / PI) *
            (2 * a1 * (Rmax (Rabs a) (Rabs b) + Rmax (Rabs c) (Rabs d)) *
             sqrt (a1 / PI))).
  assert (Hp_cont_w : forall u w, continuous (fun w' => p w' u) w).
  { intros u w. unfold p. apply continuous_Rmult.
    - apply (continuous_comp (fun w' => v - w') (gaussian_kernel a2) w);
        [apply continuous_Rminus; [apply continuous_const | apply continuous_id]
        | apply continuous_gaussian_kernel].
    - apply (continuous_comp (fun w' => w' - u) (gaussian_kernel a1) w);
        [apply continuous_Rminus; [apply continuous_id | apply continuous_const]
        | apply continuous_gaussian_kernel]. }
  assert (Hp_cont_u : forall w u, continuous (fun u' => p w u') u).
  { intros w u. unfold p. apply continuous_Rmult; [apply continuous_const |].
    apply (continuous_comp (fun u' => w - u') (gaussian_kernel a1) u);
      [apply continuous_Rminus; [apply continuous_const | apply continuous_id]
      | apply continuous_gaussian_kernel]. }
  assert (Hp_lip :
    forall w1 w2 u,
      a - 1 <= w1 <= b + 1 ->
      a - 1 <= w2 <= b + 1 ->
      c <= u <= d ->
      exists Lp, Lp >= 0 /\
        forall w1' w2' u',
          a - 1 <= w1' <= b + 1 ->
          a - 1 <= w2' <= b + 1 ->
          c <= u' <= d ->
          Rabs (p w1' u' - p w2' u') <= Lp * Rabs (w1' - w2')).
  { intros _ _ _ _ _ _.
    set (L2 := 2 * a2 * (Rmax (Rabs (v - (b + 1))) (Rabs (v - (a - 1))) +
                         Rmax (Rabs 0) (Rabs 0)) * sqrt (a2 / PI)).
    set (L1 := 2 * a1 * (Rmax (Rabs (a - 1)) (Rabs (b + 1)) +
                         Rmax (Rabs c) (Rabs d)) * sqrt (a1 / PI)).
    set (Lp := L2 * sqrt (a1 / PI) + sqrt (a2 / PI) * L1).
    exists Lp. split.
    - unfold Lp, L1, L2. apply Rle_ge.
      pose proof (rmax_rabs_nonneg (v - (b + 1)) (v - (a - 1))).
      pose proof (rmax_rabs_nonneg (a - 1) (b + 1)).
      pose proof (rmax_rabs_nonneg c d).
      pose proof (rmax_rabs_nonneg 0 0).
      pose proof (sqrt_pos (a1 / PI)).
      pose proof (sqrt_pos (a2 / PI)).
      apply Rplus_le_le_0_compat; repeat (apply Rmult_le_pos; try lra).
    - intros w1' w2' u' Hw1' Hw2' Hu'.
      unfold p.
      set (g1 := gaussian_kernel a2 (v - w1')).
      set (g2 := gaussian_kernel a2 (v - w2')).
      set (h1 := gaussian_kernel a1 (w1' - u')).
      set (h2 := gaussian_kernel a1 (w2' - u')).
      replace (g1 * h1 - g2 * h2) with ((g1 - g2) * h1 + g2 * (h1 - h2))
        by ring.
      eapply Rle_trans; [apply Rabs_triang |].
      rewrite !Rabs_mult.
      assert (Hg12 : Rabs (g1 - g2) <= L2 * Rabs (w1' - w2')).
      { assert (Hb1 := gaussian_kernel_lip_bound a2 (v - (b + 1)) (v - (a - 1))
                         0 0 (v - w1') (v - w2') 0 Ha2
                         ltac:(lra) ltac:(lra) ltac:(lra)).
        unfold g1, g2, L2.
        replace (v - w1' - 0) with (v - w1') in Hb1 by ring.
        replace (v - w2' - 0) with (v - w2') in Hb1 by ring.
        replace (Rabs (v - w1' - (v - w2'))) with (Rabs (w1' - w2')) in Hb1
          by (replace (v - w1' - (v - w2')) with (- (w1' - w2')) by ring;
              exact (eq_sym (Rabs_Ropp _))).
        exact Hb1. }
      assert (Hh12 : Rabs (h1 - h2) <= L1 * Rabs (w1' - w2')).
      { exact (gaussian_kernel_lip_bound a1 (a - 1) (b + 1) c d
                 w1' w2' u' Ha1 Hw1' Hw2' Hu'). }
      assert (Hh1_le : Rabs h1 <= sqrt (a1 / PI))
        by exact (gaussian_kernel_le_peak a1 (w1' - u') Ha1).
      assert (Hg2_le : Rabs g2 <= sqrt (a2 / PI))
        by exact (gaussian_kernel_le_peak a2 (v - w2') Ha2).
      assert (Habs_nn : 0 <= Rabs (w1' - w2')) by apply Rabs_pos.
      assert (HL1_nn : 0 <= L1).
      { unfold L1.
        pose proof (rmax_rabs_nonneg (a - 1) (b + 1)).
        pose proof (rmax_rabs_nonneg c d).
        pose proof (sqrt_pos (a1 / PI)).
        repeat (apply Rmult_le_pos; try lra). }
      assert (HL2_nn : 0 <= L2).
      { unfold L2.
        pose proof (rmax_rabs_nonneg (v - (b + 1)) (v - (a - 1))).
        pose proof (rmax_rabs_nonneg 0 0).
        pose proof (sqrt_pos (a2 / PI)).
        repeat (apply Rmult_le_pos; try lra). }
      unfold Lp.
      assert (Hterm1 : Rabs (g1 - g2) * Rabs h1 <=
                       L2 * Rabs (w1' - w2') * sqrt (a1 / PI)).
      { apply Rmult_le_compat;
          [apply Rabs_pos | apply Rabs_pos | exact Hg12 | exact Hh1_le]. }
      assert (Hterm2 : Rabs g2 * Rabs (h1 - h2) <=
                       sqrt (a2 / PI) * (L1 * Rabs (w1' - w2'))).
      { apply Rmult_le_compat;
          [apply Rabs_pos | apply Rabs_pos | exact Hg2_le | exact Hh12]. }
      lra. }
  destruct (Hp_lip a a c (ltac:(lra)) (ltac:(lra)) (ltac:(lra)))
    as [Lp [HLp_nn HLp]].
  (* Bound |f| on [c, d] *)
  assert (Hbf : exists Bf, Bf >= 0 /\ forall u, c <= u <= d -> Rabs (f u)
    <= Bf).
  { destruct (bounded_continuity f c d (fun u _ => Hf u)) as [M HM].
    exists (Rmax 0 M). split; [apply Rle_ge, Rmax_l |].
    intros u Hu. eapply Rle_trans; [left; exact (HM u Hu) | apply Rmax_r]. }
  destruct Hbf as [Bf [HBf_nn HBf]].
  set (F := fun y => RInt (fun u => RInt (fun w => p w u * f u) a y) c d).
  set (G := fun y => RInt (fun w => RInt (fun u => p w u * f u) c d) a y).
  set (phi := fun y => RInt (fun u => p y u * f u) c d).
  (* Both F and G have derivative phi on [a, b] *)
  assert (Hphi_cont : forall y, continuous phi y).
  { intro y.
    intros U HU. destruct HU as [eps HU].
    set (d0 := Rmax (Rabs (y - 1)) (Rabs (y + 1))).
    assert (Hloc_lip :
      exists Ly, Ly >= 0 /\
        forall w1 w2 u,
          y - 1 <= w1 <= y + 1 ->
          y - 1 <= w2 <= y + 1 ->
          c <= u <= d ->
          Rabs (p w1 u - p w2 u) <= Ly * Rabs (w1 - w2)).
    { set (L2y := 2 * a2 * (Rmax (Rabs (v - (y + 1))) (Rabs (v - (y - 1))) +
                            Rmax (Rabs 0) (Rabs 0)) * sqrt (a2 / PI)).
      set (L1y := 2 * a1 * (Rmax (Rabs (y - 1)) (Rabs (y + 1)) +
                            Rmax (Rabs c) (Rabs d)) * sqrt (a1 / PI)).
      exists (L2y * sqrt (a1 / PI) + sqrt (a2 / PI) * L1y).
      split.
      - unfold L1y, L2y. apply Rle_ge.
        pose proof (rmax_rabs_nonneg (v - (y + 1)) (v - (y - 1))).
        pose proof (rmax_rabs_nonneg (y - 1) (y + 1)).
        pose proof (rmax_rabs_nonneg c d).
        pose proof (rmax_rabs_nonneg 0 0).
        pose proof (sqrt_pos (a1 / PI)).
        pose proof (sqrt_pos (a2 / PI)).
        apply Rplus_le_le_0_compat; repeat (apply Rmult_le_pos; try lra).
      - intros w1 w2 u Hw1 Hw2 Hu. unfold p.
        replace (gaussian_kernel a2 (v - w1) * gaussian_kernel a1 (w1 - u) -
                 gaussian_kernel a2 (v - w2) * gaussian_kernel a1 (w2 - u))
          with ((gaussian_kernel a2 (v - w1) - gaussian_kernel a2 (v - w2)) *
                gaussian_kernel a1 (w1 - u) +
                gaussian_kernel a2 (v - w2) *
                (gaussian_kernel a1 (w1 - u) - gaussian_kernel a1 (w2 - u)))
          by ring.
        eapply Rle_trans; [apply Rabs_triang |].
        rewrite !Rabs_mult.
        assert (Hb1 := gaussian_kernel_lip_bound a2 (v - (y + 1)) (v - (y - 1))
                         0 0 (v - w1) (v - w2) 0 Ha2
                         ltac:(lra) ltac:(lra) ltac:(lra)).
        replace (v - w1 - 0) with (v - w1) in Hb1 by ring.
        replace (v - w2 - 0) with (v - w2) in Hb1 by ring.
        replace (Rabs (v - w1 - (v - w2))) with (Rabs (w1 - w2)) in Hb1
          by (replace (v - w1 - (v - w2)) with (- (w1 - w2)) by ring;
              exact (eq_sym (Rabs_Ropp _))).
        assert (Hb2 := gaussian_kernel_lip_bound a1 (y - 1) (y + 1) c d
                         w1 w2 u Ha1 Hw1 Hw2 Hu).
        assert (Hh1_le : Rabs (gaussian_kernel a1 (w1 - u)) <= sqrt (a1 / PI))
          by exact (gaussian_kernel_le_peak a1 (w1 - u) Ha1).
        assert (Hg2_le : Rabs (gaussian_kernel a2 (v - w2)) <= sqrt (a2 / PI))
          by exact (gaussian_kernel_le_peak a2 (v - w2) Ha2).
        assert (Habs_nn : 0 <= Rabs (w1 - w2)) by apply Rabs_pos.
        assert (HL1_nn : 0 <= L1y).
        { unfold L1y.
          pose proof (rmax_rabs_nonneg (y - 1) (y + 1)).
          pose proof (rmax_rabs_nonneg c d).
          pose proof (sqrt_pos (a1 / PI)).
          repeat (apply Rmult_le_pos; try lra). }
        assert (HL2_nn : 0 <= L2y).
        { unfold L2y.
          pose proof (rmax_rabs_nonneg (v - (y + 1)) (v - (y - 1))).
          pose proof (rmax_rabs_nonneg 0 0).
          pose proof (sqrt_pos (a2 / PI)).
          repeat (apply Rmult_le_pos; try lra). }
        assert (Hterm1 :
          Rabs (gaussian_kernel a2 (v - w1) - gaussian_kernel a2 (v - w2)) *
          Rabs (gaussian_kernel a1 (w1 - u)) <=
          L2y * Rabs (w1 - w2) * sqrt (a1 / PI)).
        { apply Rmult_le_compat;
            [apply Rabs_pos | apply Rabs_pos | exact Hb1 | exact Hh1_le]. }
        assert (Hterm2 :
          Rabs (gaussian_kernel a2 (v - w2)) *
          Rabs (gaussian_kernel a1 (w1 - u) - gaussian_kernel a1 (w2 - u)) <=
          sqrt (a2 / PI) * (L1y * Rabs (w1 - w2))).
        { apply Rmult_le_compat;
            [apply Rabs_pos | apply Rabs_pos | exact Hg2_le | exact Hb2]. }
        lra. }
    destruct Hloc_lip as [Ly [HLy_nn HLy]].
    set (K := Ly * Bf * (d - c) + 1).
    assert (HK_pos : 0 < K).
    { unfold K.
      assert (H0 : 0 <= Ly * Bf * (d - c))
        by (repeat (apply Rmult_le_pos; try lra)).
      lra. }
    set (del := Rmin 1 (eps / K)).
    assert (Hdel_pos : 0 < del).
    { apply Rmin_glb_lt; [exact Rlt_0_1 |].
      unfold Rdiv. apply Rmult_lt_0_compat;
        [exact (cond_pos eps) | apply Rinv_0_lt_compat, HK_pos]. }
    exists (mkposreal del Hdel_pos).
    intros y' Hy'. apply HU.
    change (Rabs (y' - y) < del) in Hy'.
    assert (Hy'_1 : y - 1 <= y' <= y + 1).
    { assert (H1 : del <= 1) by apply Rmin_l.
      apply Rabs_def2 in Hy'. lra. }
    change (Rabs (phi y' - phi y) < eps).
    unfold phi.
    assert (Hint_y' : ex_RInt (fun u => p y' u * f u) c d).
    { apply ex_RInt_cont_R. intros u _.
      apply continuous_Rmult; [apply Hp_cont_u | apply Hf]. }
    assert (Hint_y : ex_RInt (fun u => p y u * f u) c d).
    { apply ex_RInt_cont_R. intros u _.
      apply continuous_Rmult; [apply Hp_cont_u | apply Hf]. }
    assert (Hsub := is_RInt_minus (V := R_NormedModule)
                      (fun u => p y' u * f u) (fun u => p y u * f u) c d
                      _ _ (RInt_correct_R _ _ _ Hint_y')
                      (RInt_correct_R _ _ _ Hint_y)).
    assert (Hbd :
      Rabs (RInt (fun u => p y' u * f u) c d -
            RInt (fun u => p y u * f u) c d) <=
      scal (d - c) (Ly * Rabs (y' - y) * Bf)).
    { apply (norm_RInt_le (V := R_NormedModule)
               (fun u => p y' u * f u - p y u * f u)
               (fun _ => Ly * Rabs (y' - y) * Bf) c d).
      - exact Hcd.
      - intros u Hu.
        change (Rabs (p y' u * f u - p y u * f u) <= Ly * Rabs (y' - y) * Bf).
        replace (p y' u * f u - p y u * f u)
          with ((p y' u - p y u) * f u) by ring.
        rewrite Rabs_mult.
        apply Rmult_le_compat; try (apply Rabs_pos).
        + exact (HLy y' y u Hy'_1 ltac:(lra) Hu).
        + exact (HBf u Hu).
      - exact Hsub.
      - exact (is_RInt_const c d _). }
    change (Rabs (RInt (fun u => p y' u * f u) c d -
                  RInt (fun u => p y u * f u) c d) <=
            (d - c) * (Ly * Rabs (y' - y) * Bf)) in Hbd.
    eapply Rle_lt_trans; [exact Hbd |].
    assert (Hde : del <= eps / K) by apply Rmin_r.
    assert (HyK : Rabs (y' - y) * K < eps).
    { apply (Rmult_lt_reg_r (/ K)); [apply Rinv_0_lt_compat, HK_pos |].
      replace (Rabs (y' - y) * K * / K) with (Rabs (y' - y)) by (field; lra).
      replace (eps * / K) with (eps / K) by reflexivity.
      lra. }
    assert (Habs_nn : 0 <= Rabs (y' - y)) by apply Rabs_pos.
    unfold K in HyK. nra. }
  assert (HdG : forall y, is_derive G y (phi y)).
  { intro y. unfold G.
    apply is_derive_RInt with (f := phi) (a := a).
    - apply filter_forall. intro b0.
      apply RInt_correct_R. apply ex_RInt_cont_R.
      intros w _. exact (Hphi_cont w).
    - exact (Hphi_cont y). }
  assert (Hcont_p_w : forall u w, continuous (fun w' => p w' u) w)
    by exact Hp_cont_w.
  assert (Hp_int_cont : forall y1 y2 u,
    continuous (fun u' => RInt (fun w => p w u') y1 y2) u).
  { intros y1 y2 u U HU. destruct HU as [eps HU].
    set (lo := Rmin y1 y2). set (hi := Rmax y1 y2).
    assert (Hlo_hi : lo <= hi) by apply rmin_le_rmax.
    set (Lu := 2 * a1 * (Rmax (Rabs lo) (Rabs hi) +
                         Rmax (Rabs (u - 1)) (Rabs (u + 1))) *
               sqrt (a1 / PI)).
    assert (HLu_nn : 0 <= Lu).
    { unfold Lu.
      pose proof (rmax_rabs_nonneg lo hi).
      pose proof (rmax_rabs_nonneg (u - 1) (u + 1)).
      pose proof (sqrt_pos (a1 / PI)).
      repeat (apply Rmult_le_pos; try lra). }
    set (Ku := (hi - lo) * sqrt (a2 / PI) * Lu + 1).
    assert (HKu_pos : 0 < Ku).
    { unfold Ku. pose proof (sqrt_pos (a2 / PI)).
      assert (H0 : 0 <= (hi - lo) * sqrt (a2 / PI) * Lu)
        by (repeat (apply Rmult_le_pos; try lra)).
      lra. }
    set (del := Rmin 1 (eps / Ku)).
    assert (Hdel_pos : 0 < del).
    { apply Rmin_glb_lt; [exact Rlt_0_1 |].
      unfold Rdiv. apply Rmult_lt_0_compat;
        [exact (cond_pos eps) | apply Rinv_0_lt_compat, HKu_pos]. }
    exists (mkposreal del Hdel_pos).
    intros u' Hu'. apply HU.
    change (Rabs (u' - u) < del) in Hu'.
    assert (Hu'_1 : u - 1 <= u' <= u + 1)
      by (apply Rabs_def2 in Hu'; assert (del <= 1) by apply Rmin_l; lra).
    change (Rabs (RInt (fun w => p w u') y1 y2 -
                  RInt (fun w => p w u) y1 y2) < eps).
    assert (Hi1 : ex_RInt (fun w => p w u') y1 y2)
      by (apply ex_RInt_cont_R; intros w _; apply Hp_cont_w).
    assert (Hi2 : ex_RInt (fun w => p w u) y1 y2)
      by (apply ex_RInt_cont_R; intros w _; apply Hp_cont_w).
    assert (Hdiff_eq :
      Rabs (RInt (fun w => p w u') y1 y2 - RInt (fun w => p w u) y1 y2) =
      Rabs (RInt (fun w => p w u' - p w u) lo hi)).
    { unfold lo, hi.
      assert (Hsub := is_RInt_minus (V := R_NormedModule)
                        (fun w => p w u') (fun w => p w u) y1 y2 _ _
                        (RInt_correct_R _ _ _ Hi1) (RInt_correct_R _ _ _ Hi2)).
      replace (RInt (fun w => p w u') y1 y2 - RInt (fun w => p w u) y1 y2)
        with (RInt (fun w => p w u' - p w u) y1 y2)
        by exact (is_RInt_unique _ _ _ _ Hsub).
      destruct (Rle_dec y1 y2) as [Hle | Hgt].
      - rewrite Rmin_left, Rmax_right by exact Hle. reflexivity.
      - rewrite Rmin_right, Rmax_left by lra.
        rewrite RInt_swap_R.
        + rewrite Rabs_Ropp. reflexivity.
        + apply ex_RInt_cont_R. intros w _.
          apply continuous_Rminus; apply Hp_cont_w. }
    rewrite Hdiff_eq.
    assert (Hbd :
      Rabs (RInt (fun w => p w u' - p w u) lo hi) <=
      scal (hi - lo) (sqrt (a2 / PI) * (Lu * Rabs (u' - u)))).
    { apply (norm_RInt_le (V := R_NormedModule)
               (fun w => p w u' - p w u)
               (fun _ => sqrt (a2 / PI) * (Lu * Rabs (u' - u))) lo hi).
      - exact Hlo_hi.
      - intros w Hw. unfold p.
        change (Rabs (gaussian_kernel a2 (v - w) * gaussian_kernel a1 (w - u') -
                      gaussian_kernel a2 (v - w) * gaussian_kernel a1 (w - u))
                        <=
                sqrt (a2 / PI) * (Lu * Rabs (u' - u))).
        replace (gaussian_kernel a2 (v - w) * gaussian_kernel a1 (w - u') -
                 gaussian_kernel a2 (v - w) * gaussian_kernel a1 (w - u))
          with (gaussian_kernel a2 (v - w) *
                (gaussian_kernel a1 (w - u') - gaussian_kernel a1 (w - u)))
          by ring.
        rewrite Rabs_mult.
        apply Rmult_le_compat; try (apply Rabs_pos).
        + exact (gaussian_kernel_le_peak a2 (v - w) Ha2).
        + assert (Hb1 := gaussian_kernel_lip_bound a1 (u - 1) (u + 1) lo hi
                           u' u w Ha1 ltac:(lra) ltac:(lra) Hw).
          unfold gaussian_kernel in Hb1 |- *.
          replace (- a1 * (w - u') * (w - u'))
            with (- a1 * (u' - w) * (u' - w)) by ring.
          replace (- a1 * (w - u) * (w - u))
            with (- a1 * (u - w) * (u - w)) by ring.
          unfold Lu. eapply Rle_trans; [exact Hb1 | right; ring].
      - apply RInt_correct_R. apply ex_RInt_cont_R. intros w _.
        apply continuous_Rminus; apply Hp_cont_w.
      - exact (is_RInt_const lo hi _). }
    change (Rabs (RInt (fun w => p w u' - p w u) lo hi) <=
            (hi - lo) * (sqrt (a2 / PI) * (Lu * Rabs (u' - u)))) in Hbd.
    eapply Rle_lt_trans; [exact Hbd |].
    assert (Hde : del <= eps / Ku) by apply Rmin_r.
    assert (HuK : Rabs (u' - u) * Ku < eps).
    { apply (Rmult_lt_reg_r (/ Ku)); [apply Rinv_0_lt_compat, HKu_pos |].
      replace (Rabs (u' - u) * Ku * / Ku) with (Rabs (u' - u)) by (field; lra).
      replace (eps * / Ku) with (eps / Ku) by reflexivity. lra. }
    assert (Habs_nn : 0 <= Rabs (u' - u)) by apply Rabs_pos.
    unfold Ku in HuK. nra. }
  assert (Hfactor : forall y1 y2 u,
    RInt (fun w => p w u * f u) y1 y2 = RInt (fun w => p w u) y1 y2 * f u).
  { intros y1 y2 u.
    assert (Hi : ex_RInt (fun w => p w u) y1 y2)
      by (apply ex_RInt_cont_R; intros w _; apply Hp_cont_w).
    assert (Hs := is_RInt_scal (V := R_NormedModule)
                    (fun w => p w u) y1 y2 (f u) _ (RInt_correct_R _ _ _ Hi)).
    assert (Heq : RInt (fun w => f u * p w u) y1 y2 =
                  f u * RInt (fun w => p w u) y1 y2)
      by exact (is_RInt_unique _ _ _ _ Hs).
    rewrite Rmult_comm. rewrite <- Heq.
    apply RInt_ext. intros w _. apply Rmult_comm. }
  assert (HdF : forall y, a <= y <= b -> is_derive F y (phi y)).
  { intros y Hy.
    rewrite is_derive_Reals.
    intros eps Heps.
    set (K := Lp * Bf * (d - c) + 1).
    assert (HK_pos : 0 < K).
    { unfold K.
      assert (H0 : 0 <= Lp * Bf * (d - c))
        by (repeat (apply Rmult_le_pos; try lra)).
      lra. }
    set (del := Rmin 1 (eps / K)).
    assert (Hdel_pos : 0 < del).
    { apply Rmin_glb_lt; [exact Rlt_0_1 |].
      unfold Rdiv. apply Rmult_lt_0_compat;
        [exact Heps | apply Rinv_0_lt_compat, HK_pos]. }
    exists (mkposreal del Hdel_pos).
    intros h Hh_ne Hh_lt.
    change (Rabs h < del) in Hh_lt.
    assert (Hh_1 : Rabs h <= 1)
      by (eapply Rle_trans; [left; exact Hh_lt | apply Rmin_l]).
    assert (Hyh : a - 1 <= y + h <= b + 1)
      by (apply Rabs_def2 in Hh_lt; assert (del <= 1) by apply Rmin_l; lra).
    assert (Hi1 : ex_RInt (fun u => RInt (fun w => p w u * f u) a (y + h)) c d).
    { apply ex_RInt_cont_R. intros u _.
      apply (continuous_ext (fun u' => RInt (fun w => p w u') a (y + h) * f u')
               _ u (fun u' => eq_sym (Hfactor a (y + h) u'))).
      apply continuous_Rmult; [apply Hp_int_cont | apply Hf]. }
    assert (Hi2 : ex_RInt (fun u => RInt (fun w => p w u * f u) a y) c d).
    { apply ex_RInt_cont_R. intros u _.
      apply (continuous_ext (fun u' => RInt (fun w => p w u') a y * f u')
               _ u (fun u' => eq_sym (Hfactor a y u'))).
      apply continuous_Rmult; [apply Hp_int_cont | apply Hf]. }
    assert (Hip : ex_RInt (fun u => p y u * f u) c d).
    { apply ex_RInt_cont_R. intros u _.
      apply continuous_Rmult; [apply Hp_cont_u | apply Hf]. }
    assert (Hdif_eq :
      (F (y + h) - F y) / h - phi y =
      RInt (fun u => ((RInt (fun w => p w u) y (y + h)) / h - p y u) * f u)
           c d).
    { unfold F, phi.
      assert (Hs1 := is_RInt_minus (V := R_NormedModule) _ _ c d _ _
                       (RInt_correct_R _ _ _ Hi1) (RInt_correct_R _ _ _ Hi2)).
      assert (Hs2 := is_RInt_scal (V := R_NormedModule) _ c d (/ h) _ Hs1).
      assert (Hs3 := is_RInt_minus (V := R_NormedModule) _ _ c d _ _
                       Hs2 (RInt_correct_R _ _ _ Hip)).
      set (I1 := RInt (fun u => RInt (fun w => p w u * f u) a (y + h)) c d).
      set (I2 := RInt (fun u => RInt (fun w => p w u * f u) a y) c d).
      set (I3 := RInt (fun u => p y u * f u) c d).
      transitivity (minus (scal (/ h) (minus I1 I2)) I3).
      { change ((I1 - I2) / h - I3 = / h * (I1 - I2) - I3).
        unfold Rdiv. ring. }
      transitivity
        (RInt (fun u =>
                 minus (scal (/ h)
                          (minus (RInt (fun w => p w u * f u) a (y + h))
                                 (RInt (fun w => p w u * f u) a y)))
                       (p y u * f u)) c d).
      { symmetry. exact (is_RInt_unique _ _ _ _ Hs3). }
      apply RInt_ext. intros u _.
      rewrite !Hfactor.
      assert (Hch : RInt (fun w => p w u) a y +
                    RInt (fun w => p w u) y (y + h) =
                    RInt (fun w => p w u) a (y + h)).
      { apply (RInt_Chasles (V := R_CompleteNormedModule));
          apply ex_RInt_cont_R; intros w _; apply Hp_cont_w. }
      change (/ h * (RInt (fun w => p w u) a (y + h) * f u -
                     RInt (fun w => p w u) a y * f u) - p y u * f u =
              (RInt (fun w => p w u) y (y + h) / h - p y u) * f u).
      rewrite <- Hch. field. exact Hh_ne. }
    rewrite Hdif_eq.
    assert (Hbd :
      Rabs (RInt (fun u => ((RInt (fun w => p w u) y (y + h)) / h - p y u) *
                           f u) c d) <=
      scal (d - c) (Lp * Rabs h * Bf)).
    { apply (norm_RInt_le (V := R_NormedModule)
               (fun u => ((RInt (fun w => p w u) y (y + h)) / h - p y u) * f u)
               (fun _ => Lp * Rabs h * Bf) c d).
      - exact Hcd.
      - intros u Hu.
        change (Rabs (((RInt (fun w => p w u) y (y + h)) / h - p y u) * f u) <=
                Lp * Rabs h * Bf).
        rewrite Rabs_mult.
        apply Rmult_le_compat; try (apply Rabs_pos); [| exact (HBf u Hu)].
        assert (Hinner :
          RInt (fun w => p w u) y (y + h) / h - p y u =
          RInt (fun w => p w u - p y u) y (y + h) / h).
        { assert (Hiw : ex_RInt (fun w => p w u) y (y + h))
            by (apply ex_RInt_cont_R; intros w _; apply Hp_cont_w).
          assert (Hic : is_RInt (fun _ => p y u) y (y + h) (h * p y u)).
          { replace (h * p y u) with ((y + h - y) * p y u) by ring.
            exact (is_RInt_const y (y + h) (p y u)). }
          assert (Hm := is_RInt_minus (V := R_NormedModule)
                          (fun w => p w u) (fun _ => p y u) y (y + h) _ _
                          (RInt_correct_R _ _ _ Hiw) Hic).
          transitivity ((RInt (fun w => p w u) y (y + h) - h * p y u) / h);
            [field; exact Hh_ne |].
          f_equal. symmetry. exact (is_RInt_unique _ _ _ _ Hm). }
        rewrite Hinner.
        unfold Rdiv.
        rewrite Rabs_mult.
        apply (Rmult_le_reg_r (Rabs h)); [exact (Rabs_pos_lt h Hh_ne) |].
        replace (Rabs (RInt (fun w => p w u - p y u) y (y + h)) * Rabs (/ h) *
                 Rabs h)
          with (Rabs (RInt (fun w => p w u - p y u) y (y + h))).
        + set (lo := Rmin y (y + h)). set (hi := Rmax y (y + h)).
          assert (Habs_int :
            Rabs (RInt (fun w => p w u - p y u) y (y + h)) =
            Rabs (RInt (fun w => p w u - p y u) lo hi)).
          { unfold lo, hi. destruct (Rle_dec y (y + h)) as [Hle | Hgt].
            - rewrite Rmin_left, Rmax_right by exact Hle. reflexivity.
            - rewrite Rmin_right, Rmax_left by lra.
              rewrite RInt_swap_R.
              + rewrite Rabs_Ropp. reflexivity.
              + apply ex_RInt_cont_R. intros w _.
                apply continuous_Rminus; [apply Hp_cont_w
                  | apply continuous_const]. }
          rewrite Habs_int.
          assert (Hnb :
            Rabs (RInt (fun w => p w u - p y u) lo hi) <=
            scal (hi - lo) (Lp * Rabs h)).
          { apply (norm_RInt_le (V := R_NormedModule)
                     (fun w => p w u - p y u)
                     (fun _ => Lp * Rabs h) lo hi).
            - exact (rmin_le_rmax y (y + h)).
            - intros w Hw.
              change (Rabs (p w u - p y u) <= Lp * Rabs h).
              assert (Hwab : a - 1 <= w <= b + 1).
              { unfold lo, hi in Hw. split.
                - eapply Rle_trans; [| exact (proj1 Hw)].
                  apply Rmin_glb; lra.
                - eapply Rle_trans; [exact (proj2 Hw) |].
                  apply Rmax_lub; lra. }
              eapply Rle_trans; [exact (HLp w y u Hwab ltac:(lra) Hu) |].
              apply Rmult_le_compat_l; [lra |].
              unfold lo, hi in Hw.
              destruct (Rle_dec y (y + h)) as [Hle | Hgt].
              + rewrite Rmin_left, Rmax_right in Hw by exact Hle.
                rewrite (Rabs_right h) by lra.
                rewrite Rabs_right by lra. lra.
              + rewrite Rmin_right, Rmax_left in Hw by lra.
                rewrite (Rabs_left h) by lra.
                rewrite Rabs_left1 by lra. lra.
            - apply RInt_correct_R. apply ex_RInt_cont_R. intros w _.
              apply continuous_Rminus; [apply Hp_cont_w
                | apply continuous_const].
            - exact (is_RInt_const lo hi (Lp * Rabs h)). }
          change (Rabs (RInt (fun w => p w u - p y u) lo hi) <=
                  (hi - lo) * (Lp * Rabs h)) in Hnb.
          assert (Hhlen : hi - lo = Rabs h).
          { unfold lo, hi. destruct (Rle_dec y (y + h));
              rewrite ?Rmin_left, ?Rmax_right, ?Rmin_right, ?Rmax_left by lra;
              rewrite ?Rabs_right, ?Rabs_left by lra; ring. }
          rewrite Hhlen in Hnb. lra.
        + rewrite Rabs_inv.
          field. pose proof (Rabs_pos_lt h Hh_ne). lra.
      - apply RInt_correct_R. apply ex_RInt_cont_R. intros u _.
        apply continuous_Rmult; [| apply Hf].
        apply continuous_Rminus; [| apply Hp_cont_u].
        apply continuous_Rmult; [apply Hp_int_cont | apply continuous_const].
      - exact (is_RInt_const c d _). }
    change (Rabs (RInt (fun u => ((RInt (fun w => p w u) y (y + h)) / h - p y
      u) *
                                 f u) c d) <=
            (d - c) * (Lp * Rabs h * Bf)) in Hbd.
    eapply Rle_lt_trans; [exact Hbd |].
    assert (Hde : del <= eps / K) by apply Rmin_r.
    assert (HhK : Rabs h * K < eps).
    { apply (Rmult_lt_reg_r (/ K)); [apply Rinv_0_lt_compat, HK_pos |].
      replace (Rabs h * K * / K) with (Rabs h) by (field; lra).
      replace (eps * / K) with (eps / K) by reflexivity. lra. }
    assert (Habs_nn : 0 <= Rabs h) by apply Rabs_pos.
    unfold K in HhK. nra. }
  assert (HFA : F a = 0).
  { unfold F.
    transitivity (RInt (fun _ : R => 0) c d).
    - apply RInt_ext. intros u _. exact (RInt_point _ _).
    - rewrite RInt_const. change ((d - c) * 0 = 0). ring. }
  assert (HGA : G a = 0) by exact (RInt_point _ _).
  assert (Hconst : F b - G b = F a - G a).
  { destruct (Req_EM_T a b) as [-> | Hneq]; [reflexivity |].
    assert (Hd_diff : forall y, a < y < b ->
                        is_derive (fun t => F t - G t) y 0).
    { intros y Hy.
      replace 0 with (phi y - phi y) by ring.
      apply (is_derive_minus F G y (phi y) (phi y)).
      - exact (HdF y ltac:(lra)).
      - exact (HdG y). }
    assert (Hc_diff : forall y, a <= y <= b ->
                        continuity_pt (fun t => F t - G t) y).
    { intros y Hy. apply derivable_continuous_pt. exists 0.
      apply is_derive_Reals.
      replace 0 with (phi y - phi y) by ring.
      apply (is_derive_minus F G y (phi y) (phi y));
        [exact (HdF y Hy) | exact (HdG y)]. }
    destruct (MVT_gen (fun t => F t - G t) a b (fun _ => 0)
                (fun y Hy => Hd_diff y (ltac:(rewrite Rmin_left,
                  Rmax_right in Hy by lra; exact Hy)))
                (fun y Hy => Hc_diff y (ltac:(rewrite Rmin_left,
                  Rmax_right in Hy by lra; exact Hy))))
      as [xi [_ Heq]].
    lra. }
  change (G b = F b). lra.
Qed.

Lemma gaussian_conv_ex_and_cont :
  forall alpha (f : R -> R) M,
    alpha > 0 ->
    M >= 0 ->
    (forall u, continuous f u) ->
    (forall u, Rabs (f u) <= M * (1 + u * u)) ->
    (forall v, ex_RInt_gen (fun u => gaussian_kernel alpha (v - u) * f u)
                           (Rbar_locally m_infty) (Rbar_locally p_infty)) /\
    (forall v, Rabs (gaussian_conv alpha f v) <=
               M * (1 + v * v + / (2 * alpha))).
Proof.
  intros alpha f M Ha HM Hf Hbound.
  assert (Hdom : forall v,
    is_RInt_gen (fun u => M * (gaussian_kernel alpha (v - u) * (1 + u * u)))
                (Rbar_locally m_infty) (Rbar_locally p_infty)
                (M * (1 + v * v + / (2 * alpha)))).
  { intro v.
    exact (is_RInt_gen_scal (V := R_NormedModule) _ M _
             (is_RInt_gen_gaussian_second_moment alpha v Ha)). }
  assert (Hex : forall v,
    ex_RInt_gen (fun u => gaussian_kernel alpha (v - u) * f u)
                (Rbar_locally m_infty) (Rbar_locally p_infty)).
  { intro v.
    set (h := fun u => gaussian_kernel alpha (v - u) * f u).
    set (g := fun u => M * (gaussian_kernel alpha (v - u) * (1 + u * u))).
    assert (Hh_cont : forall u, continuous h u).
    { intro u. unfold h. apply continuous_Rmult; [| apply Hf].
      apply (continuous_comp (fun u' => v - u') (gaussian_kernel alpha) u);
        [apply continuous_Rminus; [apply continuous_const | apply continuous_id]
        | apply continuous_gaussian_kernel]. }
    assert (Hg_cont : forall u, continuous g u).
    { intro u. unfold g. apply continuous_Rmult; [apply continuous_const |].
      apply continuous_Rmult.
      - apply (continuous_comp (fun u' => v - u') (gaussian_kernel alpha) u);
          [apply continuous_Rminus; [apply continuous_const
            | apply continuous_id]
          | apply continuous_gaussian_kernel].
      - apply continuous_Rplus; [apply continuous_const |].
        apply continuous_Rmult; apply continuous_id. }
    assert (Hhg : forall u, Rabs (h u) <= g u).
    { intro u. unfold h, g. rewrite Rabs_mult.
      rewrite (Rabs_right (gaussian_kernel alpha (v - u)))
        by (left; exact (gaussian_kernel_pos alpha (v - u) Ha)).
      assert (Hgu := Hbound u).
      pose proof (gaussian_kernel_pos alpha (v - u) Ha). nra. }
    (* Cauchy criterion on (m_infty, p_infty) dominated by g *)
    assert (Hcauchy :
      forall eps, 0 < eps ->
        exists R0, R0 > 0 /\
          forall a b, a < - R0 -> b > R0 ->
            Rabs (RInt h a b - RInt h (- R0) R0) < eps).
    { intros eps Heps.
      specialize (Hdom v).
      assert (Hball : locally (M * (1 + v * v + / (2 * alpha)))
                        (fun y => Rabs (y - M * (1 + v * v + / (2 * alpha))) <
                                  eps / 2)).
      { exists (mkposreal (eps / 2) ltac:(lra)). intros y Hy. exact Hy. }
      destruct (Hdom _ Hball) as [P Q HP HQ HPQ].
      destruct HP as [A HA]. destruct HQ as [B HB].
      set (R0 := Rmax 1 (Rmax (- A) B) + 1).
      assert (HR0_pos : R0 > 0)
        by (unfold R0; pose proof (Rmax_l 1 (Rmax (- A) B)); lra).
      assert (HR0_A : - R0 < A).
      { unfold R0. pose proof (Rmax_r 1 (Rmax (- A) B)).
        pose proof (Rmax_l (- A) B). lra. }
      assert (HR0_B : B < R0).
      { unfold R0. pose proof (Rmax_r 1 (Rmax (- A) B)).
        pose proof (Rmax_r (- A) B). lra. }
      exists R0. split; [exact HR0_pos |].
      intros a b Ha' Hb'.
      assert (Hia : ex_RInt h a (- R0))
        by (apply ex_RInt_cont_R; intros u _; apply Hh_cont).
      assert (Hib : ex_RInt h R0 b)
        by (apply ex_RInt_cont_R; intros u _; apply Hh_cont).
      assert (Him : ex_RInt h (- R0) R0)
        by (apply ex_RInt_cont_R; intros u _; apply Hh_cont).
      assert (Hch1 : RInt h a (- R0) + RInt h (- R0) R0 = RInt h a R0)
        by exact (RInt_Chasles (V
          := R_CompleteNormedModule) h a (- R0) R0 Hia Him).
      assert (Hch2 : RInt h a R0 + RInt h R0 b = RInt h a b)
        by exact (RInt_Chasles (V := R_CompleteNormedModule) h a R0 b
                    (ex_RInt_cont_R _ _ _ (fun u _ => Hh_cont u)) Hib).
      replace (RInt h a b - RInt h (- R0) R0)
        with (RInt h a (- R0) + RInt h R0 b) by lra.
      eapply Rle_lt_trans; [apply Rabs_triang |].
      assert (Hga : Rabs (RInt h a (- R0)) <= RInt g a (- R0)).
      { apply (norm_RInt_le (V := R_NormedModule) h g a (- R0));
          [lra | intros u _; exact (Hhg u)
          | exact (RInt_correct_R _ _ _ Hia)
          | exact (RInt_correct_R _ _ _
                     (ex_RInt_cont_R _ _ _ (fun u _ => Hg_cont u)))]. }
      assert (Hgb : Rabs (RInt h R0 b) <= RInt g R0 b).
      { apply (norm_RInt_le (V := R_NormedModule) h g R0 b);
          [lra | intros u _; exact (Hhg u)
          | exact (RInt_correct_R _ _ _ Hib)
          | exact (RInt_correct_R _ _ _
                     (ex_RInt_cont_R _ _ _ (fun u _ => Hg_cont u)))]. }
      destruct (HPQ (- R0) R0 (HA _ HR0_A) (HB _ HR0_B)) as [y0 [Hy0 Hby0]].
      assert (Ha_A : a < A) by lra.
      assert (Hb_B : B < b) by lra.
      destruct (HPQ a b (HA _ Ha_A) (HB _ Hb_B)) as [y1 [Hy1 Hby1]].
      assert (Hy0_eq : y0 = RInt g (- R0) R0)
        by (symmetry; exact (is_RInt_unique _ _ _ _ Hy0)).
      assert (Hy1_eq : y1 = RInt g a b)
        by (symmetry; exact (is_RInt_unique _ _ _ _ Hy1)).
      assert (Hg_ch1 : RInt g a (- R0) + RInt g (- R0) R0 = RInt g a R0)
        by exact (RInt_Chasles (V := R_CompleteNormedModule) g a (- R0) R0
                    (ex_RInt_cont_R _ _ _ (fun u _ => Hg_cont u))
                    (ex_RInt_cont_R _ _ _ (fun u _ => Hg_cont u))).
      assert (Hg_ch2 : RInt g a R0 + RInt g R0 b = RInt g a b)
        by exact (RInt_Chasles (V := R_CompleteNormedModule) g a R0 b
                    (ex_RInt_cont_R _ _ _ (fun u _ => Hg_cont u))
                    (ex_RInt_cont_R _ _ _ (fun u _ => Hg_cont u))).
      apply Rabs_def2 in Hby0. apply Rabs_def2 in Hby1. lra. }
    assert (Hcf : cauchy (filtermap (fun ab => RInt h (fst ab) (snd ab))
                                    (filter_prod (Rbar_locally m_infty)
                                                 (Rbar_locally p_infty)))).
    { intros eps.
      destruct (Hcauchy (eps / 2) ltac:(pose proof (cond_pos eps); lra))
        as [R0 [HR0 Htail]].
      exists (RInt h (- R0) R0).
      exists (fun a => a < - R0) (fun b => R0 < b).
      - exists (- R0). intros a Ha'. exact Ha'.
      - exists R0. intros b Hb'. exact Hb'.
      - intros a b Ha' Hb'.
        change (Rabs (RInt h a b - RInt h (- R0) R0) < eps).
        pose proof (Htail a b Ha' Hb'). pose proof (cond_pos eps). lra. }
    set (FF := filtermap (fun ab => RInt h (fst ab) (snd ab))
                         (filter_prod (Rbar_locally m_infty)
                                      (Rbar_locally p_infty))).
    assert (Hpf : ProperFilter FF).
    { apply filtermap_proper_filter. apply filter_prod_proper. }
    exists (@lim R_CompleteNormedModule FF).
    intros U HU.
    destruct HU as [eps HU].
    assert (Hfl : FF (ball (@lim R_CompleteNormedModule FF) eps)).
    { exact (complete_cauchy (T := R_CompleteNormedModule) FF Hpf Hcf eps). }
    unfold FF, filtermap in Hfl.
    destruct Hfl as [P Q HP HQ HPQ].
    exists P Q; [exact HP | exact HQ |].
    intros a b Ha' Hb'.
    exists (RInt h a b). split; [| exact (HU _ (HPQ a b Ha' Hb'))].
    exact (RInt_correct_R _ _ _ (ex_RInt_cont_R _ _ _ (fun u _ => Hh_cont u))).
      }
  split; [exact Hex |].
  intro v.
  specialize (Hdom v).
  specialize (Hex v).
  assert (Hval := RInt_gen_correct _ Hex).
  set (I := gaussian_conv alpha f v).
  set (L := M * (1 + v * v + / (2 * alpha))).
  change (Rabs I <= L).
  destruct (Rle_dec (Rabs I) L) as [Hle | Hgt]; [exact Hle | exfalso].
  set (e := (Rabs I - L) / 2).
  assert (He : 0 < e) by (unfold e; lra).
  assert (Hb1 : locally I (fun y => Rabs (y - I) < e)).
  { exists (mkposreal e He). intros y Hy. exact Hy. }
  assert (Hb2 : locally L (fun y => Rabs (y - L) < e)).
  { exists (mkposreal e He). intros y Hy. exact Hy. }
  destruct (Hval _ Hb1) as [P1 Q1 HP1 HQ1 HPQ1].
  destruct (Hdom _ Hb2) as [P2 Q2 HP2 HQ2 HPQ2].
  destruct HP1 as [A1 HA1]. destruct HQ1 as [B1 HB1].
  destruct HP2 as [A2 HA2]. destruct HQ2 as [B2 HB2].
  set (a := Rmin 0 (Rmin A1 A2) - 1).
  set (b := Rmax 0 (Rmax B1 B2) + 1).
  assert (Ha1 : a < A1).
  { unfold a. pose proof (Rmin_r 0 (Rmin A1 A2)).
    pose proof (Rmin_l A1 A2). lra. }
  assert (Ha2 : a < A2).
  { unfold a. pose proof (Rmin_r 0 (Rmin A1 A2)).
    pose proof (Rmin_r A1 A2). lra. }
  assert (Hb1' : B1 < b).
  { unfold b. pose proof (Rmax_r 0 (Rmax B1 B2)).
    pose proof (Rmax_l B1 B2). lra. }
  assert (Hb2' : B2 < b).
  { unfold b. pose proof (Rmax_r 0 (Rmax B1 B2)).
    pose proof (Rmax_r B1 B2). lra. }
  assert (Hab : a <= b).
  { unfold a, b. pose proof (Rmin_l 0 (Rmin A1 A2)).
    pose proof (Rmax_l 0 (Rmax B1 B2)). lra. }
  destruct (HPQ1 a b (HA1 _ Ha1) (HB1 _ Hb1')) as [y1 [Hy1 Hby1]].
  destruct (HPQ2 a b (HA2 _ Ha2) (HB2 _ Hb2')) as [y2 [Hy2 Hby2]].
  assert (Hle12 : Rabs y1 <= y2).
  { apply (norm_RInt_le (V := R_NormedModule)
             (fun u => gaussian_kernel alpha (v - u) * f u)
             (fun u => M * (gaussian_kernel alpha (v - u) * (1 + u * u)))
             a b y1 y2).
    - exact Hab.
    - intros u _.
      change (Rabs (gaussian_kernel alpha (v - u) * f u) <=
              M * (gaussian_kernel alpha (v - u) * (1 + u * u))).
      rewrite Rabs_mult.
      rewrite (Rabs_right (gaussian_kernel alpha (v - u)))
        by (left; exact (gaussian_kernel_pos alpha (v - u) Ha)).
      pose proof (gaussian_kernel_pos alpha (v - u) Ha).
      pose proof (Hbound u). nra.
    - exact Hy1.
    - exact Hy2. }
  apply Rabs_def2 in Hby1. apply Rabs_def2 in Hby2.
  assert (Hdiff : Rabs I - Rabs y1 <= Rabs (y1 - I)).
  { replace (y1 - I) with (- (I - y1)) by ring. rewrite Rabs_Ropp.
    exact (Rabs_triang_inv I y1). }
  assert (Habs_y1 : Rabs (y1 - I) < e) by (apply Rabs_def1; lra).
  unfold e in *. lra.
Qed.

Lemma gaussian_conv_tail_unif :
  forall alpha (f : R -> R) M S eps,
    alpha > 0 ->
    M >= 0 ->
    S >= 0 ->
    eps > 0 ->
    (forall u, continuous f u) ->
    (forall u, Rabs (f u) <= M * (1 + u * u)) ->
    exists R0, R0 >= 2 * S /\
      forall R w, R >= R0 -> - S <= w <= S ->
        Rabs (gaussian_conv alpha f w -
              RInt (fun u => gaussian_kernel alpha (w - u) * f u) (- R) R) <
        eps.
Proof.
  intros alpha f M S eps Ha HM HS Heps Hf Hbound.
  set (a4 := alpha / 4).
  assert (Ha4 : a4 > 0) by (unfold a4; lra).
  set (g := fun u => 2 * M * (gaussian_kernel a4 u * (1 + u * u))).
  assert (Hg_int :
    is_RInt_gen g (Rbar_locally m_infty) (Rbar_locally p_infty)
                (2 * M * (1 + 0 * 0 + / (2 * a4)))).
  { assert (H2 := is_RInt_gen_gaussian_second_moment a4 0 Ha4).
    assert (Hsc := is_RInt_gen_scal (V := R_NormedModule) _ (2 * M) _ H2).
    eapply is_RInt_gen_ext; [| exact Hsc].
    apply filter_forall. intros ab u _.
    unfold g, gaussian_kernel.
    change (2 * M * (sqrt (a4 / PI) * exp (- a4 * (0 - u) * (0 - u)) *
                     (1 + u * u)) =
            2 * M * (sqrt (a4 / PI) * exp (- a4 * u * u) * (1 + u * u))).
    f_equal. f_equal. f_equal. f_equal. ring. }
  assert (Hg_cont : forall u, continuous g u).
  { intro u. unfold g. apply continuous_Rmult; [apply continuous_const |].
    apply continuous_Rmult; [apply continuous_gaussian_kernel |].
    apply continuous_Rplus; [apply continuous_const |].
    apply continuous_Rmult; apply continuous_id. }
  assert (Hball : locally (2 * M * (1 + 0 * 0 + / (2 * a4)))
                    (fun y => Rabs (y - 2 * M * (1 + 0 * 0 + / (2 * a4))) <
                              eps / 4)).
  { exists (mkposreal (eps / 4) ltac:(lra)). intros y Hy. exact Hy. }
  destruct (Hg_int _ Hball) as [P Q HP HQ HPQ].
  destruct HP as [A HA]. destruct HQ as [B HB].
  set (R0 := Rmax (2 * S) (Rmax (- A) B) + 1).
  exists R0. split.
  { unfold R0. pose proof (Rmax_l (2 * S) (Rmax (- A) B)). lra. }
  intros R w HR Hw.
  assert (HR_2S : 2 * S <= R).
  { unfold R0 in HR. pose proof (Rmax_l (2 * S) (Rmax (- A) B)). lra. }
  assert (HR_A : - R < A).
  { unfold R0 in HR. pose proof (Rmax_r (2 * S) (Rmax (- A) B)).
    pose proof (Rmax_l (- A) B). lra. }
  assert (HR_B : B < R).
  { unfold R0 in HR. pose proof (Rmax_r (2 * S) (Rmax (- A) B)).
    pose proof (Rmax_r (- A) B). lra. }
  set (h := fun u => gaussian_kernel alpha (w - u) * f u).
  assert (Hh_cont : forall u, continuous h u).
  { intro u. unfold h. apply continuous_Rmult; [| apply Hf].
    apply (continuous_comp (fun u' => w - u') (gaussian_kernel alpha) u);
      [apply continuous_Rminus; [apply continuous_const | apply continuous_id]
      | apply continuous_gaussian_kernel]. }
  assert (Hdom_u : forall u, Rabs u >= 2 * S -> Rabs (h u) <= g u).
  { intros u Hu. unfold h, g. rewrite Rabs_mult.
    rewrite (Rabs_right (gaussian_kernel alpha (w - u)))
      by (left; exact (gaussian_kernel_pos alpha (w - u) Ha)).
    assert (Hdist : Rabs (w - u) >= Rabs u / 2).
    { assert (Htri : Rabs u - Rabs w <= Rabs (u - w))
        by exact (Rabs_triang_inv u w).
      replace (u - w) with (- (w - u)) in Htri by ring.
      rewrite Rabs_Ropp in Htri.
      assert (Hwa : Rabs w <= S) by (apply Rabs_le; lra). lra. }
    assert (Hsq : (w - u) * (w - u) >= u * u / 4).
    { assert (H1 : Rabs (w - u) * Rabs (w - u) = (w - u) * (w - u))
        by (rewrite <- Rabs_mult; apply Rabs_right;
            pose proof (Rle_0_sqr (w - u)); unfold Rsqr in *; lra).
      assert (H2 : Rabs u * Rabs u = u * u)
        by (rewrite <- Rabs_mult; apply Rabs_right;
            pose proof (Rle_0_sqr u); unfold Rsqr in *; lra).
      nra. }
    assert (Hker : gaussian_kernel alpha (w - u) <= 2 * gaussian_kernel a4 u).
    { unfold gaussian_kernel.
      assert (Hexp : exp (- alpha * (w - u) * (w - u)) <= exp (- a4 * u * u))
        by (apply exp_le_compat; unfold a4; nra).
      assert (Hsq_rel : sqrt (alpha / PI) = 2 * sqrt (a4 / PI)).
      { unfold a4. replace (alpha / PI) with (4 * (alpha / 4 / PI))
          by (field; pose proof PI_RGT_0; lra).
        rewrite sqrt_mult.
        - replace (sqrt 4) with 2.
          + ring.
          + replace 4 with (2 * 2) by ring. rewrite sqrt_square; lra.
        - lra.
        - unfold Rdiv. apply Rmult_le_pos;
            [lra | left; apply Rinv_0_lt_compat, PI_RGT_0]. }
      rewrite Hsq_rel.
      unfold a4 in Hexp |- *.
      rewrite Rmult_assoc.
      apply Rmult_le_compat_l; [lra |].
      apply Rmult_le_compat_l; [apply sqrt_pos | exact Hexp]. }
    replace (2 * M * (gaussian_kernel a4 u * (1 + u * u)))
      with ((2 * gaussian_kernel a4 u) * (M * (1 + u * u))) by ring.
    apply Rmult_le_compat;
      [left; exact (gaussian_kernel_pos alpha (w - u) Ha)
      | apply Rabs_pos
      | exact Hker
      | exact (Hbound u)]. }
  destruct (gaussian_conv_ex_and_cont alpha f M Ha HM Hf Hbound) as [Hex _].
  assert (Hval := RInt_gen_correct _ (Hex w)).
  assert (Hb_h : locally (gaussian_conv alpha f w)
                   (fun y => Rabs (y - gaussian_conv alpha f w) < eps / 2)).
  { exists (mkposreal (eps / 2) ltac:(lra)). intros y Hy. exact Hy. }
  destruct (Hval _ Hb_h) as [P2 Q2 HP2 HQ2 HPQ2].
  destruct HP2 as [A2 HA2]. destruct HQ2 as [B2 HB2].
  set (T := Rmax R (Rmax (- A2) B2) + 1).
  assert (HT_R : R <= T).
  { unfold T. pose proof (Rmax_l R (Rmax (- A2) B2)). lra. }
  assert (HT_A2 : - T < A2).
  { unfold T. pose proof (Rmax_r R (Rmax (- A2) B2)).
    pose proof (Rmax_l (- A2) B2). lra. }
  assert (HT_B2 : B2 < T).
  { unfold T. pose proof (Rmax_r R (Rmax (- A2) B2)).
    pose proof (Rmax_r (- A2) B2). lra. }
  destruct (HPQ2 (- T) T (HA2 _ HT_A2) (HB2 _ HT_B2)) as [yT [HyT HbyT]].
  assert (HyT_eq : yT = RInt h (- T) T)
    by (symmetry; exact (is_RInt_unique _ _ _ _ HyT)).
  assert (Hch1 : RInt h (- T) (- R) + RInt h (- R) R = RInt h (- T) R)
    by exact (RInt_Chasles (V := R_CompleteNormedModule) h (- T) (- R) R
                (ex_RInt_cont_R _ _ _ (fun u _ => Hh_cont u))
                (ex_RInt_cont_R _ _ _ (fun u _ => Hh_cont u))).
  assert (Hch2 : RInt h (- T) R + RInt h R T = RInt h (- T) T)
    by exact (RInt_Chasles (V := R_CompleteNormedModule) h (- T) R T
                (ex_RInt_cont_R _ _ _ (fun u _ => Hh_cont u))
                (ex_RInt_cont_R _ _ _ (fun u _ => Hh_cont u))).
  assert (Hgl : Rabs (RInt h (- T) (- R)) <= RInt g (- T) (- R)).
  { apply (norm_RInt_le (V := R_NormedModule) h g (- T) (- R));
      [lra | intros u Hu; apply Hdom_u; rewrite Rabs_left1 by lra; lra
      | exact (RInt_correct_R _ _ _
                 (ex_RInt_cont_R _ _ _ (fun u _ => Hh_cont u)))
      | exact (RInt_correct_R _ _ _
                 (ex_RInt_cont_R _ _ _ (fun u _ => Hg_cont u)))]. }
  assert (Hgr : Rabs (RInt h R T) <= RInt g R T).
  { apply (norm_RInt_le (V := R_NormedModule) h g R T);
      [lra | intros u Hu; apply Hdom_u; rewrite Rabs_right by lra; lra
      | exact (RInt_correct_R _ _ _
                 (ex_RInt_cont_R _ _ _ (fun u _ => Hh_cont u)))
      | exact (RInt_correct_R _ _ _
                 (ex_RInt_cont_R _ _ _ (fun u _ => Hg_cont u)))]. }
  destruct (HPQ (- R) R (HA _ HR_A) (HB _ HR_B)) as [gR [HgR HbgR]].
  assert (HT_A : - T < A) by lra.
  assert (HT_B : B < T) by lra.
  destruct (HPQ (- T) T (HA _ HT_A) (HB _ HT_B)) as [gT [HgT HbgT]].
  assert (HgR_eq : gR = RInt g (- R) R)
    by (symmetry; exact (is_RInt_unique _ _ _ _ HgR)).
  assert (HgT_eq : gT = RInt g (- T) T)
    by (symmetry; exact (is_RInt_unique _ _ _ _ HgT)).
  assert (Hg_ch1 : RInt g (- T) (- R) + RInt g (- R) R = RInt g (- T) R)
    by exact (RInt_Chasles (V := R_CompleteNormedModule) g (- T) (- R) R
                (ex_RInt_cont_R _ _ _ (fun u _ => Hg_cont u))
                (ex_RInt_cont_R _ _ _ (fun u _ => Hg_cont u))).
  assert (Hg_ch2 : RInt g (- T) R + RInt g R T = RInt g (- T) T)
    by exact (RInt_Chasles (V := R_CompleteNormedModule) g (- T) R T
                (ex_RInt_cont_R _ _ _ (fun u _ => Hg_cont u))
                (ex_RInt_cont_R _ _ _ (fun u _ => Hg_cont u))).
  apply Rabs_def2 in HbyT. apply Rabs_def2 in HbgR. apply Rabs_def2 in HbgT.
  assert (Htail_diff :
    Rabs (RInt h (- T) T - RInt h (- R) R) <=
    RInt g (- T) (- R) + RInt g R T).
  { replace (RInt h (- T) T - RInt h (- R) R)
      with (RInt h (- T) (- R) + RInt h R T) by lra.
    eapply Rle_trans; [apply Rabs_triang | lra]. }
  assert (Htot : Rabs (gaussian_conv alpha f w - RInt h (- R) R) <=
                 Rabs (gaussian_conv alpha f w - RInt h (- T) T) +
                 Rabs (RInt h (- T) T - RInt h (- R) R)).
  { replace (gaussian_conv alpha f w - RInt h (- R) R)
      with ((gaussian_conv alpha f w - RInt h (- T) T) +
            (RInt h (- T) T - RInt h (- R) R)) by ring.
    apply Rabs_triang. }
  assert (H1 : Rabs (gaussian_conv alpha f w - RInt h (- T) T) < eps / 2).
  { apply Rabs_def1; lra. }
  lra.
Qed.

Lemma gaussian_conv_cont :
  forall alpha (f : R -> R) M,
    alpha > 0 ->
    M >= 0 ->
    (forall u, continuous f u) ->
    (forall u, Rabs (f u) <= M * (1 + u * u)) ->
    forall v, continuous (gaussian_conv alpha f) v.
Proof.
  intros alpha f M Ha HM Hf Hbound v U HU.
  destruct HU as [eps HU].
  assert (Heps : 0 < eps) by exact (cond_pos eps).
  set (S := Rabs v + 1).
  assert (HS : S >= 0) by (unfold S; pose proof (Rabs_pos v); lra).
  destruct (gaussian_conv_tail_unif alpha f M S (eps / 3) Ha HM HS
              ltac:(lra) Hf Hbound) as [R0 [HR0 Htail]].
  set (fR := fun w => RInt (fun u => gaussian_kernel alpha (w - u) * f u)
                           (- R0) R0).
  assert (HfR_cont : continuous fR v).
  { intros V HV. destruct HV as [e HV].
    set (Lv := 2 * alpha * (Rmax (Rabs (v - 1)) (Rabs (v + 1)) +
                            Rmax (Rabs (- R0)) (Rabs R0)) *
               sqrt (alpha / PI)).
    assert (HLv_nn : 0 <= Lv).
    { unfold Lv.
      pose proof (rmax_rabs_nonneg (v - 1) (v + 1)).
      pose proof (rmax_rabs_nonneg (- R0) R0).
      pose proof (sqrt_pos (alpha / PI)).
      repeat (apply Rmult_le_pos; try lra). }
    set (Bf := M * (1 + R0 * R0)).
    assert (HBf_nn : 0 <= Bf) by (unfold Bf; nra).
    set (K := 2 * R0 * Lv * Bf + 1).
    assert (HK_pos : 0 < K).
    { unfold K. assert (0 <= 2 * R0 * Lv * Bf)
        by (repeat (apply Rmult_le_pos; try lra)). lra. }
    set (del := Rmin 1 (e / K)).
    assert (Hdel_pos : 0 < del).
    { apply Rmin_glb_lt; [exact Rlt_0_1 |].
      unfold Rdiv. apply Rmult_lt_0_compat;
        [exact (cond_pos e) | apply Rinv_0_lt_compat, HK_pos]. }
    exists (mkposreal del Hdel_pos).
    intros w Hw. apply HV.
    change (Rabs (w - v) < del) in Hw.
    assert (Hw1 : v - 1 <= w <= v + 1)
      by (apply Rabs_def2 in Hw; assert (del <= 1) by apply Rmin_l; lra).
    change (Rabs (fR w - fR v) < e).
    unfold fR.
    assert (Hiw : ex_RInt (fun u => gaussian_kernel alpha (w - u) * f u)
                          (- R0) R0).
    { apply ex_RInt_cont_R. intros u _. apply continuous_Rmult; [| apply Hf].
      apply (continuous_comp (fun u' => w - u') (gaussian_kernel alpha) u);
        [apply continuous_Rminus; [apply continuous_const | apply continuous_id]
        | apply continuous_gaussian_kernel]. }
    assert (Hiv : ex_RInt (fun u => gaussian_kernel alpha (v - u) * f u)
                          (- R0) R0).
    { apply ex_RInt_cont_R. intros u _. apply continuous_Rmult; [| apply Hf].
      apply (continuous_comp (fun u' => v - u') (gaussian_kernel alpha) u);
        [apply continuous_Rminus; [apply continuous_const | apply continuous_id]
        | apply continuous_gaussian_kernel]. }
    assert (Hm := is_RInt_minus (V := R_NormedModule) _ _ (- R0) R0 _ _
                    (RInt_correct_R _ _ _ Hiw) (RInt_correct_R _ _ _ Hiv)).
    assert (Hbd : Rabs (RInt (fun u => gaussian_kernel alpha (w - u) * f u)
                             (- R0) R0 -
                        RInt (fun u => gaussian_kernel alpha (v - u) * f u)
                             (- R0) R0) <=
                  scal (R0 - (- R0)) (Lv * Rabs (w - v) * Bf)).
    { apply (norm_RInt_le (V := R_NormedModule)
               (fun u => gaussian_kernel alpha (w - u) * f u -
                         gaussian_kernel alpha (v - u) * f u)
               (fun _ => Lv * Rabs (w - v) * Bf) (- R0) R0).
      - lra.
      - intros u Hu.
        change (Rabs (gaussian_kernel alpha (w - u) * f u -
                      gaussian_kernel alpha (v - u) * f u) <=
                Lv * Rabs (w - v) * Bf).
        replace (gaussian_kernel alpha (w - u) * f u -
                 gaussian_kernel alpha (v - u) * f u)
          with ((gaussian_kernel alpha (w - u) -
                 gaussian_kernel alpha (v - u)) * f u) by ring.
        rewrite Rabs_mult.
        apply Rmult_le_compat; try (apply Rabs_pos).
        + exact (gaussian_kernel_lip_bound alpha (v - 1) (v + 1) (- R0) R0
                   w v u Ha Hw1 ltac:(lra) Hu).
        + eapply Rle_trans; [exact (Hbound u) |].
          unfold Bf. apply Rmult_le_compat_l; [lra | nra].
      - exact Hm.
      - exact (is_RInt_const (- R0) R0 _). }
    change (Rabs (RInt (fun u => gaussian_kernel alpha (w - u) * f u)
                       (- R0) R0 -
                  RInt (fun u => gaussian_kernel alpha (v - u) * f u)
                       (- R0) R0) <=
            (R0 - (- R0)) * (Lv * Rabs (w - v) * Bf)) in Hbd.
    eapply Rle_lt_trans; [exact Hbd |].
    assert (Hde : del <= e / K) by apply Rmin_r.
    assert (HwK : Rabs (w - v) * K < e).
    { apply (Rmult_lt_reg_r (/ K)); [apply Rinv_0_lt_compat, HK_pos |].
      replace (Rabs (w - v) * K * / K) with (Rabs (w - v)) by (field; lra).
      replace (e * / K) with (e / K) by reflexivity. lra. }
    assert (0 <= Rabs (w - v)) by apply Rabs_pos.
    unfold K in HwK. nra. }
  assert (Hball_e3 : locally (fR v) (fun y => Rabs (y - fR v) < eps / 3)).
  { exists (mkposreal (eps / 3) ltac:(lra)). intros y Hy. exact Hy. }
  destruct (HfR_cont _ Hball_e3) as [d1 Hd1].
  set (del := Rmin 1 (pos d1)).
  assert (Hdel_pos : 0 < del)
    by (apply Rmin_glb_lt; [exact Rlt_0_1 | exact (cond_pos d1)]).
  exists (mkposreal del Hdel_pos).
  intros w Hw. apply HU.
  change (Rabs (gaussian_conv alpha f w - gaussian_conv alpha f v) < eps).
  change (Rabs (w - v) < del) in Hw.
  assert (Hw_S : - S <= w <= S).
  { unfold S. apply Rabs_def2 in Hw.
    assert (del <= 1) by apply Rmin_l.
    pose proof (Rle_abs v). pose proof (Rle_abs (- v)).
    rewrite Rabs_Ropp in *. lra. }
  assert (Hv_S : - S <= v <= S).
  { unfold S. pose proof (Rle_abs v). pose proof (Rle_abs (- v)).
    rewrite Rabs_Ropp in *. lra. }
  assert (H1 : Rabs (gaussian_conv alpha f w - fR w) < eps / 3)
    by exact (Htail R0 w ltac:(lra) Hw_S).
  assert (H2 : Rabs (gaussian_conv alpha f v - fR v) < eps / 3)
    by exact (Htail R0 v ltac:(lra) Hv_S).
  assert (H3 : Rabs (fR w - fR v) < eps / 3).
  { apply Hd1. change (Rabs (w - v) < d1).
    eapply Rlt_le_trans; [exact Hw | apply Rmin_r]. }
  replace (gaussian_conv alpha f w - gaussian_conv alpha f v)
    with ((gaussian_conv alpha f w - fR w) + (fR w - fR v) -
          (gaussian_conv alpha f v - fR v)) by ring.
  eapply Rle_lt_trans; [apply Rabs_triang |].
  rewrite Rabs_Ropp.
  eapply Rle_lt_trans;
    [apply Rplus_le_compat_r; apply Rabs_triang | lra].
Qed.

Lemma gaussian_conv_semigroup :
  forall a1 a2 (f : R -> R) M v,
    a1 > 0 ->
    a2 > 0 ->
    M >= 0 ->
    (forall u, continuous f u) ->
    (forall u, Rabs (f u) <= M * (1 + u * u)) ->
    gaussian_conv a2 (gaussian_conv a1 f) v =
    gaussian_conv (1 / (1 / a1 + 1 / a2)) f v.
Proof.
  intros a1 a2 f M v Ha1 Ha2 HM Hf Hbound.
  set (aeff := 1 / (1 / a1 + 1 / a2)).
  assert (Haeff : aeff > 0).
  { unfold aeff. apply Rdiv_lt_0_compat; [lra |].
    apply Rplus_lt_0_compat; apply Rdiv_lt_0_compat; lra. }
  destruct (gaussian_conv_ex_and_cont a1 f M Ha1 HM Hf Hbound) as [Hex1 Hb1].
  assert (Hcont1 : forall w, continuous (gaussian_conv a1 f) w)
    by exact (gaussian_conv_cont a1 f M Ha1 HM Hf Hbound).
  set (M1 := M * (1 + / (2 * a1))).
  assert (HM1 : M1 >= 0).
  { unfold M1. apply Rle_ge, Rmult_le_pos; [lra |].
    assert (0 <= / (2 * a1)) by (left; apply Rinv_0_lt_compat; lra). lra. }
  assert (Hb1' : forall w, Rabs (gaussian_conv a1 f w) <= M1 * (1 + w * w)).
  { intro w. eapply Rle_trans; [exact (Hb1 w) |].
    unfold M1. assert (0 <= / (2 * a1))
      by (left; apply Rinv_0_lt_compat; lra).
    assert (0 <= w * w)
      by (pose proof (Rle_0_sqr w); unfold Rsqr in *; lra).
    replace (M * (1 + / (2 * a1)) * (1 + w * w))
      with (M * (1 + w * w + / (2 * a1)) + M * / (2 * a1) * (w * w)) by ring.
    assert (0 <= M * / (2 * a1) * (w * w))
      by (repeat (apply Rmult_le_pos; try lra)).
    lra. }
  destruct (gaussian_conv_ex_and_cont a2 (gaussian_conv a1 f) M1 Ha2 HM1
              Hcont1 Hb1') as [Hex2 _].
  destruct (gaussian_conv_ex_and_cont aeff f M Haeff HM Hf Hbound) as [HexE _].
  (* Helper: integral over [-S, S] of G_a2(v-w) * G_a1(w-u) <= G_aeff(v-u) *)
  assert (Hker_le : forall S u,
    S >= 0 ->
    RInt (fun w => gaussian_kernel a2 (v - w) *
                   gaussian_kernel a1 (w - u)) (- S) S <=
    gaussian_kernel aeff (v - u)).
  { intros S u HS.
    assert (Hsem := gaussian_kernel_semigroup a1 a2 (v - u) Ha1 Ha2).
    assert (Hsh := is_RInt_gen_lin_shift_full _ (- u) _ Hsem).
    assert (Hsem_u :
      is_RInt_gen (fun w => gaussian_kernel a2 (v - w) *
                            gaussian_kernel a1 (w - u))
                  (Rbar_locally m_infty) (Rbar_locally p_infty)
                  (gaussian_kernel aeff (v - u))).
    { eapply is_RInt_gen_ext; [| exact Hsh].
      apply filter_forall. intros ab w _.
      unfold gaussian_kernel.
      replace (v - u - (w + - u)) with (v - w) by ring.
      replace (w + - u) with (w - u) by ring.
      reflexivity. }
    destruct (Rle_dec
      (RInt (fun w => gaussian_kernel a2 (v - w) *
                      gaussian_kernel a1 (w - u)) (- S) S)
      (gaussian_kernel aeff (v - u))) as [Hle | Hgt]; [exact Hle | exfalso].
    set (e := (RInt (fun w => gaussian_kernel a2 (v - w) *
                              gaussian_kernel a1 (w - u)) (- S) S -
               gaussian_kernel aeff (v - u)) / 2).
    assert (He : 0 < e) by (unfold e; lra).
    assert (Hbl : locally (gaussian_kernel aeff (v - u))
                    (fun y => Rabs (y - gaussian_kernel aeff (v - u)) < e)).
    { exists (mkposreal e He). intros y Hy. exact Hy. }
    destruct (Hsem_u _ Hbl) as [P Q HP HQ HPQ].
    destruct HP as [A HA]. destruct HQ as [B HB].
    set (T := Rmax S (Rmax (- A) B) + 1).
    assert (HT_S : S <= T)
      by (unfold T; pose proof (Rmax_l S (Rmax (- A) B)); lra).
    assert (HT_A : - T < A).
    { unfold T. pose proof (Rmax_r S (Rmax (- A) B)).
      pose proof (Rmax_l (- A) B). lra. }
    assert (HT_B : B < T).
    { unfold T. pose proof (Rmax_r S (Rmax (- A) B)).
      pose proof (Rmax_r (- A) B). lra. }
    destruct (HPQ (- T) T (HA _ HT_A) (HB _ HT_B)) as [yT [HyT HbyT]].
    set (k := fun w => gaussian_kernel a2 (v - w) *
                       gaussian_kernel a1 (w - u)).
    assert (Hk_cont : forall w, continuous k w).
    { intro w. unfold k. apply continuous_Rmult.
      - apply (continuous_comp (fun w' => v - w') (gaussian_kernel a2) w);
          [apply continuous_Rminus; [apply continuous_const
            | apply continuous_id]
          | apply continuous_gaussian_kernel].
      - apply (continuous_comp (fun w' => w' - u) (gaussian_kernel a1) w);
          [apply continuous_Rminus; [apply continuous_id
            | apply continuous_const]
          | apply continuous_gaussian_kernel]. }
    assert (Hk_nn : forall w, 0 <= k w).
    { intro w. unfold k. left. apply Rmult_lt_0_compat;
        apply gaussian_kernel_pos; lra. }
    assert (Hch1 : RInt k (- T) (- S) + RInt k (- S) S = RInt k (- T) S)
      by exact (RInt_Chasles (V := R_CompleteNormedModule) k (- T) (- S) S
                  (ex_RInt_cont_R _ _ _ (fun w _ => Hk_cont w))
                  (ex_RInt_cont_R _ _ _ (fun w _ => Hk_cont w))).
    assert (Hch2 : RInt k (- T) S + RInt k S T = RInt k (- T) T)
      by exact (RInt_Chasles (V := R_CompleteNormedModule) k (- T) S T
                  (ex_RInt_cont_R _ _ _ (fun w _ => Hk_cont w))
                  (ex_RInt_cont_R _ _ _ (fun w _ => Hk_cont w))).
    assert (Hl_nn : 0 <= RInt k (- T) (- S))
      by (apply RInt_ge_0; [lra
        | apply ex_RInt_cont_R; intros w _; apply Hk_cont
        | intros w _; apply Hk_nn]).
    assert (Hr_nn : 0 <= RInt k S T)
      by (apply RInt_ge_0; [lra
        | apply ex_RInt_cont_R; intros w _; apply Hk_cont
        | intros w _; apply Hk_nn]).
    assert (HyT_eq : yT = RInt k (- T) T)
      by (symmetry; exact (is_RInt_unique _ _ _ _ HyT)).
    assert (Hk_eq : RInt k (- S) S =
                    RInt (fun w => gaussian_kernel a2 (v - w) *
                                   gaussian_kernel a1 (w - u)) (- S) S)
      by reflexivity.
    apply Rabs_def2 in HbyT. unfold e in *. lra. }
  (* Show |LHS - RHS| < eps for every eps > 0 *)
  assert (Hdiff : forall eps, 0 < eps ->
    Rabs (gaussian_conv a2 (gaussian_conv a1 f) v -
          gaussian_conv aeff f v) < eps).
  { intros eps Heps.
    set (e4 := eps / 4).
    assert (He4 : 0 < e4) by (unfold e4; lra).
    (* 1. Choose R1 for tail of G_aeff(v-u) * M * (1 + u^2) < e4 *)
    assert (HdomE := is_RInt_gen_scal (V := R_NormedModule) _ M _
                       (is_RInt_gen_gaussian_second_moment aeff v Haeff)).
    assert (HballE : locally (M * (1 + v * v + / (2 * aeff)))
                       (fun y => Rabs (y - M * (1 + v * v + / (2 * aeff))) <
                                 e4 / 2)).
    { exists (mkposreal (e4 / 2) ltac:(lra)). intros y Hy. exact Hy. }
    destruct (HdomE _ HballE) as [PE QE HPE HQE HPQE].
    destruct HPE as [AE HAE]. destruct HQE as [BE HBE].
    set (R1 := Rmax 1 (Rmax (- AE) BE) + 1).
    assert (HR1_pos : R1 > 0)
      by (unfold R1; pose proof (Rmax_l 1 (Rmax (- AE) BE)); lra).
    assert (HR1_A : - R1 < AE)
      by (unfold R1; pose proof (Rmax_r 1 (Rmax (- AE) BE));
          pose proof (Rmax_l (- AE) BE); lra).
    assert (HR1_B : BE < R1)
      by (unfold R1; pose proof (Rmax_r 1 (Rmax (- AE) BE));
          pose proof (Rmax_r (- AE) BE); lra).
    (* 2. Choose S large enough for:
          (a) |LHS - int_{-S}^S G_a2 (G_a1 * f)| < e4
          (b) int_{|w|>S} G_a2(v-w) dw * (2*R1 * M*(1+R1^2) * sqrt(a1/PI)) < e4
            *)
    assert (Hval2 := RInt_gen_correct _ (Hex2 v)).
    assert (Hbl2 : locally (gaussian_conv a2 (gaussian_conv a1 f) v)
                     (fun y => Rabs (y - gaussian_conv a2 (gaussian_conv a1 f)
                       v) < e4)).
    { exists (mkposreal e4 He4). intros y Hy. exact Hy. }
    destruct (Hval2 _ Hbl2) as [P2 Q2 HP2 HQ2 HPQ2].
    destruct HP2 as [A2 HA2]. destruct HQ2 as [B2 HB2].
    assert (Hnorm2 := is_RInt_gen_gaussian_norm a2 v Ha2).
    set (C1 := 2 * R1 * M * (1 + R1 * R1) * sqrt (a1 / PI) + 1).
    assert (HC1_pos : 0 < C1).
    { unfold C1. pose proof (sqrt_pos (a1 / PI)).
      assert (0 <= 2 * R1 * M * (1 + R1 * R1) * sqrt (a1 / PI))
        by (repeat (apply Rmult_le_pos; try lra; try nra)). lra. }
    assert (HblN : locally 1 (fun y => Rabs (y - 1) < e4 / (2 * C1))).
    { exists (mkposreal (e4 / (2 * C1))
                ltac:(unfold Rdiv; apply Rmult_lt_0_compat;
                      [exact He4 | apply Rinv_0_lt_compat; lra])).
      intros y Hy. exact Hy. }
    destruct (Hnorm2 _ HblN) as [PN QN HPN HQN HPQN].
    destruct HPN as [AN HAN]. destruct HQN as [BN HBN].
    set (S := Rmax 1 (Rmax (Rmax (- A2) B2) (Rmax (- AN) BN)) + 1).
    assert (HS_pos : S > 0)
      by (unfold S;
          pose proof (Rmax_l 1 (Rmax (Rmax (- A2) B2) (Rmax (- AN) BN))); lra).
    assert (HS_A2 : - S < A2).
    { unfold S. pose proof (Rmax_r 1 (Rmax (Rmax (- A2) B2) (Rmax (- AN) BN))).
      pose proof (Rmax_l (Rmax (- A2) B2) (Rmax (- AN) BN)).
      pose proof (Rmax_l (- A2) B2). lra. }
    assert (HS_B2 : B2 < S).
    { unfold S. pose proof (Rmax_r 1 (Rmax (Rmax (- A2) B2) (Rmax (- AN) BN))).
      pose proof (Rmax_l (Rmax (- A2) B2) (Rmax (- AN) BN)).
      pose proof (Rmax_r (- A2) B2). lra. }
    assert (HS_AN : - S < AN).
    { unfold S. pose proof (Rmax_r 1 (Rmax (Rmax (- A2) B2) (Rmax (- AN) BN))).
      pose proof (Rmax_r (Rmax (- A2) B2) (Rmax (- AN) BN)).
      pose proof (Rmax_l (- AN) BN). lra. }
    assert (HS_BN : BN < S).
    { unfold S. pose proof (Rmax_r 1 (Rmax (Rmax (- A2) B2) (Rmax (- AN) BN))).
      pose proof (Rmax_r (Rmax (- A2) B2) (Rmax (- AN) BN)).
      pose proof (Rmax_r (- AN) BN). lra. }
    destruct (HPQ2 (- S) S (HA2 _ HS_A2) (HB2 _ HS_B2)) as [yS [HyS HbyS]].
    assert (HyS_eq : yS = RInt (fun w => gaussian_kernel a2 (v - w) *
                                         gaussian_conv a1 f w) (- S) S)
      by (symmetry; exact (is_RInt_unique _ _ _ _ HyS)).
    (* 3. Choose R >= max(R1, 2*S) so inner tail < e4/(2*2S*sqrt(a2/PI))
          and G_aeff tail < e4 *)
    set (C2 := 2 * S * sqrt (a2 / PI) + 1).
    assert (HC2_pos : 0 < C2).
    { unfold C2. pose proof (sqrt_pos (a2 / PI)).
      assert (0 <= 2 * S * sqrt (a2 / PI))
        by (repeat (apply Rmult_le_pos; try lra)). lra. }
    destruct (gaussian_conv_tail_unif a1 f M S (e4 / C2) Ha1 HM ltac:(lra)
                ltac:(unfold Rdiv; apply Rmult_lt_0_compat;
                      [exact He4 | apply Rinv_0_lt_compat, HC2_pos])
                Hf Hbound) as [R0 [HR0 Htail1]].
    assert (HvalE := RInt_gen_correct _ (HexE v)).
    assert (HblE : locally (gaussian_conv aeff f v)
                     (fun y => Rabs (y - gaussian_conv aeff f v) < e4 / 2)).
    { exists (mkposreal (e4 / 2) ltac:(lra)). intros y Hy. exact Hy. }
    destruct (HvalE _ HblE) as [P3 Q3 HP3 HQ3 HPQ3].
    destruct HP3 as [A3 HA3]. destruct HQ3 as [B3 HB3].
    set (R := Rmax (Rmax R1 R0) (Rmax (- A3) B3) + 1).
    assert (HR_R1 : R1 < R).
    { unfold R. pose proof (Rmax_l (Rmax R1 R0) (Rmax (- A3) B3)).
      pose proof (Rmax_l R1 R0). lra. }
    assert (HR_R0 : R >= R0).
    { unfold R. pose proof (Rmax_l (Rmax R1 R0) (Rmax (- A3) B3)).
      pose proof (Rmax_r R1 R0). lra. }
    assert (HR_A3 : - R < A3).
    { unfold R. pose proof (Rmax_r (Rmax R1 R0) (Rmax (- A3) B3)).
      pose proof (Rmax_l (- A3) B3). lra. }
    assert (HR_B3 : B3 < R).
    { unfold R. pose proof (Rmax_r (Rmax R1 R0) (Rmax (- A3) B3)).
      pose proof (Rmax_r (- A3) B3). lra. }
    (* Apply compact Fubini on [-S, S] x [-R, R] *)
    set (J1 := RInt (fun w => RInt (fun u => gaussian_kernel a2 (v - w) *
                                             gaussian_kernel a1 (w - u) * f u)
                                   (- R) R) (- S) S).
    set (J2 := RInt (fun u => RInt (fun w => gaussian_kernel a2 (v - w) *
                                             gaussian_kernel a1 (w - u) * f u)
                                   (- S) S) (- R) R).
    assert (Hfub : J1 = J2)
      by exact (fubini_gaussian_compact a1 a2 v f (- S) S (- R) R
                  Ha1 Ha2 ltac:(lra) ltac:(lra) Hf).
    (* Bound |yS - J1| < e4 *)
    assert (Hdiff_J1 : Rabs (yS - J1) < e4).
    { rewrite HyS_eq. unfold J1.
      assert (Hcw1 : forall w, continuous
                       (fun w' => gaussian_kernel a2 (v - w') *
                                  gaussian_conv a1 f w') w).
      { intro w. apply continuous_Rmult; [| apply Hcont1].
        apply (continuous_comp (fun w' => v - w') (gaussian_kernel a2) w);
          [apply continuous_Rminus; [apply continuous_const
            | apply continuous_id]
          | apply continuous_gaussian_kernel]. }
      assert (Hfact_w : forall w,
        RInt (fun u => gaussian_kernel a2 (v - w) *
                       gaussian_kernel a1 (w - u) * f u) (- R) R =
        gaussian_kernel a2 (v - w) *
        RInt (fun u => gaussian_kernel a1 (w - u) * f u) (- R) R).
      { intro w.
        assert (Hiu : ex_RInt (fun u => gaussian_kernel a1 (w - u) * f u)
                              (- R) R).
        { apply ex_RInt_cont_R. intros u _. apply continuous_Rmult;
          [| apply Hf].
          apply (continuous_comp (fun u' => w - u') (gaussian_kernel a1) u);
            [apply continuous_Rminus; [apply continuous_const
              | apply continuous_id]
            | apply continuous_gaussian_kernel]. }
        assert (Hs := is_RInt_scal (V := R_NormedModule)
                        (fun u => gaussian_kernel a1 (w - u) * f u) (- R) R
                        (gaussian_kernel a2 (v - w)) _
                        (RInt_correct_R _ _ _ Hiu)).
        transitivity
          (RInt (fun u => gaussian_kernel a2 (v - w) *
                          (gaussian_kernel a1 (w - u) * f u)) (- R) R).
        - apply RInt_ext. intros u _. apply Rmult_assoc.
        - exact (is_RInt_unique _ _ _ _ Hs). }
      replace (RInt (fun w => RInt (fun u => gaussian_kernel a2 (v - w) *
                                            gaussian_kernel a1 (w - u) * f u)
                                  (- R) R) (- S) S)
        with (RInt (fun w => gaussian_kernel a2 (v - w) *
                             RInt (fun u => gaussian_kernel a1 (w - u) * f u)
                                  (- R) R) (- S) S)
        by (apply RInt_ext; intros w _; symmetry; exact (Hfact_w w)).
      assert (Hcw2 : forall w, continuous
                       (fun w' => gaussian_kernel a2 (v - w') *
                                  RInt (fun u => gaussian_kernel a1 (w' - u) *
                                                 f u) (- R) R) w).
      { intro w. apply continuous_Rmult.
        - apply (continuous_comp (fun w' => v - w') (gaussian_kernel a2) w);
            [apply continuous_Rminus; [apply continuous_const
              | apply continuous_id]
            | apply continuous_gaussian_kernel].
        - intros V HV. destruct HV as [e HV].
          set (Lw := 2 * a1 * (Rmax (Rabs (w - 1)) (Rabs (w + 1)) +
                               Rmax (Rabs (- R)) (Rabs R)) *
                     sqrt (a1 / PI)).
          assert (HLw_nn : 0 <= Lw).
          { unfold Lw.
            pose proof (rmax_rabs_nonneg (w - 1) (w + 1)).
            pose proof (rmax_rabs_nonneg (- R) R).
            pose proof (sqrt_pos (a1 / PI)).
            repeat (apply Rmult_le_pos; try lra). }
          set (Bf := M * (1 + R * R)).
          set (Kw := 2 * R * Lw * Bf + 1).
          assert (HKw_pos : 0 < Kw).
          { unfold Kw, Bf.
            assert (0 <= 2 * R * Lw * (M * (1 + R * R)))
              by (repeat (apply Rmult_le_pos; try lra; try nra)). lra. }
          set (del := Rmin 1 (e / Kw)).
          assert (Hdel_pos : 0 < del).
          { apply Rmin_glb_lt; [exact Rlt_0_1 |].
            unfold Rdiv. apply Rmult_lt_0_compat;
              [exact (cond_pos e) | apply Rinv_0_lt_compat, HKw_pos]. }
          exists (mkposreal del Hdel_pos). intros w' Hw'. apply HV.
          change (Rabs (w' - w) < del) in Hw'.
          assert (Hw'_1 : w - 1 <= w' <= w + 1)
            by (apply Rabs_def2 in Hw'; assert (del <= 1) by apply Rmin_l; lra).
          change (Rabs (RInt (fun u => gaussian_kernel a1 (w' - u) * f u) (- R)
            R -
                        RInt (fun u => gaussian_kernel a1 (w - u) * f u) (- R)
                          R) < e).
          assert (Hiu1 : ex_RInt (fun u => gaussian_kernel a1 (w' - u) * f u)
            (- R) R)
            by (apply ex_RInt_cont_R; intros u _; apply continuous_Rmult;
              [| apply Hf];
                apply (continuous_comp (fun u' => w' - u') (gaussian_kernel a1)
                  u);
                [apply continuous_Rminus; [apply continuous_const
                  | apply continuous_id]
                | apply continuous_gaussian_kernel]).
          assert (Hiu2 : ex_RInt (fun u => gaussian_kernel a1 (w - u) * f u) (-
            R) R)
            by (apply ex_RInt_cont_R; intros u _; apply continuous_Rmult;
              [| apply Hf];
                apply (continuous_comp (fun u' => w - u') (gaussian_kernel a1)
                  u);
                [apply continuous_Rminus; [apply continuous_const
                  | apply continuous_id]
                | apply continuous_gaussian_kernel]).
          assert (Hm := is_RInt_minus (V := R_NormedModule) _ _ (- R) R _ _
                          (RInt_correct_R _ _ _ Hiu1) (RInt_correct_R _ _ _
                            Hiu2)).
          assert (Hbd :
            Rabs (RInt (fun u => gaussian_kernel a1 (w' - u) * f u) (- R) R -
                  RInt (fun u => gaussian_kernel a1 (w - u) * f u) (- R) R) <=
            scal (R - (- R)) (Lw * Rabs (w' - w) * Bf)).
          { apply (norm_RInt_le (V := R_NormedModule)
                     (fun u => gaussian_kernel a1 (w' - u) * f u -
                               gaussian_kernel a1 (w - u) * f u)
                     (fun _ => Lw * Rabs (w' - w) * Bf) (- R) R).
            - lra.
            - intros u Hu.
              change (Rabs (gaussian_kernel a1 (w' - u) * f u -
                            gaussian_kernel a1 (w - u) * f u) <=
                      Lw * Rabs (w' - w) * Bf).
              replace (gaussian_kernel a1 (w' - u) * f u -
                       gaussian_kernel a1 (w - u) * f u)
                with ((gaussian_kernel a1 (w' - u) -
                       gaussian_kernel a1 (w - u)) * f u) by ring.
              rewrite Rabs_mult.
              apply Rmult_le_compat; try (apply Rabs_pos).
              + exact (gaussian_kernel_lip_bound a1 (w - 1) (w + 1) (- R) R
                         w' w u Ha1 Hw'_1 ltac:(lra) Hu).
              + eapply Rle_trans; [exact (Hbound u) |].
                unfold Bf. apply Rmult_le_compat_l; [lra | nra].
            - exact Hm.
            - exact (is_RInt_const (- R) R _). }
          change (Rabs (RInt (fun u => gaussian_kernel a1 (w' - u) * f u) (- R)
            R -
                        RInt (fun u => gaussian_kernel a1 (w - u) * f u) (- R)
                          R) <=
                  (R - (- R)) * (Lw * Rabs (w' - w) * Bf)) in Hbd.
          eapply Rle_lt_trans; [exact Hbd |].
          assert (Hde : del <= e / Kw) by apply Rmin_r.
          assert (HwK : Rabs (w' - w) * Kw < e).
          { apply (Rmult_lt_reg_r (/ Kw)); [apply Rinv_0_lt_compat, HKw_pos |].
            replace (Rabs (w' - w) * Kw * / Kw) with (Rabs (w' - w))
              by (field; lra).
            replace (e * / Kw) with (e / Kw) by reflexivity. lra. }
          assert (0 <= Rabs (w' - w)) by apply Rabs_pos.
          unfold Kw in HwK. nra. }
      assert (Hm := is_RInt_minus (V := R_NormedModule) _ _ (- S) S _ _
                      (RInt_correct_R _ _ _
                         (ex_RInt_cont_R _ _ _ (fun w _ => Hcw1 w)))
                      (RInt_correct_R _ _ _
                         (ex_RInt_cont_R _ _ _ (fun w _ => Hcw2 w)))).
      assert (Hbd :
        Rabs (RInt (fun w => gaussian_kernel a2 (v - w) *
                             gaussian_conv a1 f w) (- S) S -
              RInt (fun w => gaussian_kernel a2 (v - w) *
                             RInt (fun u => gaussian_kernel a1 (w - u) * f u)
                                  (- R) R) (- S) S) <=
        scal (S - (- S)) (sqrt (a2 / PI) * (e4 / C2))).
      { apply (norm_RInt_le (V := R_NormedModule)
                 (fun w => gaussian_kernel a2 (v - w) * gaussian_conv a1 f w -
                           gaussian_kernel a2 (v - w) *
                           RInt (fun u => gaussian_kernel a1 (w - u) * f u)
                                (- R) R)
                 (fun _ => sqrt (a2 / PI) * (e4 / C2)) (- S) S).
        - lra.
        - intros w Hw.
          change (Rabs (gaussian_kernel a2 (v - w) * gaussian_conv a1 f w -
                        gaussian_kernel a2 (v - w) *
                        RInt (fun u => gaussian_kernel a1 (w - u) * f u)
                             (- R) R) <=
                  sqrt (a2 / PI) * (e4 / C2)).
          replace (gaussian_kernel a2 (v - w) * gaussian_conv a1 f w -
                   gaussian_kernel a2 (v - w) *
                   RInt (fun u => gaussian_kernel a1 (w - u) * f u) (- R) R)
            with (gaussian_kernel a2 (v - w) *
                  (gaussian_conv a1 f w -
                   RInt (fun u => gaussian_kernel a1 (w - u) * f u) (- R) R))
            by ring.
          rewrite Rabs_mult.
          apply Rmult_le_compat; try (apply Rabs_pos).
          + exact (gaussian_kernel_le_peak a2 (v - w) Ha2).
          + left. exact (Htail1 R w HR_R0 Hw).
        - exact Hm.
        - exact (is_RInt_const (- S) S _). }
      change (Rabs (RInt (fun w => gaussian_kernel a2 (v - w) *
                                    gaussian_conv a1 f w) (- S) S -
                    RInt (fun w => gaussian_kernel a2 (v - w) *
                                   RInt (fun u => gaussian_kernel a1 (w - u) *
                                                  f u) (- R) R) (- S) S) <=
              (S - (- S)) * (sqrt (a2 / PI) * (e4 / C2))) in Hbd.
      eapply Rle_lt_trans; [exact Hbd |].
      apply (Rmult_lt_reg_r C2); [exact HC2_pos |].
      replace ((S - (- S)) * (sqrt (a2 / PI) * (e4 / C2)) * C2)
        with (2 * S * sqrt (a2 / PI) * e4) by (field; lra).
      unfold C2. nra. }
    (* Bound |J2 - gaussian_conv aeff f v| < 2 * e4 *)
    destruct (HPQ3 (- R) R (HA3 _ HR_A3) (HB3 _ HR_B3)) as [yE [HyE HbyE]].
    assert (HyE_eq : yE = RInt (fun u => gaussian_kernel aeff (v - u) * f u)
                               (- R) R)
      by (symmetry; exact (is_RInt_unique _ _ _ _ HyE)).
    assert (Hdiff_J2 : Rabs (J2 - yE) < e4 + e4 / 2).
    { unfold J2. rewrite HyE_eq.
      assert (Hfact_u : forall u,
        RInt (fun w => gaussian_kernel a2 (v - w) *
                       gaussian_kernel a1 (w - u) * f u) (- S) S =
        RInt (fun w => gaussian_kernel a2 (v - w) *
                       gaussian_kernel a1 (w - u)) (- S) S * f u).
      { intro u.
        assert (Hiw : ex_RInt (fun w => gaussian_kernel a2 (v - w) *
                                        gaussian_kernel a1 (w - u)) (- S) S).
        { apply ex_RInt_cont_R. intros w _. apply continuous_Rmult.
          - apply (continuous_comp (fun w' => v - w') (gaussian_kernel a2) w);
              [apply continuous_Rminus; [apply continuous_const
                | apply continuous_id]
              | apply continuous_gaussian_kernel].
          - apply (continuous_comp (fun w' => w' - u) (gaussian_kernel a1) w);
              [apply continuous_Rminus; [apply continuous_id
                | apply continuous_const]
              | apply continuous_gaussian_kernel]. }
        assert (Hs := is_RInt_scal (V := R_NormedModule)
                        (fun w => gaussian_kernel a2 (v - w) *
                                  gaussian_kernel a1 (w - u)) (- S) S
                        (f u) _ (RInt_correct_R _ _ _ Hiw)).
        rewrite Rmult_comm.
        transitivity
          (RInt (fun w => f u * (gaussian_kernel a2 (v - w) *
                                 gaussian_kernel a1 (w - u))) (- S) S).
        - apply RInt_ext. intros w _. apply Rmult_comm.
        - exact (is_RInt_unique _ _ _ _ Hs). }
      set (D := fun u => (gaussian_kernel aeff (v - u) -
                          RInt (fun w => gaussian_kernel a2 (v - w) *
                                         gaussian_kernel a1 (w - u)) (- S) S) *
                         f u).
      assert (HD_cont : forall u, continuous D u).
      { intro u. unfold D. apply continuous_Rmult; [| apply Hf].
        apply continuous_Rminus.
        - apply (continuous_comp (fun u' => v - u') (gaussian_kernel aeff) u);
            [apply continuous_Rminus; [apply continuous_const
              | apply continuous_id]
            | apply continuous_gaussian_kernel].
        - intros V HV. destruct HV as [e HV].
          set (Lu := 2 * a1 * (Rmax (Rabs (- S)) (Rabs S) +
                               Rmax (Rabs (u - 1)) (Rabs (u + 1))) *
                     sqrt (a1 / PI)).
          assert (HLu_nn : 0 <= Lu).
          { unfold Lu.
            pose proof (rmax_rabs_nonneg (- S) S).
            pose proof (rmax_rabs_nonneg (u - 1) (u + 1)).
            pose proof (sqrt_pos (a1 / PI)).
            repeat (apply Rmult_le_pos; try lra). }
          set (Ku := 2 * S * sqrt (a2 / PI) * Lu + 1).
          assert (HKu_pos : 0 < Ku).
          { unfold Ku. pose proof (sqrt_pos (a2 / PI)).
            assert (0 <= 2 * S * sqrt (a2 / PI) * Lu)
              by (repeat (apply Rmult_le_pos; try lra)). lra. }
          set (del := Rmin 1 (e / Ku)).
          assert (Hdel_pos : 0 < del).
          { apply Rmin_glb_lt; [exact Rlt_0_1 |].
            unfold Rdiv. apply Rmult_lt_0_compat;
              [exact (cond_pos e) | apply Rinv_0_lt_compat, HKu_pos]. }
          exists (mkposreal del Hdel_pos). intros u' Hu'. apply HV.
          change (Rabs (u' - u) < del) in Hu'.
          assert (Hu'_1 : u - 1 <= u' <= u + 1)
            by (apply Rabs_def2 in Hu'; assert (del <= 1) by apply Rmin_l; lra).
          change (Rabs (RInt (fun w => gaussian_kernel a2 (v - w) *
                                        gaussian_kernel a1 (w - u')) (- S) S -
                        RInt (fun w => gaussian_kernel a2 (v - w) *
                                        gaussian_kernel a1 (w - u)) (- S) S) <
                                          e).
          assert (Hck : forall z w, continuous
                          (fun w' => gaussian_kernel a2 (v - w') *
                                     gaussian_kernel a1 (w' - z)) w).
          { intros z w. apply continuous_Rmult.
            - apply (continuous_comp (fun w' => v - w') (gaussian_kernel a2) w);
                [apply continuous_Rminus; [apply continuous_const
                  | apply continuous_id]
                | apply continuous_gaussian_kernel].
            - apply (continuous_comp (fun w' => w' - z) (gaussian_kernel a1) w);
                [apply continuous_Rminus; [apply continuous_id
                  | apply continuous_const]
                | apply continuous_gaussian_kernel]. }
          assert (Hm := is_RInt_minus (V := R_NormedModule) _ _ (- S) S _ _
                          (RInt_correct_R _ _ _
                             (ex_RInt_cont_R _ _ _ (fun w _ => Hck u' w)))
                          (RInt_correct_R _ _ _
                             (ex_RInt_cont_R _ _ _ (fun w _ => Hck u w)))).
          assert (Hbd :
            Rabs (RInt (fun w => gaussian_kernel a2 (v - w) *
                                  gaussian_kernel a1 (w - u')) (- S) S -
                  RInt (fun w => gaussian_kernel a2 (v - w) *
                                  gaussian_kernel a1 (w - u)) (- S) S) <=
            scal (S - (- S)) (sqrt (a2 / PI) * (Lu * Rabs (u' - u)))).
          { apply (norm_RInt_le (V := R_NormedModule)
                     (fun w => gaussian_kernel a2 (v - w) *
                               gaussian_kernel a1 (w - u') -
                               gaussian_kernel a2 (v - w) *
                               gaussian_kernel a1 (w - u))
                     (fun _ => sqrt (a2 / PI) * (Lu * Rabs (u' - u)))
                     (- S) S).
            - lra.
            - intros w Hw.
              change (Rabs (gaussian_kernel a2 (v - w) *
                            gaussian_kernel a1 (w - u') -
                            gaussian_kernel a2 (v - w) *
                            gaussian_kernel a1 (w - u)) <=
                      sqrt (a2 / PI) * (Lu * Rabs (u' - u))).
              replace (gaussian_kernel a2 (v - w) *
                       gaussian_kernel a1 (w - u') -
                       gaussian_kernel a2 (v - w) *
                       gaussian_kernel a1 (w - u))
                with (gaussian_kernel a2 (v - w) *
                      (gaussian_kernel a1 (w - u') -
                       gaussian_kernel a1 (w - u))) by ring.
              rewrite Rabs_mult.
              apply Rmult_le_compat; try (apply Rabs_pos).
              + exact (gaussian_kernel_le_peak a2 (v - w) Ha2).
              + assert (Hlip := gaussian_kernel_lip_bound a1
                                  (u - 1) (u + 1) (- S) S u' u w
                                  Ha1 Hu'_1 ltac:(lra) Hw).
                unfold gaussian_kernel in Hlip |- *.
                replace (- a1 * (w - u') * (w - u'))
                  with (- a1 * (u' - w) * (u' - w)) by ring.
                replace (- a1 * (w - u) * (w - u))
                  with (- a1 * (u - w) * (u - w)) by ring.
                unfold Lu. eapply Rle_trans; [exact Hlip | right; ring].
            - exact Hm.
            - exact (is_RInt_const (- S) S _). }
          change (Rabs (RInt (fun w => gaussian_kernel a2 (v - w) *
                                        gaussian_kernel a1 (w - u')) (- S) S -
                        RInt (fun w => gaussian_kernel a2 (v - w) *
                                        gaussian_kernel a1 (w - u)) (- S) S) <=
                  (S - (- S)) *
                  (sqrt (a2 / PI) * (Lu * Rabs (u' - u)))) in Hbd.
          eapply Rle_lt_trans; [exact Hbd |].
          assert (Hde : del <= e / Ku) by apply Rmin_r.
          assert (HuK : Rabs (u' - u) * Ku < e).
          { apply (Rmult_lt_reg_r (/ Ku)); [apply Rinv_0_lt_compat, HKu_pos |].
            replace (Rabs (u' - u) * Ku * / Ku) with (Rabs (u' - u))
              by (field; lra).
            replace (e * / Ku) with (e / Ku) by reflexivity. lra. }
          assert (0 <= Rabs (u' - u)) by apply Rabs_pos.
          unfold Ku in HuK. nra. }
      assert (Habs_eq :
        Rabs (RInt (fun u => RInt (fun w => gaussian_kernel a2 (v - w) *
                                            gaussian_kernel a1 (w - u) * f u)
                                  (- S) S) (- R) R -
              RInt (fun u => gaussian_kernel aeff (v - u) * f u) (- R) R) =
        Rabs (RInt D (- R) R)).
      { rewrite <- Rabs_Ropp. f_equal.
        assert (Hker_u_cont : forall u, continuous
          (fun u' => RInt (fun w => gaussian_kernel a2 (v - w) *
                                    gaussian_kernel a1 (w - u')) (- S) S) u).
        { intros u V HV. destruct HV as [e HV].
          set (Lu := 2 * a1 * (Rmax (Rabs (- S)) (Rabs S) +
                               Rmax (Rabs (u - 1)) (Rabs (u + 1))) *
                     sqrt (a1 / PI)).
          assert (HLu_nn : 0 <= Lu).
          { unfold Lu.
            pose proof (rmax_rabs_nonneg (- S) S).
            pose proof (rmax_rabs_nonneg (u - 1) (u + 1)).
            pose proof (sqrt_pos (a1 / PI)).
            repeat (apply Rmult_le_pos; try lra). }
          set (Ku := 2 * S * sqrt (a2 / PI) * Lu + 1).
          assert (HKu_pos : 0 < Ku).
          { unfold Ku. pose proof (sqrt_pos (a2 / PI)).
            assert (0 <= 2 * S * sqrt (a2 / PI) * Lu)
              by (repeat (apply Rmult_le_pos; try lra)). lra. }
          set (del := Rmin 1 (e / Ku)).
          assert (Hdel_pos : 0 < del).
          { apply Rmin_glb_lt; [exact Rlt_0_1 |].
            unfold Rdiv. apply Rmult_lt_0_compat;
              [exact (cond_pos e) | apply Rinv_0_lt_compat, HKu_pos]. }
          exists (mkposreal del Hdel_pos). intros u' Hu'. apply HV.
          change (Rabs (u' - u) < del) in Hu'.
          assert (Hu'_1 : u - 1 <= u' <= u + 1)
            by (apply Rabs_def2 in Hu'; assert (del <= 1) by apply Rmin_l; lra).
          change (Rabs (RInt (fun w => gaussian_kernel a2 (v - w) *
                                        gaussian_kernel a1 (w - u')) (- S) S -
                        RInt (fun w => gaussian_kernel a2 (v - w) *
                                        gaussian_kernel a1 (w - u)) (- S) S) <
                                          e).
          assert (Hck : forall z w, continuous
                          (fun w' => gaussian_kernel a2 (v - w') *
                                     gaussian_kernel a1 (w' - z)) w).
          { intros z w. apply continuous_Rmult.
            - apply (continuous_comp (fun w' => v - w') (gaussian_kernel a2) w);
                [apply continuous_Rminus;
                   [apply continuous_const | apply continuous_id]
                | apply continuous_gaussian_kernel].
            - apply (continuous_comp (fun w' => w' - z) (gaussian_kernel a1) w);
                [apply continuous_Rminus;
                   [apply continuous_id | apply continuous_const]
                | apply continuous_gaussian_kernel]. }
          assert (Hm := is_RInt_minus (V := R_NormedModule) _ _ (- S) S _ _
                          (RInt_correct_R _ _ _
                             (ex_RInt_cont_R _ _ _ (fun w _ => Hck u' w)))
                          (RInt_correct_R _ _ _
                             (ex_RInt_cont_R _ _ _ (fun w _ => Hck u w)))).
          assert (Hbd :
            Rabs (RInt (fun w => gaussian_kernel a2 (v - w) *
                                  gaussian_kernel a1 (w - u')) (- S) S -
                  RInt (fun w => gaussian_kernel a2 (v - w) *
                                  gaussian_kernel a1 (w - u)) (- S) S) <=
            scal (S - (- S)) (sqrt (a2 / PI) * (Lu * Rabs (u' - u)))).
          { apply (norm_RInt_le (V := R_NormedModule)
                     (fun w => gaussian_kernel a2 (v - w) *
                               gaussian_kernel a1 (w - u') -
                               gaussian_kernel a2 (v - w) *
                               gaussian_kernel a1 (w - u))
                     (fun _ => sqrt (a2 / PI) * (Lu * Rabs (u' - u)))
                     (- S) S).
            - lra.
            - intros w Hw.
              change (Rabs (gaussian_kernel a2 (v - w) *
                            gaussian_kernel a1 (w - u') -
                            gaussian_kernel a2 (v - w) *
                            gaussian_kernel a1 (w - u)) <=
                      sqrt (a2 / PI) * (Lu * Rabs (u' - u))).
              replace (gaussian_kernel a2 (v - w) *
                       gaussian_kernel a1 (w - u') -
                       gaussian_kernel a2 (v - w) *
                       gaussian_kernel a1 (w - u))
                with (gaussian_kernel a2 (v - w) *
                      (gaussian_kernel a1 (w - u') -
                       gaussian_kernel a1 (w - u))) by ring.
              rewrite Rabs_mult.
              apply Rmult_le_compat; try (apply Rabs_pos).
              + exact (gaussian_kernel_le_peak a2 (v - w) Ha2).
              + assert (Hlip := gaussian_kernel_lip_bound a1
                                  (u - 1) (u + 1) (- S) S u' u w
                                  Ha1 Hu'_1 ltac:(lra) Hw).
                unfold gaussian_kernel in Hlip |- *.
                replace (- a1 * (w - u') * (w - u'))
                  with (- a1 * (u' - w) * (u' - w)) by ring.
                replace (- a1 * (w - u) * (w - u))
                  with (- a1 * (u - w) * (u - w)) by ring.
                unfold Lu. eapply Rle_trans; [exact Hlip | right; ring].
            - exact Hm.
            - exact (is_RInt_const (- S) S _). }
          change (Rabs (RInt (fun w => gaussian_kernel a2 (v - w) *
                                        gaussian_kernel a1 (w - u')) (- S) S -
                        RInt (fun w => gaussian_kernel a2 (v - w) *
                                        gaussian_kernel a1 (w - u)) (- S) S) <=
                  (S - (- S)) *
                  (sqrt (a2 / PI) * (Lu * Rabs (u' - u)))) in Hbd.
          eapply Rle_lt_trans; [exact Hbd |].
          assert (Hde : del <= e / Ku) by apply Rmin_r.
          assert (HuK : Rabs (u' - u) * Ku < e).
          { apply (Rmult_lt_reg_r (/ Ku)); [apply Rinv_0_lt_compat, HKu_pos |].
            replace (Rabs (u' - u) * Ku * / Ku) with (Rabs (u' - u))
              by (field; lra).
            replace (e * / Ku) with (e / Ku) by reflexivity. lra. }
          assert (0 <= Rabs (u' - u)) by apply Rabs_pos.
          unfold Ku in HuK. nra. }
        assert (Hi_a : ex_RInt (fun u => gaussian_kernel aeff (v - u) * f u)
                               (- R) R).
        { apply ex_RInt_cont_R. intros u _. apply continuous_Rmult;
          [| apply Hf].
          apply (continuous_comp (fun u' => v - u') (gaussian_kernel aeff) u);
            [apply continuous_Rminus;
               [apply continuous_const | apply continuous_id]
            | apply continuous_gaussian_kernel]. }
        assert (Hi_b : ex_RInt
          (fun u => RInt (fun w => gaussian_kernel a2 (v - w) *
                                   gaussian_kernel a1 (w - u) * f u) (- S) S)
          (- R) R).
        { apply (ex_RInt_ext
                   (fun u => RInt (fun w => gaussian_kernel a2 (v - w) *
                                            gaussian_kernel a1 (w - u))
                                  (- S) S * f u)).
          - intros u _. symmetry. exact (Hfact_u u).
          - apply ex_RInt_cont_R. intros u _.
            apply continuous_Rmult; [apply Hker_u_cont | apply Hf]. }
        assert (Hm := is_RInt_minus (V := R_NormedModule) _ _ (- R) R _ _
                        (RInt_correct_R _ _ _ Hi_a)
                        (RInt_correct_R _ _ _ Hi_b)).
        replace (- (RInt (fun u => RInt (fun w => gaussian_kernel a2 (v - w) *
                                                 gaussian_kernel a1 (w - u) *
                                                 f u) (- S) S) (- R) R -
                    RInt (fun u => gaussian_kernel aeff (v - u) * f u) (- R) R))
          with (RInt (fun u => gaussian_kernel aeff (v - u) * f u) (- R) R -
                RInt (fun u => RInt (fun w => gaussian_kernel a2 (v - w) *
                                              gaussian_kernel a1 (w - u) * f u)
                                    (- S) S) (- R) R) by ring.
        transitivity
          (RInt (fun u => minus (gaussian_kernel aeff (v - u) * f u)
                                (RInt (fun w => gaussian_kernel a2 (v - w) *
                                                gaussian_kernel a1 (w - u) *
                                                f u) (- S) S)) (- R) R).
        - symmetry. exact (is_RInt_unique _ _ _ _ Hm).
        - apply RInt_ext. intros u _. unfold D.
          change (gaussian_kernel aeff (v - u) * f u -
                  RInt (fun w => gaussian_kernel a2 (v - w) *
                                 gaussian_kernel a1 (w - u) * f u) (- S) S =
                  (gaussian_kernel aeff (v - u) -
                   RInt (fun w => gaussian_kernel a2 (v - w) *
                                  gaussian_kernel a1 (w - u)) (- S) S) * f u).
          rewrite Hfact_u. ring. }
      rewrite Habs_eq.
      (* 0 <= D_ker(u) <= G_aeff(v-u), and on [-R1, R1] bound by tail of G_a2 *)
      assert (HD_nn : forall u,
        0 <= gaussian_kernel aeff (v - u) -
             RInt (fun w => gaussian_kernel a2 (v - w) *
                            gaussian_kernel a1 (w - u)) (- S) S).
      { intro u. pose proof (Hker_le S u ltac:(lra)). lra. }
      assert (HD_le_aeff : forall u,
        Rabs (D u) <= M * (gaussian_kernel aeff (v - u) * (1 + u * u))).
      { intro u. unfold D. rewrite Rabs_mult.
        rewrite (Rabs_right _ (Rle_ge _ _ (HD_nn u))).
        assert (Hku_nn : 0 <= RInt (fun w => gaussian_kernel a2 (v - w) *
                                             gaussian_kernel a1 (w - u))
                                   (- S) S).
        { apply RInt_ge_0; [lra | |].
          - apply ex_RInt_cont_R. intros w _. apply continuous_Rmult.
            + apply (continuous_comp (fun w' => v - w') (gaussian_kernel a2) w);
                [apply continuous_Rminus;
                   [apply continuous_const | apply continuous_id]
                | apply continuous_gaussian_kernel].
            + apply (continuous_comp (fun w' => w' - u) (gaussian_kernel a1) w);
                [apply continuous_Rminus;
                   [apply continuous_id | apply continuous_const]
                | apply continuous_gaussian_kernel].
          - intros w _. left. apply Rmult_lt_0_compat;
              apply gaussian_kernel_pos; lra. }
        assert (H1 : gaussian_kernel aeff (v - u) -
                     RInt (fun w => gaussian_kernel a2 (v - w) *
                                    gaussian_kernel a1 (w - u)) (- S) S <=
                     gaussian_kernel aeff (v - u)) by lra.
        replace (M * (gaussian_kernel aeff (v - u) * (1 + u * u)))
          with (gaussian_kernel aeff (v - u) * (M * (1 + u * u))) by ring.
        apply Rmult_le_compat; [exact (HD_nn u) | apply Rabs_pos
          | exact H1 | exact (Hbound u)]. }
      set (gE := fun u => M * (gaussian_kernel aeff (v - u) * (1 + u * u))).
      assert (HgE_cont : forall u, continuous gE u).
      { intro u. unfold gE. apply continuous_Rmult; [apply continuous_const |].
        apply continuous_Rmult.
        - apply (continuous_comp (fun u' => v - u') (gaussian_kernel aeff) u);
            [apply continuous_Rminus;
               [apply continuous_const | apply continuous_id]
            | apply continuous_gaussian_kernel].
        - apply continuous_Rplus; [apply continuous_const |].
          apply continuous_Rmult; apply continuous_id. }
      assert (Hch1 : RInt D (- R) (- R1) + RInt D (- R1) R1 = RInt D (- R) R1)
        by exact (RInt_Chasles (V := R_CompleteNormedModule) D (- R) (- R1) R1
                    (ex_RInt_cont_R _ _ _ (fun u _ => HD_cont u))
                    (ex_RInt_cont_R _ _ _ (fun u _ => HD_cont u))).
      assert (Hch2 : RInt D (- R) R1 + RInt D R1 R = RInt D (- R) R)
        by exact (RInt_Chasles (V := R_CompleteNormedModule) D (- R) R1 R
                    (ex_RInt_cont_R _ _ _ (fun u _ => HD_cont u))
                    (ex_RInt_cont_R _ _ _ (fun u _ => HD_cont u))).
      assert (Habs_split :
        Rabs (RInt D (- R) R) <=
        Rabs (RInt D (- R) (- R1)) + Rabs (RInt D (- R1) R1) +
        Rabs (RInt D R1 R)).
      { replace (RInt D (- R) R)
          with (RInt D (- R) (- R1) + RInt D (- R1) R1 + RInt D R1 R) by lra.
        eapply Rle_trans; [apply Rabs_triang |].
        apply Rplus_le_compat_r, Rabs_triang. }
      (* Tails on [-R, -R1] and [R1, R] bounded by gE tails < e4 *)
      assert (Hgl : Rabs (RInt D (- R) (- R1)) <= RInt gE (- R) (- R1)).
      { apply (norm_RInt_le (V := R_NormedModule) D gE (- R) (- R1));
          [lra | intros u _; exact (HD_le_aeff u)
          | exact (RInt_correct_R _ _ _
                     (ex_RInt_cont_R _ _ _ (fun u _ => HD_cont u)))
          | exact (RInt_correct_R _ _ _
                     (ex_RInt_cont_R _ _ _ (fun u _ => HgE_cont u)))]. }
      assert (Hgr : Rabs (RInt D R1 R) <= RInt gE R1 R).
      { apply (norm_RInt_le (V := R_NormedModule) D gE R1 R);
          [lra | intros u _; exact (HD_le_aeff u)
          | exact (RInt_correct_R _ _ _
                     (ex_RInt_cont_R _ _ _ (fun u _ => HD_cont u)))
          | exact (RInt_correct_R _ _ _
                     (ex_RInt_cont_R _ _ _ (fun u _ => HgE_cont u)))]. }
      destruct (HPQE (- R1) R1 (HAE _ HR1_A) (HBE _ HR1_B)) as [g1 [Hg1 Hbg1]].
      assert (HRA : - R < AE) by lra.
      assert (HRB : BE < R) by lra.
      destruct (HPQE (- R) R (HAE _ HRA) (HBE _ HRB)) as [g2 [Hg2 Hbg2]].
      assert (Hg1_eq : g1 = RInt gE (- R1) R1)
        by (symmetry; exact (is_RInt_unique _ _ _ _ Hg1)).
      assert (Hg2_eq : g2 = RInt gE (- R) R)
        by (symmetry; exact (is_RInt_unique _ _ _ _ Hg2)).
      assert (Hg_ch1 : RInt gE (- R) (- R1) + RInt gE (- R1) R1 =
                       RInt gE (- R) R1)
        by exact (RInt_Chasles (V := R_CompleteNormedModule) gE (- R) (- R1) R1
                    (ex_RInt_cont_R _ _ _ (fun u _ => HgE_cont u))
                    (ex_RInt_cont_R _ _ _ (fun u _ => HgE_cont u))).
      assert (Hg_ch2 : RInt gE (- R) R1 + RInt gE R1 R = RInt gE (- R) R)
        by exact (RInt_Chasles (V := R_CompleteNormedModule) gE (- R) R1 R
                    (ex_RInt_cont_R _ _ _ (fun u _ => HgE_cont u))
                    (ex_RInt_cont_R _ _ _ (fun u _ => HgE_cont u))).
      apply Rabs_def2 in Hbg1. apply Rabs_def2 in Hbg2.
      assert (Htails : RInt gE (- R) (- R1) + RInt gE R1 R < e4) by lra.
      (* Core [-R1, R1] bounded by e4 / 2 *)
      assert (Htail_S : 1 - RInt (fun w => gaussian_kernel a2 (v - w)) (- S) S
        <=
                        e4 / (2 * C1)).
      { destruct (HPQN (- S) S (HAN _ HS_AN) (HBN _ HS_BN)) as [nS [HnS HbnS]].
        assert (HnS_eq : nS
          = RInt (fun w => gaussian_kernel a2 (v - w)) (- S) S)
          by (symmetry; exact (is_RInt_unique _ _ _ _ HnS)).
        apply Rabs_def2 in HbnS. lra. }
      assert (Hcore : Rabs (RInt D (- R1) R1) < e4 / 2).
      { assert (Hbd_c : Rabs (RInt D (- R1) R1) <=
                        scal (R1 - (- R1))
                          (sqrt (a1 / PI) * (e4 / (2 * C1)) *
                           (M * (1 + R1 * R1)))).
        { apply (norm_RInt_le (V := R_NormedModule) D
                   (fun _ => sqrt (a1 / PI) * (e4 / (2 * C1)) *
                             (M * (1 + R1 * R1))) (- R1) R1).
          - lra.
          - intros u Hu. unfold D.
            change (Rabs ((gaussian_kernel aeff (v - u) -
                           RInt (fun w => gaussian_kernel a2 (v - w) *
                                          gaussian_kernel a1 (w - u)) (- S) S) *
                          f u) <=
                    sqrt (a1 / PI) * (e4 / (2 * C1)) * (M * (1 + R1 * R1))).
            rewrite Rabs_mult.
            rewrite (Rabs_right _ (Rle_ge _ _ (HD_nn u))).
            apply Rmult_le_compat; [exact (HD_nn u) | apply Rabs_pos | |].
            + (* gaussian_kernel aeff (v-u) - int_{-S}^S
              <= sqrt(a1/PI) * (1 - int_{-S}^S G_a2) *)
              assert (Hsem := gaussian_kernel_semigroup a1 a2 (v - u) Ha1 Ha2).
              assert (Hsh := is_RInt_gen_lin_shift_full _ (- u) _ Hsem).
              assert (Hsem_u :
                is_RInt_gen (fun w => gaussian_kernel a2 (v - w) *
                                      gaussian_kernel a1 (w - u))
                            (Rbar_locally m_infty) (Rbar_locally p_infty)
                            (gaussian_kernel aeff (v - u))).
              { eapply is_RInt_gen_ext; [| exact Hsh].
                apply filter_forall. intros ab w _.
                unfold gaussian_kernel.
                replace (v - u - (w + - u)) with (v - w) by ring.
                replace (w + - u) with (w - u) by ring.
                reflexivity. }
              assert (Hdiff_le :
                gaussian_kernel aeff (v - u) -
                RInt (fun w => gaussian_kernel a2 (v - w) *
                               gaussian_kernel a1 (w - u)) (- S) S <=
                sqrt (a1 / PI) *
                (1 - RInt (fun w => gaussian_kernel a2 (v - w)) (- S) S)).
              { apply le_epsilon. intros eps' Heps'.
                assert (Hbe1 : locally (gaussian_kernel aeff (v - u))
                          (fun y => Rabs (y - gaussian_kernel aeff (v - u)) <
                                    eps' / 2)).
                { exists (mkposreal (eps' / 2) ltac:(lra)). auto. }
                assert (Hbe2 : locally 1
                          (fun y => Rabs (y - 1) <
                                    eps' / (2 * (sqrt (a1 / PI) + 1)))).
                { exists (mkposreal (eps' / (2 * (sqrt (a1 / PI) + 1)))
                            ltac:(unfold Rdiv; apply Rmult_lt_0_compat;
                                  [exact Heps' | apply Rinv_0_lt_compat;
                                   pose proof (sqrt_pos (a1 / PI)); lra])).
                  auto. }
                destruct (Hsem_u _ Hbe1) as [Pa Qa HPa HQa HPQa].
                destruct (Hnorm2 _ Hbe2) as [Pb Qb HPb HQb HPQb].
                destruct HPa as [Aa HAa]. destruct HQa as [Ba HBa].
                destruct HPb as [Ab HAb]. destruct HQb as [Bb HBb].
                set (T := Rmax S (Rmax (Rmax (- Aa) Ba) (Rmax (- Ab) Bb)) + 1).
                assert (HT_S : S <= T)
                  by (unfold T;
                      pose proof (Rmax_l S (Rmax (Rmax (- Aa) Ba)
                                              (Rmax (- Ab) Bb))); lra).
                assert (HT_Aa : - T < Aa).
                { unfold T.
                  pose proof (Rmax_r S (Rmax (Rmax (- Aa) Ba) (Rmax (- Ab)
                    Bb))).
                  pose proof (Rmax_l (Rmax (- Aa) Ba) (Rmax (- Ab) Bb)).
                  pose proof (Rmax_l (- Aa) Ba). lra. }
                assert (HT_Ba : Ba < T).
                { unfold T.
                  pose proof (Rmax_r S (Rmax (Rmax (- Aa) Ba) (Rmax (- Ab)
                    Bb))).
                  pose proof (Rmax_l (Rmax (- Aa) Ba) (Rmax (- Ab) Bb)).
                  pose proof (Rmax_r (- Aa) Ba). lra. }
                assert (HT_Ab : - T < Ab).
                { unfold T.
                  pose proof (Rmax_r S (Rmax (Rmax (- Aa) Ba) (Rmax (- Ab)
                    Bb))).
                  pose proof (Rmax_r (Rmax (- Aa) Ba) (Rmax (- Ab) Bb)).
                  pose proof (Rmax_l (- Ab) Bb). lra. }
                assert (HT_Bb : Bb < T).
                { unfold T.
                  pose proof (Rmax_r S (Rmax (Rmax (- Aa) Ba) (Rmax (- Ab)
                    Bb))).
                  pose proof (Rmax_r (Rmax (- Aa) Ba) (Rmax (- Ab) Bb)).
                  pose proof (Rmax_r (- Ab) Bb). lra. }
                destruct (HPQa (- T) T (HAa _ HT_Aa) (HBa _ HT_Ba))
                  as [z1 [Hz1 Hbz1]].
                destruct (HPQb (- T) T (HAb _ HT_Ab) (HBb _ HT_Bb))
                  as [z2 [Hz2 Hbz2]].
                set (ku := fun w => gaussian_kernel a2 (v - w) *
                                    gaussian_kernel a1 (w - u)).
                set (k2 := fun w => gaussian_kernel a2 (v - w)).
                assert (Hku_c : forall w, continuous ku w).
                { intro w. unfold ku. apply continuous_Rmult.
                  - apply (continuous_comp (fun w' => v - w')
                             (gaussian_kernel a2) w);
                      [apply continuous_Rminus;
                         [apply continuous_const | apply continuous_id]
                      | apply continuous_gaussian_kernel].
                  - apply (continuous_comp (fun w' => w' - u)
                             (gaussian_kernel a1) w);
                      [apply continuous_Rminus;
                         [apply continuous_id | apply continuous_const]
                      | apply continuous_gaussian_kernel]. }
                assert (Hk2_c : forall w, continuous k2 w).
                { intro w. unfold k2.
                  apply (continuous_comp (fun w' => v - w')
                           (gaussian_kernel a2) w);
                    [apply continuous_Rminus;
                       [apply continuous_const | apply continuous_id]
                    | apply continuous_gaussian_kernel]. }
                assert (Hz1_eq : z1 = RInt ku (- T) T)
                  by (symmetry; exact (is_RInt_unique _ _ _ _ Hz1)).
                assert (Hz2_eq : z2 = RInt k2 (- T) T)
                  by (symmetry; exact (is_RInt_unique _ _ _ _ Hz2)).
                assert (Hku_ch1 : RInt ku (- T) (- S) + RInt ku (- S) S =
                                  RInt ku (- T) S)
                  by exact (RInt_Chasles (V := R_CompleteNormedModule)
                              ku (- T) (- S) S
                              (ex_RInt_cont_R _ _ _ (fun w _ => Hku_c w))
                              (ex_RInt_cont_R _ _ _ (fun w _ => Hku_c w))).
                assert (Hku_ch2 : RInt ku (- T) S + RInt ku S T =
                                  RInt ku (- T) T)
                  by exact (RInt_Chasles (V := R_CompleteNormedModule)
                              ku (- T) S T
                              (ex_RInt_cont_R _ _ _ (fun w _ => Hku_c w))
                              (ex_RInt_cont_R _ _ _ (fun w _ => Hku_c w))).
                assert (Hk2_ch1 : RInt k2 (- T) (- S) + RInt k2 (- S) S =
                                  RInt k2 (- T) S)
                  by exact (RInt_Chasles (V := R_CompleteNormedModule)
                              k2 (- T) (- S) S
                              (ex_RInt_cont_R _ _ _ (fun w _ => Hk2_c w))
                              (ex_RInt_cont_R _ _ _ (fun w _ => Hk2_c w))).
                assert (Hk2_ch2 : RInt k2 (- T) S + RInt k2 S T =
                                  RInt k2 (- T) T)
                  by exact (RInt_Chasles (V := R_CompleteNormedModule)
                              k2 (- T) S T
                              (ex_RInt_cont_R _ _ _ (fun w _ => Hk2_c w))
                              (ex_RInt_cont_R _ _ _ (fun w _ => Hk2_c w))).
                assert (Hle_l : RInt ku (- T) (- S) <=
                                sqrt (a1 / PI) * RInt k2 (- T) (- S)).
                { replace (sqrt (a1 / PI) * RInt k2 (- T) (- S))
                    with (RInt (fun w => sqrt (a1 / PI) * k2 w) (- T) (- S))
                    by exact (is_RInt_unique _ _ _ _
                        (is_RInt_scal (V := R_NormedModule) k2 (- T) (- S)
                           (sqrt (a1 / PI)) _
                           (RInt_correct_R _ _ _
                              (ex_RInt_cont_R _ _ _ (fun w _ => Hk2_c w))))).
                  apply RInt_le;
                    [lra | apply ex_RInt_cont_R; intros w _; apply Hku_c
                    | apply ex_RInt_cont_R; intros w _;
                      apply continuous_Rmult;
                        [apply continuous_const | apply Hk2_c]
                    | intros w _; unfold ku, k2;
                      change (gaussian_kernel a2 (v - w) *
                              gaussian_kernel a1 (w - u) <=
                              sqrt (a1 / PI) * gaussian_kernel a2 (v - w));
                      pose proof (gaussian_kernel_le_peak a1 (w - u) Ha1);
                      pose proof (gaussian_kernel_pos a2 (v - w) Ha2);
                      pose proof (Rle_abs (gaussian_kernel a1 (w - u))); nra]. }
                assert (Hle_r : RInt ku S T <=
                                sqrt (a1 / PI) * RInt k2 S T).
                { replace (sqrt (a1 / PI) * RInt k2 S T)
                    with (RInt (fun w => sqrt (a1 / PI) * k2 w) S T)
                    by exact (is_RInt_unique _ _ _ _
                        (is_RInt_scal (V := R_NormedModule) k2 S T
                           (sqrt (a1 / PI)) _
                           (RInt_correct_R _ _ _
                              (ex_RInt_cont_R _ _ _ (fun w _ => Hk2_c w))))).
                  apply RInt_le;
                    [lra | apply ex_RInt_cont_R; intros w _; apply Hku_c
                    | apply ex_RInt_cont_R; intros w _;
                      apply continuous_Rmult;
                        [apply continuous_const | apply Hk2_c]
                    | intros w _; unfold ku, k2;
                      change (gaussian_kernel a2 (v - w) *
                              gaussian_kernel a1 (w - u) <=
                              sqrt (a1 / PI) * gaussian_kernel a2 (v - w));
                      pose proof (gaussian_kernel_le_peak a1 (w - u) Ha1);
                      pose proof (gaussian_kernel_pos a2 (v - w) Ha2);
                      pose proof (Rle_abs (gaussian_kernel a1 (w - u))); nra]. }
                apply Rabs_def2 in Hbz1. apply Rabs_def2 in Hbz2.
                assert (Hsp : sqrt (a1 / PI) *
                              (eps' / (2 * (sqrt (a1 / PI) + 1))) <
                              eps' / 2).
                { pose proof (sqrt_pos (a1 / PI)).
                  apply (Rmult_lt_reg_r (2 * (sqrt (a1 / PI) + 1)));
                    [lra |].
                  replace (sqrt (a1 / PI) *
                           (eps' / (2 * (sqrt (a1 / PI) + 1))) *
                           (2 * (sqrt (a1 / PI) + 1)))
                    with (sqrt (a1 / PI) * eps') by (field; lra).
                  replace (eps' / 2 * (2 * (sqrt (a1 / PI) + 1)))
                    with ((sqrt (a1 / PI) + 1) * eps') by (field; lra).
                  nra. }
                assert (Hku_eq : RInt ku (- S) S =
                                 RInt (fun w => gaussian_kernel a2 (v - w) *
                                                gaussian_kernel a1 (w - u))
                                      (- S) S) by reflexivity.
                assert (Hk2_eq : RInt k2 (- S) S =
                                 RInt (fun w => gaussian_kernel a2 (v - w))
                                      (- S) S) by reflexivity.
                assert (Hstep1 :
                  gaussian_kernel aeff (v - u) - RInt ku (- S) S <=
                  eps' / 2 + (RInt ku (- T) (- S) + RInt ku S T)) by lra.
                assert (Hstep2 :
                  RInt ku (- T) (- S) + RInt ku S T <=
                  sqrt (a1 / PI) * (RInt k2 (- T) (- S) + RInt k2 S T))
                  by lra.
                assert (Hstep3 :
                  RInt k2 (- T) (- S) + RInt k2 S T <=
                  1 - RInt k2 (- S) S + eps' / (2 * (sqrt (a1 / PI) + 1)))
                  by lra.
                pose proof (sqrt_pos (a1 / PI)).
                assert (Hstep4 :
                  sqrt (a1 / PI) * (RInt k2 (- T) (- S) + RInt k2 S T) <=
                  sqrt (a1 / PI) * (1 - RInt k2 (- S) S) +
                  sqrt (a1 / PI) * (eps' / (2 * (sqrt (a1 / PI) + 1))))
                  by (rewrite <- Rmult_plus_distr_l;
                      apply Rmult_le_compat_l; [lra | exact Hstep3]).
                lra. }
              eapply Rle_trans; [exact Hdiff_le |].
              apply Rmult_le_compat_l; [apply sqrt_pos | exact Htail_S].
            + eapply Rle_trans; [exact (Hbound u) |].
              apply Rmult_le_compat_l; [lra | nra].
          - exact (RInt_correct_R _ _ _
                     (ex_RInt_cont_R _ _ _ (fun u _ => HD_cont u))).
          - exact (is_RInt_const (- R1) R1 _). }
        change (Rabs (RInt D (- R1) R1) <=
                (R1 - (- R1)) *
                (sqrt (a1 / PI) * (e4 / (2 * C1)) *
                 (M * (1 + R1 * R1)))) in Hbd_c.
        eapply Rle_lt_trans; [exact Hbd_c |].
        apply (Rmult_lt_reg_r (2 * C1)); [lra |].
        replace ((R1 - (- R1)) *
                 (sqrt (a1 / PI) * (e4 / (2 * C1)) * (M * (1 + R1 * R1))) *
                 (2 * C1))
          with (2 * R1 * M * (1 + R1 * R1) * sqrt (a1 / PI) * e4)
          by (field; lra).
        replace (e4 / 2 * (2 * C1)) with (C1 * e4) by (field; lra).
        unfold C1. nra. }
      lra. }
    apply Rabs_def2 in HbyS. apply Rabs_def2 in HbyE.
    replace (gaussian_conv a2 (gaussian_conv a1 f) v - gaussian_conv aeff f v)
      with ((gaussian_conv a2 (gaussian_conv a1 f) v - yS) + (yS - J1) +
            (J2 - yE) + (yE - gaussian_conv aeff f v)) by lra.
    eapply Rle_lt_trans; [apply Rabs_triang |].
    eapply Rle_lt_trans;
      [apply Rplus_le_compat_r; apply Rabs_triang |].
    eapply Rle_lt_trans;
      [apply Rplus_le_compat_r; apply Rplus_le_compat_r; apply Rabs_triang |].
    assert (Ha1_lt : Rabs (gaussian_conv a2 (gaussian_conv a1 f) v - yS) < e4)
      by (apply Rabs_def1; lra).
    assert (Ha4_lt : Rabs (yE - gaussian_conv aeff f v) < e4 / 2)
      by (apply Rabs_def1; lra).
    unfold e4 in *. lra. }
  apply Rle_antisym.
  - apply le_epsilon. intros eps Heps.
    specialize (Hdiff eps Heps). apply Rabs_def2 in Hdiff. lra.
  - apply le_epsilon. intros eps Heps.
    specialize (Hdiff eps Heps). apply Rabs_def2 in Hdiff. lra.
Qed.

(* - odd rate lift and sigma1 semigroup section                             - *)

Lemma odd_rate_odd :
  forall sigma u, odd_rate sigma (- u) = - odd_rate sigma u.
Proof.
  intros sigma u. unfold odd_rate.
  destruct (Rlt_dec 0 (- u)) as [H1 | H1];
  destruct (Rlt_dec (- u) 0) as [H2 | H2];
  destruct (Rlt_dec 0 u) as [H3 | H3];
  destruct (Rlt_dec u 0) as [H4 | H4];
  try (exfalso; lra).
  - replace ((- u) * (- u)) with (u * u) by ring. ring.
  - replace ((- u) * (- u)) with (u * u) by ring. ring.
  - ring.
Qed.

Lemma odd_rate_admissible_props :
  forall sigma,
    sigma_admissible sigma ->
    (forall u, continuous (odd_rate sigma) u) /\
    exists M, M >= 0 /\ forall u, Rabs (odd_rate sigma u) <= M * (1 + u * u).
Proof.
  intros sigma [Hcont [M [HM Hbd]]].
  assert (Hbound : forall u, Rabs (odd_rate sigma u) <= 2 * M * (1 + u * u)).
  { intro u. unfold odd_rate.
    destruct (Rlt_dec 0 u) as [Hp | Hnp].
    - rewrite Rabs_mult, (Rabs_right (u * u)) by nra.
      assert (Hsu := Hbd (u * u) ltac:(nra)).
      rewrite sqrt_square in Hsu by lra.
      assert (H1 : u * u * (M * (1 + / u)) = M * (u * u + u))
        by (field; lra).
      eapply Rle_trans; [apply Rmult_le_compat_l; [nra | exact Hsu] |].
      rewrite H1.
      assert (Hu_le : u <= 1 + u * u) by nra.
      assert (Hsq : 0 <= u * u) by nra.
      replace (2 * M * (1 + u * u)) with (M * (2 * (1 + u * u))) by ring.
      apply Rmult_le_compat_l; [lra | lra].
    - destruct (Rlt_dec u 0) as [Hn | Hnn].
      + rewrite Rabs_Ropp, Rabs_mult, (Rabs_right (u * u)) by nra.
        assert (Hsu := Hbd (u * u) ltac:(nra)).
        replace (u * u) with ((- u) * (- u)) in Hsu by ring.
        rewrite sqrt_square in Hsu by lra.
        replace ((- u) * (- u)) with (u * u) in Hsu by ring.
        assert (H1 : u * u * (M * (1 + / (- u))) = M * (u * u - u))
          by (field; lra).
        eapply Rle_trans; [apply Rmult_le_compat_l; [nra | exact Hsu] |].
        rewrite H1.
        assert (Hmu_le : - u <= 1 + u * u) by nra.
        assert (Hsq : 0 <= u * u) by nra.
        replace (2 * M * (1 + u * u)) with (M * (2 * (1 + u * u))) by ring.
        apply Rmult_le_compat_l; [lra | lra].
      + rewrite Rabs_R0.
        assert (Hsq : 0 <= u * u)
          by (pose proof (Rle_0_sqr u); unfold Rsqr in H; lra).
        nra. }
  split.
  - intro u.
    destruct (Rlt_dec 0 u) as [Hp | Hnp].
    + apply (continuous_ext_loc (odd_rate sigma)
                                (fun t => t * t * sigma (t * t)) u).
      * exists (mkposreal u Hp). intros t Ht.
        change (Rabs (t - u) < u) in Ht. apply Rabs_def2 in Ht.
        unfold odd_rate. destruct (Rlt_dec 0 t); [reflexivity | exfalso; lra].
      * apply continuous_Rmult;
          [apply continuous_Rmult; apply continuous_id |].
        apply (continuous_comp (fun t => t * t) sigma u);
          [apply continuous_Rmult; apply continuous_id
          | apply Hcont; nra].
    + destruct (Rlt_dec u 0) as [Hn | Hnn].
      * apply (continuous_ext_loc (odd_rate sigma)
                                  (fun t => - (t * t * sigma (t * t))) u).
        -- assert (Hmu : 0 < - u) by lra.
           exists (mkposreal (- u) Hmu). intros t Ht.
           change (Rabs (t - u) < - u) in Ht. apply Rabs_def2 in Ht.
           unfold odd_rate.
           destruct (Rlt_dec 0 t); [exfalso; lra |].
           destruct (Rlt_dec t 0); [reflexivity | exfalso; lra].
        -- apply continuous_Ropp, continuous_Rmult;
             [apply continuous_Rmult; apply continuous_id |].
           apply (continuous_comp (fun t => t * t) sigma u);
             [apply continuous_Rmult; apply continuous_id
             | apply Hcont; nra].
      * assert (Hu0 : u = 0) by lra. subst u.
        intros U HU. destruct HU as [eps HU].
        assert (Heps : 0 < eps) by exact (cond_pos eps).
        set (del := Rmin 1 (eps / (4 * M + 1))).
        assert (Hdel : 0 < del).
        { apply Rmin_glb_lt; [exact Rlt_0_1 |].
          unfold Rdiv. apply Rmult_lt_0_compat;
            [exact Heps | apply Rinv_0_lt_compat; lra]. }
        exists (mkposreal del Hdel). intros t Ht. apply HU.
        change (Rabs (t - 0) < del) in Ht.
        rewrite Rminus_0_r in Ht.
        assert (Ht1 : Rabs t <= 1)
          by (eapply Rle_trans; [left; exact Ht | apply Rmin_l]).
        assert (Ht_del : Rabs t < eps / (4 * M + 1))
          by (eapply Rlt_le_trans; [exact Ht | apply Rmin_r]).
        change (Rabs (odd_rate sigma t - odd_rate sigma 0) < eps).
        assert (Ho0 : odd_rate sigma 0 = 0).
        { unfold odd_rate.
          destruct (Rlt_dec 0 0); [exfalso; lra |].
          destruct (Rlt_dec 0 0); [exfalso; lra | reflexivity]. }
        rewrite Ho0, Rminus_0_r.
        assert (Hle_t : Rabs (odd_rate sigma t) <= 4 * M * Rabs t).
        { unfold odd_rate.
          destruct (Rlt_dec 0 t) as [Htp | Htnp].
          - rewrite Rabs_mult, (Rabs_right (t * t)) by nra.
            assert (Hst := Hbd (t * t) ltac:(nra)).
            rewrite sqrt_square in Hst by lra.
            rewrite (Rabs_right t) in Ht1 |- * by lra.
            eapply Rle_trans;
              [apply Rmult_le_compat_l; [nra | exact Hst] |].
            replace (t * t * (M * (1 + / t))) with (M * (t * t + t))
              by (field; lra).
            assert (t * t <= t) by nra.
            nra.
          - destruct (Rlt_dec t 0) as [Htn | Htnn].
            + rewrite Rabs_Ropp, Rabs_mult, (Rabs_right (t * t)) by nra.
              assert (Hst := Hbd (t * t) ltac:(nra)).
              replace (t * t) with ((- t) * (- t)) in Hst by ring.
              rewrite sqrt_square in Hst by lra.
              replace ((- t) * (- t)) with (t * t) in Hst by ring.
              rewrite (Rabs_left t) in Ht1 |- * by lra.
              eapply Rle_trans;
                [apply Rmult_le_compat_l; [nra | exact Hst] |].
              replace (t * t * (M * (1 + / (- t)))) with (M * (t * t - t))
                by (field; lra).
              assert (t * t <= - t) by nra.
              nra.
            + rewrite Rabs_R0. apply Rmult_le_pos; [lra | apply Rabs_pos]. }
        eapply Rle_lt_trans; [exact Hle_t |].
        assert (Hmul : Rabs t * (4 * M + 1) < eps).
        { apply (Rmult_lt_reg_r (/ (4 * M + 1)));
            [apply Rinv_0_lt_compat; lra |].
          replace (Rabs t * (4 * M + 1) * / (4 * M + 1)) with (Rabs t)
            by (field; lra).
          exact Ht_del. }
        pose proof (Rabs_pos t). nra.
  - exists (2 * M). split; [lra | exact Hbound].
Qed.

Lemma gaussian_conv_odd :
  forall alpha (f : R -> R),
    alpha > 0 ->
    (forall u, f (- u) = - f u) ->
    (forall u, continuous f u) ->
    (exists M, M >= 0 /\ forall u, Rabs (f u) <= M * (1 + u * u)) ->
    forall v, gaussian_conv alpha f (- v) = - gaussian_conv alpha f v.
Proof.
  intros alpha f Ha Hodd Hf [M [HM Hbd]] v.
  destruct (gaussian_conv_ex_and_cont alpha f M Ha HM Hf Hbd) as [Hex _].
  assert (H1 := RInt_gen_correct _ (Hex v)).
  assert (H2 : is_RInt_gen (fun u => gaussian_kernel alpha (- v - u) * f u)
                           (Rbar_locally m_infty) (Rbar_locally p_infty)
                           (- gaussian_conv alpha f v)).
  { assert (Hopp := is_RInt_gen_opp (V := R_NormedModule)
                      (fun u => gaussian_kernel alpha (v - u) * f u)
                      (gaussian_conv alpha f v) H1).
    assert (Hsc : is_RInt_gen
      (fun u => - (gaussian_kernel alpha (v - (- u)) * f (- u)))
      (Rbar_locally m_infty) (Rbar_locally p_infty)
      (- gaussian_conv alpha f v)).
    { (* substitute u -> -u on (-inf, inf) *)
      intros U HU.
      destruct (Hopp U HU) as [P Q HP HQ HPQ].
      destruct HP as [A HA]. destruct HQ as [B HB].
      exists (fun a => B < - a) (fun b => - b < A).
      - exists (- B). intros a Ha'. lra.
      - exists (- A). intros b Hb'. lra.
      - intros a b Ha' Hb'.
        destruct (HPQ (- b) (- a) (HA _ Hb') (HB _ Ha')) as [y [Hy HUy]].
        exists y. split; [| exact HUy].
        assert (Hsw : is_RInt
                        (fun u => opp (gaussian_kernel alpha (v - u) * f u))
                        (- a) (- b) (- y))
          by exact (is_RInt_swap _ (- a) (- b) y Hy).
        assert (Hcl := is_RInt_comp_lin
                         (fun u => opp (gaussian_kernel alpha (v - u) * f u))
                         (-1) 0 a b (- y)).
        replace ((-1) * a + 0) with (- a) in Hcl by ring.
        replace ((-1) * b + 0) with (- b) in Hcl by ring.
        specialize (Hcl Hsw).
        apply is_RInt_opp in Hcl. rewrite Ropp_involutive in Hcl.
        eapply is_RInt_ext; [| exact Hcl].
        intros x _.
        change (opp (scal (-1) (opp (gaussian_kernel alpha (v - (-1 * x + 0)) *
                                     f (-1 * x + 0)))) =
                - (gaussian_kernel alpha (v - - x) * f (- x))).
        eapply eq_trans; [exact (scal_neg1_opp _) |].
        replace (-1 * x + 0) with (- x) by ring.
        reflexivity. }
    eapply is_RInt_gen_ext; [| exact Hsc].
    apply filter_forall. intros ab u _.
    rewrite Hodd. unfold gaussian_kernel.
    replace (- v - u) with (- (v - - u)) by ring.
    replace (- alpha * - (v - - u) * - (v - - u))
      with (- alpha * (v - - u) * (v - - u)) by ring.
    set (E0 := exp (- alpha * (v - - u) * (v - - u))).
    set (S0 := sqrt (alpha / PI)).
    change (- (S0 * E0 * - f u) = S0 * E0 * f u).
    ring. }
  exact (@is_RInt_gen_unique R_CompleteNormedModule _ _ _ _ _ _ H2).
Qed.

Lemma sigma1_eq_gaussian_conv :
  forall alpha sigma E,
    alpha > 0 ->
    E > 0 ->
    sigma_admissible sigma ->
    E * sigma1_broaden alpha sigma E =
    gaussian_conv alpha (odd_rate sigma) (sqrt E).
Proof.
  intros alpha sigma E Ha HE Hadm.
  destruct (odd_rate_admissible_props sigma Hadm) as [Hf_cont [M [HM Hbd]]].
  destruct (gaussian_conv_ex_and_cont alpha (odd_rate sigma) M Ha HM
              Hf_cont Hbd) as [Hex _].
  set (v := sqrt E).
  assert (Hv_pos : 0 < v) by (apply sqrt_lt_R0; exact HE).
  assert (Hv_sq : v * v = E) by (apply sqrt_sqrt; lra).
  set (g := fun u => gaussian_kernel alpha (v - u) * odd_rate sigma u).
  assert (Hg_cont : forall u, continuous g u).
  { intro u. unfold g. apply continuous_Rmult; [| apply Hf_cont].
    apply (continuous_comp (fun u' => v - u') (gaussian_kernel alpha) u);
      [apply continuous_Rminus; [apply continuous_const | apply continuous_id]
      | apply continuous_gaussian_kernel]. }
  assert (Hg_fold : is_RInt_gen (fun u => g u + g (- u))
                      (at_point 0) (Rbar_locally p_infty)
                      (gaussian_conv alpha (odd_rate sigma) v)).
  { exact (is_RInt_gen_odd_fold g _ Hg_cont (RInt_gen_correct _ (Hex v))). }
  assert (Hsc_u : is_RInt_gen
    (fun x => / sqrt alpha * (g (x / sqrt alpha) + g (- (x / sqrt alpha))))
    (at_point 0) (Rbar_locally p_infty)
    (gaussian_conv alpha (odd_rate sigma) v)).
  { intros U HU.
    destruct (Hg_fold U HU) as [P Q HP HQ HPQ].
    destruct HQ as [B HB].
    set (sa := sqrt alpha).
    assert (Hsa : 0 < sa) by (apply sqrt_lt_R0; exact Ha).
    exists (fun a => a = 0) (fun b => B * sa < b).
    - reflexivity.
    - exists (B * sa). intros b Hb. exact Hb.
    - intros a b Ha0 Hb. subst a.
      assert (Hbsa : B < b / sa).
      { apply (Rmult_lt_reg_r sa); [exact Hsa |].
        replace (b / sa * sa) with b by (field; lra). exact Hb. }
      destruct (HPQ 0 (b / sa) HP (HB _ Hbsa)) as [w [Hw HUw]].
      exists w. split; [| exact HUw].
      assert (Hcl := is_RInt_comp_lin
                       (fun u => g u + g (- u)) (/ sa) 0 0 b w).
      replace (/ sa * 0 + 0) with 0 in Hcl by ring.
      replace (/ sa * b + 0) with (b / sa) in Hcl by (unfold Rdiv; ring).
      specialize (Hcl Hw).
      eapply is_RInt_ext; [| exact Hcl].
      intros x _.
      change (/ sa * (g (/ sa * x + 0) + g (- (/ sa * x + 0))) =
              / sa * (g (x / sa) + g (- (x / sa)))).
      replace (/ sa * x + 0) with (x / sa) by (unfold Rdiv; ring).
      reflexivity. }
  assert (HdivE := is_RInt_gen_scal (V := R_NormedModule)
                     _ (/ E) (gaussian_conv alpha (odd_rate sigma) v) Hsc_u).
  change (is_RInt_gen
            (fun x => / E * (/ sqrt alpha *
                             (g (x / sqrt alpha) + g (- (x / sqrt alpha)))))
            (at_point 0) (Rbar_locally p_infty)
            (/ E * gaussian_conv alpha (odd_rate sigma) v)) in HdivE.
  assert (Hfin :
    is_RInt_gen (fun x => doppler_kernel (sqrt (alpha * E)) x *
                          sigma (x * x / alpha))
                (at_point 0) (Rbar_locally p_infty)
                (/ E * gaussian_conv alpha (odd_rate sigma) v)).
  { eapply is_RInt_gen_ext; [| exact HdivE].
    exists (fun a => a = 0) (fun b => 0 < b).
    - reflexivity.
    - exists 0. intros b Hb. exact Hb.
    - intros a b Ha0 Hb x Hx. subst a. simpl in Hx.
      rewrite Rmin_left, Rmax_right in Hx by lra.
      assert (Hxpos : 0 < x) by lra.
      set (sa := sqrt alpha).
      assert (Hsa_pos : 0 < sa) by (apply sqrt_lt_R0; exact Ha).
      assert (Hsa_sq : sa * sa = alpha) by (apply sqrt_sqrt; lra).
      unfold g, odd_rate, doppler_kernel, gaussian_kernel.
      destruct (Rlt_dec 0 (x / sa)) as [_ | Hno];
        [| exfalso; apply Hno; apply Rdiv_lt_0_compat; lra].
      destruct (Rlt_dec 0 (- (x / sa))) as [Hno | _];
        [exfalso; assert (0 < x / sa) by (apply Rdiv_lt_0_compat; lra); lra |].
      destruct (Rlt_dec (- (x / sa)) 0) as [_ | Hno];
        [| exfalso; assert (0 < x / sa) by (apply Rdiv_lt_0_compat; lra); lra].
      rewrite sqrt_sqrt by nra.
      assert (Hy_eq : sqrt (alpha * E) = sa * v)
        by (unfold sa, v; apply sqrt_mult; lra).
      rewrite Hy_eq.
      assert (Hu_sq : x / sa * (x / sa) = x * x / alpha).
      { replace (x / sa * (x / sa)) with (x * x / (sa * sa)) by (field; lra).
        rewrite Hsa_sq. reflexivity. }
      assert (Hnu_sq : - (x / sa) * - (x / sa) = x * x / alpha).
      { replace (- (x / sa) * - (x / sa)) with (x / sa * (x / sa)) by ring.
        exact Hu_sq. }
      rewrite Hu_sq, Hnu_sq.
      assert (He1 : - alpha * (v - x / sa) * (v - x / sa) =
                    - (x - sa * v) * (x - sa * v)).
      { rewrite <- Hsa_sq. field. lra. }
      assert (He2 : - alpha * (v - - (x / sa)) * (v - - (x / sa)) =
                    - (x + sa * v) * (x + sa * v)).
      { rewrite <- Hsa_sq. field. lra. }
      rewrite He1, He2.
      assert (Hpref : sqrt (alpha / PI) / sa = / sqrt PI).
      { rewrite sqrt_div by (try lra; try exact PI_RGT_0).
        fold sa. field. split; [pose proof sqrt_PI_pos; lra | lra]. }
      change (/ E * (/ sa *
              (sqrt (alpha / PI) * exp (- (x - sa * v) * (x - sa * v)) *
               (x * x / alpha * sigma (x * x / alpha)) +
               sqrt (alpha / PI) * exp (- (x + sa * v) * (x + sa * v)) *
               - (x * x / alpha * sigma (x * x / alpha)))) =
              x * x / (alpha * E * sqrt PI) *
              (exp (- (x - sa * v) * (x - sa * v)) -
               exp (- (x + sa * v) * (x + sa * v))) *
              sigma (x * x / alpha)).
      replace (/ E * (/ sa *
              (sqrt (alpha / PI) * exp (- (x - sa * v) * (x - sa * v)) *
               (x * x / alpha * sigma (x * x / alpha)) +
               sqrt (alpha / PI) * exp (- (x + sa * v) * (x + sa * v)) *
               - (x * x / alpha * sigma (x * x / alpha)))))
        with ((sqrt (alpha / PI) / sa) *
              (x * x / (alpha * E) *
               (exp (- (x - sa * v) * (x - sa * v)) -
                exp (- (x + sa * v) * (x + sa * v))) *
               sigma (x * x / alpha))) by (field; split; lra).
      rewrite Hpref.
      assert (Hsp : sqrt PI <> 0) by (pose proof sqrt_PI_pos; lra).
      field. split; [exact Hsp | split; lra]. }
  unfold sigma1_broaden.
  rewrite (@is_RInt_gen_unique R_CompleteNormedModule _ _ _ _ _ _ Hfin).
  field. lra.
Qed.

Theorem sigma1_semigroup_composition :
  forall a1 a2 sigma E,
    a1 > 0 ->
    a2 > 0 ->
    E > 0 ->
    sigma_admissible sigma ->
    sigma1_broaden a2 (sigma1_broaden a1 sigma) E =
    sigma1_broaden (1 / (1 / a1 + 1 / a2)) sigma E.
Proof.
  intros a1 a2 sigma E Ha1 Ha2 HE Hadm.
  set (aeff := 1 / (1 / a1 + 1 / a2)).
  assert (Haeff : aeff > 0).
  { unfold aeff. apply Rdiv_lt_0_compat; [lra |].
    apply Rplus_lt_0_compat; apply Rdiv_lt_0_compat; lra. }
  destruct (odd_rate_admissible_props sigma Hadm) as [Hf_cont [M [HM Hbd]]].
  assert (Hgc_cont : forall w, continuous (gaussian_conv a1 (odd_rate sigma)) w)
    by exact (gaussian_conv_cont a1 (odd_rate sigma) M Ha1 HM Hf_cont Hbd).
  assert (Hgc_odd : forall w,
    gaussian_conv a1 (odd_rate sigma) (- w) =
    - gaussian_conv a1 (odd_rate sigma) w)
    by exact (gaussian_conv_odd a1 (odd_rate sigma) Ha1 (odd_rate_odd sigma)
                Hf_cont (ex_intro _ M (conj HM Hbd))).
  destruct (gaussian_conv_ex_and_cont a1 (odd_rate sigma) M Ha1 HM Hf_cont Hbd)
    as [_ Hgc_bd].
  assert (Hlift_eq : forall u,
    odd_rate (sigma1_broaden a1 sigma) u =
    gaussian_conv a1 (odd_rate sigma) u).
  { intro u. unfold odd_rate at 1.
    destruct (Rlt_dec 0 u) as [Hp | Hnp].
    - assert (H
      := sigma1_eq_gaussian_conv a1 sigma (u * u) Ha1 ltac:(nra) Hadm).
      rewrite sqrt_square in H by lra. exact H.
    - destruct (Rlt_dec u 0) as [Hn | Hnn].
      + assert (H
        := sigma1_eq_gaussian_conv a1 sigma (u * u) Ha1 ltac:(nra) Hadm).
        replace (u * u) with ((- u) * (- u)) in H by ring.
        rewrite sqrt_square in H by lra.
        replace ((- u) * (- u)) with (u * u) in H by ring.
        rewrite H, Hgc_odd. ring.
      + assert (Hu0 : u = 0) by lra. subst u.
        pose proof (Hgc_odd 0). replace (- 0) with 0 in H by ring. lra. }
  assert (H1_eq : E * sigma1_broaden a2 (sigma1_broaden a1 sigma) E =
                  gaussian_conv a2 (gaussian_conv a1 (odd_rate sigma)) (sqrt
                    E)).
  { set (v := sqrt E).
    assert (Hv_pos : 0 < v) by (apply sqrt_lt_R0; exact HE).
    assert (Hv_sq : v * v = E) by (apply sqrt_sqrt; lra).
    set (M1 := M * (1 + / (2 * a1))).
    assert (HM1 : M1 >= 0).
  { unfold M1. apply Rle_ge, Rmult_le_pos; [lra |].
    assert (0 <= / (2 * a1)) by (left; apply Rinv_0_lt_compat; lra). lra. }
    assert (Hb1' : forall w,
      Rabs (gaussian_conv a1 (odd_rate sigma) w) <= M1 * (1 + w * w)).
    { intro w. eapply Rle_trans; [exact (Hgc_bd w) |].
      unfold M1. assert (0 <= / (2 * a1))
        by (left; apply Rinv_0_lt_compat; lra).
      assert (0 <= w * w)
        by (pose proof (Rle_0_sqr w); unfold Rsqr in *; lra).
      replace (M * (1 + / (2 * a1)) * (1 + w * w))
        with (M * (1 + w * w + / (2 * a1)) + M * / (2 * a1) * (w * w)) by ring.
      assert (0 <= M * / (2 * a1) * (w * w))
        by (repeat (apply Rmult_le_pos; try lra)).
      lra. }
    destruct (gaussian_conv_ex_and_cont a2 (gaussian_conv a1 (odd_rate sigma))
                M1 Ha2 HM1 Hgc_cont Hb1') as [Hex2 _].
    set (g2 := fun u => gaussian_kernel a2 (v - u) *
                        gaussian_conv a1 (odd_rate sigma) u).
    assert (Hg2_cont : forall u, continuous g2 u).
    { intro u. unfold g2. apply continuous_Rmult; [| apply Hgc_cont].
      apply (continuous_comp (fun u' => v - u') (gaussian_kernel a2) u);
        [apply continuous_Rminus; [apply continuous_const | apply continuous_id]
        | apply continuous_gaussian_kernel]. }
    assert (Hg2_fold := is_RInt_gen_odd_fold g2 _ Hg2_cont
                          (RInt_gen_correct _ (Hex2 v))).
    assert (Hsc_u : is_RInt_gen
      (fun x => / sqrt a2 * (g2 (x / sqrt a2) + g2 (- (x / sqrt a2))))
      (at_point 0) (Rbar_locally p_infty)
      (gaussian_conv a2 (gaussian_conv a1 (odd_rate sigma)) v)).
    { intros U HU.
      destruct (Hg2_fold U HU) as [P Q HP HQ HPQ].
      destruct HQ as [B HB].
      set (sa := sqrt a2).
      assert (Hsa : 0 < sa) by (apply sqrt_lt_R0; exact Ha2).
      exists (fun a => a = 0) (fun b => B * sa < b).
      - reflexivity.
      - exists (B * sa). intros b Hb. exact Hb.
      - intros a b Ha0 Hb. subst a.
        assert (Hbsa : B < b / sa).
        { apply (Rmult_lt_reg_r sa); [exact Hsa |].
          replace (b / sa * sa) with b by (field; lra). exact Hb. }
        destruct (HPQ 0 (b / sa) HP (HB _ Hbsa)) as [w [Hw HUw]].
        exists w. split; [| exact HUw].
        assert (Hcl := is_RInt_comp_lin
                         (fun u => g2 u + g2 (- u)) (/ sa) 0 0 b w).
        replace (/ sa * 0 + 0) with 0 in Hcl by ring.
        replace (/ sa * b + 0) with (b / sa) in Hcl by (unfold Rdiv; ring).
        specialize (Hcl Hw).
        eapply is_RInt_ext; [| exact Hcl].
        intros x _.
        change (/ sa * (g2 (/ sa * x + 0) + g2 (- (/ sa * x + 0))) =
                / sa * (g2 (x / sa) + g2 (- (x / sa)))).
        replace (/ sa * x + 0) with (x / sa) by (unfold Rdiv; ring).
        reflexivity. }
    assert (HdivE := is_RInt_gen_scal (V := R_NormedModule)
                       _ (/ E) _ Hsc_u).
    change (is_RInt_gen
              (fun x => / E * (/ sqrt a2 *
                               (g2 (x / sqrt a2) + g2 (- (x / sqrt a2)))))
              (at_point 0) (Rbar_locally p_infty)
              (/ E * gaussian_conv a2 (gaussian_conv a1 (odd_rate sigma)) v))
      in HdivE.
    assert (Hfin :
      is_RInt_gen (fun x => doppler_kernel (sqrt (a2 * E)) x *
                            sigma1_broaden a1 sigma (x * x / a2))
                  (at_point 0) (Rbar_locally p_infty)
                  (/ E * gaussian_conv a2 (gaussian_conv a1 (odd_rate sigma))
                    v)).
    { eapply is_RInt_gen_ext; [| exact HdivE].
      exists (fun a => a = 0) (fun b => 0 < b).
      - reflexivity.
      - exists 0. intros b Hb. exact Hb.
      - intros a b Ha0 Hb x Hx. subst a. simpl in Hx.
        rewrite Rmin_left, Rmax_right in Hx by lra.
        assert (Hxpos : 0 < x) by lra.
        set (sa := sqrt a2).
        assert (Hsa_pos : 0 < sa) by (apply sqrt_lt_R0; exact Ha2).
        assert (Hsa_sq : sa * sa = a2) by (apply sqrt_sqrt; lra).
        unfold g2. rewrite <- !Hlift_eq. unfold odd_rate, doppler_kernel,
          gaussian_kernel.
        destruct (Rlt_dec 0 (x / sa)) as [_ | Hno];
          [| exfalso; apply Hno; apply Rdiv_lt_0_compat; lra].
        destruct (Rlt_dec 0 (- (x / sa))) as [Hno | _];
          [exfalso; assert (0 < x / sa)
            by (apply Rdiv_lt_0_compat; lra); lra |].
        destruct (Rlt_dec (- (x / sa)) 0) as [_ | Hno];
          [| exfalso; assert (0 < x / sa)
            by (apply Rdiv_lt_0_compat; lra); lra].
        rewrite sqrt_sqrt by nra.
        assert (Hy_eq : sqrt (a2 * E) = sa * v)
          by (unfold sa, v; apply sqrt_mult; lra).
        rewrite Hy_eq.
        assert (Hu_sq : x / sa * (x / sa) = x * x / a2).
        { replace (x / sa * (x / sa)) with (x * x / (sa * sa)) by (field; lra).
          rewrite Hsa_sq. reflexivity. }
        assert (Hnu_sq : - (x / sa) * - (x / sa) = x * x / a2).
        { replace (- (x / sa) * - (x / sa)) with (x / sa * (x / sa)) by ring.
          exact Hu_sq. }
        rewrite Hu_sq, Hnu_sq.
        assert (He1 : - a2 * (v - x / sa) * (v - x / sa) =
                      - (x - sa * v) * (x - sa * v)).
        { rewrite <- Hsa_sq. field. lra. }
        assert (He2 : - a2 * (v - - (x / sa)) * (v - - (x / sa)) =
                      - (x + sa * v) * (x + sa * v)).
        { rewrite <- Hsa_sq. field. lra. }
        rewrite He1, He2.
        assert (Hpref : sqrt (a2 / PI) / sa = / sqrt PI).
        { rewrite sqrt_div by (try lra; try exact PI_RGT_0).
          fold sa. field. split; [pose proof sqrt_PI_pos; lra | lra]. }
        change (/ E * (/ sa *
                (sqrt (a2 / PI) * exp (- (x - sa * v) * (x - sa * v)) *
                 (x * x / a2 * sigma1_broaden a1 sigma (x * x / a2)) +
                 sqrt (a2 / PI) * exp (- (x + sa * v) * (x + sa * v)) *
                 - (x * x / a2 * sigma1_broaden a1 sigma (x * x / a2)))) =
                x * x / (a2 * E * sqrt PI) *
                (exp (- (x - sa * v) * (x - sa * v)) -
                 exp (- (x + sa * v) * (x + sa * v))) *
                sigma1_broaden a1 sigma (x * x / a2)).
        replace (/ E * (/ sa *
                (sqrt (a2 / PI) * exp (- (x - sa * v) * (x - sa * v)) *
                 (x * x / a2 * sigma1_broaden a1 sigma (x * x / a2)) +
                 sqrt (a2 / PI) * exp (- (x + sa * v) * (x + sa * v)) *
                 - (x * x / a2 * sigma1_broaden a1 sigma (x * x / a2)))))
          with ((sqrt (a2 / PI) / sa) *
                (x * x / (a2 * E) *
                 (exp (- (x - sa * v) * (x - sa * v)) -
                  exp (- (x + sa * v) * (x + sa * v))) *
                 sigma1_broaden a1 sigma (x * x / a2))) by (field; split; lra).
        rewrite Hpref.
        assert (Hsp : sqrt PI <> 0) by (pose proof sqrt_PI_pos; lra).
        field. split; [exact Hsp | split; lra]. }
    unfold sigma1_broaden at 1.
    rewrite (@is_RInt_gen_unique R_CompleteNormedModule _ _ _ _ _ _ Hfin).
    field. lra. }
  assert (H2_eq := sigma1_eq_gaussian_conv aeff sigma E Haeff HE Hadm).
  assert (Hsem := gaussian_conv_semigroup a1 a2 (odd_rate sigma) M (sqrt E)
                    Ha1 Ha2 HM Hf_cont Hbd).
  apply (Rmult_eq_reg_l E); [| lra].
  rewrite H1_eq, H2_eq. exact Hsem.
Qed.

(* - concrete temperature witness section                                   - *)

Definition k_boltzmann_ev_per_k : R := 8617333262 / 100000000000000.
Definition u238_awr : R := 238.
Definition temp_0_k : R := 2936 / 10.
Definition temp_1_k : R := 900.
Definition temp_2_k : R := 1500.

Definition alpha_01 : R
  := u238_awr / (k_boltzmann_ev_per_k * (temp_1_k - temp_0_k)).
Definition alpha_12 : R
  := u238_awr / (k_boltzmann_ev_per_k * (temp_2_k - temp_1_k)).
Definition alpha_02 : R
  := u238_awr / (k_boltzmann_ev_per_k * (temp_2_k - temp_0_k)).

Lemma alpha_01_pos : alpha_01 > 0.
Proof.
  unfold alpha_01, u238_awr, k_boltzmann_ev_per_k, temp_0_k, temp_1_k.
  apply Rdiv_lt_0_compat; lra.
Qed.

Lemma alpha_12_pos : alpha_12 > 0.
Proof.
  unfold alpha_12, u238_awr, k_boltzmann_ev_per_k, temp_1_k, temp_2_k.
  apply Rdiv_lt_0_compat; lra.
Qed.

Lemma alpha_02_semigroup_param :
  1 / (1 / alpha_01 + 1 / alpha_12) = alpha_02.
Proof.
  unfold alpha_01, alpha_12, alpha_02,
    u238_awr, k_boltzmann_ev_per_k, temp_0_k, temp_1_k, temp_2_k.
  field.
Qed.

Lemma witness_doppler_u238_inv_v :
  forall E,
    E > 0 ->
    sigma1_broaden alpha_01 (fun E' => 1 / sqrt E') E = 1 / sqrt E /\
    sigma1_broaden alpha_12 (sigma1_broaden alpha_01 (fun E' => 1 / sqrt E')) E
      = sigma1_broaden alpha_02 (fun E' => 1 / sqrt E') E.
Proof.
  intros E HE.
  assert (H01 := sigma1_inv_v_conservation alpha_01 1 E
                   alpha_01_pos ltac:(lra) HE).
  assert (H02_pos : alpha_02 > 0).
  { rewrite <- alpha_02_semigroup_param.
    pose proof alpha_01_pos. pose proof alpha_12_pos.
    apply Rdiv_lt_0_compat; [lra |].
    apply Rplus_lt_0_compat; apply Rdiv_lt_0_compat; lra. }
  assert (H02 := sigma1_inv_v_conservation alpha_02 1 E
                   H02_pos ltac:(lra) HE).
  assert (H12 := sigma1_inv_v_conservation alpha_12 1 E
                   alpha_12_pos ltac:(lra) HE).
  split; [exact H01 |].
  rewrite H02, <- H12.
  assert (Hext_gen :
    is_RInt_gen
      (fun x => doppler_kernel (sqrt (alpha_12 * E)) x *
                sigma1_broaden alpha_01 (fun E' => 1 / sqrt E')
                  (x * x / alpha_12))
      (at_point 0) (Rbar_locally p_infty)
      (sigma1_broaden alpha_12 (fun E' => 1 / sqrt E') E)).
  { assert (H12_int :
      is_RInt_gen
        (fun x => doppler_kernel (sqrt (alpha_12 * E)) x *
                  (1 / sqrt (x * x / alpha_12)))
        (at_point 0) (Rbar_locally p_infty) (1 / sqrt E)).
    { (* rewrite via sigma1_broaden uniqueness from sigma1_inv_v_conservation *)
      assert (Hbase := sigma1_inv_v_conservation alpha_12 1 E
                         alpha_12_pos ltac:(lra) HE).
      (* directly prove is_RInt_gen using the same odd fold *)
      set (y := sqrt (alpha_12 * E)).
      assert (Hy_pos : 0 < y)
        by (apply sqrt_lt_R0; pose proof alpha_12_pos; nra).
      assert (Hsa_pos : 0 < sqrt alpha_12)
        by (apply sqrt_lt_R0; exact alpha_12_pos).
      assert (Hse_pos : 0 < sqrt E) by (apply sqrt_lt_R0; exact HE).
      assert (Hy_eq : y = sqrt alpha_12 * sqrt E)
        by (unfold y; apply sqrt_mult; pose proof alpha_12_pos; lra).
      set (g := fun x => x * exp (- (x - y) * (x - y))).
      assert (Hg_full :
        is_RInt_gen g (Rbar_locally m_infty) (Rbar_locally p_infty)
                    (y * sqrt PI)).
      { assert (H1 := is_RInt_gen_x_exp_neg_alpha_sq 1 y Rlt_0_1).
        assert (H2 := is_RInt_gen_exp_neg_alpha_sq 1 y Rlt_0_1).
        replace (PI / 1) with PI in H2 by field.
        apply (is_RInt_gen_scal (V := R_NormedModule) _ y (sqrt PI)) in H2.
        assert (Hsum := is_RInt_gen_plus (V := R_NormedModule) _ _ _ _ H1 H2).
        change (is_RInt_gen
                  (fun x => (x - y) * exp (- 1 * (x - y) * (x - y)) +
                            y * exp (- 1 * (x - y) * (x - y)))
                  (Rbar_locally m_infty) (Rbar_locally p_infty)
                  (0 + y * sqrt PI)) in Hsum.
        rewrite Rplus_0_l in Hsum.
        eapply is_RInt_gen_ext; [| exact Hsum].
        apply filter_forall. intros ab x _. unfold g.
        replace (- 1 * (x - y) * (x - y)) with (- (x - y) * (x - y)) by ring.
        rewrite <- Rmult_plus_distr_r. f_equal. ring. }
      assert (Hg_fold :
        is_RInt_gen (fun x => g x + g (- x))
                    (at_point 0) (Rbar_locally p_infty) (y * sqrt PI)).
      { apply is_RInt_gen_odd_fold; [| exact Hg_full].
        intro x. unfold g. apply continuous_Rmult; [apply continuous_id |].
        apply (continuous_comp (fun t : R => - (t - y) * (t - y)) exp x).
        - apply continuous_Rmult.
          + apply continuous_Ropp, continuous_Rminus;
              [apply continuous_id | apply continuous_const].
          + apply continuous_Rminus;
              [apply continuous_id | apply continuous_const].
        - apply continuous_exp. }
      assert (Hsc := is_RInt_gen_scal (V := R_NormedModule)
                       (fun x => g x + g (- x))
                       (1 * sqrt alpha_12 / (y * y * sqrt PI))
                       (y * sqrt PI) Hg_fold).
      assert (Hval :
        1 * sqrt alpha_12 / (y * y * sqrt PI) * (y * sqrt PI) = 1 / sqrt E).
      { rewrite Hy_eq.
        assert (Hsp : sqrt PI <> 0) by (pose proof sqrt_PI_pos; lra).
        field. split; [lra | split; [exact Hsp | lra]]. }
      change (is_RInt_gen
                (fun x => 1 * sqrt alpha_12 / (y * y * sqrt PI) *
                          (g x + g (- x)))
                (at_point 0) (Rbar_locally p_infty)
                (1 * sqrt alpha_12 / (y * y * sqrt PI) * (y * sqrt PI)))
        in Hsc.
      rewrite Hval in Hsc.
      eapply is_RInt_gen_ext; [| exact Hsc].
      exists (fun a => a = 0) (fun b => 0 < b).
      - reflexivity.
      - exists 0. intros b Hb. exact Hb.
      - intros a b Ha0 Hb x Hx. subst a. simpl in Hx.
        rewrite Rmin_left, Rmax_right in Hx by lra.
        unfold doppler_kernel, g.
        change (1 * sqrt alpha_12 / (y * y * sqrt PI) *
                (x * exp (- (x - y) * (x - y)) +
                 - x * exp (- (- x - y) * (- x - y))) =
                x * x / (y * y * sqrt PI) *
                (exp (- (x - y) * (x - y)) - exp (- (x + y) * (x + y))) *
                (1 / sqrt (x * x / alpha_12))).
        assert (Hsq : sqrt (x * x / alpha_12) = x / sqrt alpha_12).
        { rewrite sqrt_div by (try (apply Rle_0_sqr); try lra;
                                try exact alpha_12_pos).
          rewrite sqrt_square by lra. reflexivity. }
        rewrite Hsq.
        assert (Hsp : sqrt PI <> 0) by (pose proof sqrt_PI_pos; lra).
        replace (- (- x - y) * (- x - y)) with (- (x + y) * (x + y)) by ring.
        assert (Hsa_ne : sqrt alpha_12 <> 0) by lra.
        assert (Hx_ne : x <> 0) by lra.
        assert (Hy_ne : y <> 0) by lra.
        field. split; [exact Hsa_ne | split; [exact Hx_ne |
          split; [exact Hsp | exact Hy_ne]]]. }
    rewrite H12.
    eapply is_RInt_gen_ext; [| exact H12_int].
    exists (fun a => a = 0) (fun b => 0 < b).
    - reflexivity.
    - exists 0. intros b Hb. exact Hb.
    - intros a b Ha Hb x Hx. subst a. simpl in Hx.
      rewrite Rmin_left, Rmax_right in Hx by lra.
      f_equal. symmetry.
      apply sigma1_inv_v_conservation; [exact alpha_01_pos | lra |].
      unfold Rdiv. apply Rmult_lt_0_compat;
        [nra | apply Rinv_0_lt_compat, alpha_12_pos]. }
  unfold sigma1_broaden at 1.
  exact (@is_RInt_gen_unique R_CompleteNormedModule _ _ _ _ _ _ Hext_gen).
Qed.
