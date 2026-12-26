@@ (* SPDX-License-Identifier: MIT *) portable

(** Adaptive halving linearizer, channel-closure verification, and combined [MF=2 + MF=3]
    resolved-resonance reconstruction (native OxCaml replacement for [NJOY2016 RECONR]).

    {[
      match Reconr.reconstruct_resolved ~mf2 ~mf3 ~cfg with
      | Ok nuc -> Reconr.eval_linear nuc.total.grid 6.674
      | Error _ -> 0.0
    ]} *)

(* - types section - *)

(** A pointwise cross-section curve on a strictly ascending energy grid. *)
type pointwise_xs =
  { energies_ev : float array
  ; sigma_b : float array
  }

(** Result of a reconstruction: linearized grid plus diagnostics. *)
type reconstruction_result =
  { grid : pointwise_xs
  ; n_intervals_split : int
  ; max_rel_error : float
  }

(** Result of a combined [MF=2 + MF=3] resolved-resonance reconstruction on a shared
    strictly ascending energy grid with exact channel closure. *)
type reconstructed_nuclide =
  { total : reconstruction_result
  ; elastic : pointwise_xs
  ; capture : pointwise_xs
  ; fission : pointwise_xs
  ; other : pointwise_xs
  }

(* - functions section - *)

(** Zero-alloc unboxed linear interpolation on a pointwise grid at energy [e]. Keeps [e]
    and the interpolated cross section in FP registers ([float#], [[@@zero_alloc]]) for
    inner Doppler/group-collapse loops; see [eval_linear] for the boxed wrapper. *)
val eval_linear_u : pointwise_xs -> float# -> float#
[@@zero_alloc]

(** Linear interpolation on a pointwise grid at energy [e]. *)
val eval_linear : pointwise_xs -> float -> float

(** Adaptive halving linearization using recursive interval bisection (O(N) total).
    Processes intervals in-order; bisects any interval whose midpoint error exceeds
    [err * |exact(mid)| + err_floor]. Fails closed with [Linearization_failed] if
    [max_depth] is exceeded with error above tolerance. Tracks [max_rel_error] across
    converged leaf intervals. *)
val adaptive_linearize
  :  (float -> (float, Atome_error.Reconr.t) result)
  -> float
  -> float
  -> float array
  -> float
  -> float
  -> (reconstruction_result, Atome_error.Reconr.t) result

(** Verifies channel closure: [sigma_total(E) = sum of partials] at each grid knot within
    relative tolerance [rel_tol]. Rejects non-finite values. *)
val verify_channel_closure
  :  (float -> (float, Atome_error.Reconr.t) result)
  -> (string * (float -> (float, Atome_error.Reconr.t) result)) list
  -> pointwise_xs
  -> float
  -> (unit, Atome_error.Reconr.t) result

(** Checks non-negativity and finiteness of all cross-section values on the grid. *)
val check_non_negativity : pointwise_xs -> string -> (unit, Atome_error.Reconr.t) result

(** Combines optional [MF=2/MT=151] ([SLBW]/[MLBW]/[Reich-Moore]/[RML]) resonance
    reconstruction with [MF=3] background cross-section tables onto a shared adaptive
    linearized grid, verifying non-negativity on every channel and exact [<= 1e-12]
    channel closure. *)
val reconstruct_resolved
  :  mf2:Mf2_resonance.mf2_section option
  -> mf3:Mf3_xs.mf3_section list
  -> cfg:Njoy_pipeline.reconr_config
  -> (reconstructed_nuclide, Atome_error.Reconr.t) result

(** Same as [reconstruct_resolved], partitioning independent seed intervals across up to
    [domains] OxCaml domains using a shared [portable] prepared [MF=2] resonance table and
    chunk-local scratch buffers. Produces bit-for-bit identical energy and cross-section
    arrays to [domains = 1]. *)
val reconstruct_resolved_par
  :  domains:int
  -> mf2:Mf2_resonance.mf2_section option
  -> mf3:Mf3_xs.mf3_section list
  -> cfg:Njoy_pipeline.reconr_config
  -> (reconstructed_nuclide, Atome_error.Reconr.t) result

(** Greedy forward chord knot thinning preserving
    [|y_k - y_lin(e_k)| <= err * |y_k| + err_floor] at every dropped interior knot. *)
val thin_grid : pointwise_xs -> err:float -> err_floor:float -> pointwise_xs

(** Thins all 5 channels of a [reconstructed_nuclide] jointly on a shared energy grid,
    keeping channel closure exact at every retained knot. *)
val thin_nuclide
  :  reconstructed_nuclide
  -> err:float
  -> err_floor:float
  -> reconstructed_nuclide
