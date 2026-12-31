@@ (* SPDX-License-Identifier: MIT *) portable

(** Internal reaction-rate and flux weighting helpers for native ENDF MF3x covariance
    collapsing in [Errorr_native]. *)

(* - types section - *)

(** Cross-section, nubar, and fission-spectrum context used to weight MF3x bins onto
    multigroup boundaries. *)
type weight_context =
  { iwt4 : Njoy_pipeline.iwt4_params
  ; broadened_t0 : Reconr.reconstructed_nuclide option
  ; mf3 : Mf3_xs.mf3_section list
  ; nubars : Mf1_nubar.nubar_section list
  ; mf5_fission : Mf5_energy.mf5_section option
  ; chi_prompt : float array option
  }

(* - functions section - *)

(** Fraction of descending group [[e_lo, e_hi]] overlapping ENDF bin [[a, b]]. *)
val overlap_frac : e_lo:float -> e_hi:float -> a:float -> b:float -> float

(** Integrates scalar function [f] over [[a, b]] using adaptive Gauss-Legendre segments. *)
val integrate_fn_interval : f:(float -> float) -> float -> float -> float

(** Computes group-integrated weighting flux [phi_g] over descending [bounds]. *)
val compute_group_phi : ctx:weight_context -> g:int -> bounds:float array -> float array

(** Returns memoized group-averaged cross section for [mt], or [None] when absent. *)
val get_group_xs
  :  ctx:weight_context
  -> g:int
  -> bounds:float array
  -> group_phi:float array
  -> cache:(int, float array option) Hashtbl.t
  -> int
  -> float array option

(** Builds uniform energy-overlap weights projecting ENDF bins onto descending [bounds]. *)
val build_unweighted_weights : g:int -> bounds:float array -> float array -> float array

(** Builds reaction-rate-weighted projection weights for [mt], falling back to unweighted
    overlaps when [ctx_opt] or the reaction curve is absent. *)
val build_rel_weights
  :  ctx_opt:weight_context option
  -> mt:int
  -> g:int
  -> bounds:float array
  -> group_phi:float array
  -> group_xs_cache:(int, float array option) Hashtbl.t
  -> float array
  -> float array
