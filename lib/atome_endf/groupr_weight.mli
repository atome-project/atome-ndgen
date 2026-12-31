@@ (* SPDX-License-Identifier: MIT *) portable

(** Gauss-Legendre quadrature tables, fast MF3/grid lookup helpers, and NJOY [iwt=4/-4]
    weighting flux evaluators shared by [Groupr] and [Errorr_weights]. *)

(* - constants section - *)

(** 8-point Gauss-Legendre nodes on [[-1, 1]]. *)
val gl8_x : float iarray @@ stateless

(** 8-point Gauss-Legendre weights on [[-1, 1]]. *)
val gl8_w : float iarray @@ stateless

(** 4-point Gauss-Legendre nodes on [[-1, 1]]. *)
val gl4_x : float iarray @@ stateless

(** 4-point Gauss-Legendre weights on [[-1, 1]]. *)
val gl4_w : float iarray @@ stateless

(** First 2-point Gauss-Legendre node mapped to [[0, 1]]. *)
val gl2_a : float @@ stateless

(** Second 2-point Gauss-Legendre node mapped to [[0, 1]]. *)
val gl2_b : float @@ stateless

(* - functions section - *)

(** Locates the descending energy group index containing [e] (clamped to bounds). *)
val find_group_idx : float array -> float -> int
[@@zero_alloc]

(** Evaluates an MF3 cross-section section at energy [e] [eV] without allocation. *)
val eval_mf3_fast : Mf3_xs.mf3_section -> float -> float

(** Returns the index of the first element strictly greater than [x] in [arr.(0..n-1)]. *)
val find_first_gt : float array -> int -> float -> int

(** Clamps destination group index to forbid upscatter when [allow_upscatter] is [false]. *)
val clamp_dst : allow_upscatter:bool -> src:'a -> 'a -> 'a

(** Evaluates analytic NJOY [iwt=4] weighting flux using precomputed unboxed parameters. *)
val eval_iwt4_precomputed_u
  :  eb:float#
  -> inv_tb:float#
  -> c_th:float#
  -> ec:float#
  -> inv_tc:float#
  -> c_fis:float#
  -> float#
  -> float#
[@@zero_alloc]

(** Evaluates analytic NJOY [iwt=4] weighting flux at energy [e] [eV]. *)
val eval_iwt4 : Njoy_pipeline.iwt4_params -> float -> float

(** Exact [O(N)] 1D narrow-resonance slowing-down solver matching NJOY2016 [iwt=-4]. *)
val solve_slowing_down_flux
  :  awr:float
  -> sigma0_b:float
  -> fehi_ev:float
  -> sigpot_b:float
  -> iwt4:Njoy_pipeline.iwt4_params
  -> energies_ev:float array
  -> sigma_tot_b:float array
  -> sigma_el_b:float array
  -> float array
