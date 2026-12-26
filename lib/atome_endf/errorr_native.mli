@@ (* SPDX-License-Identifier: MIT *) portable

(** Native OxCaml [ERRORR] multigroup covariance collapser (native replacement for
    [NJOY2016 ERRORR]).

    Collapses parsed [MF=31/33/35] sections onto descending Atome group bounds and emits
    [Errorr.tape] directly consumable by [Covariance.covariances_of_tapes]. *)

(* - types section - *)

(** Optional reaction and spectrum context enabling group-activity masking and
    absolute-to-relative conversion matching [NJOY2016 ERRORR] ([npend = 0], [ngout = 25],
    [irelco = 1], [iwt = 4], [efmean = 2 MeV]). *)
type weight_context =
  { iwt4 : Njoy_pipeline.iwt4_params
  ; broadened_t0 : Reconr.reconstructed_nuclide option
  ; mf3 : Mf3_xs.mf3_section list
  ; nubars : Mf1_nubar.nubar_section list
  ; mf5_fission : Mf5_energy.mf5_section option
  ; chi_prompt : float array option
  }

(* - functions section - *)

(** Collapses parsed [Mf3x_cov.cov_section list] onto descending [energy_bounds_ev]
    ([E_0 > ... > E_G] in eV) at temperature [temp_k] (K), enforcing exact symmetry on
    diagonal blocks. When [?xs_ctx] is supplied, applies flat-in-group GENDF overlap
    weights masked by [sigma_g > 0] (matching [NJOY2016 ERRORR] with
    [npend = 0, ngout = 25]), converts absolute [MF=35 LB=7] and [MF=33 LB=0/8] blocks to
    relative covariance, handles [LB=3/4] second tables, and weights [NC LTY=0]
    combinations by group cross-section ratios and overlap fractions. *)
val collapse_to_errorr_tape
  :  ?xs_ctx:weight_context
  -> mat:int
  -> za:int
  -> awr:float
  -> temp_k:float
  -> energy_bounds_ev:float array
  -> Mf3x_cov.cov_section list
  -> Errorr.tape
