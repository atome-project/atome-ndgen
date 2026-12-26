@@ (* SPDX-License-Identifier: MIT *) portable

(** Native OxCaml [ERRORR] multigroup covariance collapser (native replacement for
    [NJOY2016 ERRORR]).

    Collapses parsed [MF=31/33/35] sections onto descending Atome group bounds and emits
    [Errorr.tape] directly consumable by [Covariance.covariances_of_tapes]. *)

(* - functions section - *)

(** Collapses parsed [Mf3x_cov.cov_section list] onto descending [energy_bounds_ev]
    ([E_0 > ... > E_G] in eV) at temperature [temp_k] (K), enforcing exact symmetry on
    diagonal blocks. *)
val collapse_to_errorr_tape
  :  mat:int
  -> za:int
  -> awr:float
  -> temp_k:float
  -> energy_bounds_ev:float array
  -> Mf3x_cov.cov_section list
  -> Errorr.tape
