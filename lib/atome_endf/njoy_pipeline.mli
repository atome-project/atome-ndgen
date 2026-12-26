@@ (* SPDX-License-Identifier: MIT *) portable

(** Typed configuration and intermediate representation for the native OxCaml replacement
    of [NJOY2016] ([RECONR], [BROADR], [PURR], [GROUPR], [ERRORR]).

    Defaults mirror the exact cards currently emitted in [External_decks]. *)

open Atome_units

(* - types section - *)

(** [RECONR] linearization tolerance and reconstruction temperature. *)
type reconr_config =
  { err : float
  ; err_floor_b : float
  ; temp_k : Units.kelvin Units.qty
  }

(** [BROADR] exact [SIGMA1] Doppler-broadening parameters. *)
type broadr_config =
  { err : float
  ; emax_ev : Units.ev Units.qty
  ; temps_k : Units.kelvin Units.qty array
  }

(** [PURR] deterministic [SplitMix64] URR probability-table parameters. *)
type purr_config =
  { n_bins : int
  ; n_ladders : int
  ; seed_base : int64
  ; temps_k : Units.kelvin Units.qty array
  ; sigma0_b : Units.barn Units.qty array
  }

(** One probability-table band at a fixed unresolved-resonance energy knot. *)
type prob_table_band =
  { prob : float
  ; tot_b : Units.barn Units.qty
  ; ela_b : Units.barn Units.qty
  ; fis_b : Units.barn Units.qty
  ; cap_b : Units.barn Units.qty
  }

(** Complete probability table at one URR energy knot. *)
type prob_table =
  { energy_ev : Units.ev Units.qty
  ; bands : prob_table_band array
  }

(** Maxwellian + 1/E + fission weighting parameters ([iwt = 4] / Card 8c). *)
type iwt4_params =
  { eb_ev : Units.ev Units.qty
  ; tb_ev : Units.ev Units.qty
  ; ec_ev : Units.ev Units.qty
  ; tc_ev : Units.ev Units.qty
  }

(** [GROUPR] flux-weighting strategy ([iwt = 4] or [iwt = -4] slowing-down). *)
type flux_weight_mode =
  | Iwt4_analytic of iwt4_params
  | Iwt_neg4_slowing_down of
      { iwt4 : iwt4_params
      ; fehi_ev : Units.ev Units.qty
      ; sigpot_b : Units.barn Units.qty
      ; nflmax : int
      }

(** [GROUPR] multigroup collapse configuration. *)
type groupr_config =
  { energy_bounds_ev : Units.ev Units.qty array
  ; legendre_order_max : int
  ; weight_mode : flux_weight_mode
  ; temps_k : Units.kelvin Units.qty array
  ; sigma0_b : Units.barn Units.qty array
  }

(** [ERRORR] multigroup covariance collapse configuration ([MF=31/33/35]). *)
type errorr_config =
  { mfcovs : int array
  ; energy_bounds_ev : Units.ev Units.qty array
  ; relative : bool
  }

(* - constants section - *)

(** Default [RECONR] config ([err = 0.001], [err_floor_b = 1e-10], [T = 0 K]). *)
val default_reconr_config : reconr_config

(** Default [BROADR] config ([err = 0.001], [emax = 2.0e6 eV], empty [temps_k]). *)
val default_broadr_config : broadr_config

(** Default [PURR] config ([20] bins, [64] ladders, fixed seed). *)
val default_purr_config : purr_config

(** Default [iwt = 4] parameters ([(0.10, 0.0253, 8.2085e5, 1.40e6) eV]). *)
val default_iwt4_params : iwt4_params
