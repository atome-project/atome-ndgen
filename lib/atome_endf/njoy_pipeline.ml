(* SPDX-License-Identifier: MIT *)

open Atome_units

(* - types section - *)

type reconr_config =
  { err : float
  ; err_floor_b : float
  ; temp_k : Units.kelvin Units.qty
  }

type broadr_config =
  { err : float
  ; emax_ev : Units.ev Units.qty
  ; temps_k : Units.kelvin Units.qty array
  }

type purr_config =
  { n_bins : int
  ; n_ladders : int
  ; seed_base : int64
  ; temps_k : Units.kelvin Units.qty array
  ; sigma0_b : Units.barn Units.qty array
  }

type prob_table_band =
  { prob : float
  ; tot_b : Units.barn Units.qty
  ; ela_b : Units.barn Units.qty
  ; fis_b : Units.barn Units.qty
  ; cap_b : Units.barn Units.qty
  }

type prob_table =
  { energy_ev : Units.ev Units.qty
  ; bands : prob_table_band array
  }

type iwt4_params =
  { eb_ev : Units.ev Units.qty
  ; tb_ev : Units.ev Units.qty
  ; ec_ev : Units.ev Units.qty
  ; tc_ev : Units.ev Units.qty
  }

type flux_weight_mode =
  | Iwt4_analytic of iwt4_params
  | Iwt_neg4_slowing_down of
      { iwt4 : iwt4_params
      ; fehi_ev : Units.ev Units.qty
      ; sigpot_b : Units.barn Units.qty
      ; nflmax : int
      }

type groupr_config =
  { energy_bounds_ev : Units.ev Units.qty array
  ; legendre_order_max : int
  ; weight_mode : flux_weight_mode
  ; temps_k : Units.kelvin Units.qty array
  ; sigma0_b : Units.barn Units.qty array
  }

type errorr_config =
  { mfcovs : int array
  ; energy_bounds_ev : Units.ev Units.qty array
  ; relative : bool
  }

(* - constants section - *)

let default_reconr_config =
  { err = 0.001; err_floor_b = 1e-10; temp_k = Units.kelvin 0.0 }
;;

let default_broadr_config = { err = 0.001; emax_ev = Units.ev 2.0e6; temps_k = [||] }

let default_purr_config =
  { n_bins = 20
  ; n_ladders = 64
  ; seed_base = 0x9E3779B97F4A7C15L
  ; temps_k = [||]
  ; sigma0_b = [||]
  }
;;

let default_iwt4_params =
  { eb_ev = Units.ev 0.10
  ; tb_ev = Units.ev 0.0253
  ; ec_ev = Units.ev 8.2085e5
  ; tc_ev = Units.ev 1.40e6
  }
;;
