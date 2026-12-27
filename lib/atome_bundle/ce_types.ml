(* SPDX-License-Identifier: MIT *)

open Atome_units

(* - constants section - *)

let schema_version = "3.0.0-ce"

(* - types section - *)

type ce_urr_grid =
  { e_grid_ev : Units.ev Units.qty array
  ; n_bins : int
  ; prob : float array
  ; tot_b : float array
  ; ela_b : float array
  ; fis_b : float array
  ; cap_b : float array
  }

type ce_temp_data =
  { temp_k : Units.kelvin Units.qty
  ; xs_by_mt : (int * float array) array
  ; urr : ce_urr_grid option
  }

type ce_angular_dist =
  { mt : int
  ; frame_lab : bool
  ; energies_ev : Units.ev Units.qty array
  ; payload : float array
  }

type ce_energy_dist =
  { mt : int
  ; law : int
  ; energies_ev : Units.ev Units.qty array
  ; payload : float array
  }

type ce_correlated_dist =
  { mt : int
  ; law : int
  ; energies_ev : Units.ev Units.qty array
  ; payload : float array
  }

type ce_nubar =
  { total : Atome_endf.Endf_tab.tab1 option
  ; prompt : Atome_endf.Endf_tab.tab1 option
  ; delayed : Atome_endf.Endf_tab.tab1 option
  }

type ce_nuclide =
  { zai : Nuclide_id.t
  ; awr : float
  ; q_fission_ev : Units.ev Units.qty
  ; energy_grid_ev : Units.ev Units.qty array
  ; union_grid_idx : int array
  ; temps : ce_temp_data array
  ; nubar : ce_nubar option
  ; mf4 : ce_angular_dist array
  ; mf5 : ce_energy_dist array
  ; mf6 : ce_correlated_dist array
  }

type ce_meta =
  { library_id : string
  ; compiler_version : string
  ; sha256_provenance : string
  ; temperature_grid_k : Units.kelvin Units.qty array
  ; union_energy_grid_ev : Units.ev Units.qty array
  }

(** Continuous-energy bound-kernel thermal scattering S(alpha, beta) table (MF=7). *)
type ce_thermal_scattering =
  { name : string
  ; bound_zai : int
  ; temperatures_k : float array
  ; alpha_grid : float array
  ; beta_grid : float array
  ; s_alpha_beta : float array
  ; elastic_e_ev : float array
  ; elastic_xs_b : float array
  ; e_max_ev : float
  }

type ce_bundle =
  { meta : ce_meta
  ; nuclides : ce_nuclide array
  ; thermal_scattering : ce_thermal_scattering array
  }
