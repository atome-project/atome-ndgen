@@ (* SPDX-License-Identifier: MIT *) portable

(** Continuous-energy HDF5 bundle data model ([Schema 3.0.0-ce]) bridging [atome-ndgen]
    and the [atome-mc] continuous-energy Monte Carlo solver.

    Energy grids are strictly ascending in [eV]; [union_grid_idx] maps each union-grid
    index to the local bracket index for [O(1)] lookup after one binary search. *)

open Atome_units

(* - constants section - *)

(** Canonical schema version string written to [/meta/schema_version] and [manifest.json]. *)
val schema_version : string

(* - types section - *)

(** Flattened unresolved-resonance probability-table grid ([N_u * n_bins]). *)
type ce_urr_grid =
  { e_grid_ev : Units.ev Units.qty array
  ; n_bins : int
  ; prob : float array
  ; tot_b : float array
  ; ela_b : float array
  ; fis_b : float array
  ; cap_b : float array
  }

(** Temperature-indexed pointwise cross sections and optional URR probability tables. *)
type ce_temp_data =
  { temp_k : Units.kelvin Units.qty
  ; xs_by_mt : (int * float array) array
  ; urr : ce_urr_grid option
  }

(** [MF=4] angular distribution entry for one reaction [MT]. *)
type ce_angular_dist =
  { mt : int
  ; frame_lab : bool
  ; energies_ev : Units.ev Units.qty array
  ; payload : float array
  }

(** [MF=5] secondary energy distribution entry for one reaction [MT]. *)
type ce_energy_dist =
  { mt : int
  ; law : int
  ; energies_ev : Units.ev Units.qty array
  ; payload : float array
  }

(** [MF=6] correlated energy-angle distribution entry for one reaction [MT]. *)
type ce_correlated_dist =
  { mt : int
  ; law : int
  ; energies_ev : Units.ev Units.qty array
  ; payload : float array
  }

(** Actinide [nubar] curves ([MT=452, 456, 455]). *)
type ce_nubar =
  { total : Atome_endf.Endf_tab.tab1 option
  ; prompt : Atome_endf.Endf_tab.tab1 option
  ; delayed : Atome_endf.Endf_tab.tab1 option
  }

(** Complete continuous-energy data for one nuclide ([/nuclides/{Z}_{A}_{M}/]). *)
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

(** Bundle-level metadata written to [/meta/]. *)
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

(** Top-level continuous-energy bundle ([Schema 3.0.0-ce]). *)
type ce_bundle =
  { meta : ce_meta
  ; nuclides : ce_nuclide array
  ; thermal_scattering : ce_thermal_scattering array
  }
