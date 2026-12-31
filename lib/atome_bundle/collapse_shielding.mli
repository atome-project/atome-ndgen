@@ (* SPDX-License-Identifier: MIT *) portable

(** Internal reaction-index resolution, [(sqrt(T), ln(sigma0))] self-shielding grids,
    Bondarenko/subgroup mixture solvers, and flux/current normalization for [Collapse]. *)

open Atome_units
open Types

(* - types section - *)

(** Resolved indices into [bundle.meta.rx_names] and [bundle.meta.rx_ss_names]. *)
type rx_indices =
  { idx_t : int
  ; idx_a : int
  ; idx_c : int
  ; idx_f : int
  ; idx_n2n : int
  ; idx_n3n : int or_null
  ; idx_np : int or_null
  ; idx_na : int or_null
  ; idx_inel : int or_null
  ; idx_ss_t : int or_null
  ; idx_ss_c : int or_null
  ; idx_ss_f : int or_null
  ; idx_ss_el : int or_null
  ; idx_ss_p1 : int or_null
  }

(** Precomputed [(sqrt(T), ln(sigma0))] Bondarenko interpolation grid. *)
type ss_grid =
  { n_rx_ss : int
  ; n_t : int
  ; n_s0 : int
  ; sqrt_t : float array
  ; ln_s0_asc : float array
  ; s0_orig_idx : int array
  ; s0_top : float
  }

(** Macroscopic Bondarenko-shielded state for one homogenized region. *)
type region_macro_state =
  { active : (nuclide_data * float) array
  ; active_idx : int array
  ; s0_by_k : float array
  ; ft_table : float array
  ; fc_table : float array
  ; fel_table : float array
  ; ff_table : float array
  ; fp1_table : float array
  ; mac_t : float array
  ; mac_tr : float array
  ; mac_nuf : float array
  ; mac_s0_diag : float array
  ; mac_chi : float array
  ; has_fiss : bool
  ; ss_unconverged_groups : int
  (** groups whose [sigma0] fixed point hit the 16-pass cap before [1e-5] *)
  ; ss_worst_rel_change : float (** largest last relative [sigma0] change among them *)
  }

(** Converged flux/current spectra and Bondarenko macroscopic state for one region. *)
type region_spectrum_data =
  { reg_id : string
  ; temp_k : float
  ; phi : float array
  ; cur : float array
  ; macro : region_macro_state
  }

(* - functions section - *)

(** Resolves required reaction and self-shielding row indices in [b.meta] after checking
    every nuclide's [f_factors] shape. *)
val resolve_rx_indices
  :  fn_name:string
  -> bundle
  -> (rx_indices, Atome_error.Collapse.t) result

(** Precomputes the [(sqrt(T), ln(sigma0))] Bondarenko interpolation grid for [b]. *)
val build_ss_grid : bundle -> ss_grid

(** Selects nuclides from [all_nuclides] present with positive density in [mixture]. *)
val select_active_mixture
  :  nuclide_data array
  -> (int * float) list
  -> (nuclide_data * float) array

(** Variant of [solve_bondarenko_mixture_opt] incorporating a per-group heterogeneous
    escape cross section [sigma_e_cm_inv] [1/cm] into the Bondarenko background. *)
val solve_bondarenko_mixture_het
  :  sigma_e_cm_inv:float array
  -> pchip_s0:bool
  -> subgroup_mutual:int
  -> energy_bounds_ev:Units.ev Units.qty array
  -> i_del:int
  -> grid:ss_grid
  -> rx:rx_indices
  -> ng:int
  -> temp_k:float
  -> all_nuclides:nuclide_data array
  -> active:(nuclide_data * float) array
  -> region_macro_state

(** Variant of [solve_bondarenko_mixture] enabling PCHIP [ln(sigma0)] and/or multi-nuclide
    subgroup mutual resonance shielding ([subgroup_mutual = 0 | 2 | 3]). *)
val solve_bondarenko_mixture_opt
  :  pchip_s0:bool
  -> subgroup_mutual:int
  -> energy_bounds_ev:Units.ev Units.qty array
  -> i_del:int
  -> grid:ss_grid
  -> rx:rx_indices
  -> ng:int
  -> temp_k:float
  -> all_nuclides:nuclide_data array
  -> active:(nuclide_data * float) array
  -> region_macro_state

(** Solves per-nuclide Bondarenko background cross sections [sigma0_{k,g}] and
    self-shielded macroscopic cross sections for [active] at [temp_k]. *)
val solve_bondarenko_mixture
  :  energy_bounds_ev:Units.ev Units.qty array
  -> i_del:int
  -> grid:ss_grid
  -> rx:rx_indices
  -> ng:int
  -> temp_k:float
  -> all_nuclides:nuclide_data array
  -> active:(nuclide_data * float) array
  -> region_macro_state

(** Gaussian elimination with partial pivoting on row-major [n x n] matrix [a] and RHS [b]
    in place. Checked [@zero_alloc]. *)
val solve_linear_inplace : int -> float array -> float array -> unit
[@@zero_alloc]

(** Normalizes scalar flux [phi] to unit sum and derives normalized P1 current spectrum
    [J(g) = phi(g) / (3 * Sigma_tr(g))] (or normalizes [current] when provided). *)
val normalize_phi_and_current
  :  ?escape:float
  -> ?current:float array
  -> g_fine:int
  -> mac_tr:float array
  -> float array
  -> (float array * float array, Atome_error.Collapse.t) result

(** Logs a warning if any group of a Bondarenko [sigma0] solve stopped at the iteration
    cap. *)
val log_bondarenko_convergence
  :  log:Atome_log.t
  -> solver:string
  -> temp_k:float
  -> region_macro_state
  -> unit
