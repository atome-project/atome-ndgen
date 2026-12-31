@@ (* SPDX-License-Identifier: MIT *) portable

(** Internal fine-to-coarse reaction/scattering condensation, SPH collapse, and bundle
    finalization for [Collapse]. *)

open Atome_units
open Types
open Collapse_shielding

(* - functions section - *)

(** Validates target bounds, spectra, and absence of covariances, returning fine-group cut
    indices, fine-to-coarse map, and current weighting spectrum. *)
val validate_collapse_inputs
  :  target_bounds_ev:Units.ev Units.qty array
  -> flux_spectrum:float array
  -> ?current_spectrum:float array
  -> bundle
  -> (int array * int array * float array, Atome_error.Collapse.t) result

(** Converts a row-major [g_coarse x g_coarse] dense matrix to CSR format. *)
val dense_to_csr : g_coarse:int -> keep_diag:bool -> float array -> csr_matrix

(** Condenses all nuclides for one region, preserving reaction rates and self-shielding
    [f_factors] with NJOY GROUPR [l = 0] diagonal closure. *)
val collapse_region_nuclides
  :  ?log:Atome_log.t
  -> ?pchip_s0:bool
  -> ?rr_preserve:bool
  -> b:bundle
  -> rx:rx_indices
  -> grid:ss_grid
  -> target_bounds_ev:Units.ev Units.qty array
  -> fine_cut_indices:int array
  -> fine_to_coarse:int array
  -> flux_spectrum:float array
  -> w1_spectrum:float array
  -> ?ss_reg:float * region_macro_state
  -> unit
  -> nuclide_data array

(** Flux-weights per-region SPH factors from the fine group grid onto [target_bounds_ev]. *)
val collapse_sph_factors
  :  g_fine:int
  -> g_coarse:int
  -> fine_cut_indices:int array
  -> region_ids:string array
  -> reg_spectra:float array array
  -> default_flux:float array
  -> (string * float array) array
  -> ((string * float array) array, Atome_error.Collapse.t) result

(** Builds the collapsed [bundle], clears schema 2.0 covariances, and optionally runs
    [Validate.validate_bundle]. *)
val finalize_collapsed_bundle
  :  validate:bool
  -> b:bundle
  -> g_fine:int
  -> g_coarse:int
  -> fine_cut_indices:int array
  -> target_bounds_ev:Units.ev Units.qty array
  -> reg_spectra:float array array
  -> sph_factors:(string * float array) array
  -> nuclides:nuclide_data array
  -> region_nuclides:(string * nuclide_data array) array
  -> (bundle, Atome_error.Collapse.t) result
