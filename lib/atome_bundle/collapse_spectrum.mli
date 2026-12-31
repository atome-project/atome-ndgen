@@ (* SPDX-License-Identifier: MIT *) portable

(** Internal 0D, coupled multi-region, and whole-core [Core_spectrum] fine-group
    slowing-down spectrum solvers for [Collapse]. *)

open Types
open Collapse_escape
open Collapse_shielding

(* - functions section - *)

(** Solves the 0D critical-buckling slowing-down balance on a fine-group bundle, returning
    normalized [(phi, J)]. *)
val solve_slowing_down_spectrum
  :  ?log:Atome_log.t
  -> ?temp_k:float
  -> ?mixture:(int * float) list
  -> bundle
  -> (float array * float array, Atome_error.Collapse.t) result

(** Coupled multi-region slowing-down solver with per-region Bondarenko self-shielding,
    incident-energy [chi_matrix] fission source, and harmonic nodal coupling. *)
val solve_multiregion_slowing_down_spectra
  :  ?log:Atome_log.t
  -> ?channel_streaming:bool
  -> ?channel_current:channel_current
  -> ?pchip_s0:bool
  -> ?subgroup_mutual:int
  -> ?default_temp_k:float
  -> ?region_mixtures:(string * float * (int * float) list) list
  -> bundle
  -> (region_spectrum_data array, Atome_error.Collapse.t) result

(** Replaces network spectra [net] with those of the fine-group whole-core [Core_spectrum]
    model on [core_map], returning the updated region solutions and raw flux iterate for
    warm-starting perturbed branches. *)
val solve_core_map_spectra
  :  ?log:Atome_log.t
  -> ?channel_streaming:bool
  -> ?init_phi:float array array
  -> core_map:Core_spectrum.assembly array * float
  -> bundle
  -> region_spectrum_data array
  -> (region_spectrum_data array * float array array, Atome_error.Collapse.t) result
