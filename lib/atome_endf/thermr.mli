@@ (* SPDX-License-Identifier: MIT *) portable

(** Native OxCaml [THERMR] thermal scattering cross-section and Legendre transfer-matrix
    generator supporting thermal upscatter ([dst < src] below [e_max_ev], default
    [4.0 eV]) and exact discrete detailed balance.

    Also provides descending [XMAS-172] ([173] bounds, [19.64e6 .. 1e-5 eV]) and
    [SHEM-361] ([362] bounds, [20.0e6 .. 1e-5 eV]) energy grids plus a [Schema 3.0.0]
    thermal-upscatter configuration helper.

    {[
      let h2o = Mf7_thermal.make_preset Mf7_thermal.H2O in
      let bounds = Thermr.xmas_172_bounds_ev () in
      match
        Thermr.build_thermal_transfer h2o ~temp_k:293.6 ~bounds_ev:bounds ~max_l:1 ()
      with
      | Ok res -> res.upscatter_entries
      | Error _ -> 0
    ]} *)

open Atome_units

(* - types section - *)

(** Result of collapsing a thermal moderator onto a descending multigroup grid. *)
type thermal_transfer_result =
  { bounds_ev : float array
  ; temp_k : float
  ; e_max_ev : float
  ; sigma_inelastic_b : float array (** [G] total thermal inelastic XS per group [b]. *)
  ; sigma_elastic_b : float array (** [G] thermal elastic XS per group [b]. *)
  ; sigma_total_b : float array (** [G] [inelastic + elastic] thermal XS [b]. *)
  ; scatter_l : Gendf.csr_scatter array
  (** Length [max_l + 1]; direct CSR ([row = dst, col = src]) WITH upscatter entries
      ([dst < src]) below [e_max_ev]. *)
  ; upscatter_entries : int (** Count of non-zero [dst < src] entries in [P0]. *)
  ; max_detailed_balance_err : float
  (** Max relative residual of [Phi_M(src) * S_0(dst, src) = Phi_M(dst) * S_0(src, dst)]
      over off-diagonal thermal group pairs. *)
  }

(** [Schema 3.0.0] thermal-upscatter configuration record (self-contained inside
    [atome_endf]). *)
type thermal_upscatter_config =
  { schema_version : string
  ; allow_upscatter : bool
  ; upscatter_cutoff_ev : Units.ev Units.qty
  ; grid_name : string
  ; energy_bounds_ev : Units.ev Units.qty array
  ; moderator_preset : Mf7_thermal.moderator_preset option
  ; temperature_k : Units.kelvin Units.qty
  ; legendre_order_max : int
  ; detailed_balance_enforced : bool
  }

(* - energy grids section - *)

(** Strictly descending [XMAS-172] energy group bounds ([173] bounds from [19.64e6 eV]
    down to [1.0e-5 eV]). Returns a fresh copy on each call. *)
val xmas_172_bounds_ev : unit -> float array

(** Strictly descending [SHEM-361] energy group bounds ([362] bounds from [20.0e6 eV] down
    to [1.0e-5 eV]). Returns a fresh copy on each call. *)
val shem_361_bounds_ev : unit -> float array

(* - pointwise and multigroup thermal kernels section - *)

(** Integrated incoherent inelastic bound-kernel scattering XS [barns] at incident energy
    [e_ev] and temperature [temp_k]. *)
val sigma_inelastic
  :  Mf7_thermal.mt4_section
  -> temp_k:float
  -> e_ev:float
  -> ?e_max_ev:float
  -> ?n_mu:int
  -> unit
  -> float

(** Total thermal scattering XS ([inelastic + optional MT=2 elastic]) in [barns]. *)
val sigma_thermal_total
  :  Mf7_thermal.thermal_material
  -> temp_k:float
  -> e_ev:float
  -> float

(** Collapses a [Mf7_thermal.thermal_material] onto descending [bounds_ev], producing
    [P0..P_max_l] CSR transfer matrices allowing thermal upscatter ([dst < src]) below
    [e_max_ev] (default [4.0 eV]) with exact discrete Maxwellian detailed balance. *)
val build_thermal_transfer
  :  Mf7_thermal.thermal_material
  -> temp_k:float
  -> bounds_ev:float array
  -> max_l:int
  -> ?e_max_ev:float
  -> ?n_energy_quad:int
  -> ?n_mu_quad:int
  -> unit
  -> (thermal_transfer_result, Atome_error.Groupr.t) result

(** Counts non-zero entries with [dst < src] (thermal upscatter) in a CSR matrix. *)
val count_upscatter_entries : Gendf.csr_scatter -> int

(** Computes the max relative detailed-balance residual
    [|Phi_M(src) * S(dst, src) - Phi_M(dst) * S(src, dst)| / max] across off-diagonal
    thermal groups ([e_hi <= e_max_ev]). *)
val max_detailed_balance_residual
  :  p0:Gendf.csr_scatter
  -> bounds_ev:float array
  -> temp_k:float
  -> e_max_ev:float
  -> ?n_energy_quad:int
  -> unit
  -> float

(* - schema 3.0.0 config helper section - *)

(** Builds a validated [Schema 3.0.0] thermal-upscatter configuration. *)
val make_schema_3_0_0_config
  :  ?preset:Mf7_thermal.moderator_preset
  -> ?upscatter_cutoff_ev:float
  -> ?legendre_order_max:int
  -> ?temperature_k:float
  -> grid:[ `Xmas_172 | `Shem_361 | `Custom of string * float array ]
  -> unit
  -> (thermal_upscatter_config, Atome_error.Groupr.t) result

(** Serializes the [Schema 3.0.0] thermal-upscatter configuration fields as JSON. *)
val schema_3_0_0_manifest_json : thermal_upscatter_config -> string

(** Projects a [thermal_upscatter_config] into an [Njoy_pipeline.groupr_config]. *)
val to_groupr_config
  :  ?sigma0_b:Units.barn Units.qty array
  -> thermal_upscatter_config
  -> Njoy_pipeline.groupr_config
