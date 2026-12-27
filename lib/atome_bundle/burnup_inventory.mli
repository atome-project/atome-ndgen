(* SPDX-License-Identifier: MIT *)

(** Canonical burnup nuclide inventory and multi-library build-config generator.

    Enumerates 180 unique, strictly ascending nuclides (30 actinides [Th-230..Cm-248], 110
    fission products [Ge-72..Gd-160], and 40 structural, coolant, absorber, and moderator
    isotopes [H-1..Ni-62]) with library-specific ENDF-6 filenames and MAT identifiers for
    [JEFF-3.3], [JEFF-4.0], [ENDF/B-VIII.1], and [JENDL-5].

    Also emits validated multi-library JSON build configurations covering the [ECCO-33],
    [ECCO-1968], [XMAS-172], [SHEM-281], and [SHEM-361] group grids, thermal MF=7
    scattering-law flags, and bundle schemas [2.0.0], [3.0.0], and [3.0.0-ce]. *)

(* - types section - *)

(** Physical role of an inventory nuclide in a reactor burnup calculation. *)
type category =
  | Actinide
  | Fission_product
  | Structural
  | Coolant
  | Absorber
  | Moderator

(** Supported evaluated nuclear data libraries for multi-library builds. *)
type library =
  | Jeff33
  | Jeff40
  | Endfb81
  | Jendl5

(** Supported multigroup energy-structure presets. *)
type energy_grid =
  | Ecco33
  | Ecco1968
  | Xmas172
  | Shem281
  | Shem361

(** Target Atome bundle schema version. *)
type schema_version =
  | V2_0_0
  | V3_0_0
  | V3_0_0_ce

(** One canonical nuclide entry in the burnup inventory. *)
type nuclide_entry =
  { zai : Atome_units.Nuclide_id.t
  ; z : int
  ; a : int
  ; isomer : int
  ; symbol : string
  ; category : category
  }

(** Library-resolved ENDF-6 tape metadata for one nuclide. *)
type library_file_entry =
  { entry : nuclide_entry
  ; library : library
  ; mat : int
  ; filename : string
  }

(** Thermal scattering-law (ENDF-6 MF=7) configuration block. *)
type thermal_mf7_config =
  { enabled : bool
  ; moderators : string list
  ; max_upscatter_ev : float
  }

(** Specification for emitting a multi-library JSON build configuration. *)
type build_config_spec =
  { library : library
  ; schema : schema_version
  ; energy_grid : energy_grid
  ; allow_upscatter : bool
  ; thermal_mf7 : thermal_mf7_config
  ; data_dir : string
  ; region_ids : string list
  ; temp_grid_k : float list
  ; sigma0_grid_b : float list
  ; include_covariances : bool
  ; njoy_version : string
  ; openmc_version : string
  ; hdf5_version : string
  ; nuclides : nuclide_entry list
  }

(* - constants section - *)

(** All four supported evaluated nuclear data library presets. *)
val all_libraries : library list

(** All four supported multigroup energy-grid presets. *)
val all_energy_grids : energy_grid list

(** All three supported bundle schema versions. *)
val all_schema_versions : schema_version list

(* - catalog functions section - *)

(** Canonical catalog of 180 unique nuclides sorted strictly ascending by ZAI. *)
val catalog : nuclide_entry list

(** Filters [catalog] to entries belonging to [category], preserving ZAI order. *)
val catalog_by_category : category -> nuclide_entry list

(** Number of entries in [catalog] belonging to [category]. *)
val count_by_category : category -> int

(** Looks up a catalog entry by canonical ZAI integer. *)
val find_by_zai : int -> nuclide_entry option

(** Returns [true] iff [entries] has strictly ascending (hence unique) ZAIs. *)
val is_strictly_ascending_unique : nuclide_entry list -> bool

(* - metadata functions section - *)

(** Human-readable category label. *)
val category_name : category -> string

(** Canonical display name (e.g. ["JEFF-3.3"], ["ENDF/B-VIII.1"]). *)
val library_id : library -> string

(** Filesystem-safe lowercase library slug (e.g. ["jeff33"], ["endfb81"]). *)
val library_slug : library -> string

(** Canonical energy-grid label (e.g. ["ECCO-33"], ["XMAS-172"]). *)
val energy_grid_name : energy_grid -> string

(** Number of energy groups in the named grid preset. *)
val energy_grid_groups : energy_grid -> int

(** Schema version string (["2.0.0"], ["3.0.0"], or ["3.0.0-ce"]). *)
val schema_version_string : schema_version -> string

(** ENDF-6 MAT identifier for [entry] in [library]. *)
val mat_for_library : library -> nuclide_entry -> int

(** Library-conventional ENDF-6 filename for [entry] in [library]. *)
val filename_for_library : library -> nuclide_entry -> string

(** Resolves ENDF-6 MAT numbers and filenames for every nuclide in [entries]. *)
val resolve_library_files : library -> nuclide_entry list -> library_file_entry list

(* - config generation functions section - *)

(** Default thermal MF=7 scattering-law configuration. *)
val default_thermal_mf7_config : enabled:bool -> thermal_mf7_config

(** Builds a default multi-library configuration specification for [library].

    When [schema] is omitted, selects [V3_0_0] for [Xmas172], [Shem361], or enabled
    thermal MF=7, and [V2_0_0] otherwise. *)
val default_config_spec
  :  ?schema:schema_version
  -> ?energy_grid:energy_grid
  -> ?thermal_mf7:thermal_mf7_config
  -> ?data_dir:string
  -> ?nuclides:nuclide_entry list
  -> library
  -> build_config_spec

(** Validates [spec] and converts it to a [Yojson.Safe.t] configuration document. Returns
    [Error (Atome_error.Pipeline.Config_json_error _)] on invalid grids, empty regions,
    duplicate/unsorted nuclides, or invalid thermal MF=7 bounds. *)
val to_yojson : build_config_spec -> (Yojson.Safe.t, Atome_error.Pipeline.t) result

(** Validates [spec] and renders it as pretty-printed RFC 8259 JSON. *)
val emit_config_json : build_config_spec -> (string, Atome_error.Pipeline.t) result
