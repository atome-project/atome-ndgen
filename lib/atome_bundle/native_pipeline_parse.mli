(* SPDX-License-Identifier: MIT *)

(** Internal JSON configuration parsing, ENDF-6 base tape ingestion, provenance hashing,
    and domain-partitioned parallel compilation helpers for [Native_pipeline]. *)

open Atome_units
open Atome_endf

(* - types section - *)

(** Parsed ENDF-6 tape metadata and raw sections prior to reconstruction/broadening. *)
type parsed_endf_base =
  { mat : int
  ; zai : Nuclide_id.t
  ; awr : float
  ; q_fission_ev : float
  ; kappa_prompt_ev : Units.ev Units.qty
  ; kappa_decay_ev : Units.ev Units.qty
  ; mf2_opt : Mf2_resonance.mf2_section option
  ; mf3 : Mf3_xs.mf3_section list
  ; nubars : Mf1_nubar.nubar_section list
  ; mf4 : Mf4_angle.mf4_section list
  ; mf5 : Mf5_energy.mf5_section list
  ; mf6 : Mf6_correlated.mf6_section list
  ; mf3x : Mf3x_cov.cov_section list
  ; urr_lssf : int
  ; endf_path : string
  }

(** Reconstructed, Doppler-broadened, and PURR-processed ENDF-6 nuclide data. *)
type compiled_endf =
  { mat : int
  ; zai : Nuclide_id.t
  ; awr : float
  ; q_fission_ev : float
  ; kappa_prompt_ev : Units.ev Units.qty
  ; kappa_decay_ev : Units.ev Units.qty
  ; recon : Reconr.reconstructed_nuclide
  ; broadened : (Units.kelvin Units.qty * Reconr.reconstructed_nuclide) array
  ; urr_by_temp : Njoy_pipeline.prob_table array array
  ; urr_lssf : int
  ; mf3 : Mf3_xs.mf3_section list
  ; nubars : Mf1_nubar.nubar_section list
  ; mf4 : Mf4_angle.mf4_section list
  ; mf5 : Mf5_energy.mf5_section list
  ; mf6 : Mf6_correlated.mf6_section list
  ; mf3x : Mf3x_cov.cov_section list
  ; endf_path : string
  }

(* - constants section - *)

(** Default multigroup temperature grid [K]. *)
val default_temp_grid : float array

(** Default Bondarenko background cross-section grid [b]. *)
val default_sigma0_grid : float array

(* - json helpers section - *)

(** Monadic bind for [result] values. *)
val ( let* ) : ('a, 'b) result -> ('a -> ('c, 'b) result) -> ('c, 'b) result @@ portable

(** Extracts an optional string field from a JSON object. *)
val get_string_opt
  :  [> `Assoc of ('a * [> `String of 'b ]) list ]
  -> 'a
  -> 'b option
  @@ portable

(** Extracts a float field (accepting JSON ints) with fallback [default]. *)
val get_float_default
  :  [> `Assoc of ('a * [> `Float of float | `Int of int ]) list ]
  -> 'a
  -> float
  -> float
  @@ portable

(** Extracts an int field with fallback [default]. *)
val get_int_default
  :  [> `Assoc of ('a * [> `Int of 'b ]) list ]
  -> 'a
  -> 'b
  -> 'b
  @@ portable

(** Extracts a bool field with fallback [default]. *)
val get_bool_default
  :  [> `Assoc of ('a * [> `Bool of 'b ]) list ]
  -> 'a
  -> 'b
  -> 'b
  @@ portable

(** Extracts a list of strings (supporting object entries or bare strings) from a JSON
    array field. *)
val get_string_list
  :  [> `Assoc of
        ('a
        * [> `List of
             [> `Assoc of (string * [> `String of 'b ]) list | `String of 'b ] list
          ])
          list
     ]
  -> 'a
  -> 'b list
  @@ portable

(** Extracts [(name, bound_zai, path)] thermal scattering entries from a JSON array field. *)
val get_tsl_entries
  :  [> `Assoc of
        ('a
        * [> `List of [> `Assoc of (string * [> `Int of 'b | `String of 'c ]) list ] list
          ])
          list
     ]
  -> 'a
  -> ('c * 'b * 'c) list
  @@ portable

(** Extracts an optional float array field (accepting JSON ints) from a JSON object. *)
val get_float_array_opt
  :  [> `Assoc of ('a * [> `List of [> `Float of float | `Int of int ] list ]) list ]
  -> 'a
  -> float array option
  @@ portable

(** Resolves [p] relative to [base_dir] unless [p] is already absolute. *)
val resolve_rel : string -> string -> string @@ portable

(** Loads and parses a JSON configuration file at [cfg_path]. *)
val load_json_config : cfg_path:string -> (Yojson.Safe.t, Atome_error.App.t) result

(** Computes a combined SHA-256 provenance digest over [paths]. *)
val hash_files : string list -> string

(* - endf ingestion section - *)

(** Parses an ENDF-6 file into [parsed_endf_base] before resonance reconstruction. *)
val parse_endf_base : string -> (parsed_endf_base, Atome_error.App.t) result @@ portable

(** Reconstructs, broadens, and generates URR probability tables for one ENDF-6 tape. *)
val compile_one_endf
  :  inner_dom:int
  -> recon_cfg:Njoy_pipeline.reconr_config
  -> broad_cfg:Njoy_pipeline.broadr_config
  -> purr_cfg:Njoy_pipeline.purr_config
  -> string
  -> (compiled_endf, Atome_error.App.t) result
  @@ portable

(** Pre-parses tapes to count resonances, then partitions [total_dom] domains across light
    parallel nuclides and heavy resonance actinides. *)
val partition_and_compile_endf
  :  total_dom:int
  -> files:string list
  -> run_file:(inner_dom:int -> string -> ('a, Atome_error.App.t) result) @ portable
  -> ('a list * int * int, Atome_error.App.t) result
  @@ portable
