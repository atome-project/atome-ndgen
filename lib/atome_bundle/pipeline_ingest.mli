(* SPDX-License-Identifier: MIT *)

(** Internal parallel ENDF/GENDF/ERRORR ingestion, provenance hashing, and nuclide
    assembly helpers for [Pipeline]. *)

open Atome_units
open Atome_endf
open Types

(* - types section - *)

type ingest_task =
  | Gendf_tape of string
  | Fission_energy of string
  | Decay of string
  | Indep_yield of string
  | Cum_yield of string
  | Sf_yield of string

(** Aggregated parsed inputs produced by ingesting external NJOY/OpenMC artifacts. *)
type ingest_outcome =
  | Gendf_parsed of (Gendf.gendf_nuclide list, Atome_error.App.t) result
  | Fission_energy_parsed of (Mf1_mt458.fission_energy list, Atome_error.App.t) result
  | Decay_parsed of (Mf8_mt457.decay_data list, Atome_error.App.t) result
  | Yield_parsed of (Mf8_mt454_459.yield_table list, Atome_error.App.t) result

(* - constants section - *)

(** Default 8-group JEFF-3.3 delayed-neutron precursor decay constants [s^-1]. *)
val jeff_default_delayed_lambda : Units.s_inv Units.qty array

(* - functions section - *)

(** Elapsed wall-clock milliseconds since monotonic/Unix timestamp [t0]. *)
val elapsed_ms : float -> float

(** Default radiative-capture Q-value [eV] for common structural/fuel ZAIs. *)
val default_kappa_capture_ev : int -> float option

(** Deterministic SHA-256 provenance digest over [(tag, path)] input pairs. *)
val hash_input_provenance : (string * string) list -> string

(** Converts an [Atome_endf.Gendf.csr_scatter] matrix to [Types.csr_matrix]. *)
val gendf_csr_to_bundle : Gendf.csr_scatter -> csr_matrix

(** Returns an empty [g x g] CSR matrix with zero nonzeros. *)
val empty_diag_csr : int -> csr_matrix

(** True iff reaction [rx_name] has any strictly positive cross section across [g] groups. *)
val has_positive_xs : Gendf.gendf_nuclide -> int -> string -> bool

(** True iff [gn] has any positive fission spectrum, cross section, or prompt nubar. *)
val is_fissile_gnuc : Gendf.gendf_nuclide -> int -> bool

(** Returns the first non-empty delayed-neutron decay-constant array in [gnucs], or
    [jeff_default_delayed_lambda] (calling [on_default] if provided). *)
val resolve_delayed_lambda
  :  ?on_default:(unit -> unit)
  -> Gendf.gendf_nuclide list
  -> Units.s_inv Units.qty array

(** Returns the first length-[g] MT=259 [1/v] array in [gnucs], or the geometric-midpoint
    fallback computed from [energy_bounds_ev] (calling [on_fallback] if provided). *)
val resolve_base_inv_vel
  :  ?on_fallback:(unit -> unit)
  -> energy_bounds_ev:float array
  -> g:int
  -> Gendf.gendf_nuclide list
  -> float array

(** Expands a Dancoff array of length [n_reg * g] or [n_reg] to [n_reg * g], otherwise
    fills with [fallback] (calling [on_mismatch] if provided). *)
val expand_dancoff
  :  ?on_mismatch:(got:int -> expected:int -> unit)
  -> fallback:float
  -> n_reg:int
  -> g:int
  -> float array
  -> float array

(** Looks up [zai] in [d_tbl] and projects its decay data into bundle form, treating
    absent entries as stable (calling [on_missing] if provided). *)
val resolve_decay_branching
  :  ?on_missing:(unit -> unit)
  -> (int, Mf8_mt457.decay_data) Hashtbl.t
  -> int
  -> Units.s_inv Units.qty * Units.s_inv Units.qty * decay_branching

(** Expands or replicates [chi_prompt] into an [i_del * g] delayed-spectrum array. *)
val expand_chi_delayed
  :  ?on_fallback:(got:int -> expected:int -> unit)
  -> is_fiss:bool
  -> i_del:int
  -> g:int
  -> Gendf.gendf_nuclide
  -> float array

(** Returns per-family [nu_delayed] when present, else splits total uniformly over [i_del]
    families (calling [on_fallback] when non-zero total is split). *)
val expand_nu_delayed
  :  ?on_fallback:(unit -> unit)
  -> is_fiss:bool
  -> i_del:int
  -> g:int
  -> Gendf.gendf_nuclide
  -> float array

(** Portable worker entrypoint invoked from [Par.map_with_main]. *)
val run_ingest_task
  :  mat_liso:(int * int) list
  -> log:Atome_log.t
  -> ingest_task
  -> ingest_outcome * Atome_log.Entry.t list
  @@ portable

(** Replays worker log buffers in deterministic input order and extracts typed outcomes. *)
val replay_category
  :  log:Atome_log.t
  -> (ingest_outcome * Atome_log.Entry.t list, exn) result array
  -> offset:int
  -> string list
  -> (ingest_outcome -> ('a list, Atome_error.App.t) result)
  -> ('a list, Atome_error.App.t) result

(** Extracts parsed GENDF nuclides from an [ingest_outcome]. *)
val gendf_of : ingest_outcome -> (Gendf.gendf_nuclide list, Atome_error.App.t) result

(** Extracts parsed [MF=1/MT=458] fission-energy records from an [ingest_outcome]. *)
val fission_energy_of
  :  ingest_outcome
  -> (Mf1_mt458.fission_energy list, Atome_error.App.t) result

(** Extracts parsed [MF=8/MT=457] decay records from an [ingest_outcome]. *)
val decay_of : ingest_outcome -> (Mf8_mt457.decay_data list, Atome_error.App.t) result

(** Extracts parsed [MF=8/MT=454/459] yield tables from an [ingest_outcome]. *)
val yields_of
  :  ingest_outcome
  -> (Mf8_mt454_459.yield_table list, Atome_error.App.t) result

(** Assembles per-nuclide transmutation branching arrays from build-config entries. *)
val build_transmutation_for_nuclide
  :  zai:int
  -> gn:Gendf.gendf_nuclide
  -> g:int
  -> Pipeline_config.transmutation_entry_cfg list
  -> (transmutation_branching, Atome_error.Pipeline.t) result

(** Collapses per-region fine-group inverse neutron velocities onto [target_bounds]. *)
val compute_region_coarse_inv_vel
  :  fine_bounds:Units.ev Units.qty array
  -> target_bounds:Units.ev Units.qty array
  -> region_ids:string array
  -> region_spectra:(string * float array) list
  -> default_flux:float array
  -> base_inv_vel:float array
  -> (float array, Atome_error.Pipeline.t) result

(** Scans ENDF files to build a [(MAT, LISO)] isomer lookup list. *)
val collect_mat_liso_from_endf_files
  :  string list
  -> ((int * int) list, Atome_error.App.t) result

(** Verifies all ingested GENDF nuclides share identical energy, T, and [sigma0] grids. *)
val check_gnuc_grid_compatibility
  :  Gendf.gendf_nuclide
  -> Gendf.gendf_nuclide list
  -> (unit, Atome_error.Pipeline.t) result

(** Ingests and assembles Schema 2.0.0 multigroup covariances for the configured nuclides. *)
val build_covariances
  :  log:Atome_log.t
  -> Pipeline_config.build_config
  -> mat_liso:(int * int) list
  -> energy_bounds_ev:Units.ev Units.qty array
  -> nuclides:nuclide_data array
  -> (nuclide_covariance array, Atome_error.App.t) result
