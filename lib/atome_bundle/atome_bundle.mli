(* SPDX-License-Identifier: MIT *)

(** Public entry module for [atome-ndgen.bundle]. *)

(* - constants section - *)

(** Compiler package version string (e.g. ["0.2.0"]). *)
val version : string

(* - modules section - *)

module Types = Types
module Ce_types = Ce_types
module Ce_validate = Ce_validate
module Ce_writer = Ce_writer
module Ce_reader = Ce_reader
module Hdf5 = Hdf5
module Validate = Validate
module Writer = Writer
module Reader = Reader
module Synthetic = Synthetic
module Escape_xs = Escape_xs
module Core_spectrum = Core_spectrum
module Subgroup = Subgroup
module Tone_shielding = Tone_shielding
module Collapse = Collapse
module Sph = Sph
module External_decks = External_decks
module Par = Par
module Covariance = Covariance
module Posterior_cov = Posterior_cov
module Burnup_inventory = Burnup_inventory
module Pipeline = Pipeline
module Native_pipeline = Native_pipeline
module Atg_compress = Atg_compress
module Cli = Cli

(* - functions section - *)

(** Lowercase hexadecimal SHA-256 digest of the input byte string. *)
val sha256_hex : string -> string
