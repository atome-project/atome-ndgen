(* SPDX-License-Identifier: MIT *)

(** Read-back verifier for [Schema 3.0.0-ce] continuous-energy HDF5 bundles. *)

(* - functions section - *)

(** Reads [manifest.json] and [bundle.h5] from [dir], verifies [schema_version] and
    [bundle_sha256], reconstructs [Ce_types.ce_bundle], and validates all invariants. *)
val read_ce_bundle : string -> (Ce_types.ce_bundle, Atome_error.Ce_validate.t) result
