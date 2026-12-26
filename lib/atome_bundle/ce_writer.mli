(* SPDX-License-Identifier: MIT *)

(** Deterministic atomic HDF5 writer for [Schema 3.0.0-ce] continuous-energy bundles. *)

(* - functions section - *)

(** Validates [b] and atomically emits [bundle.h5] + [manifest.json] in [out_dir],
    returning the SHA-256 hex digest of [bundle.h5]. *)
val write_ce_bundle
  :  out_dir:string
  -> Ce_types.ce_bundle
  -> (string, Atome_error.Ce_validate.t) result
