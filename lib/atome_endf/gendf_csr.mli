@@ (* SPDX-License-Identifier: MIT *) portable

(** Internal CSR scattering and column-normalized fission-spectrum matrix builders. *)

open Atome_units

(* - types section - *)

type sparse_entry =
  { dst : Group_idx.dst
  ; src : Group_idx.src
  ; value : float
  }

(** Compressed sparse row ([row = dst, col = src]) multigroup scattering matrix. *)
type csr_scatter =
  { n_rows : int
  ; n_cols : int
  ; indptr : int array
  ; indices : int array
  ; values : float array
  }

(** Mutable sparse row accumulator bucket used during CSR assembly. *)
type row_bucket

(* - functions section - *)

(** Returns an empty [ng x ng] CSR scattering matrix. *)
val empty_csr : ng:int -> keep_diag:bool -> csr_scatter

(** Allocates a growable per-row [(col, value)] accumulator bucket. *)
val make_row_bucket : unit -> row_bucket

(** Appends [(col, value)] into [bucket], growing capacity geometrically. *)
val push_row_bucket : row_bucket -> int -> float -> unit

(** Builds a sorted-column CSR matrix from [row_bucket] accumulators. *)
val csr_of_row_buckets : ng:int -> keep_diag:bool -> row_bucket array -> csr_scatter

(** Builds a sorted-column CSR matrix from per-row [(col, value)] association lists. *)
val csr_of_buckets : ng:int -> keep_diag:bool -> (int * float) list array -> csr_scatter

(** Builds a column-normalized CSR [chi_matrix] from per-row buckets, or [None] if empty. *)
val csr_col_normalized_of_buckets
  :  ng:int
  -> (int * float) list array
  -> csr_scatter option
