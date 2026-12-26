@@ (* SPDX-License-Identifier: MIT *) portable

(** Lightweight deterministic data-parallel map over immutable ['a iarray] inputs for
    [atome_endf] intra-nuclide parallelism, statically checked by OxCaml modes: [f] must
    be [portable] (capturing no shared mutable state) and results are always returned in
    input order. *)

(* - functions section - *)

(** Spawned workers plus the caller: [Domain.recommended_domain_count ()]. *)
val default_domains : unit -> int

(** [map ?domains f xs] evaluates [f (Iarray.get xs i)] for every [i] on up to
    [domains - 1] spawned domains plus the calling domain, returning each item's outcome
    ([Ok v] or [Error exn]) in exact input order. With [domains <= 1] or at most one item,
    nothing is spawned. *)
val map
  : ('a : value mod contended portable) 'b.
  ?domains:int -> ('a -> 'b) @ portable -> 'a iarray -> ('b, exn) result array
