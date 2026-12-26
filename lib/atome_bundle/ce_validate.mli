@@ (* SPDX-License-Identifier: MIT *) portable

(** Fail-closed validator for continuous-energy [Schema 3.0.0-ce] bundles bridging
    [atome-ndgen] and [atome-mc]. *)

(* - functions section - *)

(** Validates ascending ZAIs, ascending temperatures (K), ascending union/local energy
    grids (eV), [union_grid_idx] bounds, non-negative finite XS (barns), [MT=1] channel
    closure, and URR probability-table invariants. *)
val validate_ce_bundle : Ce_types.ce_bundle -> (unit, Atome_error.Ce_validate.t) result
