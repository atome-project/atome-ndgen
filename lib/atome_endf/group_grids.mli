@@ (* SPDX-License-Identifier: MIT *) portable

(** Exact published descending energy group boundary tables in [eV].

    All tables are strictly descending, strictly positive, and match the canonical
    NJOY2016 / CEA / OECD-NEA definitions verbatim: ECCO-33 ([ign=19]), XMAS-172
    ([ign=18]), SHEM-281 ([ign=24]), SHEM-361 ([ign=26]), and ECCO-1968 ([ign=20]). *)

(* - functions section - *)

(** Returns a fresh copy of the exact 34-bound descending ECCO-33 grid in [eV]. *)
val ecco_33_bounds_ev : unit -> float array

(** Returns a fresh copy of the exact 173-bound descending XMAS-172 grid in [eV]. *)
val xmas_172_bounds_ev : unit -> float array

(** Returns a fresh copy of the exact 282-bound descending SHEM-281 grid in [eV]. *)
val shem_281_bounds_ev : unit -> float array

(** Returns a fresh copy of the exact 362-bound descending SHEM-361 grid in [eV]. *)
val shem_361_bounds_ev : unit -> float array

(** Returns a fresh copy of the exact 1969-bound descending ECCO-1968 grid in [eV]. *)
val ecco_1968_bounds_ev : unit -> float array

(** Resolves a grid name (case-insensitive, ignoring [-], [_], and spaces) among
    ["ecco33"], ["xmas172"], ["shem281"], ["shem361"], and ["ecco1968"]. *)
val by_name : string -> float array option
