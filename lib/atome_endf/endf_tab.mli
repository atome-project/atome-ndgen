@@ (* SPDX-License-Identifier: MIT *) portable

(** ENDF-6 [TAB1] and [TAB2] data structures, parsers, and [INT=1..5] interpolation laws. *)

(* - types section - *)

(** ENDF-6 interpolation law identifiers ([INT = 1..5]). *)
type interp_law =
  | Histogram
  | Lin_lin
  | Lin_log
  | Log_lin
  | Log_log

(** One [(NBT, INT)] interpolation region ending at 1-based knot index [nbt]. *)
type interp_region =
  { nbt : int
  ; law : interp_law
  }

(** ENDF-6 [TAB1] one-dimensional tabulated function. *)
type tab1 =
  { c1 : float
  ; c2 : float
  ; l1 : int
  ; l2 : int
  ; regions : interp_region array
  ; x : float array
  ; y : float array
  }

(** ENDF-6 [TAB2] two-dimensional family of [TAB1] tables indexed by [z]. *)
type tab2 =
  { c1 : float
  ; c2 : float
  ; l1 : int
  ; l2 : int
  ; regions : interp_region array
  ; z : float array
  ; tables : tab1 array
  }

(* - functions section - *)

(** Maps an interpolation law to its ENDF-6 integer code ([1..5]). *)
val int_of_law : interp_law -> int

(** Parses an ENDF-6 interpolation code ([1..5], corresponding-point [11..15], or
    unit-base [21..25]), returning [None] otherwise. *)
val law_of_int : int -> interp_law option

(** Parses a TAB1 record from [tape] starting at card [idx]. Returns [(tab1, next_idx)]
    where [next_idx] is the first card after the TAB1. *)
val parse_tab1_tape
  :  Endf_record.tape
  -> int
  -> (tab1 * int, Atome_error.Endf_tab.t) result

(** Parses a TAB2 record from [tape] starting at card [idx]. Returns [(tab2, next_idx)]. *)
val parse_tab2_tape
  :  Endf_record.tape
  -> int
  -> (tab2 * int, Atome_error.Endf_tab.t) result

(** Binary search: finds the bracket index [i] such that [x.(i) <= query < x.(i+1)].
    Returns [None] if query is out of range. *)
val find_bracket : float array -> float -> int option

(** Zero-alloc fast-path [TAB1] evaluator returning an unboxed pair [#(ok, value)] in CPU
    registers (avoiding [result] and [float] heap boxing inside inner quadrature loops).
    Callers fall back to [eval_tab1] when [ok = false] to emit a typed error. *)
val eval_tab1_fast_u : tab1 -> float# -> #(bool * float#)
[@@zero_alloc]

(** Evaluates the TAB1 function at [query] using the appropriate INT law, falling back to
    [Lin_log]/[Lin_lin] for non-positive log-law arguments per ENDF-6 [terp1] rules.
    Returns [Error Out_of_range_query] when [query] is outside the table bounds. *)
val eval_tab1 : tab1 -> float -> (float, Atome_error.Endf_tab.t) result

(** Evaluates the TAB2 function at [(z_query, x_query)] by interpolating between child
    TAB1 tables along [z] then evaluating at [x_query]. *)
val eval_tab2 : tab2 -> float -> float -> (float, Atome_error.Endf_tab.t) result
