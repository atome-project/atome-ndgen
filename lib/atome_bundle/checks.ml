(* SPDX-License-Identifier: MIT *)

(** Allocation-free string-array lookup and unboxed numeric reductions shared by the
    bundle validators and the group collapse. *)

module F = Stdlib_upstream_compatible.Float_u

(* - functions section - *)

let[@zero_alloc] find_index_null (arr : string array) (needle : string) : int or_null =
  let n = Array.length arr in
  let mutable found = -1 in
  let mutable i = 0 in
  while found < 0 && i < n do
    if String.equal arr.(i) needle then found <- i else i <- i + 1
  done;
  if found >= 0 then This found else Null
;;

let[@zero_alloc] all_finite (arr : float array) : bool =
  let n = Array.length arr in
  let mutable ok = true in
  let mutable i = 0 in
  while ok && i < n do
    if not (Float.is_finite arr.(i)) then ok <- false;
    i <- i + 1
  done;
  ok
;;

let[@zero_alloc] all_pos_finite (arr : float array) : bool =
  let n = Array.length arr in
  let mutable ok = true in
  let mutable i = 0 in
  while ok && i < n do
    let v = arr.(i) in
    if not (Float.is_finite v && v > 0.0) then ok <- false;
    i <- i + 1
  done;
  ok
;;

let[@zero_alloc] all_nonneg_finite (arr : float array) : bool =
  let n = Array.length arr in
  let mutable ok = true in
  let mutable i = 0 in
  while ok && i < n do
    let v = arr.(i) in
    if not (Float.is_finite v && v >= 0.0) then ok <- false;
    i <- i + 1
  done;
  ok
;;

let[@zero_alloc] all_in_range (arr : float array) ~lo ~hi : bool =
  let n = Array.length arr in
  let mutable ok = true in
  let mutable i = 0 in
  while ok && i < n do
    let v = arr.(i) in
    if not (Float.is_finite v && v >= lo && v <= hi) then ok <- false;
    i <- i + 1
  done;
  ok
;;

let[@zero_alloc] max_abs_f64_u (arr : float array) : float# =
  let n = Array.length arr in
  let mutable m = #0.0 in
  for i = 0 to n - 1 do
    let v = F.of_float arr.(i) in
    let av = F.abs v in
    if F.to_float av > F.to_float m then m <- av
  done;
  m
;;

let max_abs_f64 (arr : float array) : float = F.to_float (max_abs_f64_u arr)

let[@zero_alloc] sum_f64_u (arr : float array) : float# =
  let n = Array.length arr in
  let mutable s = #0.0 in
  for i = 0 to n - 1 do
    s <- F.add s (F.of_float arr.(i))
  done;
  s
;;

let[@zero_alloc] contains_substring ~(haystack : string) ~(needle : string) : bool =
  let hl = String.length haystack in
  let nl = String.length needle in
  if nl = 0
  then true
  else if nl > hl
  then false
  else (
    let mutable found = false in
    let mutable i = 0 in
    while (not found) && i <= hl - nl do
      let mutable j = 0 in
      let mutable eq = true in
      while eq && j < nl do
        if String.get haystack (i + j) <> String.get needle j
        then eq <- false
        else j <- j + 1
      done;
      if eq then found <- true else i <- i + 1
    done;
    found)
;;
