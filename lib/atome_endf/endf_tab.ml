(* SPDX-License-Identifier: MIT *)

module F = Stdlib_upstream_compatible.Float_u
module E = Atome_error.Endf_tab
module R = Atome_error.Endf_record

(* - types section - *)

type interp_law =
  | Histogram
  | Lin_lin
  | Lin_log
  | Log_lin
  | Log_log

type interp_region =
  { nbt : int
  ; law : interp_law
  }

type tab1 =
  { c1 : float
  ; c2 : float
  ; l1 : int
  ; l2 : int
  ; regions : interp_region array
  ; x : float array
  ; y : float array
  }

type tab2 =
  { c1 : float
  ; c2 : float
  ; l1 : int
  ; l2 : int
  ; regions : interp_region array
  ; z : float array
  ; tables : tab1 array
  }

(* - internal helpers section - *)

let[@cold] err_endf (e : R.t) : ('a, E.t) result = Error (E.Endf_error e)

let[@cold] err_invalid_interp_code code : ('a, E.t) result =
  Error (E.Invalid_interp_code code)
;;

let[@cold] err_non_ascending_x ~idx ~prev ~cur : ('a, E.t) result =
  Error (E.Non_ascending_x { idx; prev = F.of_float prev; cur = F.of_float cur })
;;

let[@cold] err_empty_table () : ('a, E.t) result = Error E.Empty_table

let[@cold] err_mismatched_xy ~nx ~ny : ('a, E.t) result =
  Error (E.Mismatched_xy_length { nx; ny })
;;

let[@cold] err_invalid_nbt ~idx ~nbt ~np : ('a, E.t) result =
  Error (E.Invalid_nbt { idx; nbt; np })
;;

let[@cold] err_region_count ~got ~expected : ('a, E.t) result =
  Error (E.Region_count_mismatch { got; expected })
;;

let[@cold] err_out_of_range ~x ~lo ~hi : ('a, E.t) result =
  Error
    (E.Out_of_range_query { x = F.of_float x; lo = F.of_float lo; hi = F.of_float hi })
;;

let[@cold] err_invalid_log ~law ~x ~y : ('a, E.t) result =
  Error (E.Invalid_log_argument { law; x = F.of_float x; y = F.of_float y })
;;

let[@cold] err_non_positive_spacing ~idx ~x0 ~x1 : ('a, E.t) result =
  Error (E.Non_positive_spacing { idx; x0 = F.of_float x0; x1 = F.of_float x1 })
;;

(* - functions section - *)

let int_of_law = function
  | Histogram -> 1
  | Lin_lin -> 2
  | Lin_log -> 3
  | Log_lin -> 4
  | Log_log -> 5
;;

let law_of_int = function
  | 1 | 11 | 21 -> Some Histogram
  | 2 | 12 | 22 -> Some Lin_lin
  | 3 | 13 | 23 -> Some Lin_log
  | 4 | 14 | 24 -> Some Log_lin
  | 5 | 15 | 25 -> Some Log_log
  | _ -> None
;;

(** Extracts the raw text of card [i] from [tape]. *)
let card_text (tape : Endf_record.tape) (i : int) : string =
  String.sub tape.text tape.line_start.(i) (tape.line_end.(i) - tape.line_start.(i))
;;

(** Parses one integer field from a card field string. *)
let parse_int_field (field : string) : (int, E.t) result =
  match Endf_record.parse_endf_int field with
  | Ok v -> Ok v
  | Error e -> err_endf e
;;

(** Parses one float field from a card field string. *)
let parse_float_field (field : string) : (float, E.t) result =
  match Endf_record.parse_endf_float field with
  | Ok v -> Ok v
  | Error e -> err_endf e
;;

(** Reads [nr] integer pairs (NBT, INT) from cards starting at [start_idx]. Each card
    holds 3 pairs (6 integer fields). Returns (regions, next_idx). *)
let read_interp_regions (tape : Endf_record.tape) (start_idx : int) (nr : int)
  : (interp_region array * int, E.t) result
  =
  if nr < 0
  then err_region_count ~got:nr ~expected:0
  else if nr = 0
  then Ok ([||], start_idx)
  else (
    let regions = Array.make nr { nbt = 0; law = Histogram } in
    let n_cards = (nr + 2) / 3 in
    let parse_card_pairs idx pair_off =
      match Endf_record.parse_card (card_text tape idx) with
      | Error e -> Error (E.Endf_error e)
      | Ok card ->
        let fields = [| card.f1; card.f2; card.f3; card.f4; card.f5; card.f6 |] in
        let rec loop field_off acc =
          if field_off >= 6 || pair_off + acc >= nr
          then Ok (pair_off + acc)
          else (
            match parse_int_field fields.(field_off) with
            | Error e -> Error e
            | Ok nbt ->
              (match parse_int_field fields.(field_off + 1) with
               | Error e -> Error e
               | Ok int_code ->
                 (match law_of_int int_code with
                  | None -> err_invalid_interp_code int_code
                  | Some law ->
                    regions.(pair_off + acc) <- { nbt; law };
                    loop (field_off + 2) (acc + 1))))
        in
        loop 0 0
    in
    let rec loop card_off pair_off =
      if pair_off >= nr
      then Ok (regions, start_idx + n_cards)
      else (
        let idx = start_idx + card_off in
        if idx >= Endf_record.tape_length tape
        then err_endf R.Unexpected_eof_list_header
        else (
          match parse_card_pairs idx pair_off with
          | Error e -> Error e
          | Ok next_pair -> loop (card_off + 1) next_pair))
    in
    loop 0 0)
;;

(** Reads [np] float pairs (x, y) from cards starting at [start_idx]. Each card holds 3
    pairs (6 float fields). Returns (x_arr, y_arr, next_idx). *)
let read_xy_pairs (tape : Endf_record.tape) (start_idx : int) (np : int)
  : (float array * float array * int, E.t) result
  =
  if np <= 0
  then err_empty_table ()
  else (
    let xs = Array.make np 0.0 in
    let ys = Array.make np 0.0 in
    let n_cards = (np + 2) / 3 in
    let parse_card_pairs idx pair_off =
      match Endf_record.parse_card (card_text tape idx) with
      | Error e -> Error (E.Endf_error e)
      | Ok card ->
        let fields = [| card.f1; card.f2; card.f3; card.f4; card.f5; card.f6 |] in
        let rec loop field_off acc =
          if field_off >= 6 || pair_off + acc >= np
          then Ok (pair_off + acc)
          else (
            match parse_float_field fields.(field_off) with
            | Error e -> Error e
            | Ok xv ->
              (match parse_float_field fields.(field_off + 1) with
               | Error e -> Error e
               | Ok yv ->
                 xs.(pair_off + acc) <- xv;
                 ys.(pair_off + acc) <- yv;
                 loop (field_off + 2) (acc + 1)))
        in
        loop 0 0
    in
    let rec loop card_off pair_off =
      if pair_off >= np
      then Ok (xs, ys, start_idx + n_cards)
      else (
        let idx = start_idx + card_off in
        if idx >= Endf_record.tape_length tape
        then err_endf R.Unexpected_eof_list_header
        else (
          match parse_card_pairs idx pair_off with
          | Error e -> Error e
          | Ok next_pair -> loop (card_off + 1) next_pair))
    in
    loop 0 0)
;;

(** Validates that interpolation regions are non-empty, strictly ascending in [nbt],
    bounded in [[1, n]], and end at [n]. *)
let validate_regions (regions : interp_region array) (n : int) : (unit, E.t) result =
  let nr = Array.length regions in
  if nr = 0
  then err_region_count ~got:0 ~expected:1
  else (
    let rec check_regions i prev_nbt =
      if i >= nr
      then
        if prev_nbt <> n then err_invalid_nbt ~idx:(nr - 1) ~nbt:prev_nbt ~np:n else Ok ()
      else (
        let r = regions.(i) in
        if r.nbt <= prev_nbt || r.nbt > n
        then err_invalid_nbt ~idx:i ~nbt:r.nbt ~np:n
        else check_regions (i + 1) r.nbt)
    in
    check_regions 0 0)
;;

(** Validates that [x] is finite and weakly ascending (non-decreasing), allowing ENDF-6
    jump discontinuities where [x.(i) = x.(i - 1)]. *)
let validate_ascending_axis (axis : float array) : (unit, E.t) result =
  let n = Array.length axis in
  if n = 0
  then err_empty_table ()
  else (
    let rec check i =
      if i >= n
      then Ok ()
      else if not (Float.is_finite axis.(i))
      then err_invalid_log ~law:"non-finite" ~x:axis.(i) ~y:0.0
      else if i > 0 && not (axis.(i) >= axis.(i - 1))
      then err_non_ascending_x ~idx:i ~prev:axis.(i - 1) ~cur:axis.(i)
      else check (i + 1)
    in
    check 0)
;;

(** Validates that x/y values are finite, x is weakly ascending (allowing ENDF-6 jump
    discontinuities), and regions are well-formed. *)
let validate_tab1 (regions : interp_region array) (x : float array) (y : float array)
  : (unit, E.t) result
  =
  let np = Array.length x in
  if np = 0
  then err_empty_table ()
  else if Array.length y <> np
  then err_mismatched_xy ~nx:np ~ny:(Array.length y)
  else (
    match validate_ascending_axis x with
    | Error e -> Error e
    | Ok () ->
      let rec check_y i =
        if i >= np
        then Ok ()
        else if not (Float.is_finite y.(i))
        then err_invalid_log ~law:"non-finite" ~x:x.(i) ~y:y.(i)
        else check_y (i + 1)
      in
      (match check_y 0 with
       | Error e -> Error e
       | Ok () -> validate_regions regions np))
;;

(** Parses a TAB1 record from [tape] starting at card [idx]. Returns (tab1, next_idx)
    where next_idx is the first card after the TAB1. *)
let parse_tab1_tape (tape : Endf_record.tape) (idx : int) : (tab1 * int, E.t) result =
  match Endf_record.parse_cont_tape tape idx with
  | Error e -> err_endf e
  | Ok head ->
    let nr = head.n1 in
    let np = head.n2 in
    (match read_interp_regions tape (idx + 1) nr with
     | Error e -> Error e
     | Ok (regions, data_start) ->
       (match read_xy_pairs tape data_start np with
        | Error e -> Error e
        | Ok (x, y, next_idx) ->
          (match validate_tab1 regions x y with
           | Error e -> Error e
           | Ok () ->
             Ok
               ( { c1 = head.c1; c2 = head.c2; l1 = head.l1; l2 = head.l2; regions; x; y }
               , next_idx ))))
;;

(** Parses a TAB2 record from [tape] starting at card [idx]. Returns (tab2, next_idx). *)
let parse_tab2_tape (tape : Endf_record.tape) (idx : int) : (tab2 * int, E.t) result =
  match Endf_record.parse_cont_tape tape idx with
  | Error e -> err_endf e
  | Ok head ->
    let nr = head.n1 in
    let nz = head.n2 in
    if nz <= 0
    then err_empty_table ()
    else (
      match read_interp_regions tape (idx + 1) nr with
      | Error e -> Error e
      | Ok (regions, tables_start) ->
        (* ENDF-6 TAB2: no separate z_vals block. Each child TAB1's C2 field carries its
           z_i value. Read NZ child TAB1 records directly after interp regions. *)
        let rec read_tables t_off cur_idx acc_tables acc_z =
          if t_off >= nz
          then
            Ok
              ( Array.of_list (List.rev acc_tables)
              , Array.of_list (List.rev acc_z)
              , cur_idx )
          else (
            match parse_tab1_tape tape cur_idx with
            | Error e -> Error e
            | Ok (t, next_idx) ->
              read_tables (t_off + 1) next_idx (t :: acc_tables) (t.c2 :: acc_z))
        in
        (match read_tables 0 tables_start [] [] with
         | Error e -> Error e
         | Ok (tab1_arr, z_arr, next_idx) ->
           (match validate_ascending_axis z_arr with
            | Error e -> Error e
            | Ok () ->
              (match validate_regions regions nz with
               | Error e -> Error e
               | Ok () ->
                 Ok
                   ( { c1 = head.c1
                     ; c2 = head.c2
                     ; l1 = head.l1
                     ; l2 = head.l2
                     ; regions
                     ; z = z_arr
                     ; tables = tab1_arr
                     }
                   , next_idx )))))
;;

(** Zero-alloc binary search: returns bracket index [i] such that
    [x.(i) <= query < x.(i+1)], or [-1] if out of range / NaN. *)
let[@inline] [@zero_alloc] find_bracket_idx (x : float array) (query : float) : int =
  let n = Array.length x in
  if n = 0 || Float.is_nan query || query < x.(0) || query > x.(n - 1)
  then -1
  else if n = 1
  then if query = x.(0) then 0 else -1
  else if query = x.(n - 1)
  then n - 2
  else (
    let mutable lo = 0 in
    let mutable hi = n - 1 in
    while hi - lo > 1 do
      let mid = (lo + hi) lsr 1 in
      if x.(mid) <= query then lo <- mid else hi <- mid
    done;
    lo)
;;

let find_bracket (x : float array) (query : float) : int option =
  let i = find_bracket_idx x query in
  if i < 0 then None else Some i
;;

(** Finds the interpolation law for the bracket starting at 0-based knot [i]. The 1-based
    right-knot index is [i+2]; finds the first region with [nbt >= i+2]. *)
let[@inline] [@zero_alloc] law_for_bracket (regions : interp_region array) (i : int)
  : interp_law
  =
  let right_knot_1based = i + 2 in
  let n = Array.length regions in
  let mutable r = 0 in
  let mutable law = Lin_lin in
  while r < n do
    if regions.(r).nbt >= right_knot_1based
    then (
      law <- regions.(r).law;
      r <- n)
    else r <- r + 1
  done;
  law
;;

(** Zero-alloc TAB1 fast-path evaluator for finite in-range queries. Returns
    [#(ok, value)] with [ok = false] when the caller should fall back to [eval_tab1] for
    typed error reporting. *)
let[@zero_alloc] eval_tab1_fast_u (t : tab1) (query_u : float#) : #(bool * float#) =
  let query = F.to_float query_u in
  let n = Array.length t.x in
  if n = 0
  then #(false, #0.0)
  else (
    let i = find_bracket_idx t.x query in
    if i < 0
    then #(false, #0.0)
    else if query = t.x.(n - 1)
    then #(true, F.of_float t.y.(n - 1))
    else if query = t.x.(i)
    then #(true, F.of_float t.y.(i))
    else (
      let x0 = t.x.(i) in
      let x1 = t.x.(i + 1) in
      let y0 = t.y.(i) in
      let y1 = t.y.(i + 1) in
      if x1 <= x0
      then #(false, #0.0)
      else (
        let law = law_for_bracket t.regions i in
        let lin_lin () =
          let dx = x1 -. x0 in
          #(true, F.of_float (y0 +. ((y1 -. y0) *. (query -. x0) /. dx)))
        in
        match law with
        | Histogram -> #(true, F.of_float y0)
        | Lin_lin -> lin_lin ()
        | Lin_log ->
          if query <= 0.0 || x0 <= 0.0 || x1 <= 0.0
          then lin_lin ()
          else (
            let ln_x = log (query /. x0) in
            let ln_dx = log (x1 /. x0) in
            #(true, F.of_float (y0 +. ((y1 -. y0) *. ln_x /. ln_dx))))
        | Log_lin ->
          if y0 <= 0.0 || y1 <= 0.0
          then lin_lin ()
          else (
            let dx = x1 -. x0 in
            let ln_y_ratio = log (y1 /. y0) in
            #(true, F.of_float (y0 *. exp (ln_y_ratio *. (query -. x0) /. dx))))
        | Log_log ->
          if query <= 0.0 || x0 <= 0.0 || x1 <= 0.0
          then lin_lin ()
          else if y0 <= 0.0 || y1 <= 0.0
          then (
            let ln_x = log (query /. x0) in
            let ln_dx = log (x1 /. x0) in
            #(true, F.of_float (y0 +. ((y1 -. y0) *. ln_x /. ln_dx))))
          else (
            let ln_x_ratio = log (query /. x0) in
            let ln_dx_ratio = log (x1 /. x0) in
            let ln_y_ratio = log (y1 /. y0) in
            #(true, F.of_float (y0 *. exp (ln_y_ratio *. ln_x_ratio /. ln_dx_ratio)))))))
;;

(** Evaluates the TAB1 function at [query] using the appropriate INT law. *)
let eval_tab1 (t : tab1) (query : float) : (float, E.t) result =
  let n = Array.length t.x in
  if n = 0
  then err_empty_table ()
  else (
    let i = find_bracket_idx t.x query in
    if i < 0
    then err_out_of_range ~x:query ~lo:t.x.(0) ~hi:t.x.(n - 1)
    else if query = t.x.(n - 1)
    then Ok t.y.(n - 1)
    else if query = t.x.(i)
    then Ok t.y.(i)
    else (
      let x0 = t.x.(i) in
      let x1 = t.x.(i + 1) in
      let y0 = t.y.(i) in
      let y1 = t.y.(i + 1) in
      if x1 <= x0
      then err_non_positive_spacing ~idx:i ~x0 ~x1
      else (
        let law = law_for_bracket t.regions i in
        let lin_lin () =
          let dx = x1 -. x0 in
          Ok (y0 +. ((y1 -. y0) *. (query -. x0) /. dx))
        in
        match law with
        | Histogram -> Ok y0
        | Lin_lin -> lin_lin ()
        | Lin_log ->
          if query <= 0.0 || x0 <= 0.0 || x1 <= 0.0
          then lin_lin ()
          else (
            let ln_x = log (query /. x0) in
            let ln_dx = log (x1 /. x0) in
            Ok (y0 +. ((y1 -. y0) *. ln_x /. ln_dx)))
        | Log_lin ->
          if y0 <= 0.0 || y1 <= 0.0
          then lin_lin ()
          else (
            let dx = x1 -. x0 in
            let ln_y_ratio = log (y1 /. y0) in
            Ok (y0 *. exp (ln_y_ratio *. (query -. x0) /. dx)))
        | Log_log ->
          if query <= 0.0 || x0 <= 0.0 || x1 <= 0.0
          then lin_lin ()
          else if y0 <= 0.0 || y1 <= 0.0
          then (
            let ln_x = log (query /. x0) in
            let ln_dx = log (x1 /. x0) in
            Ok (y0 +. ((y1 -. y0) *. ln_x /. ln_dx)))
          else (
            let ln_x_ratio = log (query /. x0) in
            let ln_dx_ratio = log (x1 /. x0) in
            let ln_y_ratio = log (y1 /. y0) in
            Ok (y0 *. exp (ln_y_ratio *. ln_x_ratio /. ln_dx_ratio))))))
;;

(** Interpolates between [y0] at [z0] and [y1] at [z1] using [law] at [z_query]. *)
let interp_between
  (law : interp_law)
  (z0 : float)
  (z1 : float)
  (y0 : float)
  (y1 : float)
  (z_query : float)
  : (float, E.t) result
  =
  if (not (Float.is_finite z0)) || (not (Float.is_finite z1)) || z1 <= z0
  then err_non_positive_spacing ~idx:0 ~x0:z0 ~x1:z1
  else if z_query = z0
  then Ok y0
  else if z_query = z1
  then Ok y1
  else (
    let lin_lin () =
      let dz = z1 -. z0 in
      Ok (y0 +. ((y1 -. y0) *. (z_query -. z0) /. dz))
    in
    match law with
    | Histogram -> Ok y0
    | Lin_lin -> lin_lin ()
    | Lin_log ->
      if z_query <= 0.0 || z0 <= 0.0 || z1 <= 0.0
      then lin_lin ()
      else (
        let ln_z = log (z_query /. z0) in
        let ln_dz = log (z1 /. z0) in
        Ok (y0 +. ((y1 -. y0) *. ln_z /. ln_dz)))
    | Log_lin ->
      if y0 <= 0.0 || y1 <= 0.0
      then lin_lin ()
      else (
        let dz = z1 -. z0 in
        let ln_y_ratio = log (y1 /. y0) in
        Ok (y0 *. exp (ln_y_ratio *. (z_query -. z0) /. dz)))
    | Log_log ->
      if z_query <= 0.0 || z0 <= 0.0 || z1 <= 0.0
      then lin_lin ()
      else if y0 <= 0.0 || y1 <= 0.0
      then (
        let ln_z = log (z_query /. z0) in
        let ln_dz = log (z1 /. z0) in
        Ok (y0 +. ((y1 -. y0) *. ln_z /. ln_dz)))
      else (
        let ln_z_ratio = log (z_query /. z0) in
        let ln_dz_ratio = log (z1 /. z0) in
        let ln_y_ratio = log (y1 /. y0) in
        Ok (y0 *. exp (ln_y_ratio *. ln_z_ratio /. ln_dz_ratio))))
;;

(** Evaluates the TAB2 function at [(z_query, x_query)] by interpolating between child
    TAB1 tables along [z] then evaluating at [x_query]. *)
let eval_tab2 (t : tab2) (z_query : float) (x_query : float) : (float, E.t) result =
  let nz = Array.length t.z in
  if nz = 0
  then err_empty_table ()
  else (
    match find_bracket t.z z_query with
    | None -> err_out_of_range ~x:z_query ~lo:t.z.(0) ~hi:t.z.(nz - 1)
    | Some i ->
      if z_query = t.z.(nz - 1)
      then eval_tab1 t.tables.(nz - 1) x_query
      else if z_query = t.z.(i)
      then eval_tab1 t.tables.(i) x_query
      else (
        let z0 = t.z.(i) in
        let z1 = t.z.(i + 1) in
        match eval_tab1 t.tables.(i) x_query with
        | Error e -> Error e
        | Ok y0 ->
          (match eval_tab1 t.tables.(i + 1) x_query with
           | Error e -> Error e
           | Ok y1 ->
             let law = law_for_bracket t.regions i in
             interp_between law z0 z1 y0 y1 z_query)))
;;
