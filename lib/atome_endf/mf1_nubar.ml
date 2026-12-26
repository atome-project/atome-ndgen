(* SPDX-License-Identifier: MIT *)

module E = Atome_error.Mf456

(* - types section - *)

type nubar_data =
  | Polynomial of float array
  | Tabulated of Endf_tab.tab1

type nubar_section =
  { mt : int
  ; data : nubar_data
  ; delayed_lambda_s_inv : float array
  }

(* - internal helpers section - *)

let[@cold] err_endf e : ('a, E.t) result = Error (E.Endf_error e)
let[@cold] err_tab e : ('a, E.t) result = Error (E.Endf_tab_error e)

(* - functions section - *)

let parse_tape (tape : Endf_record.tape) : (nubar_section list, E.t) result =
  let n = Endf_record.tape_length tape in
  let rec loop i acc =
    if i >= n
    then Ok (List.rev acc)
    else (
      let mf = tape.mf.(i) in
      let mt = tape.mt.(i) in
      if mf <> 1 || (mt <> 452 && mt <> 455 && mt <> 456)
      then loop (i + 1) acc
      else (
        match Endf_record.parse_cont_tape tape i with
        | Error e -> err_endf e
        | Ok head ->
          let lnu = head.l2 in
          let ldg = head.l1 in
          let body_idx, lambdas_res =
            if mt = 455
            then
              if ldg = 0
              then (
                match Endf_record.read_list_tape tape (i + 1) with
                | Error e -> i + 1, Error (E.Endf_error e)
                | Ok (lr, next_i) -> next_i, Ok lr.values)
              else i + 1, Error (E.Unsupported_law { mf = 1; law = ldg })
            else i + 1, Ok [||]
          in
          (match lambdas_res with
           | Error e -> Error e
           | Ok delayed_lambda_s_inv ->
             if lnu = 1
             then (
               match Endf_record.read_list_tape tape body_idx with
               | Error e -> err_endf e
               | Ok (lr, next_i) ->
                 let sec = { mt; data = Polynomial lr.values; delayed_lambda_s_inv } in
                 loop next_i (sec :: acc))
             else if lnu = 2
             then (
               match Endf_tab.parse_tab1_tape tape body_idx with
               | Error e -> err_tab e
               | Ok (tab, next_i) ->
                 let sec = { mt; data = Tabulated tab; delayed_lambda_s_inv } in
                 loop next_i (sec :: acc))
             else Error (E.Unsupported_law { mf = 1; law = lnu }))))
  in
  loop 0 []
;;

let parse_string s =
  match Endf_record.read_tape s with
  | Error e -> err_endf e
  | Ok tape -> parse_tape tape
;;

let eval_nubar (sec : nubar_section) (e_ev : float) : (float, E.t) result =
  match sec.data with
  | Polynomial coeffs ->
    let mutable acc = 0.0 in
    for i = Array.length coeffs - 1 downto 0 do
      acc <- (acc *. e_ev) +. coeffs.(i)
    done;
    Ok acc
  | Tabulated tab ->
    (match Endf_tab.eval_tab1 tab e_ev with
     | Ok v -> Ok v
     | Error e -> err_tab e)
;;

let to_tab1 (sec : nubar_section) : Endf_tab.tab1 =
  match sec.data with
  | Tabulated tab -> tab
  | Polynomial coeffs ->
    let x = [| 1e-5; 1.0; 1e3; 1e5; 1e6; 2e7 |] in
    let y =
      Array.map
        (fun e ->
          let mutable acc = 0.0 in
          for i = Array.length coeffs - 1 downto 0 do
            acc <- (acc *. e) +. coeffs.(i)
          done;
          acc)
        x
    in
    { Endf_tab.c1 = 0.0
    ; c2 = 0.0
    ; l1 = 0
    ; l2 = 0
    ; regions = [| { Endf_tab.nbt = Array.length x; law = Endf_tab.Lin_lin } |]
    ; x
    ; y
    }
;;
