(* SPDX-License-Identifier: MIT *)

module R = Atome_error.Endf_record

(* - types section - *)

type nc_sub =
  { e1 : float
  ; e2 : float
  ; coeffs : float array
  ; mts : int array
  }

type ni_sub =
  { lb : int
  ; ls : int
  ; ek : float array
  ; el : float array
  ; f_vals : float array
  }

type subsection =
  { mat1 : int
  ; mt1 : int
  ; nc : nc_sub array
  ; ni : ni_sub array
  }

type cov_section =
  { mf : int
  ; mt : int
  ; za : int
  ; awr : float
  ; subsections : subsection array
  }

(* - internal helpers section - *)

let parse_ni_list (lr : Endf_record.list_rec) : ni_sub =
  let ls = lr.head.l1 in
  let lb = lr.head.l2 in
  let nt = Array.length lr.values in
  let ne = lr.head.n2 in
  match lb with
  | 0 | 1 | 2 | 3 | 4 | 8 | 9 ->
    let np = if ne > 0 && nt >= 2 * ne then ne else nt / 2 in
    let lt = if ls > 0 && ls < np && lb <= 4 then ls else 0 in
    let nk = np - lt in
    let ek = Array.init nk (fun i -> lr.values.(2 * i)) in
    let f_vals = Array.init np (fun i -> lr.values.((2 * i) + 1)) in
    let el = if lt > 0 then Array.init lt (fun i -> lr.values.(2 * (nk + i))) else [||] in
    { lb; ls; ek; el; f_vals }
  | 5 | 7 ->
    if ne <= 0 || nt < ne
    then { lb; ls; ek = [||]; el = [||]; f_vals = [||] }
    else (
      let ek = Array.sub lr.values 0 ne in
      let f_vals = Array.sub lr.values ne (nt - ne) in
      { lb; ls; ek; el = [||]; f_vals })
  | 6 ->
    let ner = ne in
    let nec = if ner > 0 && nt > ner then (nt - 1) / ner else 0 in
    if ner <= 0 || nec <= 0 || nt < ner + nec
    then { lb; ls; ek = [||]; el = [||]; f_vals = [||] }
    else (
      let ek = Array.sub lr.values 0 ner in
      let el = Array.sub lr.values ner nec in
      let f_vals = Array.sub lr.values (ner + nec) (nt - ner - nec) in
      { lb; ls; ek; el; f_vals })
  | _ -> { lb; ls; ek = [||]; el = [||]; f_vals = lr.values }
;;

(* - functions section - *)

let parse_tape (tape : Endf_record.tape) : (cov_section list, R.t) result =
  let n = Endf_record.tape_length tape in
  let rec read_nc k cur_idx acc =
    if k <= 0
    then Ok (Array.of_list (List.rev acc), cur_idx)
    else (
      match Endf_record.parse_cont_tape tape cur_idx with
      | Error e -> Error e
      | Ok c ->
        let lty = c.l2 in
        if lty = 0
        then (
          match Endf_record.read_list_tape tape (cur_idx + 1) with
          | Error e -> Error e
          | Ok (lr, next_i) ->
            let np = Array.length lr.values / 2 in
            let coeffs = Array.init np (fun i -> lr.values.(2 * i)) in
            let mts =
              Array.init np (fun i -> int_of_float (Float.round lr.values.((2 * i) + 1)))
            in
            let sub = { e1 = lr.head.c1; e2 = lr.head.c2; coeffs; mts } in
            read_nc (k - 1) next_i (sub :: acc))
        else (
          match Endf_record.read_list_tape tape (cur_idx + 1) with
          | Error e -> Error e
          | Ok (_lr, next_i) -> read_nc (k - 1) next_i acc))
  in
  let rec read_ni_raw k cur_idx acc =
    if k <= 0
    then Ok (List.rev acc, cur_idx)
    else (
      match Endf_record.read_list_tape tape cur_idx with
      | Error e -> Error e
      | Ok (lr, next_i) ->
        read_ni_raw (k - 1) next_i ((lr.head.c1, lr.head.c2, parse_ni_list lr) :: acc))
  in
  let rec read_ni k cur_idx acc =
    if k <= 0
    then Ok (Array.of_list (List.rev acc), cur_idx)
    else (
      match Endf_record.read_list_tape tape cur_idx with
      | Error e -> Error e
      | Ok (lr, next_i) -> read_ni (k - 1) next_i (parse_ni_list lr :: acc))
  in
  let rec read_subs ns cur_idx acc =
    if ns <= 0
    then Ok (Array.of_list (List.rev acc), cur_idx)
    else (
      match Endf_record.parse_cont_tape tape cur_idx with
      | Error e -> Error e
      | Ok sh ->
        let mat1 = sh.l1 in
        let mt1 = sh.l2 in
        let n_nc = sh.n1 in
        let n_ni = sh.n2 in
        (match read_nc n_nc (cur_idx + 1) [] with
         | Error e -> Error e
         | Ok (nc, ni_idx) ->
           (match read_ni n_ni ni_idx [] with
            | Error e -> Error e
            | Ok (ni, next_i) -> read_subs (ns - 1) next_i ({ mat1; mt1; nc; ni } :: acc))))
  in
  let rec loop i acc =
    if i >= n
    then Ok (List.rev acc)
    else (
      let mf = tape.mf.(i) in
      let mt = tape.mt.(i) in
      if (mf <> 31 && mf <> 33 && mf <> 35) || mt = 0
      then loop (i + 1) acc
      else (
        match Endf_record.parse_cont_tape tape i with
        | Error e -> Error e
        | Ok head ->
          let za = int_of_float (Float.round head.c1) in
          let awr = head.c2 in
          if mf = 35
          then (
            (* ENDF-6 §35.2: HEAD(ZA, AWR, 0, 0, NK, 0) followed directly by NK LISTs.
               When multiple incident-energy subsections exist, pick the one straddling 2
               MeV (matching NJOY2016 ERRORR [efmean = 2.0e6]), falling back to 1 MeV or
               the last subsection. *)
            let nk = head.n1 in
            match read_ni_raw nk (i + 1) [] with
            | Error e -> Error e
            | Ok (raw_nis, next_i) ->
              let picked =
                match raw_nis with
                | [] -> [||]
                | [ (_, _, ni) ] -> [| ni |]
                | _ ->
                  (match
                     List.find_opt (fun (e1, e2, _) -> e1 <= 2.0e6 && 2.0e6 <= e2) raw_nis
                   with
                   | Some (_, _, ni) -> [| ni |]
                   | None ->
                     (match
                        List.find_opt
                          (fun (e1, e2, _) -> e1 <= 1.0e6 && 1.0e6 <= e2)
                          raw_nis
                      with
                      | Some (_, _, ni) -> [| ni |]
                      | None ->
                        let _, _, last_ni = List.nth raw_nis (List.length raw_nis - 1) in
                        [| last_ni |]))
              in
              let subsections =
                Array.map
                  (fun ni -> { mat1 = 0; mt1 = mt; nc = [||]; ni = [| ni |] })
                  picked
              in
              loop next_i ({ mf; mt; za; awr; subsections } :: acc))
          else (
            let nk = head.n2 in
            match read_subs nk (i + 1) [] with
            | Error e -> Error e
            | Ok (subsections, next_i) ->
              loop next_i ({ mf; mt; za; awr; subsections } :: acc))))
  in
  loop 0 []
;;

let parse_string s =
  match Endf_record.read_tape s with
  | Error e -> Error e
  | Ok tape -> parse_tape tape
;;
