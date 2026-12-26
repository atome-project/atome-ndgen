(* SPDX-License-Identifier: MIT *)

open Atome_units
module F = Stdlib_upstream_compatible.Float_u
module E = Atome_error.Ce_validate

(* - internal helpers section - *)

let is_strictly_ascending_f arr =
  let n = Array.length arr in
  let rec loop i =
    if i >= n
    then true
    else if (not (Float.is_finite arr.(i))) || (i > 0 && not (arr.(i) > arr.(i - 1)))
    then false
    else loop (i + 1)
  in
  loop 0
;;

let validate_urr zai_i (urr : Ce_types.ce_urr_grid) =
  let nu = Array.length urr.e_grid_ev in
  let nb = urr.n_bins in
  let expected = nu * nb in
  if nu = 0 || nb <= 0
  then
    Error (E.Invalid_urr_table { zai = zai_i; detail = "empty URR grid or n_bins <= 0" })
  else if Array.length urr.prob <> expected
          || Array.length urr.tot_b <> expected
          || Array.length urr.ela_b <> expected
          || Array.length urr.fis_b <> expected
          || Array.length urr.cap_b <> expected
  then
    Error (E.Invalid_urr_table { zai = zai_i; detail = "URR flat array shape mismatch" })
  else (
    let rec check_u u =
      if u >= nu
      then Ok ()
      else (
        let base = u * nb in
        let mutable sum_p = 0.0 in
        let mutable bad = None in
        for b = 0 to nb - 1 do
          let idx = base + b in
          let p = urr.prob.(idx) in
          let t = urr.tot_b.(idx) in
          let el = urr.ela_b.(idx) in
          let fs = urr.fis_b.(idx) in
          let cp = urr.cap_b.(idx) in
          if (not (Float.is_finite p))
             || p < 0.0
             || (not (Float.is_finite t))
             || el < 0.0
             || fs < 0.0
             || cp < 0.0
          then bad <- Some "negative or non-finite URR entry";
          if b > 0 && t < urr.tot_b.(idx - 1) -. 1e-12
          then bad <- Some "URR tot_b not ascending";
          if abs_float (t -. (el +. fs +. cp)) > 1e-10 *. Float.max 1.0 (abs_float t)
          then bad <- Some "URR tot_b != ela + fis + cap";
          sum_p <- sum_p +. p
        done;
        match bad with
        | Some detail -> Error (E.Invalid_urr_table { zai = zai_i; detail })
        | None ->
          if abs_float (sum_p -. 1.0) > 1e-12
          then Error (E.Invalid_urr_table { zai = zai_i; detail = "URR prob sum != 1.0" })
          else check_u (u + 1))
    in
    check_u 0)
;;

(* - functions section - *)

let validate_ce_bundle (b : Ce_types.ce_bundle) : (unit, E.t) result =
  let n_nuc = Array.length b.nuclides in
  let n_t = Array.length b.meta.temperature_grid_k in
  let n_u = Array.length b.meta.union_energy_grid_ev in
  if n_nuc = 0
  then Error E.Empty_nuclides
  else if n_t = 0
  then Error E.Empty_temperatures
  else if n_u = 0
  then Error E.Empty_union_grid
  else if not
            (is_strictly_ascending_f
               (Units.float_array_of_kelvin b.meta.temperature_grid_k))
  then Error E.Non_ascending_temperatures
  else if not
            (is_strictly_ascending_f
               (Units.float_array_of_ev b.meta.union_energy_grid_ev))
  then Error E.Empty_union_grid
  else (
    let rec check_nucs i prev_zai =
      if i >= n_nuc
      then Ok ()
      else (
        let nuc = b.nuclides.(i) in
        let zi = Nuclide_id.to_int nuc.zai in
        if i > 0 && zi <= prev_zai
        then Error E.Non_ascending_zais
        else (
          let es = Units.float_array_of_ev nuc.energy_grid_ev in
          let ne = Array.length es in
          if ne = 0 || not (is_strictly_ascending_f es)
          then Error (E.Non_ascending_energy_grid zi)
          else if Array.length nuc.union_grid_idx <> n_u
                  || Array.exists (fun idx -> idx < 0 || idx >= ne) nuc.union_grid_idx
          then Error (E.Invalid_union_index zi)
          else (
            let rec check_temps ti =
              if ti >= Array.length nuc.temps
              then check_nucs (i + 1) zi
              else (
                let td = nuc.temps.(ti) in
                let xs_bad =
                  Array.find_map
                    (fun (mt, arr) ->
                      if Array.length arr <> ne
                         || Array.exists
                              (fun v -> (not (Float.is_finite v)) || v < 0.0)
                              arr
                      then Some (E.Negative_or_non_finite_xs { zai = zi; mt })
                      else None)
                    td.xs_by_mt
                in
                match xs_bad with
                | Some e -> Error e
                | None ->
                  let mt1_opt =
                    Array.find_map
                      (fun (mt, arr) -> if mt = 1 then Some arr else None)
                      td.xs_by_mt
                  in
                  let n_xs = Array.length td.xs_by_mt in
                  let closure_err =
                    match mt1_opt with
                    | Some tot_arr when n_xs > 1 ->
                      let rec ck k =
                        if k >= ne
                        then None
                        else (
                          let mutable s = F.of_float 0.0 in
                          for xi = 0 to n_xs - 1 do
                            let mt, arr = td.xs_by_mt.(xi) in
                            if mt <> 1 then s <- F.add s (F.of_float arr.(k))
                          done;
                          let t = tot_arr.(k) in
                          if abs_float (t -. F.to_float s)
                             > 1e-9 *. Float.max 1.0 (abs_float t)
                          then
                            Some
                              (E.Total_closure_mismatch
                                 { zai = zi; energy_ev = F.of_float es.(k) })
                          else ck (k + 1))
                      in
                      ck 0
                    | _ -> None
                  in
                  (match closure_err with
                   | Some e -> Error e
                   | None ->
                     (match td.urr with
                      | None -> check_temps (ti + 1)
                      | Some urr ->
                        (match validate_urr zi urr with
                         | Error e -> Error e
                         | Ok () -> check_temps (ti + 1)))))
            in
            check_temps 0)))
    in
    check_nucs 0 0)
;;
