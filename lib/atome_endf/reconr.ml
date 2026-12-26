(* SPDX-License-Identifier: MIT *)

open Atome_units
module F = Stdlib_upstream_compatible.Float_u
module E = Atome_error.Reconr

(* - types section - *)

(** A pointwise cross-section curve on a strictly ascending energy grid. *)
type pointwise_xs =
  { energies_ev : float array
  ; sigma_b : float array
  }

(** Result of a reconstruction: linearized grid plus diagnostics. *)
type reconstruction_result =
  { grid : pointwise_xs
  ; n_intervals_split : int
  ; max_rel_error : float
  }

(** Result of a combined [MF=2 + MF=3] resolved-resonance reconstruction on a shared
    strictly ascending energy grid with exact channel closure. *)
type reconstructed_nuclide =
  { total : reconstruction_result
  ; elastic : pointwise_xs
  ; capture : pointwise_xs
  ; fission : pointwise_xs
  ; other : pointwise_xs
  }

type lin_acc =
  { mutable out_e : float array
  ; mutable out_s : float array
  ; mutable n_out : int
  ; mutable splits : int
  ; mutable max_rel : float
  }

type knot_acc =
  { mutable buf : float array
  ; mutable n_buf : int
  }

type multi_acc =
  { mutable out_e : float array
  ; mutable out_tot : float array
  ; mutable out_el : float array
  ; mutable out_cap : float array
  ; mutable out_fis : float array
  ; mutable out_oth : float array
  ; mutable n_out : int
  ; mutable splits : int
  ; mutable max_rel : float
  }

type prepared_mf3 =
  { mt : int
  ; qm_ev : float
  ; qi_ev : float
  ; lr : int
  ; c1 : float
  ; c2 : float
  ; l1 : int
  ; l2 : int
  ; regions : Endf_tab.interp_region iarray
  ; x : float iarray
  ; y : float iarray
  }

type recon_chunk_out =
  { c_e : float array
  ; c_tot : float array
  ; c_el : float array
  ; c_cap : float array
  ; c_fis : float array
  ; c_oth : float array
  ; c_n : int
  ; c_splits : int
  ; c_max_rel : float
  }

(* - internal helpers section - *)

let[@cold] err_linearization_failed ~energy_ev ~err ~tolerance : ('a, E.t) result =
  Error
    (E.Linearization_failed
       { energy_ev = F.of_float energy_ev
       ; err = F.of_float err
       ; tolerance = F.of_float tolerance
       })
;;

let[@cold] err_channel_closure ~energy_ev ~total_b ~sum_partials_b : ('a, E.t) result =
  Error
    (E.Channel_closure_violation
       { energy_ev = F.of_float energy_ev
       ; total_b = F.of_float total_b
       ; sum_partials_b = F.of_float sum_partials_b
       })
;;

let[@cold] err_negative_xs ~energy_ev ~sigma_b ~channel : ('a, E.t) result =
  Error
    (E.Negative_cross_section
       { energy_ev = F.of_float energy_ev; sigma_b = F.of_float sigma_b; channel })
;;

let[@cold] err_empty_grid () : ('a, E.t) result = Error E.Empty_grid

let dedup_sorted_tol ~(tol : float) (arr : float array) : float array =
  let sorted = Array.copy arr in
  Array.sort Float.compare sorted;
  let n = Array.length sorted in
  if n = 0
  then [||]
  else (
    let out = Array.make n 0.0 in
    let mutable k = 1 in
    out.(0) <- sorted.(0);
    for i = 1 to n - 1 do
      let v = sorted.(i) in
      let prev = out.(k - 1) in
      if abs_float (v -. prev) > tol *. max 1.0 (abs_float prev)
      then (
        out.(k) <- v;
        k <- k + 1)
    done;
    let last_val = sorted.(n - 1) in
    let prev = out.(k - 1) in
    if last_val > prev
       && abs_float (last_val -. prev) <= tol *. max 1.0 (abs_float last_val)
    then out.(k - 1) <- last_val;
    if k = n then out else Array.sub out 0 k)
;;

(* - functions section - *)

(** Unboxed, zero-alloc linear interpolation on a pointwise grid at energy [e]. *)
let[@inline] [@zero_alloc] eval_linear_u (grid : pointwise_xs) (e : float#) : float# =
  let es = grid.energies_ev in
  let ss = grid.sigma_b in
  let n = Array.length es in
  if n = 0
  then #0.0
  else (
    let ef = F.to_float e in
    if ef <= es.(0)
    then F.of_float ss.(0)
    else if ef >= es.(n - 1)
    then F.of_float ss.(n - 1)
    else (
      let mutable lo = 0 in
      let mutable hi = n - 1 in
      while hi - lo > 1 do
        let mid = (lo + hi) lsr 1 in
        if es.(mid) <= ef then lo <- mid else hi <- mid
      done;
      let e0 = es.(lo) in
      let e1 = es.(lo + 1) in
      let s0 = F.of_float ss.(lo) in
      let s1 = F.of_float ss.(lo + 1) in
      if e1 <= e0
      then s0
      else
        F.add
          s0
          (F.div (F.mul (F.sub s1 s0) (F.sub e (F.of_float e0))) (F.of_float (e1 -. e0)))))
;;

(** Linear interpolation on a pointwise grid at energy [e]. *)
let[@inline] eval_linear (grid : pointwise_xs) (e : float) : float =
  F.to_float (eval_linear_u grid (F.of_float e))
;;

(** Adaptive halving linearization using NJOY-style recursive interval bisection. Tracks
    [max_rel_error] across converged leaf intervals and fails closed with
    [Linearization_failed] when [max_depth] is exceeded with error above tolerance. *)
let adaptive_linearize
  (exact_fn : float -> (float, E.t) result)
  (e_lo : float)
  (e_hi : float)
  (init_knots : float array)
  (err : float)
  (err_floor : float)
  : (reconstruction_result, E.t) result
  =
  if (not (Float.is_finite e_lo)) || (not (Float.is_finite e_hi)) || not (e_hi > e_lo)
  then err_empty_grid ()
  else if (not (Float.is_finite err)) || err <= 0.0
  then err_linearization_failed ~energy_ev:e_lo ~err ~tolerance:err_floor
  else if (not (Float.is_finite err_floor)) || err_floor < 0.0
  then err_linearization_failed ~energy_ev:e_lo ~err ~tolerance:err_floor
  else (
    let n_raw = Array.length init_knots in
    let tmp = Array.make (n_raw + 2) 0.0 in
    let mutable n_tmp = 0 in
    for i = 0 to n_raw - 1 do
      let e = init_knots.(i) in
      if Float.is_finite e && e >= e_lo && e <= e_hi
      then (
        tmp.(n_tmp) <- e;
        n_tmp <- n_tmp + 1)
    done;
    let filtered = if n_tmp = n_raw + 2 then tmp else Array.sub tmp 0 n_tmp in
    Array.sort Float.compare filtered;
    let initial_buf = Array.make (n_tmp + 2) 0.0 in
    let mutable n_init = 0 in
    if n_tmp = 0 || filtered.(0) > e_lo
    then (
      initial_buf.(n_init) <- e_lo;
      n_init <- n_init + 1);
    for i = 0 to n_tmp - 1 do
      let v = filtered.(i) in
      if n_init = 0 || Float.compare v initial_buf.(n_init - 1) <> 0
      then (
        initial_buf.(n_init) <- v;
        n_init <- n_init + 1)
    done;
    if initial_buf.(n_init - 1) < e_hi
    then (
      initial_buf.(n_init) <- e_hi;
      n_init <- n_init + 1);
    let init_s = Array.make n_init 0.0 in
    let mutable init_err : E.t option = None in
    let mutable idx = 0 in
    while idx < n_init && Option.is_none init_err do
      let e = initial_buf.(idx) in
      match exact_fn e with
      | Error e_err -> init_err <- Some e_err
      | Ok v ->
        if not (Float.is_finite v)
        then
          init_err
          <- Some
               (E.Linearization_failed
                  { energy_ev = F.of_float e
                  ; err = F.of_float Float.infinity
                  ; tolerance = F.of_float err
                  })
        else (
          init_s.(idx) <- v;
          idx <- idx + 1)
    done;
    match init_err with
    | Some e -> Error e
    | None ->
      let max_depth = 60 in
      let err_floor_scaled = err_floor /. err in
      let init_cap = max 64 (n_init * 2) in
      let acc =
        { out_e = Array.make init_cap 0.0
        ; out_s = Array.make init_cap 0.0
        ; n_out = 0
        ; splits = 0
        ; max_rel = 0.0
        }
      in
      let[@inline] push e s =
        let n = acc.n_out in
        if n = Array.length acc.out_e
        then (
          let nc = n * 2 in
          let ne = Array.make nc 0.0 in
          let ns = Array.make nc 0.0 in
          Array.blit acc.out_e 0 ne 0 n;
          Array.blit acc.out_s 0 ns 0 n;
          acc.out_e <- ne;
          acc.out_s <- ns);
        acc.out_e.(n) <- e;
        acc.out_s.(n) <- s;
        acc.n_out <- n + 1
      in
      let rec bisect e0 s0 e1 s1 depth : E.t option =
        let mid = 0.5 *. (e0 +. e1) in
        if mid <= e0 || mid >= e1
        then (
          push e0 s0;
          None)
        else (
          match exact_fn mid with
          | Error e -> Some e
          | Ok s_mid ->
            if not (Float.is_finite s_mid)
            then
              Some
                (E.Linearization_failed
                   { energy_ev = F.of_float mid
                   ; err = F.of_float Float.infinity
                   ; tolerance = F.of_float err
                   })
            else (
              let s_lin = 0.5 *. (s0 +. s1) in
              let abs_err = abs_float (s_mid -. s_lin) in
              let tolerance = (err *. abs_float s_mid) +. err_floor in
              if abs_err > tolerance
              then
                if depth >= max_depth
                then
                  Some
                    (E.Linearization_failed
                       { energy_ev = F.of_float mid
                       ; err = F.of_float abs_err
                       ; tolerance = F.of_float tolerance
                       })
                else (
                  acc.splits <- acc.splits + 1;
                  match bisect e0 s0 mid s_mid (depth + 1) with
                  | Some _ as err_opt -> err_opt
                  | None -> bisect mid s_mid e1 s1 (depth + 1))
              else (
                let rel_err = abs_err /. (abs_float s_mid +. err_floor_scaled) in
                if rel_err > acc.max_rel then acc.max_rel <- rel_err;
                push e0 s0;
                None)))
      in
      let mutable run_err : E.t option = None in
      let mutable k = 0 in
      while k < n_init - 1 && Option.is_none run_err do
        run_err <- bisect initial_buf.(k) init_s.(k) initial_buf.(k + 1) init_s.(k + 1) 0;
        k <- k + 1
      done;
      (match run_err with
       | Some e -> Error e
       | None ->
         push initial_buf.(n_init - 1) init_s.(n_init - 1);
         let n = acc.n_out in
         let oe = acc.out_e in
         let os = acc.out_s in
         let final_e = if n = Array.length oe then oe else Array.sub oe 0 n in
         let final_s = if n = Array.length os then os else Array.sub os 0 n in
         Ok
           { grid = { energies_ev = final_e; sigma_b = final_s }
           ; n_intervals_split = acc.splits
           ; max_rel_error = acc.max_rel
           }))
;;

(** Verifies channel closure: [sigma_total(E) = sum of partials] at each grid knot within
    relative tolerance [rel_tol]. Rejects non-finite values. *)
let verify_channel_closure
  (total_fn : float -> (float, E.t) result)
  (partial_fns : (string * (float -> (float, E.t) result)) list)
  (grid : pointwise_xs)
  (rel_tol : float)
  : (unit, E.t) result
  =
  let n = Array.length grid.energies_ev in
  let rec loop i =
    if i >= n
    then Ok ()
    else (
      let e = grid.energies_ev.(i) in
      match total_fn e with
      | Error err -> Error err
      | Ok s_total ->
        let rec sum_partials acc fns =
          match fns with
          | [] -> Ok acc
          | (_, fn) :: rest ->
            (match fn e with
             | Error err -> Error err
             | Ok s -> sum_partials (acc +. s) rest)
        in
        (match sum_partials 0.0 partial_fns with
         | Error err -> Error err
         | Ok s_sum ->
           let diff = abs_float (s_total -. s_sum) in
           let tolerance = rel_tol *. max (abs_float s_total) 1e-300 in
           if (not (Float.is_finite s_total))
              || (not (Float.is_finite s_sum))
              || diff > tolerance
           then err_channel_closure ~energy_ev:e ~total_b:s_total ~sum_partials_b:s_sum
           else loop (i + 1)))
  in
  loop 0
;;

(** Checks non-negativity and finiteness of all cross-section values on the grid. *)
let check_non_negativity (grid : pointwise_xs) (channel : string) : (unit, E.t) result =
  let n = Array.length grid.energies_ev in
  let rec loop i =
    if i >= n
    then Ok ()
    else (
      let s = grid.sigma_b.(i) in
      if (not (Float.is_finite s)) || s < 0.0
      then err_negative_xs ~energy_ev:grid.energies_ev.(i) ~sigma_b:s ~channel
      else loop (i + 1))
  in
  loop 0
;;

(** Collects initial seed knots from [MF=2] resolved-resonance ranges/peaks/wings and
    [MF=3] background tables. *)
let collect_seed_knots
  ~(mf2 : Mf2_resonance.mf2_section option)
  ~(mf3_active : Mf3_xs.mf3_section list)
  : float array
  =
  let ka = { buf = Array.make 64 0.0; n_buf = 0 } in
  let[@inline] push v =
    if Float.is_finite v && v > 0.0
    then (
      let n = ka.n_buf in
      if n = Array.length ka.buf
      then (
        let nb = Array.make (n * 2) 0.0 in
        Array.blit ka.buf 0 nb 0 n;
        ka.buf <- nb);
      ka.buf.(n) <- v;
      ka.n_buf <- n + 1)
  in
  (match mf2 with
   | None -> ()
   | Some sec ->
     for ri = 0 to Array.length sec.resolved - 1 do
       let rr = sec.resolved.(ri) in
       let e_lo = Units.to_float rr.e_lo_ev in
       let e_hi = Units.to_float rr.e_hi_ev in
       push e_lo;
       push e_hi;
       if e_lo > 0.0 then push (e_lo *. (1.0 -. 1e-9));
       if e_hi > e_lo
       then (
         let e_hi_left = e_hi *. (1.0 -. 1e-9) in
         if e_hi_left > e_lo then push e_hi_left);
       (match rr.rml with
        | None -> ()
        | Some rml ->
          for sgi = 0 to Array.length rml.spin_groups - 1 do
            let sg = rml.spin_groups.(sgi) in
            for r_i = 0 to Array.length sg.resonances - 1 do
              let er = Units.to_float sg.resonances.(r_i).er_ev in
              if Float.is_finite er && er >= e_lo && er <= e_hi then push er
            done
          done);
       for li = 0 to Array.length rr.l_waves - 1 do
         let lw = rr.l_waves.(li) in
         for bi = 0 to Array.length lw.resonances_bw - 1 do
           let res = lw.resonances_bw.(bi) in
           let er = Units.to_float res.er_ev in
           let w = Float.max res.gt_ev (res.gn_ev +. res.gg_ev +. res.gf_ev) in
           if Float.is_finite er && er >= e_lo && er <= e_hi
           then (
             push er;
             if Float.is_finite w && w > 0.0
             then
               for ki = 0 to 3 do
                 let k =
                   match ki with
                   | 0 -> 0.5
                   | 1 -> 1.0
                   | 2 -> 5.0
                   | _ -> 10.0
                 in
                 let lo_pt = er -. (k *. w) in
                 let hi_pt = er +. (k *. w) in
                 if lo_pt > e_lo && lo_pt < e_hi then push lo_pt;
                 if hi_pt > e_lo && hi_pt < e_hi then push hi_pt
               done)
         done;
         for ri = 0 to Array.length lw.resonances_rm - 1 do
           let res = lw.resonances_rm.(ri) in
           let er = Units.to_float res.er_ev in
           let w =
             res.gn_ev +. res.gg_ev +. abs_float res.gfa_ev +. abs_float res.gfb_ev
           in
           if Float.is_finite er && er >= e_lo && er <= e_hi
           then (
             push er;
             if Float.is_finite w && w > 0.0
             then
               for ki = 0 to 3 do
                 let k =
                   match ki with
                   | 0 -> 0.5
                   | 1 -> 1.0
                   | 2 -> 5.0
                   | _ -> 10.0
                 in
                 let lo_pt = er -. (k *. w) in
                 let hi_pt = er +. (k *. w) in
                 if lo_pt > e_lo && lo_pt < e_hi then push lo_pt;
                 if hi_pt > e_lo && hi_pt < e_hi then push hi_pt
               done)
         done
       done
     done);
  List.iter
    (fun (s : Mf3_xs.mf3_section) ->
      let xs = s.table.Endf_tab.x in
      let ys = s.table.Endf_tab.y in
      for i = 0 to Array.length xs - 1 do
        if i > 0 && xs.(i) = xs.(i - 1) && ys.(i) <> ys.(i - 1) && xs.(i) > 0.0
        then push (xs.(i) *. (1.0 -. 1e-9));
        push xs.(i)
      done)
    mf3_active;
  let b = ka.buf in
  let n = ka.n_buf in
  dedup_sorted_tol ~tol:1e-12 (if n = Array.length b then b else Array.sub b 0 n)
;;

let prepare_mf3 (s : Mf3_xs.mf3_section) : prepared_mf3 =
  { mt = s.mt
  ; qm_ev = Units.to_float s.qm_ev
  ; qi_ev = Units.to_float s.qi_ev
  ; lr = s.lr
  ; c1 = s.table.Endf_tab.c1
  ; c2 = s.table.Endf_tab.c2
  ; l1 = s.table.Endf_tab.l1
  ; l2 = s.table.Endf_tab.l2
  ; regions = Iarray.of_array s.table.Endf_tab.regions
  ; x = Iarray.of_array s.table.Endf_tab.x
  ; y = Iarray.of_array s.table.Endf_tab.y
  }
;;

let materialize_mf3 (p : prepared_mf3) : Mf3_xs.mf3_section =
  { Mf3_xs.mt = p.mt
  ; qm_ev = Units.ev p.qm_ev
  ; qi_ev = Units.ev p.qi_ev
  ; lr = p.lr
  ; table =
      { Endf_tab.c1 = p.c1
      ; c2 = p.c2
      ; l1 = p.l1
      ; l2 = p.l2
      ; regions = Iarray.to_array p.regions
      ; x = Iarray.to_array p.x
      ; y = Iarray.to_array p.y
      }
  }
;;

let reconstruct_chunk
  ~(prepared_mf2 : Mf2_resonance.prepared_section option)
  ~(mf3_arr : Mf3_xs.mf3_section array)
  ~(init_knots : float iarray)
  ~(err : float)
  ~(err_floor : float)
  ~(k_lo : int)
  ~(k_hi : int)
  ~(include_last : bool)
  : (recon_chunk_out, E.t) result
  =
  let e_max_grid = Iarray.get init_knots (Iarray.length init_knots - 1) in
  let tol_snap = 1e-12 in
  let mf2_scratch = Mf2_resonance.make_eval_scratch () in
  let n_mf3 = Array.length mf3_arr in
  let ch = Array.make 5 0.0 in
  let chan_of_mt = function
    | 2 -> 1
    | 102 -> 2
    | 18 | 19 | 20 | 21 | 38 -> 3
    | _ -> 4
  in
  let add_mf3_snapped (s : Mf3_xs.mf3_section) (e_ev_u : float#) : E.t option =
    let e_ev = F.to_float e_ev_u in
    let x = s.table.Endf_tab.x in
    let n = Array.length x in
    if n = 0
    then None
    else (
      let lo = x.(0) in
      let hi = x.(n - 1) in
      let e =
        if e_ev < lo && lo -. e_ev <= tol_snap *. max 1.0 (abs_float lo)
        then lo
        else if e_ev > hi && e_ev -. hi <= tol_snap *. max 1.0 (abs_float hi)
        then hi
        else e_ev
      in
      let #(ok_fast, v_fast) = Endf_tab.eval_tab1_fast_u s.table (F.of_float e) in
      if ok_fast
      then (
        let v = F.to_float v_fast in
        let ci = chan_of_mt s.mt in
        ch.(ci) <- ch.(ci) +. v;
        None)
      else (
        match Mf3_xs.eval_section s e with
        | Ok v ->
          let ci = chan_of_mt s.mt in
          ch.(ci) <- ch.(ci) +. v;
          None
        | Error tab_err -> Some (E.Endf_tab_error tab_err)))
  in
  let eval_channels_into (e_ev_u : float#) : E.t option =
    let base_err =
      match prepared_mf2 with
      | None ->
        ch.(1) <- 0.0;
        ch.(2) <- 0.0;
        ch.(3) <- 0.0;
        None
      | Some sec ->
        (match
           Mf2_resonance.eval_prepared_grid_into_arr
             mf2_scratch
             sec
             e_ev_u
             ~e_max_grid
             ch
             ~offset:1
         with
         | Some m_err -> Some (E.Mf2_error m_err)
         | None -> None)
    in
    match base_err with
    | Some _ as e -> e
    | None ->
      ch.(4) <- 0.0;
      let mutable err_opt : E.t option = None in
      let mutable mi = 0 in
      while mi < n_mf3 && Option.is_none err_opt do
        err_opt <- add_mf3_snapped mf3_arr.(mi) e_ev_u;
        mi <- mi + 1
      done;
      if Option.is_some err_opt
      then err_opt
      else if Float.is_finite ch.(1)
              && Float.is_finite ch.(2)
              && Float.is_finite ch.(3)
              && Float.is_finite ch.(4)
      then (
        let el = Float.max 0.0 ch.(1)
        and cp = Float.max 0.0 ch.(2)
        and fs = Float.max 0.0 ch.(3)
        and ot = Float.max 0.0 ch.(4) in
        ch.(1) <- el;
        ch.(2) <- cp;
        ch.(3) <- fs;
        ch.(4) <- ot;
        let tot = el +. cp +. fs +. ot in
        if Float.is_finite tot
        then (
          ch.(0) <- tot;
          None)
        else
          Some
            (E.Linearization_failed
               { energy_ev = e_ev_u
               ; err = F.of_float Float.infinity
               ; tolerance = F.of_float err
               }))
      else
        Some
          (E.Linearization_failed
             { energy_ev = e_ev_u
             ; err = F.of_float Float.infinity
             ; tolerance = F.of_float err
             })
  in
  let n_local = k_hi - k_lo + 1 in
  let init_tot = Array.make n_local 0.0 in
  let init_el = Array.make n_local 0.0 in
  let init_cap = Array.make n_local 0.0 in
  let init_fis = Array.make n_local 0.0 in
  let init_oth = Array.make n_local 0.0 in
  let mutable init_err : E.t option = None in
  let mutable ii = 0 in
  while ii < n_local && Option.is_none init_err do
    let e = Iarray.get init_knots (k_lo + ii) in
    match eval_channels_into (F.of_float e) with
    | Some e_err -> init_err <- Some e_err
    | None ->
      init_tot.(ii) <- ch.(0);
      init_el.(ii) <- ch.(1);
      init_cap.(ii) <- ch.(2);
      init_fis.(ii) <- ch.(3);
      init_oth.(ii) <- ch.(4);
      ii <- ii + 1
  done;
  match init_err with
  | Some e -> Error e
  | None ->
    let max_depth = 60 in
    let err_floor_scaled = err_floor /. err in
    let init_cap_out = max 64 (n_local * 2) in
    let ma =
      { out_e = Array.make init_cap_out 0.0
      ; out_tot = Array.make init_cap_out 0.0
      ; out_el = Array.make init_cap_out 0.0
      ; out_cap = Array.make init_cap_out 0.0
      ; out_fis = Array.make init_cap_out 0.0
      ; out_oth = Array.make init_cap_out 0.0
      ; n_out = 0
      ; splits = 0
      ; max_rel = 0.0
      }
    in
    let[@inline] push
      (e : float#)
      (t : float#)
      (el : float#)
      (c : float#)
      (f : float#)
      (o : float#)
      =
      let n = ma.n_out in
      if n = Array.length ma.out_e
      then (
        let nc = n * 2 in
        let grow a =
          let na = Array.make nc 0.0 in
          Array.blit a 0 na 0 n;
          na
        in
        ma.out_e <- grow ma.out_e;
        ma.out_tot <- grow ma.out_tot;
        ma.out_el <- grow ma.out_el;
        ma.out_cap <- grow ma.out_cap;
        ma.out_fis <- grow ma.out_fis;
        ma.out_oth <- grow ma.out_oth);
      ma.out_e.(n) <- F.to_float e;
      ma.out_tot.(n) <- F.to_float t;
      ma.out_el.(n) <- F.to_float el;
      ma.out_cap.(n) <- F.to_float c;
      ma.out_fis.(n) <- F.to_float f;
      ma.out_oth.(n) <- F.to_float o;
      ma.n_out <- n + 1
    in
    let[@inline] [@zero_alloc] check_chan
      (s_mid : float#)
      (s0 : float#)
      (s1 : float#)
      ~(chan_floor_scaled : float#)
      (exc : bool)
      (w_err : float#)
      (w_tol : float#)
      (w_rel : float#)
      : #(bool * float# * float# * float#)
      =
      let s_lin = F.mul #0.5 (F.add s0 s1) in
      let ae = F.abs (F.sub s_mid s_lin) in
      let denom = F.add (F.abs s_mid) chan_floor_scaled in
      let tol = F.mul (F.of_float err) denom in
      let rel = F.div ae denom in
      let w_rel' = F.max rel w_rel in
      if F.to_float ae > F.to_float tol
         && F.to_float (F.sub ae tol) >= F.to_float (F.sub w_err w_tol)
      then #(true, ae, tol, w_rel')
      else #(exc, w_err, w_tol, w_rel')
    in
    let rec bisect
      (e0 : float#)
      (t0 : float#)
      (el0 : float#)
      (c0 : float#)
      (f0 : float#)
      (o0 : float#)
      (e1 : float#)
      (t1 : float#)
      (el1 : float#)
      (c1 : float#)
      (f1 : float#)
      (o1 : float#)
      depth
      : E.t option
      =
      let mid = F.mul #0.5 (F.add e0 e1) in
      let midf = F.to_float mid in
      let e0f = F.to_float e0 in
      let e1f = F.to_float e1 in
      if midf <= e0f || midf >= e1f || e1f -. e0f <= 2e-9 *. Float.max 1.0 (abs_float e1f)
      then (
        push e0 t0 el0 c0 f0 o0;
        None)
      else (
        match eval_channels_into mid with
        | Some e -> Some e
        | None ->
          let tm = F.of_float ch.(0)
          and elm = F.of_float ch.(1)
          and cm = F.of_float ch.(2)
          and fm = F.of_float ch.(3)
          and om = F.of_float ch.(4) in
          let err_floor_scaled_u = F.of_float err_floor_scaled in
          let ref_tot = F.max (F.abs tm) (F.mul #0.5 (F.add (F.abs t0) (F.abs t1))) in
          let partial_floor_scaled = F.max err_floor_scaled_u (F.mul #1e-3 ref_tot) in
          let #(e1', we1, wt1, wr1) =
            check_chan tm t0 t1 ~chan_floor_scaled:err_floor_scaled_u false #0.0 #0.0 #0.0
          in
          let #(e2', we2, wt2, wr2) =
            check_chan elm el0 el1 ~chan_floor_scaled:partial_floor_scaled e1' we1 wt1 wr1
          in
          let #(e3', we3, wt3, wr3) =
            check_chan cm c0 c1 ~chan_floor_scaled:partial_floor_scaled e2' we2 wt2 wr2
          in
          let #(e4', we4, wt4, wr4) =
            check_chan fm f0 f1 ~chan_floor_scaled:partial_floor_scaled e3' we3 wt3 wr3
          in
          let #(exceeded, worst_err_u, worst_tol_u, worst_rel_u) =
            check_chan om o0 o1 ~chan_floor_scaled:partial_floor_scaled e4' we4 wt4 wr4
          in
          if exceeded
          then
            if depth >= max_depth
            then
              Some
                (E.Linearization_failed
                   { energy_ev = mid; err = worst_err_u; tolerance = worst_tol_u })
            else (
              ma.splits <- ma.splits + 1;
              match bisect e0 t0 el0 c0 f0 o0 mid tm elm cm fm om (depth + 1) with
              | Some _ as err_opt -> err_opt
              | None -> bisect mid tm elm cm fm om e1 t1 el1 c1 f1 o1 (depth + 1))
          else (
            let wr = F.to_float worst_rel_u in
            if wr > ma.max_rel then ma.max_rel <- wr;
            push e0 t0 el0 c0 f0 o0;
            None))
    in
    let mutable run_err : E.t option = None in
    let mutable k = 0 in
    while k < n_local - 1 && Option.is_none run_err do
      run_err
      <- bisect
           (F.of_float (Iarray.get init_knots (k_lo + k)))
           (F.of_float init_tot.(k))
           (F.of_float init_el.(k))
           (F.of_float init_cap.(k))
           (F.of_float init_fis.(k))
           (F.of_float init_oth.(k))
           (F.of_float (Iarray.get init_knots (k_lo + k + 1)))
           (F.of_float init_tot.(k + 1))
           (F.of_float init_el.(k + 1))
           (F.of_float init_cap.(k + 1))
           (F.of_float init_fis.(k + 1))
           (F.of_float init_oth.(k + 1))
           0;
      k <- k + 1
    done;
    (match run_err with
     | Some e -> Error e
     | None ->
       if include_last
       then (
         let last = n_local - 1 in
         push
           (F.of_float (Iarray.get init_knots k_hi))
           (F.of_float init_tot.(last))
           (F.of_float init_el.(last))
           (F.of_float init_cap.(last))
           (F.of_float init_fis.(last))
           (F.of_float init_oth.(last)));
       Ok
         { c_e = ma.out_e
         ; c_tot = ma.out_tot
         ; c_el = ma.out_el
         ; c_cap = ma.out_cap
         ; c_fis = ma.out_fis
         ; c_oth = ma.out_oth
         ; c_n = ma.n_out
         ; c_splits = ma.splits
         ; c_max_rel = ma.max_rel
         })
;;

let finalize_recon_chunks (chunks : recon_chunk_out array)
  : (reconstructed_nuclide, E.t) result
  =
  let nc = Array.length chunks in
  let mutable total_n = 0 in
  let mutable total_splits = 0 in
  let mutable max_rel = 0.0 in
  for ci = 0 to nc - 1 do
    let c = chunks.(ci) in
    total_n <- total_n + c.c_n;
    total_splits <- total_splits + c.c_splits;
    if c.c_max_rel > max_rel then max_rel <- c.c_max_rel
  done;
  let energies_ev = Array.make total_n 0.0 in
  let tot_a = Array.make total_n 0.0 in
  let el_a = Array.make total_n 0.0 in
  let cap_a = Array.make total_n 0.0 in
  let fis_a = Array.make total_n 0.0 in
  let oth_a = Array.make total_n 0.0 in
  let mutable pos = 0 in
  for ci = 0 to nc - 1 do
    let c = chunks.(ci) in
    let len = c.c_n in
    if len > 0
    then (
      Array.blit c.c_e 0 energies_ev pos len;
      Array.blit c.c_tot 0 tot_a pos len;
      Array.blit c.c_el 0 el_a pos len;
      Array.blit c.c_cap 0 cap_a pos len;
      Array.blit c.c_fis 0 fis_a pos len;
      Array.blit c.c_oth 0 oth_a pos len;
      pos <- pos + len)
  done;
  let grid_total = { energies_ev; sigma_b = tot_a } in
  let grid_el = { energies_ev; sigma_b = el_a } in
  let grid_cap = { energies_ev; sigma_b = cap_a } in
  let grid_fis = { energies_ev; sigma_b = fis_a } in
  let grid_oth = { energies_ev; sigma_b = oth_a } in
  let check_nn_all () =
    match check_non_negativity grid_total "total" with
    | Error _ as e -> e
    | Ok () ->
      (match check_non_negativity grid_el "elastic" with
       | Error _ as e -> e
       | Ok () ->
         (match check_non_negativity grid_cap "capture" with
          | Error _ as e -> e
          | Ok () ->
            (match check_non_negativity grid_fis "fission" with
             | Error _ as e -> e
             | Ok () -> check_non_negativity grid_oth "other")))
  in
  match check_nn_all () with
  | Error e -> Error e
  | Ok () ->
    let mutable closure_err : E.t option = None in
    let mutable ci = 0 in
    while ci < total_n && Option.is_none closure_err do
      let s_total = tot_a.(ci) in
      let s_sum = el_a.(ci) +. cap_a.(ci) +. fis_a.(ci) +. oth_a.(ci) in
      let diff = abs_float (s_total -. s_sum) in
      let tolerance = 1e-12 *. max (abs_float s_total) 1e-300 in
      if (not (Float.is_finite s_total))
         || (not (Float.is_finite s_sum))
         || diff > tolerance
      then
        closure_err
        <- Some
             (E.Channel_closure_violation
                { energy_ev = F.of_float energies_ev.(ci)
                ; total_b = F.of_float s_total
                ; sum_partials_b = F.of_float s_sum
                });
      ci <- ci + 1
    done;
    (match closure_err with
     | Some e -> Error e
     | None ->
       Ok
         { total =
             { grid = grid_total
             ; n_intervals_split = total_splits
             ; max_rel_error = max_rel
             }
         ; elastic = grid_el
         ; capture = grid_cap
         ; fission = grid_fis
         ; other = grid_oth
         })
;;

(** Combines optional [MF=2/MT=151] ([SLBW]/[MLBW]/[Reich-Moore]/[RML]) resonance
    reconstruction with [MF=3] background cross-section tables onto a shared adaptive
    linearized grid with exact [<= 1e-12] channel closure and non-negativity checks,
    optionally parallelized across up to [domains] domains. *)
let reconstruct_resolved_par
  ~(domains : int)
  ~(mf2 : Mf2_resonance.mf2_section option)
  ~(mf3 : Mf3_xs.mf3_section list)
  ~(cfg : Njoy_pipeline.reconr_config)
  : (reconstructed_nuclide, E.t) result
  =
  let err = cfg.err in
  let err_floor = cfg.err_floor_b in
  if (not (Float.is_finite err)) || err <= 0.0
  then err_linearization_failed ~energy_ev:0.0 ~err ~tolerance:err_floor
  else if (not (Float.is_finite err_floor)) || err_floor < 0.0
  then err_linearization_failed ~energy_ev:0.0 ~err ~tolerance:err_floor
  else (
    let filter_non_redundant_mf3 (secs : Mf3_xs.mf3_section list) =
      let has mt = List.exists (fun (s : Mf3_xs.mf3_section) -> s.mt = mt) secs in
      if not (List.exists (fun (s : Mf3_xs.mf3_section) -> s.mt <> 1) secs)
      then secs
      else (
        let has4 = has 4 in
        let has16 = has 16 in
        let has18 = has 18 in
        let has103 = has 103 in
        let has104 = has 104 in
        let has105 = has 105 in
        let has106 = has 106 in
        let has107 = has 107 in
        List.filter
          (fun (s : Mf3_xs.mf3_section) ->
            let mt = s.mt in
            not
              (mt = 1
               || mt = 3
               || mt = 27
               || mt = 101
               || (mt >= 200 && mt < 600)
               || (has4 && mt >= 51 && mt <= 91)
               || (has18 && (mt = 19 || mt = 20 || mt = 21 || mt = 38))
               || (has103 && mt >= 600 && mt <= 649)
               || (has104 && mt >= 650 && mt <= 699)
               || (has105 && mt >= 700 && mt <= 749)
               || (has106 && mt >= 750 && mt <= 799)
               || (has107 && mt >= 800 && mt <= 849)
               || (has16 && mt >= 875 && mt <= 891)))
          secs)
    in
    let mf3_active = filter_non_redundant_mf3 mf3 in
    let init_knots_arr = collect_seed_knots ~mf2 ~mf3_active in
    let n_init = Array.length init_knots_arr in
    if n_init < 2 || not (init_knots_arr.(n_init - 1) > init_knots_arr.(0))
    then err_empty_grid ()
    else (
      let prepared_mf2_res =
        match mf2 with
        | None -> Ok None
        | Some sec ->
          (match Mf2_resonance.prepare_section sec with
           | Error e -> Error (E.Mf2_error e)
           | Ok p -> Ok (Some p))
      in
      match prepared_mf2_res with
      | Error e -> Error e
      | Ok prepared_mf2 ->
        let init_knots = Iarray.of_array init_knots_arr in
        let n_intervals = n_init - 1 in
        if domains <= 1 || n_init < 32
        then (
          let mf3_arr = Array.of_list mf3_active in
          match
            reconstruct_chunk
              ~prepared_mf2
              ~mf3_arr
              ~init_knots
              ~err
              ~err_floor
              ~k_lo:0
              ~k_hi:n_intervals
              ~include_last:true
          with
          | Error e -> Error e
          | Ok c -> finalize_recon_chunks [| c |])
        else (
          let mf3_prep = Iarray.of_list (List.map prepare_mf3 mf3_active) in
          let n_chunks = min n_intervals (domains * 4) in
          let chunk_ids = Iarray.init n_chunks (fun ci -> ci) in
          let results =
            Par_endf.map
              ~domains
              (fun (ci : int) ->
                let k_lo = ci * n_intervals / n_chunks in
                let k_hi = (ci + 1) * n_intervals / n_chunks in
                let include_last = ci = n_chunks - 1 in
                let n_m = Iarray.length mf3_prep in
                let mf3_arr =
                  Array.init n_m (fun i -> materialize_mf3 (Iarray.get mf3_prep i))
                in
                reconstruct_chunk
                  ~prepared_mf2
                  ~mf3_arr
                  ~init_knots
                  ~err
                  ~err_floor
                  ~k_lo
                  ~k_hi
                  ~include_last)
              chunk_ids
          in
          let rec collect ci acc =
            if ci >= n_chunks
            then Ok (Array.of_list (List.rev acc))
            else (
              match results.(ci) with
              | Ok (Ok c) -> collect (ci + 1) (c :: acc)
              | Ok (Error e) -> Error e
              | Error exn -> raise exn)
          in
          match collect 0 [] with
          | Error e -> Error e
          | Ok chunks -> finalize_recon_chunks chunks)))
;;

let reconstruct_resolved
  ~(mf2 : Mf2_resonance.mf2_section option)
  ~(mf3 : Mf3_xs.mf3_section list)
  ~(cfg : Njoy_pipeline.reconr_config)
  : (reconstructed_nuclide, E.t) result
  =
  reconstruct_resolved_par ~domains:1 ~mf2 ~mf3 ~cfg
;;

(** Greedy forward [O(N)] slope-envelope chord thinning preserving
    [|y_k - y_lin(e_k)| <= err * |y_k| + err_floor] at every dropped interior knot. *)
let thin_grid (g : pointwise_xs) ~(err : float) ~(err_floor : float) : pointwise_xs =
  let n = Array.length g.energies_ev in
  if n <= 2
  then g
  else (
    let es = g.energies_ev in
    let ys = g.sigma_b in
    let keep = Array.make n 0 in
    let mutable n_keep = 1 in
    keep.(0) <- 0;
    let mutable i = 0 in
    while i < n - 1 do
      let e0 = es.(i) in
      let y0 = ys.(i) in
      let mutable lo = -.Float.infinity in
      let mutable hi = Float.infinity in
      let mutable best_j = i + 1 in
      let mutable j = i + 1 in
      let mutable active = true in
      while j < n && active do
        let de = es.(j) -. e0 in
        if de <= 0.0
        then active <- false
        else (
          let inv_de = 1.0 /. de in
          let dy = ys.(j) -. y0 in
          let s = dy *. inv_de in
          if s >= lo && s <= hi then best_j <- j;
          let tol = (err *. abs_float ys.(j)) +. err_floor in
          lo <- Float.max lo ((dy -. tol) *. inv_de);
          hi <- Float.min hi ((dy +. tol) *. inv_de);
          if lo > hi || j - best_j >= 16 then active <- false else j <- j + 1)
      done;
      keep.(n_keep) <- best_j;
      n_keep <- n_keep + 1;
      i <- best_j
    done;
    let out_e = Array.make n_keep 0.0 in
    let out_s = Array.make n_keep 0.0 in
    for m = 0 to n_keep - 1 do
      let idx = keep.(m) in
      out_e.(m) <- es.(idx);
      out_s.(m) <- ys.(idx)
    done;
    { energies_ev = out_e; sigma_b = out_s })
;;

(** Thins all 5 channels of a [reconstructed_nuclide] jointly on a shared energy grid in
    strictly [O(N)] time via exact slope-envelope chord intersection. *)
let thin_nuclide (nuc : reconstructed_nuclide) ~(err : float) ~(err_floor : float)
  : reconstructed_nuclide
  =
  let es = nuc.total.grid.energies_ev in
  let n = Array.length es in
  if n <= 2
  then nuc
  else (
    let c0 = nuc.total.grid.sigma_b in
    let c1 = nuc.elastic.sigma_b in
    let c2 = nuc.capture.sigma_b in
    let c3 = nuc.fission.sigma_b in
    let c4 = nuc.other.sigma_b in
    let keep = Array.make n 0 in
    let mutable n_keep = 1 in
    keep.(0) <- 0;
    let mutable i = 0 in
    while i < n - 1 do
      let e0 = es.(i) in
      let y00 = c0.(i) in
      let y10 = c1.(i) in
      let y20 = c2.(i) in
      let y30 = c3.(i) in
      let y40 = c4.(i) in
      let mutable lo0 = -.Float.infinity in
      let mutable hi0 = Float.infinity in
      let mutable lo1 = -.Float.infinity in
      let mutable hi1 = Float.infinity in
      let mutable lo2 = -.Float.infinity in
      let mutable hi2 = Float.infinity in
      let mutable lo3 = -.Float.infinity in
      let mutable hi3 = Float.infinity in
      let mutable lo4 = -.Float.infinity in
      let mutable hi4 = Float.infinity in
      let mutable best_j = i + 1 in
      let mutable j = i + 1 in
      let mutable active = true in
      while j < n && active do
        let de = es.(j) -. e0 in
        if de <= 0.0
        then active <- false
        else (
          let inv_de = 1.0 /. de in
          let v0 = c0.(j) in
          let v1 = c1.(j) in
          let v2 = c2.(j) in
          let v3 = c3.(j) in
          let v4 = c4.(j) in
          let dy0 = v0 -. y00 in
          let dy1 = v1 -. y10 in
          let dy2 = v2 -. y20 in
          let dy3 = v3 -. y30 in
          let dy4 = v4 -. y40 in
          let s0 = dy0 *. inv_de in
          let s1 = dy1 *. inv_de in
          let s2 = dy2 *. inv_de in
          let s3 = dy3 *. inv_de in
          let s4 = dy4 *. inv_de in
          if s0 >= lo0
             && s0 <= hi0
             && s1 >= lo1
             && s1 <= hi1
             && s2 >= lo2
             && s2 <= hi2
             && s3 >= lo3
             && s3 <= hi3
             && s4 >= lo4
             && s4 <= hi4
          then best_j <- j;
          let t0 = (err *. abs_float v0) +. err_floor in
          let t1 = (err *. abs_float v1) +. err_floor in
          let t2 = (err *. abs_float v2) +. err_floor in
          let t3 = (err *. abs_float v3) +. err_floor in
          let t4 = (err *. abs_float v4) +. err_floor in
          lo0 <- Float.max lo0 ((dy0 -. t0) *. inv_de);
          hi0 <- Float.min hi0 ((dy0 +. t0) *. inv_de);
          lo1 <- Float.max lo1 ((dy1 -. t1) *. inv_de);
          hi1 <- Float.min hi1 ((dy1 +. t1) *. inv_de);
          lo2 <- Float.max lo2 ((dy2 -. t2) *. inv_de);
          hi2 <- Float.min hi2 ((dy2 +. t2) *. inv_de);
          lo3 <- Float.max lo3 ((dy3 -. t3) *. inv_de);
          hi3 <- Float.min hi3 ((dy3 +. t3) *. inv_de);
          lo4 <- Float.max lo4 ((dy4 -. t4) *. inv_de);
          hi4 <- Float.min hi4 ((dy4 +. t4) *. inv_de);
          if lo0 > hi0
             || lo1 > hi1
             || lo2 > hi2
             || lo3 > hi3
             || lo4 > hi4
             || j - best_j >= 16
          then active <- false
          else j <- j + 1)
      done;
      keep.(n_keep) <- best_j;
      n_keep <- n_keep + 1;
      i <- best_j
    done;
    let n_k = n_keep in
    let sub arr =
      let out = Array.make n_k 0.0 in
      for m = 0 to n_k - 1 do
        out.(m) <- arr.(keep.(m))
      done;
      out
    in
    let energies_ev = sub es in
    { total = { nuc.total with grid = { energies_ev; sigma_b = sub c0 } }
    ; elastic = { energies_ev; sigma_b = sub c1 }
    ; capture = { energies_ev; sigma_b = sub c2 }
    ; fission = { energies_ev; sigma_b = sub c3 }
    ; other = { energies_ev; sigma_b = sub c4 }
    })
;;
