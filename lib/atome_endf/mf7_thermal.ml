(* SPDX-License-Identifier: MIT *)

module E = Atome_error.Mf456
module R = Atome_error.Endf_record
module F = Stdlib_upstream_compatible.Float_u

(* - constants section - *)

let pi = 4.0 *. atan 1.0
let four_pi = 4.0 *. pi
let sqrt_2_pi = sqrt (2.0 *. pi)
let k_boltzmann_ev_per_k = 8.617333262e-5
let reference_temp_k = 293.6

(* - types section - *)

type moderator_preset =
  | H2O
  | D2O
  | Graphite
  | BeO

type coherent_elastic =
  { bragg_edges_ev : float array
  ; temps_k : float array
  ; structure_factors : float array array
  }

type incoherent_elastic =
  { bound_xs_b : float
  ; debye_waller : Endf_tab.tab1
  }

type elastic_data =
  | Coherent of coherent_elastic
  | Incoherent of incoherent_elastic

type mt2_section =
  { za : int
  ; awr : float
  ; lthr : int
  ; data : elastic_data
  }

type beta_table =
  { beta : float
  ; alphas : float array
  ; temps_k : float array
  ; values : float array array
  }

type mt4_section =
  { za : int
  ; awr : float
  ; lat : int
  ; lasym : int
  ; lln : int
  ; b_params : float array
  ; bound_xs_b : float
  ; principal_a0 : float
  ; e_max_ev : float
  ; beta_tables : beta_table array
  }

type thermal_material =
  { name : string
  ; preset : moderator_preset option
  ; za : int
  ; awr : float
  ; elastic : mt2_section option
  ; inelastic : mt4_section
  }

type temp_prepared =
  { sec : mt4_section
  ; nb : int
  ; b_lo : float
  ; b_hi : float
  ; a_lo : float
  ; a_hi : float
  ; it0 : int array
  ; it1 : int array
  ; tt : float array
  ; log_vals_t0 : float array array
  ; log_vals_t1 : float array array
  }

(* - internal helpers section - *)

let[@cold] err_endf e : ('a, E.t) result = Error (E.Endf_error e)
let[@cold] err_tab e : ('a, E.t) result = Error (E.Endf_tab_error e)

let find_section_start (tape : Endf_record.tape) (mt_target : int) : int option =
  let n = Endf_record.tape_length tape in
  let rec loop i =
    if i >= n
    then None
    else if tape.mf.(i) = 7 && tape.mt.(i) = mt_target
    then Some i
    else loop (i + 1)
  in
  loop 0
;;

let[@inline] [@zero_alloc] find_bracket_clamped_u (xs : float array) (q : float)
  : #(int * int * float#)
  =
  let n = Array.length xs in
  if n <= 1
  then #(0, 0, #0.0)
  else if q <= xs.(0)
  then #(0, 0, #0.0)
  else if q >= xs.(n - 1)
  then #(n - 1, n - 1, #0.0)
  else (
    let mutable lo = 0 in
    let mutable hi = n - 1 in
    while hi - lo > 1 do
      let mid = (lo + hi) lsr 1 in
      if xs.(mid) <= q then lo <- mid else hi <- mid
    done;
    let x0 = xs.(lo) in
    let x1 = xs.(lo + 1) in
    let t = if x1 > x0 then (q -. x0) /. (x1 -. x0) else 0.0 in
    #(lo, lo + 1, F.of_float t))
;;

let[@inline] find_bracket_clamped (xs : float array) (q : float) : int * int * float =
  let #(i0, i1, t) = find_bracket_clamped_u xs q in
  i0, i1, F.to_float t
;;

let[@inline] [@zero_alloc] safe_exp_u (x : float#) : float# =
  let xf = F.to_float x in
  if xf < -700.0
  then #0.0
  else if xf > 700.0
  then F.of_float (exp 700.0)
  else F.of_float (exp xf)
;;

let[@inline] safe_exp (x : float) : float = F.to_float (safe_exp_u (F.of_float x))

let[@inline] [@zero_alloc] interp_1d_at_bracket_u
  (ys : float array)
  ~(i0 : int)
  ~(i1 : int)
  ~(tu : float#)
  : float#
  =
  if i0 = i1
  then F.of_float ys.(i0)
  else (
    let y0 = ys.(i0) in
    let y1 = ys.(i1) in
    if y0 > 0.0 && y1 > 0.0
    then (
      let ly0 = F.of_float (log y0) in
      let ly1 = F.of_float (log y1) in
      safe_exp_u (F.add ly0 (F.mul tu (F.sub ly1 ly0))))
    else (
      let y0u = F.of_float y0 in
      F.add y0u (F.mul tu (F.sub (F.of_float y1) y0u))))
;;

(* Fast-path log-domain 1D interpolation using precomputed [log ys] so positive table
   entries avoid calling [log] and [exp] during [(alpha, T, beta)] interpolation. Returns
   [#(true, log_val)] when strictly positive in log-space, or [#(false, linear_val)] when
   a zero entry requires linear fallback. *)
let[@inline] [@zero_alloc] interp_1d_logspace_u
  (ys : float array)
  (lys : float array)
  ~(i0 : int)
  ~(i1 : int)
  ~(tu : float#)
  : #(bool * float#)
  =
  if i0 = i1
  then (
    let y0 = ys.(i0) in
    if y0 > 0.0 then #(true, F.of_float lys.(i0)) else #(false, F.of_float y0))
  else (
    let y0 = ys.(i0) in
    let y1 = ys.(i1) in
    if y0 > 0.0 && y1 > 0.0
    then (
      let ly0 = F.of_float lys.(i0) in
      let ly1 = F.of_float lys.(i1) in
      #(true, F.add ly0 (F.mul tu (F.sub ly1 ly0))))
    else (
      let y0u = F.of_float y0 in
      #(false, F.add y0u (F.mul tu (F.sub (F.of_float y1) y0u)))))
;;

let read_temp_variants
  (tape : Endf_record.tape)
  ~(start_idx : int)
  ~(lt : int)
  ~(base_temp : float)
  ~(base_vals : float array)
  ~(lln : int)
  : (float array * float array array * int, E.t) result
  =
  let np = Array.length base_vals in
  let decode v = if lln = 1 then safe_exp v else v in
  let temps = Array.make (lt + 1) base_temp in
  let vals = Array.make (lt + 1) [||] in
  vals.(0) <- Array.map decode base_vals;
  let rec loop k idx =
    if k > lt
    then Ok (temps, vals, idx)
    else if idx >= Endf_record.tape_length tape
    then err_endf R.Unexpected_eof_list_header
    else (
      match Endf_record.read_list_tape tape idx with
      | Error e -> err_endf e
      | Ok (lr, next_idx) ->
        temps.(k) <- lr.head.c1;
        let li = lr.head.l1 in
        if li <> 0 && Array.length lr.values = 0
        then (
          vals.(k) <- Array.copy vals.(k - 1);
          loop (k + 1) next_idx)
        else if Array.length lr.values <> np
        then
          Error
            (E.Invalid_distribution
               (Printf.sprintf
                  "MF=7 temperature LIST length %d <> NP %d"
                  (Array.length lr.values)
                  np))
        else (
          vals.(k) <- Array.map decode lr.values;
          loop (k + 1) next_idx))
  in
  loop 1 start_idx
;;

(* - parsing section - *)

let parse_mt2_tape (tape : Endf_record.tape) : (mt2_section option, E.t) result =
  match find_section_start tape 2 with
  | None -> Ok None
  | Some i ->
    let n = Endf_record.tape_length tape in
    (match Endf_record.parse_cont_tape tape i with
     | Error e -> err_endf e
     | Ok head ->
       let za = int_of_float (Float.round head.c1) in
       let awr = head.c2 in
       let lthr = head.l1 in
       if i + 1 >= n
       then err_endf R.Unexpected_eof_list_header
       else if lthr = 1
       then (
         match Endf_tab.parse_tab1_tape tape (i + 1) with
         | Error e -> err_tab e
         | Ok (t1, after_t1) ->
           let lt = t1.l1 in
           let t0 = t1.c1 in
           (match
              read_temp_variants
                tape
                ~start_idx:after_t1
                ~lt
                ~base_temp:t0
                ~base_vals:t1.y
                ~lln:0
            with
            | Error e -> Error e
            | Ok (temps_k, structure_factors, _) ->
              Ok
                (Some
                   { za
                   ; awr
                   ; lthr
                   ; data = Coherent { bragg_edges_ev = t1.x; temps_k; structure_factors }
                   })))
       else if lthr = 2
       then (
         match Endf_tab.parse_tab1_tape tape (i + 1) with
         | Error e -> err_tab e
         | Ok (t1, _) ->
           Ok
             (Some
                { za
                ; awr
                ; lthr
                ; data = Incoherent { bound_xs_b = t1.c1; debye_waller = t1 }
                }))
       else Error (E.Unsupported_law { mf = 7; law = lthr }))
;;

let parse_mt4_tape (tape : Endf_record.tape) : (mt4_section option, E.t) result =
  match find_section_start tape 4 with
  | None -> Ok None
  | Some i ->
    let n = Endf_record.tape_length tape in
    (match Endf_record.parse_cont_tape tape i with
     | Error e -> err_endf e
     | Ok head ->
       let za = int_of_float (Float.round head.c1) in
       let awr = head.c2 in
       let lat = head.l2 in
       if i + 1 >= n
       then err_endf R.Unexpected_eof_list_header
       else (
         match Endf_record.read_list_tape tape (i + 1) with
         | Error e -> err_endf e
         | Ok (b_list, tab2_idx) ->
           let lasym = b_list.head.l1 in
           let b = b_list.values in
           let npl = Array.length b in
           let principal_a0 =
             if npl >= 3 && b.(2) > 0.0 then b.(2) else Float.max 1.0 awr
           in
           let e_max_ev = if npl >= 4 && b.(3) > 0.0 then b.(3) else 4.0 in
           let m0 = if npl >= 6 && b.(5) > 0.0 then b.(5) else 1.0 in
           let bound_xs_b =
             if npl >= 1 && b.(0) > 0.0
             then (
               let sigma_f = b.(0) /. m0 in
               let ratio = (principal_a0 +. 1.0) /. principal_a0 in
               sigma_f *. ratio *. ratio)
             else 20.49
           in
           if tab2_idx >= n
           then err_endf R.Unexpected_eof_list_header
           else (
             match Endf_record.parse_cont_tape tape tab2_idx with
             | Error e -> err_endf e
             | Ok t2_head ->
               let lln = t2_head.l1 in
               let nr = t2_head.n1 in
               let nb = t2_head.n2 in
               let region_cards = if nr <= 0 then 0 else (nr + 2) / 3 in
               let first_beta_idx = tab2_idx + 1 + region_cards in
               let rec read_betas ib cur_idx acc =
                 if ib >= nb
                 then Ok (Array.of_list (List.rev acc))
                 else if cur_idx >= n
                 then err_endf R.Unexpected_eof_list_header
                 else (
                   match Endf_tab.parse_tab1_tape tape cur_idx with
                   | Error e -> err_tab e
                   | Ok (t1, after_t1) ->
                     let beta = t1.c2 in
                     let t0 = t1.c1 in
                     let lt = t1.l1 in
                     (match
                        read_temp_variants
                          tape
                          ~start_idx:after_t1
                          ~lt
                          ~base_temp:t0
                          ~base_vals:t1.y
                          ~lln
                      with
                      | Error e -> Error e
                      | Ok (temps_k, values, next_idx) ->
                        let bt = { beta; alphas = t1.x; temps_k; values } in
                        read_betas (ib + 1) next_idx (bt :: acc)))
               in
               (match read_betas 0 first_beta_idx [] with
                | Error e -> Error e
                | Ok raw_tables ->
                  Array.sort (fun a b -> Float.compare a.beta b.beta) raw_tables;
                  Ok
                    (Some
                       { za
                       ; awr
                       ; lat
                       ; lasym
                       ; lln
                       ; b_params = b
                       ; bound_xs_b
                       ; principal_a0
                       ; e_max_ev
                       ; beta_tables = raw_tables
                       })))))
;;

let parse_tape (tape : Endf_record.tape)
  : (mt2_section option * mt4_section option, E.t) result
  =
  match parse_mt2_tape tape with
  | Error e -> Error e
  | Ok mt2 ->
    (match parse_mt4_tape tape with
     | Error e -> Error e
     | Ok mt4 -> Ok (mt2, mt4))
;;

let parse_string (s : string) : (mt2_section option * mt4_section option, E.t) result =
  match Endf_record.read_tape s with
  | Error e -> err_endf e
  | Ok tape -> parse_tape tape
;;

(* - kinematics and evaluation section - *)

let[@inline] [@zero_alloc] alpha_beta_u
  ~(awr : float#)
  ~(temp_k : float#)
  ~(e_in_ev : float#)
  ~(e_out_ev : float#)
  ~(mu : float#)
  : #(float# * float#)
  =
  let a0 = F.max (F.of_float 1.0e-6) awr in
  let kt = F.max (F.of_float 1.0e-12) (F.mul (F.of_float k_boltzmann_ev_per_k) temp_k) in
  let ein = F.max #0.0 e_in_ev in
  let eout = F.max #0.0 e_out_ev in
  let mu_c = F.max (F.of_float (-1.0)) (F.min #1.0 mu) in
  let prod = F.mul ein eout in
  let num =
    F.sub (F.add ein eout) (F.mul (F.mul #2.0 mu_c) (F.of_float (sqrt (F.to_float prod))))
  in
  let alpha = F.max #0.0 (F.div num (F.mul a0 kt)) in
  let beta = F.div (F.sub ein eout) kt in
  #(alpha, beta)
;;

let alpha_beta
  ~(awr : float)
  ~(temp_k : float)
  ~(e_in_ev : float)
  ~(e_out_ev : float)
  ~(mu : float)
  : float * float
  =
  let #(a, b) =
    alpha_beta_u
      ~awr:(F.of_float awr)
      ~temp_k:(F.of_float temp_k)
      ~e_in_ev:(F.of_float e_in_ev)
      ~e_out_ev:(F.of_float e_out_ev)
      ~mu:(F.of_float mu)
  in
  F.to_float a, F.to_float b
;;

let[@inline] free_gas_s_sym ~(alpha : float) ~(beta : float) : float =
  if alpha <= 0.0 || (not (Float.is_finite alpha)) || not (Float.is_finite beta)
  then 0.0
  else (
    let expo = -.((alpha *. alpha) +. (beta *. beta)) /. (4.0 *. alpha) in
    safe_exp expo /. sqrt (four_pi *. alpha))
;;

let[@inline] [@zero_alloc] free_gas_s_alpha_beta_u ~(alpha : float#) ~(beta : float#)
  : float#
  =
  let af = F.to_float alpha in
  let bf = F.to_float beta in
  if af <= 0.0 || (not (Float.is_finite af)) || not (Float.is_finite bf)
  then #0.0
  else (
    let diff = F.sub alpha beta in
    let expo = F.div (F.neg (F.mul diff diff)) (F.mul #4.0 alpha) in
    F.div (safe_exp_u expo) (F.of_float (sqrt (four_pi *. af))))
;;

let[@inline] free_gas_s_alpha_beta ~(alpha : float) ~(beta : float) : float =
  F.to_float (free_gas_s_alpha_beta_u ~alpha:(F.of_float alpha) ~beta:(F.of_float beta))
;;

let eval_mt2_xs (sec : mt2_section) ~(temp_k : float) ~(e_ev : float) : float =
  if e_ev <= 0.0 || not (Float.is_finite e_ev)
  then 0.0
  else (
    match sec.data with
    | Coherent c ->
      let ne = Array.length c.bragg_edges_ev in
      if ne = 0 || e_ev < c.bragg_edges_ev.(0)
      then 0.0
      else (
        let it0, it1, tt = find_bracket_clamped c.temps_k temp_k in
        (* Cumulative Bragg sum: step function at each edge E_i <= e_ev *)
        let rec find_edge lo hi =
          if hi - lo <= 1
          then lo
          else (
            let mid = (lo + hi) / 2 in
            if c.bragg_edges_ev.(mid) <= e_ev then find_edge mid hi else find_edge lo mid)
        in
        let ie =
          if e_ev >= c.bragg_edges_ev.(ne - 1) then ne - 1 else find_edge 0 (ne - 1)
        in
        let s0 = c.structure_factors.(it0).(ie) in
        let s1 = c.structure_factors.(it1).(ie) in
        let s = if it0 = it1 then s0 else s0 +. (tt *. (s1 -. s0)) in
        Float.max 0.0 (s /. e_ev))
    | Incoherent inc ->
      let wp =
        match Endf_tab.eval_tab1 inc.debye_waller temp_k with
        | Ok v -> v
        | Error _ ->
          let n = Array.length inc.debye_waller.x in
          if n = 0
          then 0.0
          else (
            let i0, i1, t = find_bracket_clamped inc.debye_waller.x temp_k in
            let y0 = inc.debye_waller.y.(i0) in
            let y1 = inc.debye_waller.y.(i1) in
            if i0 = i1 then y0 else y0 +. (t *. (y1 -. y0)))
      in
      let c = 4.0 *. e_ev *. wp in
      if c <= 1.0e-8
      then inc.bound_xs_b *. (1.0 -. (0.5 *. c))
      else inc.bound_xs_b *. (1.0 -. safe_exp (-.c)) /. c)
;;

let[@inline] [@zero_alloc] eval_beta_table_at_temp_u
  (bt : beta_table)
  ~(it0 : int)
  ~(it1 : int)
  ~(ttu : float#)
  ~(alpha : float)
  : float#
  =
  let n = Array.length bt.alphas in
  if n = 0
  then #0.0
  else (
    let #(i0, i1, tau) = find_bracket_clamped_u bt.alphas alpha in
    let v0 = interp_1d_at_bracket_u bt.values.(it0) ~i0 ~i1 ~tu:tau in
    if it0 = it1
    then v0
    else (
      let v1 = interp_1d_at_bracket_u bt.values.(it1) ~i0 ~i1 ~tu:tau in
      let v0f = F.to_float v0 in
      let v1f = F.to_float v1 in
      if v0f > 0.0 && v1f > 0.0
      then (
        let lv0 = F.of_float (log v0f) in
        let lv1 = F.of_float (log v1f) in
        safe_exp_u (F.add lv0 (F.mul ttu (F.sub lv1 lv0))))
      else F.add v0 (F.mul ttu (F.sub v1 v0))))
;;

let[@inline] [@zero_alloc] eval_beta_table_u
  (bt : beta_table)
  ~(temp_k : float)
  ~(alpha : float)
  : float#
  =
  let #(it0, it1, ttu) = find_bracket_clamped_u bt.temps_k temp_k in
  eval_beta_table_at_temp_u bt ~it0 ~it1 ~ttu ~alpha
;;

let[@inline] [@zero_alloc] eval_beta_table_prepared_logspace_u
  (bt : beta_table)
  ~(it0 : int)
  ~(it1 : int)
  ~(ttu : float#)
  ~(lv0 : float array)
  ~(lv1 : float array)
  ~(alpha : float)
  : #(bool * float#)
  =
  let n = Array.length bt.alphas in
  if n = 0
  then #(false, #0.0)
  else (
    let #(i0, i1, tau) = find_bracket_clamped_u bt.alphas alpha in
    let #(ok0, v0) = interp_1d_logspace_u bt.values.(it0) lv0 ~i0 ~i1 ~tu:tau in
    if it0 = it1
    then #(ok0, v0)
    else (
      let #(ok1, v1) = interp_1d_logspace_u bt.values.(it1) lv1 ~i0 ~i1 ~tu:tau in
      if ok0 && ok1
      then #(true, F.add v0 (F.mul ttu (F.sub v1 v0)))
      else (
        let lin0 = if ok0 then safe_exp_u v0 else v0 in
        let lin1 = if ok1 then safe_exp_u v1 else v1 in
        let lin0f = F.to_float lin0 in
        let lin1f = F.to_float lin1 in
        if lin0f > 0.0 && lin1f > 0.0
        then (
          let l0 = if ok0 then v0 else F.of_float (log lin0f) in
          let l1 = if ok1 then v1 else F.of_float (log lin1f) in
          #(true, F.add l0 (F.mul ttu (F.sub l1 l0))))
        else #(false, F.add lin0 (F.mul ttu (F.sub lin1 lin0))))))
;;

let prepare_mt4_temp (sec : mt4_section) ~(temp_k : float) : temp_prepared =
  let nb = Array.length sec.beta_tables in
  if nb = 0
  then
    { sec
    ; nb = 0
    ; b_lo = 0.0
    ; b_hi = -1.0
    ; a_lo = 0.0
    ; a_hi = -1.0
    ; it0 = [||]
    ; it1 = [||]
    ; tt = [||]
    ; log_vals_t0 = [||]
    ; log_vals_t1 = [||]
    }
  else (
    let b_lo = sec.beta_tables.(0).beta in
    let b_hi = sec.beta_tables.(nb - 1).beta in
    let a0_arr = sec.beta_tables.(0).alphas in
    let na0 = Array.length a0_arr in
    let a_lo = if na0 > 0 then a0_arr.(0) else 0.0 in
    let a_hi = if na0 > 0 then a0_arr.(na0 - 1) else -1.0 in
    let it0 = Array.make nb 0 in
    let it1 = Array.make nb 0 in
    let tt = Array.make nb 0.0 in
    let log_vals_t0 = Array.make nb [||] in
    let log_vals_t1 = Array.make nb [||] in
    let mk_logs (arr : float array) =
      let m = Array.length arr in
      let out = Array.make m Float.neg_infinity in
      for i = 0 to m - 1 do
        let v = arr.(i) in
        if v > 0.0 then out.(i) <- log v
      done;
      out
    in
    for ib = 0 to nb - 1 do
      let bt = sec.beta_tables.(ib) in
      let #(t0, t1, tu) = find_bracket_clamped_u bt.temps_k temp_k in
      it0.(ib) <- t0;
      it1.(ib) <- t1;
      tt.(ib) <- F.to_float tu;
      let l0 = mk_logs bt.values.(t0) in
      log_vals_t0.(ib) <- l0;
      log_vals_t1.(ib) <- (if t1 = t0 then l0 else mk_logs bt.values.(t1))
    done;
    { sec; nb; b_lo; b_hi; a_lo; a_hi; it0; it1; tt; log_vals_t0; log_vals_t1 })
;;

let[@zero_alloc] find_beta_bracket_u (p : temp_prepared) ~(beta : float#)
  : #(int * int * float# * float#)
  =
  let bf = F.to_float beta in
  let nb = p.nb in
  if nb = 0 || not (Float.is_finite bf)
  then #(-1, -1, #0.0, #1.0)
  else (
    let beta_q = if p.sec.lasym = 0 then abs_float bf else bf in
    if beta_q < p.b_lo || beta_q > p.b_hi
    then #(-1, -1, #0.0, #1.0)
    else (
      let exp_hb = if p.sec.lasym = 0 then safe_exp_u (F.mul #0.5 beta) else #1.0 in
      if nb = 1
      then #(0, 0, #0.0, exp_hb)
      else (
        let bts = p.sec.beta_tables in
        let mutable lo = 0 in
        let mutable hi = nb - 1 in
        while hi - lo > 1 do
          let mid = (lo + hi) lsr 1 in
          if bts.(mid).beta <= beta_q then lo <- mid else hi <- mid
        done;
        let b0 = bts.(lo).beta in
        let b1 = bts.(lo + 1).beta in
        let tbu = if b1 > b0 then F.of_float ((beta_q -. b0) /. (b1 -. b0)) else #0.0 in
        #(lo, lo + 1, tbu, exp_hb))))
;;

let[@zero_alloc] eval_prepared_alpha_u
  (p : temp_prepared)
  ~(lo : int)
  ~(hi : int)
  ~(tb : float#)
  ~(exp_hb : float#)
  ~(alpha : float#)
  ~(beta : float#)
  : float#
  =
  let af = F.to_float alpha in
  let bf = F.to_float beta in
  if af <= 0.0 || (not (Float.is_finite af)) || not (Float.is_finite bf)
  then #0.0
  else if lo < 0 || af < p.a_lo || af > p.a_hi
  then free_gas_s_alpha_beta_u ~alpha ~beta
  else (
    let bts = p.sec.beta_tables in
    let s =
      if lo = hi
      then (
        let #(ok0, v0) =
          eval_beta_table_prepared_logspace_u
            bts.(lo)
            ~it0:p.it0.(lo)
            ~it1:p.it1.(lo)
            ~ttu:(F.of_float p.tt.(lo))
            ~lv0:p.log_vals_t0.(lo)
            ~lv1:p.log_vals_t1.(lo)
            ~alpha:af
        in
        if ok0 then safe_exp_u v0 else v0)
      else (
        let #(ok0, v0) =
          eval_beta_table_prepared_logspace_u
            bts.(lo)
            ~it0:p.it0.(lo)
            ~it1:p.it1.(lo)
            ~ttu:(F.of_float p.tt.(lo))
            ~lv0:p.log_vals_t0.(lo)
            ~lv1:p.log_vals_t1.(lo)
            ~alpha:af
        in
        let #(ok1, v1) =
          eval_beta_table_prepared_logspace_u
            bts.(hi)
            ~it0:p.it0.(hi)
            ~it1:p.it1.(hi)
            ~ttu:(F.of_float p.tt.(hi))
            ~lv0:p.log_vals_t0.(hi)
            ~lv1:p.log_vals_t1.(hi)
            ~alpha:af
        in
        if ok0 && ok1
        then safe_exp_u (F.add v0 (F.mul tb (F.sub v1 v0)))
        else (
          let s0 = if ok0 then safe_exp_u v0 else v0 in
          let s1 = if ok1 then safe_exp_u v1 else v1 in
          let s0f = F.to_float s0 in
          let s1f = F.to_float s1 in
          let interp =
            if s0f > 0.0 && s1f > 0.0
            then (
              let ls0 = if ok0 then v0 else F.of_float (log s0f) in
              let ls1 = if ok1 then v1 else F.of_float (log s1f) in
              safe_exp_u (F.add ls0 (F.mul tb (F.sub ls1 ls0))))
            else F.add s0 (F.mul tb (F.sub s1 s0))
          in
          F.max #0.0 interp))
    in
    if p.sec.lasym = 0 then F.mul s exp_hb else s)
;;

let[@inline] [@zero_alloc] eval_table_raw_u
  (sec : mt4_section)
  ~(temp_k : float)
  ~(alpha : float)
  ~(beta_q : float)
  : #(bool * float#)
  =
  let nb = Array.length sec.beta_tables in
  if nb = 0
  then #(false, #0.0)
  else (
    let b_lo = sec.beta_tables.(0).beta in
    let b_hi = sec.beta_tables.(nb - 1).beta in
    if beta_q < b_lo || beta_q > b_hi
    then #(false, #0.0)
    else (
      let a_lo = sec.beta_tables.(0).alphas.(0) in
      let na0 = Array.length sec.beta_tables.(0).alphas in
      let a_hi = sec.beta_tables.(0).alphas.(na0 - 1) in
      if alpha < a_lo || alpha > a_hi
      then #(false, #0.0)
      else if nb = 1
      then #(true, eval_beta_table_u sec.beta_tables.(0) ~temp_k ~alpha)
      else (
        let mutable lo = 0 in
        let mutable hi = nb - 1 in
        while hi - lo > 1 do
          let mid = (lo + hi) lsr 1 in
          if sec.beta_tables.(mid).beta <= beta_q then lo <- mid else hi <- mid
        done;
        let b0 = sec.beta_tables.(lo).beta in
        let b1 = sec.beta_tables.(lo + 1).beta in
        let tbu = if b1 > b0 then F.of_float ((beta_q -. b0) /. (b1 -. b0)) else #0.0 in
        let s0 = eval_beta_table_u sec.beta_tables.(lo) ~temp_k ~alpha in
        let s1 = eval_beta_table_u sec.beta_tables.(lo + 1) ~temp_k ~alpha in
        let s0f = F.to_float s0 in
        let s1f = F.to_float s1 in
        let s =
          if s0f > 0.0 && s1f > 0.0
          then (
            let ls0 = F.of_float (log s0f) in
            let ls1 = F.of_float (log s1f) in
            safe_exp_u (F.add ls0 (F.mul tbu (F.sub ls1 ls0))))
          else F.add s0 (F.mul tbu (F.sub s1 s0))
        in
        #(true, F.max #0.0 s))))
;;

let eval_s_sym (sec : mt4_section) ~(temp_k : float) ~(alpha : float) ~(beta : float)
  : float
  =
  if alpha <= 0.0 || (not (Float.is_finite alpha)) || not (Float.is_finite beta)
  then 0.0
  else if sec.lasym = 0
  then (
    let b_abs = abs_float beta in
    let #(ok, su) = eval_table_raw_u sec ~temp_k ~alpha ~beta_q:b_abs in
    if ok then F.to_float su else free_gas_s_sym ~alpha ~beta:b_abs)
  else (
    let #(okp, spu) = eval_table_raw_u sec ~temp_k ~alpha ~beta_q:beta in
    let #(okm, smu) = eval_table_raw_u sec ~temp_k ~alpha ~beta_q:(-.beta) in
    if okp && okm
    then sqrt (Float.max 0.0 (F.to_float spu *. F.to_float smu))
    else free_gas_s_sym ~alpha ~beta:(abs_float beta))
;;

let[@zero_alloc] eval_s_alpha_beta_u
  (sec : mt4_section)
  ~(temp_k : float#)
  ~(alpha : float#)
  ~(beta : float#)
  : float#
  =
  let af = F.to_float alpha in
  let bf = F.to_float beta in
  let tk = F.to_float temp_k in
  if af <= 0.0 || (not (Float.is_finite af)) || not (Float.is_finite bf)
  then #0.0
  else if sec.lasym = 0
  then (
    let b_abs = abs_float bf in
    let #(ok, su) = eval_table_raw_u sec ~temp_k:tk ~alpha:af ~beta_q:b_abs in
    if ok
    then F.mul su (safe_exp_u (F.mul #0.5 beta))
    else free_gas_s_alpha_beta_u ~alpha ~beta)
  else (
    let #(ok, su) = eval_table_raw_u sec ~temp_k:tk ~alpha:af ~beta_q:bf in
    if ok then su else free_gas_s_alpha_beta_u ~alpha ~beta)
;;

let[@inline] eval_s_alpha_beta
  (sec : mt4_section)
  ~(temp_k : float)
  ~(alpha : float)
  ~(beta : float)
  : float
  =
  F.to_float
    (eval_s_alpha_beta_u
       sec
       ~temp_k:(F.of_float temp_k)
       ~alpha:(F.of_float alpha)
       ~beta:(F.of_float beta))
;;

let double_diff_inelastic
  (sec : mt4_section)
  ~(temp_k : float)
  ~(e_in_ev : float)
  ~(e_out_ev : float)
  ~(mu : float)
  : float
  =
  if e_in_ev <= 0.0 || e_out_ev <= 0.0
  then 0.0
  else (
    let t_scale = if sec.lat = 1 then reference_temp_k else temp_k in
    let kt = Float.max 1.0e-12 (k_boltzmann_ev_per_k *. t_scale) in
    let alpha, beta =
      alpha_beta ~awr:sec.principal_a0 ~temp_k:t_scale ~e_in_ev ~e_out_ev ~mu
    in
    let s = eval_s_alpha_beta sec ~temp_k ~alpha ~beta in
    sec.bound_xs_b /. (2.0 *. kt) *. sqrt (e_out_ev /. e_in_ev) *. s)
;;

(* - moderator presets section - *)

let preset_name = function
  | H2O -> "H2O"
  | D2O -> "D2O"
  | Graphite -> "Graphite"
  | BeO -> "BeO"
;;

let build_analytic_beta_tables
  ~(a0 : float)
  ~(a_mol : float)
  ~(temps_k : float array)
  ~(modes : (float * float * float) array)
  : beta_table array
  =
  let betas =
    [| 0.0
     ; 0.05
     ; 0.1
     ; 0.2
     ; 0.4
     ; 0.7
     ; 1.0
     ; 1.5
     ; 2.0
     ; 3.0
     ; 4.0
     ; 6.0
     ; 8.0
     ; 12.0
     ; 16.0
     ; 22.0
     ; 30.0
     ; 40.0
    |]
  in
  let alphas =
    [| 1.0e-3
     ; 5.0e-3
     ; 1.0e-2
     ; 3.0e-2
     ; 1.0e-1
     ; 3.0e-1
     ; 1.0
     ; 2.5
     ; 5.0
     ; 10.0
     ; 20.0
     ; 40.0
     ; 80.0
     ; 150.0
    |]
  in
  let mass_scale = a0 /. a_mol in
  let w_trans = mass_scale in
  let n_modes = Array.length modes in
  let w_osc_rem = Float.max 0.0 (1.0 -. w_trans) in
  Array.map
    (fun beta ->
      let values =
        Array.map
          (fun temp_k ->
            let kt = k_boltzmann_ev_per_k *. temp_k in
            Array.map
              (fun alpha ->
                let a_t = Float.max 1.0e-9 (alpha *. mass_scale) in
                let mutable s = w_trans *. free_gas_s_sym ~alpha:a_t ~beta in
                if n_modes > 0 && w_osc_rem > 0.0
                then
                  for k = 0 to n_modes - 1 do
                    let wk, ek_ev, sig_b = modes.(k) in
                    let bk = ek_ev /. kt in
                    let d1 = (beta -. bk) /. sig_b in
                    let d2 = (beta +. bk) /. sig_b in
                    let gauss =
                      0.5
                      *. (safe_exp (-0.5 *. d1 *. d1) +. safe_exp (-0.5 *. d2 *. d2))
                      /. (sqrt_2_pi *. sig_b)
                    in
                    let debye = alpha *. safe_exp (-0.08 *. alpha) in
                    s <- s +. (w_osc_rem *. wk *. debye *. gauss)
                  done;
                Float.max 1.0e-300 s)
              alphas)
          temps_k
      in
      { beta; alphas; temps_k; values })
    betas
;;

let make_coherent_elastic
  ~(za : int)
  ~(awr : float)
  ~(edges : float array)
  ~(sf_300 : float array)
  ~(temps_k : float array)
  : mt2_section
  =
  let structure_factors =
    Array.map
      (fun temp_k ->
        let ratio = (temp_k -. 293.6) /. 1000.0 in
        Array.mapi
          (fun ie s0 ->
            let e = edges.(ie) in
            let dw = safe_exp (-.Float.max 0.0 (0.35 *. ratio *. e *. 100.0)) in
            Float.max 0.0 (s0 *. dw))
          sf_300)
      temps_k
  in
  { za
  ; awr
  ; lthr = 1
  ; data = Coherent { bragg_edges_ev = edges; temps_k; structure_factors }
  }
;;

let make_preset (p : moderator_preset) : thermal_material =
  match p with
  | H2O ->
    let temps_k = [| 293.6; 350.0; 400.0; 500.0; 600.0 |] in
    let modes =
      (* Librational + bending + O-H stretching modes *)
      [| 0.45, 0.060, 0.85; 0.20, 0.205, 0.95; 0.35, 0.480, 1.2 |]
    in
    let a0 = 0.999167 in
    let bound_xs_b = 82.02 in
    let beta_tables = build_analytic_beta_tables ~a0 ~a_mol:18.0 ~temps_k ~modes in
    { name = "H2O"
    ; preset = Some H2O
    ; za = 1001
    ; awr = a0
    ; elastic = None
    ; inelastic =
        { za = 1001
        ; awr = a0
        ; lat = 0
        ; lasym = 0
        ; lln = 0
        ; b_params = [| 20.49; 0.0; a0; 4.0; 0.0; 2.0 |]
        ; bound_xs_b
        ; principal_a0 = a0
        ; e_max_ev = 4.0
        ; beta_tables
        }
    }
  | D2O ->
    let temps_k = [| 293.6; 350.0; 400.0; 500.0; 600.0 |] in
    let modes = [| 0.45, 0.048, 0.80; 0.20, 0.146, 0.90; 0.35, 0.340, 1.1 |] in
    let a0 = 1.99680 in
    let bound_xs_b = 7.64 in
    let beta_tables = build_analytic_beta_tables ~a0 ~a_mol:20.0 ~temps_k ~modes in
    { name = "D2O"
    ; preset = Some D2O
    ; za = 1002
    ; awr = a0
    ; elastic = None
    ; inelastic =
        { za = 1002
        ; awr = a0
        ; lat = 0
        ; lasym = 0
        ; lln = 0
        ; b_params = [| 3.39; 0.0; a0; 4.0; 0.0; 2.0 |]
        ; bound_xs_b
        ; principal_a0 = a0
        ; e_max_ev = 4.0
        ; beta_tables
        }
    }
  | Graphite ->
    let temps_k = [| 293.6; 400.0; 600.0; 800.0; 1000.0; 1200.0 |] in
    let modes = [| 0.35, 0.045, 0.70; 0.35, 0.110, 0.85; 0.30, 0.195, 1.0 |] in
    let a0 = 11.8969 in
    let bound_xs_b = 5.55 in
    let edges = [| 0.00182; 0.00449; 0.00534; 0.00727; 0.00790; 0.01350; 0.02500 |] in
    let sf_300 = [| 0.021; 0.048; 0.072; 0.090; 0.105; 0.145; 0.190 |] in
    let beta_tables = build_analytic_beta_tables ~a0 ~a_mol:36.0 ~temps_k ~modes in
    { name = "Graphite"
    ; preset = Some Graphite
    ; za = 6000
    ; awr = a0
    ; elastic = Some (make_coherent_elastic ~za:6000 ~awr:a0 ~edges ~sf_300 ~temps_k)
    ; inelastic =
        { za = 6000
        ; awr = a0
        ; lat = 0
        ; lasym = 0
        ; lln = 0
        ; b_params = [| 4.74; 0.0; a0; 4.0; 0.0; 1.0 |]
        ; bound_xs_b
        ; principal_a0 = a0
        ; e_max_ev = 4.0
        ; beta_tables
        }
    }
  | BeO ->
    let temps_k = [| 293.6; 400.0; 600.0; 800.0; 1000.0; 1200.0 |] in
    let modes = [| 0.30, 0.042, 0.70; 0.40, 0.088, 0.85; 0.30, 0.140, 0.95 |] in
    let a0 = 8.93476 in
    let bound_xs_b = 7.63 in
    let edges = [| 0.00374; 0.00426; 0.00478; 0.00798; 0.01120; 0.01340; 0.02800 |] in
    let sf_300 = [| 0.028; 0.056; 0.084; 0.115; 0.155; 0.185; 0.240 |] in
    let beta_tables = build_analytic_beta_tables ~a0 ~a_mol:25.0 ~temps_k ~modes in
    { name = "BeO"
    ; preset = Some BeO
    ; za = 4009
    ; awr = a0
    ; elastic = Some (make_coherent_elastic ~za:4009 ~awr:a0 ~edges ~sf_300 ~temps_k)
    ; inelastic =
        { za = 4009
        ; awr = a0
        ; lat = 0
        ; lasym = 0
        ; lln = 0
        ; b_params = [| 6.15; 0.0; a0; 4.0; 0.0; 1.0 |]
        ; bound_xs_b
        ; principal_a0 = a0
        ; e_max_ev = 4.0
        ; beta_tables
        }
    }
;;
