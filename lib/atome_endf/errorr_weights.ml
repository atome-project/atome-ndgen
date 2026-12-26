(* SPDX-License-Identifier: MIT *)

module F = Stdlib_upstream_compatible.Float_u

(* - types section - *)

type weight_context =
  { iwt4 : Njoy_pipeline.iwt4_params
  ; broadened_t0 : Reconr.reconstructed_nuclide option
  ; mf3 : Mf3_xs.mf3_section list
  ; nubars : Mf1_nubar.nubar_section list
  ; mf5_fission : Mf5_energy.mf5_section option
  ; chi_prompt : float array option
  }

type rx_curve =
  | Pw of Reconr.pointwise_xs
  | Mf3_sec of Mf3_xs.mf3_section
  | Mf3_sum of Mf3_xs.mf3_section list
  | Nubar_rx of Mf1_nubar.nubar_section * rx_curve option

(* - constants section - *)

let gl4_x0 = 0.8611363115940526
let gl4_x1 = 0.3399810435848563
let gl4_w0 = 0.3478548451374538
let gl4_w1 = 0.6521451548625461
let inv_sqrt3 = 0.57735026918962576451

(* - quadrature helpers section - *)

(** Fraction of descending group [[e_lo, e_hi]] overlapping ENDF bin [[a, b]]. *)
let[@inline always] [@zero_alloc] overlap_frac_u
  ~(e_lo : float#)
  ~(e_hi : float#)
  ~(a : float#)
  ~(b : float#)
  : float#
  =
  let lo = F.max e_lo a in
  let hi = F.min e_hi b in
  let de = F.sub e_hi e_lo in
  if F.to_float hi <= F.to_float lo || F.to_float de <= 0.0
  then #0.0
  else F.div (F.sub hi lo) de
;;

let[@inline always] overlap_frac ~e_lo ~e_hi ~a ~b =
  F.to_float
    (overlap_frac_u
       ~e_lo:(F.of_float e_lo)
       ~e_hi:(F.of_float e_hi)
       ~a:(F.of_float a)
       ~b:(F.of_float b))
;;

let integrate_gl4_seg ~(f : float -> float) lo hi =
  let mid = 0.5 *. (lo +. hi) in
  let half = 0.5 *. (hi -. lo) in
  let dx0 = half *. gl4_x0 in
  let dx1 = half *. gl4_x1 in
  half
  *. ((gl4_w0 *. (f (mid -. dx0) +. f (mid +. dx0)))
      +. (gl4_w1 *. (f (mid -. dx1) +. f (mid +. dx1))))
;;

let integrate_gl2_seg ~(f : float -> float) lo hi =
  let mid = 0.5 *. (lo +. hi) in
  let half = 0.5 *. (hi -. lo) in
  let off = half *. inv_sqrt3 in
  half *. (f (mid -. off) +. f (mid +. off))
;;

let integrate_fn_interval ~(f : float -> float) lo hi =
  if hi <= lo
  then 0.0
  else if lo > 0.0 && hi /. lo > 2.0
  then (
    let n_sub =
      max 1 (min 16 (int_of_float (Float.ceil (Float.log10 (hi /. lo) *. 4.0))))
    in
    let ratio = (hi /. lo) ** (1.0 /. float_of_int n_sub) in
    let mutable acc = 0.0 in
    let mutable a = lo in
    for i = 0 to n_sub - 1 do
      let b = if i = n_sub - 1 then hi else a *. ratio in
      acc <- acc +. integrate_gl4_seg ~f a b;
      a <- b
    done;
    acc)
  else integrate_gl4_seg ~f lo hi
;;

let integrate_flux ~iwt4 lo hi =
  integrate_fn_interval ~f:(fun e -> Groupr_weight.eval_iwt4 iwt4 e) lo hi
;;

let lower_bound (arr : float array) x =
  let n = Array.length arr in
  let mutable lo = 0 in
  let mutable hi = n in
  while lo < hi do
    let mid = lo + ((hi - lo) lsr 1) in
    if arr.(mid) < x then lo <- mid + 1 else hi <- mid
  done;
  lo
;;

let eval_nubar_f (nb : Mf1_nubar.nubar_section) e =
  match Mf1_nubar.eval_nubar nb e with
  | Ok v -> if Float.is_finite v && v > 0.0 then v else 0.0
  | Error _ -> 0.0
;;

let eval_mf3_f (sec : Mf3_xs.mf3_section) e =
  match Mf3_xs.eval_section sec e with
  | Ok v -> if Float.is_finite v && v > 0.0 then v else 0.0
  | Error _ -> 0.0
;;

let integrate_pw_fn ~eval_f (pw : Reconr.pointwise_xs) lo hi =
  let es = pw.energies_ev in
  let ss = pw.sigma_b in
  let n = Array.length es in
  if n < 2 || hi <= lo
  then 0.0
  else (
    let a0 = Float.max lo es.(0) in
    let b0 = Float.min hi es.(n - 1) in
    if b0 <= a0
    then 0.0
    else (
      let i_start = max 0 (lower_bound es a0 - 1) in
      let mutable acc = 0.0 in
      let mutable i = i_start in
      while i < n - 1 && es.(i) < b0 do
        let seg_lo = Float.max a0 es.(i) in
        let seg_hi = Float.min b0 es.(i + 1) in
        if seg_hi > seg_lo
        then (
          let e0 = es.(i) in
          let e1 = es.(i + 1) in
          let s0 = ss.(i) in
          let s1 = ss.(i + 1) in
          let slope = if e1 > e0 then (s1 -. s0) /. (e1 -. e0) else 0.0 in
          let f_seg e =
            let s = s0 +. (slope *. (e -. e0)) in
            let sv = if s > 0.0 then s else 0.0 in
            sv *. eval_f e
          in
          let seg_int =
            if seg_lo > 0.0 && seg_hi /. seg_lo > 2.0
            then integrate_fn_interval ~f:f_seg seg_lo seg_hi
            else if seg_lo > 0.0 && seg_hi /. seg_lo > 1.1
            then integrate_gl4_seg ~f:f_seg seg_lo seg_hi
            else integrate_gl2_seg ~f:f_seg seg_lo seg_hi
          in
          acc <- acc +. seg_int);
        i <- i + 1
      done;
      acc))
;;

let integrate_mf3_fn ~eval_f (sec : Mf3_xs.mf3_section) lo hi =
  let es = sec.table.x in
  let n = Array.length es in
  if n < 2 || hi <= lo
  then 0.0
  else (
    let a0 = Float.max lo es.(0) in
    let b0 = Float.min hi es.(n - 1) in
    if b0 <= a0
    then 0.0
    else (
      let i_start = max 0 (lower_bound es a0 - 1) in
      let mutable acc = 0.0 in
      let mutable i = i_start in
      while i < n - 1 && es.(i) < b0 do
        let seg_lo = Float.max a0 es.(i) in
        let seg_hi = Float.min b0 es.(i + 1) in
        if seg_hi > seg_lo
        then (
          let f_seg e = eval_mf3_f sec e *. eval_f e in
          let seg_int =
            if seg_lo > 0.0 && seg_hi /. seg_lo > 2.0
            then integrate_fn_interval ~f:f_seg seg_lo seg_hi
            else if seg_lo > 0.0 && seg_hi /. seg_lo > 1.1
            then integrate_gl4_seg ~f:f_seg seg_lo seg_hi
            else integrate_gl2_seg ~f:f_seg seg_lo seg_hi
          in
          acc <- acc +. seg_int);
        i <- i + 1
      done;
      acc))
;;

(* - weighting functions section - *)

let find_mf3 (ctx : weight_context) mt =
  List.find_opt (fun (s : Mf3_xs.mf3_section) -> s.mt = mt) ctx.mf3
;;

let find_nubar (ctx : weight_context) mt =
  List.find_opt (fun (s : Mf1_nubar.nubar_section) -> s.mt = mt) ctx.nubars
;;

let fission_sf_curve (ctx : weight_context) : rx_curve option =
  match ctx.broadened_t0 with
  | Some nuc when Array.exists (fun v -> v > 0.0) nuc.fission.sigma_b ->
    Some (Pw nuc.fission)
  | _ ->
    (match find_mf3 ctx 18 with
     | Some s -> Some (Mf3_sec s)
     | None -> None)
;;

let lookup_rx_curve (ctx : weight_context) mt : rx_curve option =
  match mt with
  | 1 ->
    (match ctx.broadened_t0 with
     | Some nuc -> Some (Pw nuc.total.grid)
     | None -> Option.map (fun s -> Mf3_sec s) (find_mf3 ctx 1))
  | 2 ->
    (match ctx.broadened_t0 with
     | Some nuc -> Some (Pw nuc.elastic)
     | None -> Option.map (fun s -> Mf3_sec s) (find_mf3 ctx 2))
  | 18 ->
    (match ctx.broadened_t0 with
     | Some nuc when Array.exists (fun v -> v > 0.0) nuc.fission.sigma_b ->
       Some (Pw nuc.fission)
     | _ -> Option.map (fun s -> Mf3_sec s) (find_mf3 ctx 18))
  | 102 ->
    (match ctx.broadened_t0 with
     | Some nuc -> Some (Pw nuc.capture)
     | None -> Option.map (fun s -> Mf3_sec s) (find_mf3 ctx 102))
  | 4 ->
    (match find_mf3 ctx 4 with
     | Some s -> Some (Mf3_sec s)
     | None ->
       let levels =
         List.filter (fun (s : Mf3_xs.mf3_section) -> s.mt >= 51 && s.mt <= 91) ctx.mf3
       in
       if levels = [] then None else Some (Mf3_sum levels))
  | 452 | 455 | 456 ->
    Option.map (fun nb -> Nubar_rx (nb, fission_sf_curve ctx)) (find_nubar ctx mt)
  | _ -> Option.map (fun s -> Mf3_sec s) (find_mf3 ctx mt)
;;

let integrate_curve_with_fn ~(eval_f : float -> float) curve lo hi =
  match curve with
  | Pw pw -> integrate_pw_fn ~eval_f pw lo hi
  | Mf3_sec sec -> integrate_mf3_fn ~eval_f sec lo hi
  | Mf3_sum secs ->
    List.fold_left (fun acc s -> acc +. integrate_mf3_fn ~eval_f s lo hi) 0.0 secs
  | Nubar_rx (nb, sf_opt) ->
    (match sf_opt with
     | Some (Pw pw) ->
       integrate_pw_fn ~eval_f:(fun e -> eval_nubar_f nb e *. eval_f e) pw lo hi
     | Some (Mf3_sec sec) ->
       integrate_mf3_fn ~eval_f:(fun e -> eval_nubar_f nb e *. eval_f e) sec lo hi
     | _ -> integrate_fn_interval ~f:(fun e -> eval_nubar_f nb e *. eval_f e) lo hi)
;;

let integrate_rx_interval ~(ctx : weight_context) curve lo hi =
  let iwt4 = ctx.iwt4 in
  let eval_phi e = Groupr_weight.eval_iwt4 iwt4 e in
  integrate_curve_with_fn ~eval_f:eval_phi curve lo hi
;;

let compute_group_phi ~(ctx : weight_context) ~g ~(bounds : float array) =
  let iwt4 = ctx.iwt4 in
  Array.init g (fun grp -> integrate_flux ~iwt4 bounds.(grp + 1) bounds.(grp))
;;

let get_group_xs
  ~(ctx : weight_context)
  ~(g : int)
  ~(bounds : float array)
  ~(group_phi : float array)
  ~(cache : (int, float array option) Hashtbl.t)
  mt
  : float array option
  =
  match Hashtbl.find_opt cache mt with
  | Some v -> v
  | None ->
    let res =
      match lookup_rx_curve ctx mt with
      | None -> None
      | Some (Nubar_rx (nb, sf_opt)) ->
        let iwt4 = ctx.iwt4 in
        let eval_phi e = Groupr_weight.eval_iwt4 iwt4 e in
        let arr =
          Array.init g (fun grp ->
            let e_lo = bounds.(grp + 1) in
            let e_hi = bounds.(grp) in
            match sf_opt with
            | Some sf_c ->
              let denom = integrate_curve_with_fn ~eval_f:eval_phi sf_c e_lo e_hi in
              if denom > 0.0
              then (
                let num =
                  integrate_curve_with_fn
                    ~eval_f:(fun e -> eval_nubar_f nb e *. eval_phi e)
                    sf_c
                    e_lo
                    e_hi
                in
                num /. denom)
              else if group_phi.(grp) > 0.0
              then (
                let num =
                  integrate_fn_interval
                    ~f:(fun e -> eval_nubar_f nb e *. eval_phi e)
                    e_lo
                    e_hi
                in
                num /. group_phi.(grp))
              else 0.0
            | None ->
              if group_phi.(grp) > 0.0
              then (
                let num =
                  integrate_fn_interval
                    ~f:(fun e -> eval_nubar_f nb e *. eval_phi e)
                    e_lo
                    e_hi
                in
                num /. group_phi.(grp))
              else 0.0)
        in
        Some arr
      | Some curve ->
        let arr =
          Array.init g (fun grp ->
            let denom = group_phi.(grp) in
            if denom <= 0.0
            then 0.0
            else integrate_rx_interval ~ctx curve bounds.(grp + 1) bounds.(grp) /. denom)
        in
        Some arr
    in
    Hashtbl.replace cache mt res;
    res
;;

let build_unweighted_weights ~g ~(bounds : float array) (ek : float array) =
  let nbins = max 0 (Array.length ek - 1) in
  let weights = Array.make (g * nbins) 0.0 in
  for grp = 0 to g - 1 do
    let e_hi = bounds.(grp) in
    let e_lo = bounds.(grp + 1) in
    let row_off = grp * nbins in
    for k = 0 to nbins - 1 do
      weights.(row_off + k) <- overlap_frac ~e_lo ~e_hi ~a:ek.(k) ~b:ek.(k + 1)
    done
  done;
  weights
;;

let build_rel_weights
  ~(ctx_opt : weight_context option)
  ~mt
  ~g
  ~(bounds : float array)
  ~(group_phi : float array)
  ~(group_xs_cache : (int, float array option) Hashtbl.t)
  (ek : float array)
  =
  match ctx_opt with
  | None -> build_unweighted_weights ~g ~bounds ek
  | Some ctx ->
    let sr_opt = get_group_xs ~ctx ~g ~bounds ~group_phi ~cache:group_xs_cache mt in
    let nbins = max 0 (Array.length ek - 1) in
    let weights = Array.make (g * nbins) 0.0 in
    for grp = 0 to g - 1 do
      let active =
        match sr_opt with
        | Some sr -> sr.(grp) > 0.0
        | None -> true
      in
      if active
      then (
        let e_hi = bounds.(grp) in
        let e_lo = bounds.(grp + 1) in
        let row_off = grp * nbins in
        for k = 0 to nbins - 1 do
          weights.(row_off + k) <- overlap_frac ~e_lo ~e_hi ~a:ek.(k) ~b:ek.(k + 1)
        done)
    done;
    weights
;;
