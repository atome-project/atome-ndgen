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

(* - internal helpers section - *)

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
  integrate_fn_interval ~f:(fun e -> Groupr.eval_iwt4 iwt4 e) lo hi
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
  let eval_phi e = Groupr.eval_iwt4 iwt4 e in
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
        let eval_phi e = Groupr.eval_iwt4 iwt4 e in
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

let build_flux_weights
  ~(ctx_opt : weight_context option)
  ~g
  ~(bounds : float array)
  ~(group_phi : float array)
  (ek : float array)
  =
  match ctx_opt with
  | None -> build_unweighted_weights ~g ~bounds ek
  | Some ctx ->
    let iwt4 = ctx.iwt4 in
    let nbins = max 0 (Array.length ek - 1) in
    let weights = Array.make (g * nbins) 0.0 in
    for grp = 0 to g - 1 do
      let denom = group_phi.(grp) in
      if denom > 0.0
      then (
        let e_hi = bounds.(grp) in
        let e_lo = bounds.(grp + 1) in
        let row_off = grp * nbins in
        for k = 0 to nbins - 1 do
          let lo = Float.max e_lo ek.(k) in
          let hi = Float.min e_hi ek.(k + 1) in
          if hi > lo then weights.(row_off + k) <- integrate_flux ~iwt4 lo hi /. denom
        done)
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
    let iwt4 = ctx.iwt4 in
    let nbins = max 0 (Array.length ek - 1) in
    let weights = Array.make (g * nbins) 0.0 in
    for grp = 0 to g - 1 do
      let active =
        match sr_opt with
        | Some sr -> sr.(grp) > 0.0
        | None -> true
      in
      let denom = group_phi.(grp) in
      if active && denom > 0.0
      then (
        let e_hi = bounds.(grp) in
        let e_lo = bounds.(grp + 1) in
        let row_off = grp * nbins in
        for k = 0 to nbins - 1 do
          let lo = Float.max e_lo ek.(k) in
          let hi = Float.min e_hi ek.(k + 1) in
          if hi > lo then weights.(row_off + k) <- integrate_flux ~iwt4 lo hi /. denom
        done)
    done;
    weights
;;

let read_sym_or_rect ~(is_sym : bool) ~nbins ~(f_vals : float array) k1 k2 =
  let nf = Array.length f_vals in
  let idx =
    if is_sym
    then (
      let r = if k1 <= k2 then k1 else k2 in
      let c = if k1 <= k2 then k2 else k1 in
      (r * nbins) - (r * (r - 1) / 2) + (c - r))
    else (k1 * nbins) + k2
  in
  if idx >= 0 && idx < nf then f_vals.(idx) else 0.0
;;

let accum_mf35_lb7
  ~(ctx_opt : weight_context option)
  (mat : float array)
  ~g
  ~(bounds : float array)
  (ni : Mf3x_cov.ni_sub)
  =
  let ne = Array.length ni.ek in
  if ne >= 2
  then (
    let nbins = ne - 1 in
    let is_sym = ni.ls = 1 in
    match ctx_opt with
    | Some ctx when Option.is_some ctx.mf5_fission || Option.is_some ctx.chi_prompt ->
      let chi_ov = Array.make (g * nbins) 0.0 in
      let chi_bin = Array.make nbins 0.0 in
      let f_proj = Array.make (g * nbins) 0.0 in
      let chi_g = Array.make g 0.0 in
      (match ctx.mf5_fission with
       | Some mf5 ->
         let eval_chi e = Mf5_energy.eval_spectrum mf5 ~e_in_ev:2.0e6 ~e_out_ev:e in
         for k = 0 to nbins - 1 do
           let a = ni.ek.(k) in
           let b = ni.ek.(k + 1) in
           if b > a then chi_bin.(k) <- integrate_fn_interval ~f:eval_chi a b
         done;
         for grp = 0 to g - 1 do
           let e_hi = bounds.(grp) in
           let e_lo = bounds.(grp + 1) in
           let row_off = grp * nbins in
           let mutable sum_c = 0.0 in
           for k = 0 to nbins - 1 do
             let a = ni.ek.(k) in
             let b = ni.ek.(k + 1) in
             let lo = Float.max e_lo a in
             let hi = Float.min e_hi b in
             if hi > lo
             then (
               let ov = integrate_fn_interval ~f:eval_chi lo hi in
               chi_ov.(row_off + k) <- ov;
               sum_c <- sum_c +. ov;
               let cb = chi_bin.(k) in
               f_proj.(row_off + k)
               <- (if cb > 0.0
                   then ov /. cb
                   else if b > a
                   then (hi -. lo) /. (b -. a)
                   else 0.0))
           done;
           chi_g.(grp) <- sum_c
         done
       | None ->
         let chi_p = Option.value ~default:[||] ctx.chi_prompt in
         for grp = 0 to g - 1 do
           let cp = if grp < Array.length chi_p then chi_p.(grp) else 0.0 in
           let e_hi = bounds.(grp) in
           let e_lo = bounds.(grp + 1) in
           let row_off = grp * nbins in
           let mutable sum_c = 0.0 in
           for k = 0 to nbins - 1 do
             let ov = cp *. overlap_frac ~e_lo ~e_hi ~a:ni.ek.(k) ~b:ni.ek.(k + 1) in
             chi_ov.(row_off + k) <- ov;
             chi_bin.(k) <- chi_bin.(k) +. ov;
             sum_c <- sum_c +. ov
           done;
           chi_g.(grp) <- sum_c
         done;
         for grp = 0 to g - 1 do
           let e_hi = bounds.(grp) in
           let e_lo = bounds.(grp + 1) in
           let row_off = grp * nbins in
           for k = 0 to nbins - 1 do
             let a = ni.ek.(k) in
             let b = ni.ek.(k + 1) in
             let lo = Float.max e_lo a in
             let hi = Float.min e_hi b in
             if hi > lo
             then (
               let cb = chi_bin.(k) in
               f_proj.(row_off + k)
               <- (if cb > 0.0
                   then chi_ov.(row_off + k) /. cb
                   else if b > a
                   then (hi -. lo) /. (b -. a)
                   else 0.0))
           done
         done);
      for g1 = 0 to g - 1 do
        let c1 = chi_g.(g1) in
        if c1 > 1e-15
        then (
          let w1_off = g1 * nbins in
          for g2 = 0 to g - 1 do
            let c2 = chi_g.(g2) in
            if c2 > 1e-15
            then (
              let w2_off = g2 * nbins in
              let mutable acc = #0.0 in
              for k1 = 0 to nbins - 1 do
                let w1 = f_proj.(w1_off + k1) in
                if w1 > 0.0
                then
                  for k2 = 0 to nbins - 1 do
                    let w2 = f_proj.(w2_off + k2) in
                    if w2 > 0.0
                    then (
                      let fv = read_sym_or_rect ~is_sym ~nbins ~f_vals:ni.f_vals k1 k2 in
                      acc <- F.add acc (F.of_float (w1 *. w2 *. fv)))
                  done
              done;
              let idx = (g1 * g) + g2 in
              mat.(idx) <- mat.(idx) +. (F.to_float acc /. (c1 *. c2)))
          done)
      done
    | _ ->
      let weights = build_unweighted_weights ~g ~bounds ni.ek in
      for g1 = 0 to g - 1 do
        let w1_off = g1 * nbins in
        for g2 = 0 to g - 1 do
          let w2_off = g2 * nbins in
          let mutable acc = #0.0 in
          for k1 = 0 to nbins - 1 do
            let w1 = weights.(w1_off + k1) in
            if w1 > 0.0
            then
              for k2 = 0 to nbins - 1 do
                let w2 = weights.(w2_off + k2) in
                if w2 > 0.0
                then (
                  let fv = read_sym_or_rect ~is_sym ~nbins ~f_vals:ni.f_vals k1 k2 in
                  acc <- F.add acc (F.of_float (w1 *. w2 *. fv)))
              done
          done;
          let idx = (g1 * g) + g2 in
          mat.(idx) <- mat.(idx) +. F.to_float acc
        done
      done)
;;

let accum_ni
  ~(ctx_opt : weight_context option)
  ~(group_phi : float array)
  ~(group_xs_cache : (int, float array option) Hashtbl.t)
  ~mf
  ~row_mt
  ~col_mt
  (mat : float array)
  ~(g : int)
  ~(bounds : float array)
  (ni : Mf3x_cov.ni_sub)
  =
  let ne = Array.length ni.ek in
  if mf = 35 && (ni.lb = 7 || ni.lb = 5)
  then accum_mf35_lb7 ~ctx_opt mat ~g ~bounds ni
  else if ne >= 2
  then (
    let nbins = ne - 1 in
    let get_xs mt =
      match ctx_opt with
      | None -> None
      | Some ctx -> get_group_xs ~ctx ~g ~bounds ~group_phi ~cache:group_xs_cache mt
    in
    match ni.lb with
    | 0 ->
      let nf = Array.length ni.f_vals in
      let lim = min nbins nf in
      let w_phi = build_flux_weights ~ctx_opt ~g ~bounds ~group_phi ni.ek in
      let sr_opt = get_xs row_mt in
      let sc_opt = if row_mt = col_mt then sr_opt else get_xs col_mt in
      for g1 = 0 to g - 1 do
        let w1_off = g1 * nbins in
        for g2 = 0 to g - 1 do
          let w2_off = g2 * nbins in
          let mutable acc = #0.0 in
          for k = 0 to lim - 1 do
            let w1 = w_phi.(w1_off + k) in
            let w2 = w_phi.(w2_off + k) in
            if w1 > 0.0 && w2 > 0.0
            then acc <- F.add acc (F.of_float (w1 *. w2 *. ni.f_vals.(k)))
          done;
          let cov_abs = F.to_float acc in
          if cov_abs <> 0.0
          then (
            let idx = (g1 * g) + g2 in
            match ctx_opt, sr_opt, sc_opt with
            | Some _, Some sr, Some sc ->
              let s1 = sr.(g1) in
              let s2 = sc.(g2) in
              if s1 > 0.0 && s2 > 0.0
              then mat.(idx) <- mat.(idx) +. (cov_abs /. (s1 *. s2))
            | None, _, _ -> mat.(idx) <- mat.(idx) +. cov_abs
            | Some _, _, _ -> ())
        done
      done
    | 1 ->
      let nf = Array.length ni.f_vals in
      let lim = min nbins nf in
      let wr =
        build_rel_weights ~ctx_opt ~mt:row_mt ~g ~bounds ~group_phi ~group_xs_cache ni.ek
      in
      let wc =
        if row_mt = col_mt
        then wr
        else
          build_rel_weights
            ~ctx_opt
            ~mt:col_mt
            ~g
            ~bounds
            ~group_phi
            ~group_xs_cache
            ni.ek
      in
      for g1 = 0 to g - 1 do
        let w1_off = g1 * nbins in
        for g2 = 0 to g - 1 do
          let w2_off = g2 * nbins in
          let mutable acc = #0.0 in
          for k = 0 to lim - 1 do
            let w1 = wr.(w1_off + k) in
            let w2 = wc.(w2_off + k) in
            if w1 > 0.0 && w2 > 0.0
            then acc <- F.add acc (F.of_float (w1 *. w2 *. ni.f_vals.(k)))
          done;
          let idx = (g1 * g) + g2 in
          mat.(idx) <- mat.(idx) +. F.to_float acc
        done
      done
    | 2 ->
      let nf = Array.length ni.f_vals in
      let lim = min nbins nf in
      let wr =
        build_rel_weights ~ctx_opt ~mt:row_mt ~g ~bounds ~group_phi ~group_xs_cache ni.ek
      in
      let wc =
        if row_mt = col_mt
        then wr
        else
          build_rel_weights
            ~ctx_opt
            ~mt:col_mt
            ~g
            ~bounds
            ~group_phi
            ~group_xs_cache
            ni.ek
      in
      let v1 =
        Array.init g (fun g1 ->
          let off = g1 * nbins in
          let mutable s = #0.0 in
          for k = 0 to lim - 1 do
            s <- F.add s (F.of_float (wr.(off + k) *. ni.f_vals.(k)))
          done;
          F.to_float s)
      in
      let v2 =
        Array.init g (fun g2 ->
          let off = g2 * nbins in
          let mutable s = #0.0 in
          for k = 0 to lim - 1 do
            s <- F.add s (F.of_float (wc.(off + k) *. ni.f_vals.(k)))
          done;
          F.to_float s)
      in
      for g1 = 0 to g - 1 do
        let a = v1.(g1) in
        for g2 = 0 to g - 1 do
          let idx = (g1 * g) + g2 in
          mat.(idx) <- mat.(idx) +. (a *. v2.(g2))
        done
      done
    | 3 ->
      let nk = Array.length ni.ek in
      let lt = Array.length ni.el in
      let nf = Array.length ni.f_vals in
      if lt >= 2 && nf >= nk + lt
      then (
        let nbins_k = nk - 1 in
        let nbins_l = lt - 1 in
        let wr =
          build_rel_weights
            ~ctx_opt
            ~mt:row_mt
            ~g
            ~bounds
            ~group_phi
            ~group_xs_cache
            ni.ek
        in
        let wc =
          build_rel_weights
            ~ctx_opt
            ~mt:col_mt
            ~g
            ~bounds
            ~group_phi
            ~group_xs_cache
            ni.el
        in
        let v1 =
          Array.init g (fun g1 ->
            let off = g1 * nbins_k in
            let mutable s = #0.0 in
            for k = 0 to nbins_k - 1 do
              s <- F.add s (F.of_float (wr.(off + k) *. ni.f_vals.(k)))
            done;
            F.to_float s)
        in
        let v2 =
          Array.init g (fun g2 ->
            let off = g2 * nbins_l in
            let mutable s = #0.0 in
            for l = 0 to nbins_l - 1 do
              s <- F.add s (F.of_float (wc.(off + l) *. ni.f_vals.(nk + l)))
            done;
            F.to_float s)
        in
        for g1 = 0 to g - 1 do
          let a = v1.(g1) in
          for g2 = 0 to g - 1 do
            let idx = (g1 * g) + g2 in
            mat.(idx) <- mat.(idx) +. (a *. v2.(g2))
          done
        done)
      else (
        let lim = min nbins nf in
        let wr =
          build_rel_weights
            ~ctx_opt
            ~mt:row_mt
            ~g
            ~bounds
            ~group_phi
            ~group_xs_cache
            ni.ek
        in
        let wc =
          if row_mt = col_mt
          then wr
          else
            build_rel_weights
              ~ctx_opt
              ~mt:col_mt
              ~g
              ~bounds
              ~group_phi
              ~group_xs_cache
              ni.ek
        in
        let v1 =
          Array.init g (fun g1 ->
            let off = g1 * nbins in
            let mutable s = #0.0 in
            for k = 0 to lim - 1 do
              s <- F.add s (F.of_float (wr.(off + k) *. ni.f_vals.(k)))
            done;
            F.to_float s)
        in
        let v2 =
          Array.init g (fun g2 ->
            let off = g2 * nbins in
            let mutable s = #0.0 in
            for k = 0 to lim - 1 do
              s <- F.add s (F.of_float (wc.(off + k) *. ni.f_vals.(k)))
            done;
            F.to_float s)
        in
        for g1 = 0 to g - 1 do
          let a = v1.(g1) in
          for g2 = 0 to g - 1 do
            let idx = (g1 * g) + g2 in
            mat.(idx) <- mat.(idx) +. (a *. v2.(g2))
          done
        done)
    | 4 ->
      let nk = Array.length ni.ek in
      let lt = Array.length ni.el in
      let nf = Array.length ni.f_vals in
      if lt >= 2 && nf >= nk + lt
      then (
        let nbins_k = nk - 1 in
        let nbins_l = lt - 1 in
        let wr_k =
          build_rel_weights
            ~ctx_opt
            ~mt:row_mt
            ~g
            ~bounds
            ~group_phi
            ~group_xs_cache
            ni.ek
        in
        let wc_k =
          if row_mt = col_mt
          then wr_k
          else
            build_rel_weights
              ~ctx_opt
              ~mt:col_mt
              ~g
              ~bounds
              ~group_phi
              ~group_xs_cache
              ni.ek
        in
        let wr_l =
          build_rel_weights
            ~ctx_opt
            ~mt:row_mt
            ~g
            ~bounds
            ~group_phi
            ~group_xs_cache
            ni.el
        in
        let wc_l =
          if row_mt = col_mt
          then wr_l
          else
            build_rel_weights
              ~ctx_opt
              ~mt:col_mt
              ~g
              ~bounds
              ~group_phi
              ~group_xs_cache
              ni.el
        in
        let v1 =
          Array.init g (fun g1 ->
            let off = g1 * nbins_k in
            let mutable s = #0.0 in
            for k = 0 to nbins_k - 1 do
              s <- F.add s (F.of_float (wr_k.(off + k) *. ni.f_vals.(k)))
            done;
            F.to_float s)
        in
        let v2 =
          Array.init g (fun g2 ->
            let off = g2 * nbins_k in
            let mutable s = #0.0 in
            for k = 0 to nbins_k - 1 do
              s <- F.add s (F.of_float (wc_k.(off + k) *. ni.f_vals.(k)))
            done;
            F.to_float s)
        in
        for g1 = 0 to g - 1 do
          let l1_off = g1 * nbins_l in
          let a = v1.(g1) in
          for g2 = 0 to g - 1 do
            let l2_off = g2 * nbins_l in
            let mutable fl_acc = #0.0 in
            for l = 0 to nbins_l - 1 do
              let w1 = wr_l.(l1_off + l) in
              let w2 = wc_l.(l2_off + l) in
              if w1 > 0.0 && w2 > 0.0
              then fl_acc <- F.add fl_acc (F.of_float (w1 *. w2 *. ni.f_vals.(nk + l)))
            done;
            let idx = (g1 * g) + g2 in
            mat.(idx) <- mat.(idx) +. (F.to_float fl_acc *. a *. v2.(g2))
          done
        done)
      else (
        let lim = min nbins nf in
        let wr =
          build_rel_weights
            ~ctx_opt
            ~mt:row_mt
            ~g
            ~bounds
            ~group_phi
            ~group_xs_cache
            ni.ek
        in
        let wc =
          if row_mt = col_mt
          then wr
          else
            build_rel_weights
              ~ctx_opt
              ~mt:col_mt
              ~g
              ~bounds
              ~group_phi
              ~group_xs_cache
              ni.ek
        in
        let v1 =
          Array.init g (fun g1 ->
            let off = g1 * nbins in
            let mutable s = #0.0 in
            for k = 0 to lim - 1 do
              s <- F.add s (F.of_float (wr.(off + k) *. ni.f_vals.(k)))
            done;
            F.to_float s)
        in
        let v2 =
          Array.init g (fun g2 ->
            let off = g2 * nbins in
            let mutable s = #0.0 in
            for k = 0 to lim - 1 do
              s <- F.add s (F.of_float (wc.(off + k) *. ni.f_vals.(k)))
            done;
            F.to_float s)
        in
        for g1 = 0 to g - 1 do
          let a = v1.(g1) in
          for g2 = 0 to g - 1 do
            let idx = (g1 * g) + g2 in
            mat.(idx) <- mat.(idx) +. (a *. v2.(g2))
          done
        done)
    | 5 | 7 ->
      let is_sym = ni.ls = 1 in
      let wr =
        build_rel_weights ~ctx_opt ~mt:row_mt ~g ~bounds ~group_phi ~group_xs_cache ni.ek
      in
      let wc =
        if row_mt = col_mt
        then wr
        else
          build_rel_weights
            ~ctx_opt
            ~mt:col_mt
            ~g
            ~bounds
            ~group_phi
            ~group_xs_cache
            ni.ek
      in
      for g1 = 0 to g - 1 do
        let w1_off = g1 * nbins in
        for g2 = 0 to g - 1 do
          let w2_off = g2 * nbins in
          let mutable acc = #0.0 in
          for k1 = 0 to nbins - 1 do
            let w1 = wr.(w1_off + k1) in
            if w1 > 0.0
            then
              for k2 = 0 to nbins - 1 do
                let w2 = wc.(w2_off + k2) in
                if w2 > 0.0
                then (
                  let fv = read_sym_or_rect ~is_sym ~nbins ~f_vals:ni.f_vals k1 k2 in
                  acc <- F.add acc (F.of_float (w1 *. w2 *. fv)))
              done
          done;
          let idx = (g1 * g) + g2 in
          mat.(idx) <- mat.(idx) +. F.to_float acc
        done
      done
    | 6 ->
      let ner = Array.length ni.ek in
      let nec = Array.length ni.el in
      if ner >= 2 && nec >= 2
      then (
        let nr = ner - 1 in
        let nc = nec - 1 in
        let nf = Array.length ni.f_vals in
        let wr =
          build_rel_weights
            ~ctx_opt
            ~mt:row_mt
            ~g
            ~bounds
            ~group_phi
            ~group_xs_cache
            ni.ek
        in
        let wc =
          build_rel_weights
            ~ctx_opt
            ~mt:col_mt
            ~g
            ~bounds
            ~group_phi
            ~group_xs_cache
            ni.el
        in
        for g1 = 0 to g - 1 do
          let w1_off = g1 * nr in
          for g2 = 0 to g - 1 do
            let w2_off = g2 * nc in
            let mutable acc = #0.0 in
            for k1 = 0 to nr - 1 do
              let w1 = wr.(w1_off + k1) in
              if w1 > 0.0
              then
                for k2 = 0 to nc - 1 do
                  let w2 = wc.(w2_off + k2) in
                  let f_idx = (k1 * nc) + k2 in
                  if w2 > 0.0 && f_idx < nf
                  then acc <- F.add acc (F.of_float (w1 *. w2 *. ni.f_vals.(f_idx)))
                done
            done;
            let idx = (g1 * g) + g2 in
            mat.(idx) <- mat.(idx) +. F.to_float acc
          done
        done)
    | 8 ->
      let nf = Array.length ni.f_vals in
      let lim = min nbins nf in
      let sr_opt = get_xs row_mt in
      for grp = 0 to g - 1 do
        let e_hi = bounds.(grp) in
        let e_lo = bounds.(grp + 1) in
        let de_g = e_hi -. e_lo in
        if de_g > 0.0
        then (
          let mutable var_abs = #0.0 in
          for k = 0 to lim - 1 do
            let a = ni.ek.(k) in
            let b = ni.ek.(k + 1) in
            let lo = Float.max e_lo a in
            let hi = Float.min e_hi b in
            if hi > lo && b > a
            then (
              let term = ni.f_vals.(k) *. ((b -. a) /. de_g) *. ((hi -. lo) /. de_g) in
              var_abs <- F.add var_abs (F.of_float term))
          done;
          let v = F.to_float var_abs in
          if v <> 0.0
          then (
            let idx = (grp * g) + grp in
            match ctx_opt, sr_opt with
            | Some _, Some sr ->
              let s = sr.(grp) in
              if s > 0.0 then mat.(idx) <- mat.(idx) +. (v /. (s *. s))
            | None, _ -> mat.(idx) <- mat.(idx) +. v
            | Some _, None -> ()))
      done
    | 9 ->
      let nf = Array.length ni.f_vals in
      let lim = min nbins nf in
      let weights =
        build_rel_weights ~ctx_opt ~mt:row_mt ~g ~bounds ~group_phi ~group_xs_cache ni.ek
      in
      for grp = 0 to g - 1 do
        let off = grp * nbins in
        let mutable v = #0.0 in
        for k = 0 to lim - 1 do
          let w = weights.(off + k) in
          v <- F.add v (F.of_float (w *. w *. ni.f_vals.(k)))
        done;
        let idx = (grp * g) + grp in
        mat.(idx) <- mat.(idx) +. F.to_float v
      done
    | _ -> ())
;;

let symmetrize_inplace (m : float array) g =
  for i = 0 to g - 1 do
    for j = i + 1 to g - 1 do
      let ij = (i * g) + j in
      let ji = (j * g) + i in
      let v = 0.5 *. (m.(ij) +. m.(ji)) in
      m.(ij) <- v;
      m.(ji) <- v
    done
  done
;;

let transpose_mat (m : float array) g =
  let tr = Array.make (g * g) 0.0 in
  for r = 0 to g - 1 do
    for col = 0 to g - 1 do
      tr.((col * g) + r) <- m.((r * g) + col)
    done
  done;
  tr
;;

let compute_nc_r_coeffs
  ~(ctx_opt : weight_context option)
  ~(group_phi : float array)
  ~(group_xs_cache : (int, float array option) Hashtbl.t)
  ~row_mt
  ~g
  ~(bounds : float array)
  (nc : Mf3x_cov.nc_sub)
  =
  let n_terms = min (Array.length nc.mts) (Array.length nc.coeffs) in
  let mask_2d =
    build_rel_weights
      ~ctx_opt
      ~mt:row_mt
      ~g
      ~bounds
      ~group_phi
      ~group_xs_cache
      [| nc.e1; nc.e2 |]
  in
  let r_coeff = Array.make (n_terms * g) 0.0 in
  let s_row_opt =
    match ctx_opt with
    | None -> None
    | Some ctx -> get_group_xs ~ctx ~g ~bounds ~group_phi ~cache:group_xs_cache row_mt
  in
  for a = 0 to n_terms - 1 do
    let mt_a = nc.mts.(a) in
    let ca = nc.coeffs.(a) in
    let s_a_opt =
      match ctx_opt with
      | None -> None
      | Some ctx -> get_group_xs ~ctx ~g ~bounds ~group_phi ~cache:group_xs_cache mt_a
    in
    let a_off = a * g in
    for grp = 0 to g - 1 do
      let mw = mask_2d.(grp) in
      match ctx_opt, s_row_opt, s_a_opt with
      | Some _, Some sr, Some sa ->
        if sr.(grp) > 0.0 then r_coeff.(a_off + grp) <- mw *. ca *. (sa.(grp) /. sr.(grp))
      | None, _, _ -> r_coeff.(a_off + grp) <- mw *. ca
      | Some _, _, _ -> ()
    done
  done;
  n_terms, r_coeff
;;

(* - functions section - *)

let collapse_to_errorr_tape
  ?(xs_ctx : weight_context option)
  ~(mat : int)
  ~(za : int)
  ~(awr : float)
  ~(temp_k : float)
  ~(energy_bounds_ev : float array)
  (sections : Mf3x_cov.cov_section list)
  : Errorr.tape
  =
  let g = max 0 (Array.length energy_bounds_ev - 1) in
  let group_phi =
    match xs_ctx with
    | None -> [||]
    | Some ctx -> compute_group_phi ~ctx ~g ~bounds:energy_bounds_ev
  in
  let group_xs_cache : (int, float array option) Hashtbl.t = Hashtbl.create 32 in
  let ni_table : (int * int, float array) Hashtbl.t = Hashtbl.create 16 in
  let explicit_pairs : (int * int, unit) Hashtbl.t = Hashtbl.create 32 in
  (* Pass 1: collapse NI subsections and index them (plus transposes) for NC lookup. *)
  let entries =
    List.fold_left
      (fun acc (sec : Mf3x_cov.cov_section) ->
        let row_mt = if sec.mf = 35 then Errorr.chi_mt else sec.mt in
        let mutable cur = acc in
        for s_idx = 0 to Array.length sec.subsections - 1 do
          let sub = sec.subsections.(s_idx) in
          if sub.mat1 = 0 || sub.mat1 = mat
          then (
            let col_mt = if sec.mf = 35 then Errorr.chi_mt else sub.mt1 in
            Hashtbl.replace explicit_pairs (row_mt, col_mt) ();
            Hashtbl.replace explicit_pairs (col_mt, row_mt) ();
            let m = Array.make (g * g) 0.0 in
            Array.iter
              (accum_ni
                 ~ctx_opt:xs_ctx
                 ~group_phi
                 ~group_xs_cache
                 ~mf:sec.mf
                 ~row_mt
                 ~col_mt
                 m
                 ~g
                 ~bounds:energy_bounds_ev)
              sub.ni;
            if Array.length sub.ni > 0
            then (
              if row_mt = col_mt then symmetrize_inplace m g;
              Hashtbl.replace ni_table (row_mt, col_mt) m;
              if row_mt <> col_mt && not (Hashtbl.mem ni_table (col_mt, row_mt))
              then Hashtbl.replace ni_table (col_mt, row_mt) (transpose_mat m g));
            cur <- (row_mt, col_mt, sub, m) :: cur)
        done;
        cur)
      []
      sections
  in
  (* Pass 2: propagate NC (LTY=0) linear combinations with exact XS ratio weighting. *)
  let rec eval_pass2 entries_rem blocks_acc nc_acc =
    match entries_rem with
    | [] -> List.rev blocks_acc, List.rev nc_acc
    | (row_mt, col_mt, (sub : Mf3x_cov.subsection), m) :: rest ->
      let next_nc_acc =
        if Array.length sub.nc > 0
        then (
          let nc_r_list =
            Array.to_list
              (Array.map
                 (fun nc ->
                   ( nc
                   , compute_nc_r_coeffs
                       ~ctx_opt:xs_ctx
                       ~group_phi
                       ~group_xs_cache
                       ~row_mt
                       ~g
                       ~bounds:energy_bounds_ev
                       nc ))
                 sub.nc)
          in
          List.iter
            (fun ((nc : Mf3x_cov.nc_sub), (n_terms, r_coeff)) ->
              for a = 0 to n_terms - 1 do
                let mt_a = nc.mts.(a) in
                let a_off = a * g in
                for b = 0 to n_terms - 1 do
                  let mt_b = nc.mts.(b) in
                  let b_off = b * g in
                  match Hashtbl.find_opt ni_table (mt_a, mt_b) with
                  | None -> ()
                  | Some src_mat ->
                    for g1 = 0 to g - 1 do
                      let r1 = r_coeff.(a_off + g1) in
                      if r1 <> 0.0
                      then
                        for g2 = 0 to g - 1 do
                          let r2 = r_coeff.(b_off + g2) in
                          if r2 <> 0.0
                          then (
                            let idx = (g1 * g) + g2 in
                            m.(idx) <- m.(idx) +. (r1 *. r2 *. src_mat.(idx)))
                        done
                    done
                done
              done)
            nc_r_list;
          if row_mt = col_mt
          then (
            symmetrize_inplace m g;
            Hashtbl.replace ni_table (row_mt, row_mt) m;
            (row_mt, nc_r_list) :: nc_acc)
          else nc_acc)
        else nc_acc
      in
      eval_pass2
        rest
        ({ Errorr.mt = row_mt; mt1 = col_mt; mat1 = 0; matrix = m } :: blocks_acc)
        next_nc_acc
  in
  let blocks, nc_derived = eval_pass2 (List.rev entries) [] [] in
  (* Synthesize missing cross-blocks (row_mt, other_mt) for NC-derived reactions. *)
  let synth_blocks =
    if nc_derived = []
    then []
    else (
      let mt_set : (int, unit) Hashtbl.t = Hashtbl.create 16 in
      Hashtbl.iter
        (fun (a, b) _ ->
          Hashtbl.replace mt_set a ();
          Hashtbl.replace mt_set b ())
        ni_table;
      let other_mts =
        Hashtbl.fold (fun mt _ acc -> mt :: acc) mt_set [] |> List.sort Int.compare
      in
      let rec synth_rows rows acc =
        match rows with
        | [] -> List.rev acc
        | (row_mt, nc_r_list) :: rest_rows ->
          let rec synth_others mts acc_o =
            match mts with
            | [] -> acc_o
            | other_mt :: rest_o ->
              let acc_o' =
                if other_mt <> row_mt
                   && not (Hashtbl.mem explicit_pairs (row_mt, other_mt))
                then (
                  let cross = Array.make (g * g) 0.0 in
                  let rec sum_nc touched ncs =
                    match ncs with
                    | [] -> touched
                    | ((nc : Mf3x_cov.nc_sub), (n_terms, r_coeff)) :: rest_nc ->
                      let mutable any_hit = touched in
                      for a = 0 to n_terms - 1 do
                        let mt_a = nc.mts.(a) in
                        match Hashtbl.find_opt ni_table (mt_a, other_mt) with
                        | None -> ()
                        | Some src_mat ->
                          any_hit <- true;
                          let a_off = a * g in
                          for g1 = 0 to g - 1 do
                            let r1 = r_coeff.(a_off + g1) in
                            if r1 <> 0.0
                            then
                              for g2 = 0 to g - 1 do
                                let idx = (g1 * g) + g2 in
                                cross.(idx) <- cross.(idx) +. (r1 *. src_mat.(idx))
                              done
                          done
                      done;
                      sum_nc any_hit rest_nc
                  in
                  let touched = sum_nc false nc_r_list in
                  if touched
                  then (
                    Hashtbl.replace explicit_pairs (row_mt, other_mt) ();
                    Hashtbl.replace explicit_pairs (other_mt, row_mt) ();
                    Hashtbl.replace ni_table (row_mt, other_mt) cross;
                    Hashtbl.replace ni_table (other_mt, row_mt) (transpose_mat cross g);
                    { Errorr.mt = row_mt; mt1 = other_mt; mat1 = 0; matrix = cross }
                    :: acc_o)
                  else acc_o)
                else acc_o
              in
              synth_others rest_o acc_o'
          in
          synth_rows rest_rows (synth_others other_mts acc)
      in
      synth_rows nc_derived [])
  in
  (* Deduplicate blocks by canonical unordered pair (min mt mt1, max mt mt1), transposing
     if mt > mt1 so downstream covariance assembly never sees duplicate keys. *)
  let seen_keys : (int * int, unit) Hashtbl.t = Hashtbl.create 16 in
  let dedup_blocks =
    blocks @ synth_blocks
    |> List.filter_map (fun (b : Errorr.cov_block) ->
      let a, c, mat_data =
        if b.mt <= b.mt1
        then b.mt, b.mt1, b.matrix
        else b.mt1, b.mt, transpose_mat b.matrix g
      in
      let key = a, c in
      if Hashtbl.mem seen_keys key
      then None
      else (
        Hashtbl.add seen_keys key ();
        Some { Errorr.mt = a; mt1 = c; mat1 = 0; matrix = mat_data }))
  in
  { Errorr.mat
  ; za
  ; awr
  ; temp_k
  ; num_groups = g
  ; energy_bounds_ev
  ; xs_by_mt = []
  ; chi = None
  ; blocks = dedup_blocks
  ; other_material_blocks = 0
  ; warnings = []
  }
;;
