(* SPDX-License-Identifier: MIT *)

module F = Stdlib_upstream_compatible.Float_u

(* - types section - *)

type weight_context = Errorr_weights.weight_context =
  { iwt4 : Njoy_pipeline.iwt4_params
  ; broadened_t0 : Reconr.reconstructed_nuclide option
  ; mf3 : Mf3_xs.mf3_section list
  ; nubars : Mf1_nubar.nubar_section list
  ; mf5_fission : Mf5_energy.mf5_section option
  ; chi_prompt : float array option
  }

(* - internal helpers section - *)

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
           if b > a
           then chi_bin.(k) <- Errorr_weights.integrate_fn_interval ~f:eval_chi a b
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
               let ov = Errorr_weights.integrate_fn_interval ~f:eval_chi lo hi in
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
             let ov =
               cp *. Errorr_weights.overlap_frac ~e_lo ~e_hi ~a:ni.ek.(k) ~b:ni.ek.(k + 1)
             in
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
      let weights = Errorr_weights.build_unweighted_weights ~g ~bounds ni.ek in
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
      | Some ctx ->
        Errorr_weights.get_group_xs ~ctx ~g ~bounds ~group_phi ~cache:group_xs_cache mt
    in
    match ni.lb with
    | 0 ->
      let nf = Array.length ni.f_vals in
      let lim = min nbins nf in
      let w_phi = Errorr_weights.build_unweighted_weights ~g ~bounds ni.ek in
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
        Errorr_weights.build_rel_weights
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
          Errorr_weights.build_rel_weights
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
        Errorr_weights.build_rel_weights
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
          Errorr_weights.build_rel_weights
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
          Errorr_weights.build_rel_weights
            ~ctx_opt
            ~mt:row_mt
            ~g
            ~bounds
            ~group_phi
            ~group_xs_cache
            ni.ek
        in
        let wc =
          Errorr_weights.build_rel_weights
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
          Errorr_weights.build_rel_weights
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
            Errorr_weights.build_rel_weights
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
          Errorr_weights.build_rel_weights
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
            Errorr_weights.build_rel_weights
              ~ctx_opt
              ~mt:col_mt
              ~g
              ~bounds
              ~group_phi
              ~group_xs_cache
              ni.ek
        in
        let wr_l =
          Errorr_weights.build_rel_weights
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
            Errorr_weights.build_rel_weights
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
          Errorr_weights.build_rel_weights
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
            Errorr_weights.build_rel_weights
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
        Errorr_weights.build_rel_weights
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
          Errorr_weights.build_rel_weights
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
          Errorr_weights.build_rel_weights
            ~ctx_opt
            ~mt:row_mt
            ~g
            ~bounds
            ~group_phi
            ~group_xs_cache
            ni.ek
        in
        let wc =
          Errorr_weights.build_rel_weights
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
        Errorr_weights.build_rel_weights
          ~ctx_opt
          ~mt:row_mt
          ~g
          ~bounds
          ~group_phi
          ~group_xs_cache
          ni.ek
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
    Errorr_weights.build_rel_weights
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
    | Some ctx ->
      Errorr_weights.get_group_xs ~ctx ~g ~bounds ~group_phi ~cache:group_xs_cache row_mt
  in
  for a = 0 to n_terms - 1 do
    let mt_a = nc.mts.(a) in
    let ca = nc.coeffs.(a) in
    let s_a_opt =
      match ctx_opt with
      | None -> None
      | Some ctx ->
        Errorr_weights.get_group_xs ~ctx ~g ~bounds ~group_phi ~cache:group_xs_cache mt_a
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
    | Some ctx -> Errorr_weights.compute_group_phi ~ctx ~g ~bounds:energy_bounds_ev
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
