(* SPDX-License-Identifier: MIT *)

module F = Stdlib_upstream_compatible.Float_u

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

let accum_ni (mat : float array) ~(g : int) ~(bounds : float array) (ni : Mf3x_cov.ni_sub)
  =
  let ne = Array.length ni.ek in
  if ne >= 2
  then (
    let nbins = ne - 1 in
    match ni.lb with
    | 0 | 1 | 2 | 3 | 4 | 8 | 9 ->
      let nf = Array.length ni.f_vals in
      let weights = Array.make (g * nbins) 0.0 in
      for grp = 0 to g - 1 do
        let e_hi = bounds.(grp) in
        let e_lo = bounds.(grp + 1) in
        for k = 0 to nbins - 1 do
          weights.((grp * nbins) + k)
          <- overlap_frac ~e_lo ~e_hi ~a:ni.ek.(k) ~b:ni.ek.(k + 1)
        done
      done;
      if ni.lb = 2 || ni.lb = 3 || ni.lb = 4
      then
        (* Long-range / fully correlated amplitude product *)
        for g1 = 0 to g - 1 do
          let mutable v1 = #0.0 in
          for k = 0 to min (nbins - 1) (nf - 1) do
            v1 <- F.add v1 (F.of_float (weights.((g1 * nbins) + k) *. ni.f_vals.(k)))
          done;
          let v1f = F.to_float v1 in
          for g2 = 0 to g - 1 do
            let mutable v2 = #0.0 in
            for k = 0 to min (nbins - 1) (nf - 1) do
              v2 <- F.add v2 (F.of_float (weights.((g2 * nbins) + k) *. ni.f_vals.(k)))
            done;
            let idx = (g1 * g) + g2 in
            mat.(idx) <- mat.(idx) +. (v1f *. F.to_float v2)
          done
        done
      else
        (* Diagonal/short-range variance LB=0,1,8,9 *)
        for grp = 0 to g - 1 do
          let mutable v = #0.0 in
          for k = 0 to min (nbins - 1) (nf - 1) do
            let w = weights.((grp * nbins) + k) in
            v <- F.add v (F.of_float (w *. w *. ni.f_vals.(k)))
          done;
          let idx = (grp * g) + grp in
          mat.(idx) <- mat.(idx) +. F.to_float v
        done
    | 5 | 7 ->
      let nf = Array.length ni.f_vals in
      let is_sym = ni.ls = 1 in
      let weights = Array.make (g * nbins) 0.0 in
      for grp = 0 to g - 1 do
        let e_hi = bounds.(grp) in
        let e_lo = bounds.(grp + 1) in
        for k = 0 to nbins - 1 do
          weights.((grp * nbins) + k)
          <- overlap_frac ~e_lo ~e_hi ~a:ni.ek.(k) ~b:ni.ek.(k + 1)
        done
      done;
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
                  let idx =
                    if is_sym
                    then (
                      let r = if k1 <= k2 then k1 else k2 in
                      let c = if k1 <= k2 then k2 else k1 in
                      (r * nbins) - (r * (r - 1) / 2) + (c - r))
                    else (k1 * nbins) + k2
                  in
                  if idx >= 0 && idx < nf
                  then acc <- F.add acc (F.of_float (w1 *. w2 *. ni.f_vals.(idx))))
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
        let weights_r = Array.make (g * nr) 0.0 in
        let weights_c = Array.make (g * nc) 0.0 in
        for grp = 0 to g - 1 do
          let e_hi = bounds.(grp) in
          let e_lo = bounds.(grp + 1) in
          for k = 0 to nr - 1 do
            weights_r.((grp * nr) + k)
            <- overlap_frac ~e_lo ~e_hi ~a:ni.ek.(k) ~b:ni.ek.(k + 1)
          done;
          for k = 0 to nc - 1 do
            weights_c.((grp * nc) + k)
            <- overlap_frac ~e_lo ~e_hi ~a:ni.el.(k) ~b:ni.el.(k + 1)
          done
        done;
        for g1 = 0 to g - 1 do
          for g2 = 0 to g - 1 do
            let mutable acc = #0.0 in
            for k1 = 0 to nr - 1 do
              let w1 = weights_r.((g1 * nr) + k1) in
              if w1 > 0.0
              then
                for k2 = 0 to nc - 1 do
                  let w2 = weights_c.((g2 * nc) + k2) in
                  let f_idx = (k1 * nc) + k2 in
                  if w2 > 0.0 && f_idx < nf
                  then acc <- F.add acc (F.of_float (w1 *. w2 *. ni.f_vals.(f_idx)))
                done
            done;
            let idx = (g1 * g) + g2 in
            mat.(idx) <- mat.(idx) +. F.to_float acc
          done
        done)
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

(* - functions section - *)

let collapse_to_errorr_tape
  ~(mat : int)
  ~(za : int)
  ~(awr : float)
  ~(temp_k : float)
  ~(energy_bounds_ev : float array)
  (sections : Mf3x_cov.cov_section list)
  : Errorr.tape
  =
  let g = max 0 (Array.length energy_bounds_ev - 1) in
  let ni_table : (int * int, float array) Hashtbl.t = Hashtbl.create 16 in
  (* Pass 1: collapse NI subsections and index them for NC (LTY=0) lookup. *)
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
            let m = Array.make (g * g) 0.0 in
            Array.iter (accum_ni m ~g ~bounds:energy_bounds_ev) sub.ni;
            if Array.length sub.ni > 0
            then (
              if row_mt = col_mt then symmetrize_inplace m g;
              Hashtbl.replace ni_table (row_mt, col_mt) m);
            cur <- (row_mt, col_mt, sub, m) :: cur)
        done;
        cur)
      []
      sections
  in
  (* Pass 2: propagate NC (LTY=0) linear combinations from indexed NI blocks. *)
  let blocks =
    List.fold_left
      (fun acc (row_mt, col_mt, (sub : Mf3x_cov.subsection), m) ->
        if Array.length sub.nc > 0
        then (
          Array.iter
            (fun (nc : Mf3x_cov.nc_sub) ->
              let mask =
                Array.init g (fun grp ->
                  overlap_frac
                    ~e_lo:energy_bounds_ev.(grp + 1)
                    ~e_hi:energy_bounds_ev.(grp)
                    ~a:nc.e1
                    ~b:nc.e2)
              in
              let n_terms = min (Array.length nc.mts) (Array.length nc.coeffs) in
              for a = 0 to n_terms - 1 do
                let mt_a = nc.mts.(a) in
                let ca = nc.coeffs.(a) in
                for b = 0 to n_terms - 1 do
                  let mt_b = nc.mts.(b) in
                  let cb = nc.coeffs.(b) in
                  match Hashtbl.find_opt ni_table (mt_a, mt_b) with
                  | None -> ()
                  | Some src_mat ->
                    let cc = ca *. cb in
                    for g1 = 0 to g - 1 do
                      let w1 = mask.(g1) in
                      if w1 > 0.0
                      then
                        for g2 = 0 to g - 1 do
                          let w2 = mask.(g2) in
                          if w2 > 0.0
                          then (
                            let idx = (g1 * g) + g2 in
                            m.(idx) <- m.(idx) +. (w1 *. w2 *. cc *. src_mat.(idx)))
                        done
                    done
                done
              done)
            sub.nc;
          if row_mt = col_mt then symmetrize_inplace m g);
        { Errorr.mt = row_mt; mt1 = col_mt; mat1 = 0; matrix = m } :: acc)
      []
      (List.rev entries)
  in
  (* Deduplicate blocks by canonical unordered pair (min mt mt1, max mt mt1), transposing
     if mt > mt1 so downstream covariance assembly never sees duplicate keys. *)
  let seen_keys : (int * int, unit) Hashtbl.t = Hashtbl.create 16 in
  let dedup_blocks =
    List.rev blocks
    |> List.filter_map (fun (b : Errorr.cov_block) ->
      let a, c, mat_data =
        if b.mt <= b.mt1
        then b.mt, b.mt1, b.matrix
        else (
          let tr = Array.make (g * g) 0.0 in
          for r = 0 to g - 1 do
            for col = 0 to g - 1 do
              tr.((col * g) + r) <- b.matrix.((r * g) + col)
            done
          done;
          b.mt1, b.mt, tr)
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
