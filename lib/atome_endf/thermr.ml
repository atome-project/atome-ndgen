(* SPDX-License-Identifier: MIT *)

open Atome_units
module F = Stdlib_upstream_compatible.Float_u
module E = Atome_error.Groupr

(* - types section - *)

type thermal_transfer_result =
  { bounds_ev : float array
  ; temp_k : float
  ; e_max_ev : float
  ; sigma_inelastic_b : float array
  ; sigma_elastic_b : float array
  ; sigma_total_b : float array
  ; scatter_l : Gendf.csr_scatter array
  ; upscatter_entries : int
  ; max_detailed_balance_err : float
  }

type thermal_upscatter_config =
  { schema_version : string
  ; allow_upscatter : bool
  ; upscatter_cutoff_ev : Units.ev Units.qty
  ; grid_name : string
  ; energy_bounds_ev : Units.ev Units.qty array
  ; moderator_preset : Mf7_thermal.moderator_preset option
  ; temperature_k : Units.kelvin Units.qty
  ; legendre_order_max : int
  ; detailed_balance_enforced : bool
  }

(* - constants section - *)

let gl2_x : float iarray = [: -0.57735026918962576; 0.57735026918962576 :]
let gl2_w : float iarray = [: 1.0; 1.0 :]

let gl4_x : float iarray =
  [: -0.86113631159405257
   ; -0.33998104358485626
   ; 0.33998104358485626
   ; 0.86113631159405257
  :]
;;

let gl4_w : float iarray =
  [: 0.34785484513745386; 0.65214515486254614; 0.65214515486254614; 0.34785484513745386 :]
;;

let gl6_x : float iarray =
  [: -0.93246951420315203
   ; -0.66120938646626451
   ; -0.23861918608319691
   ; 0.23861918608319691
   ; 0.66120938646626451
   ; 0.93246951420315203
  :]
;;

let gl6_w : float iarray =
  [: 0.17132449237917035
   ; 0.36076157304813861
   ; 0.46791393457269105
   ; 0.46791393457269105
   ; 0.36076157304813861
   ; 0.17132449237917035
  :]
;;

let gl8_x : float iarray =
  [: -0.96028985649753623
   ; -0.79666647741362674
   ; -0.52553240991632899
   ; -0.18343464249564980
   ; 0.18343464249564980
   ; 0.52553240991632899
   ; 0.79666647741362674
   ; 0.96028985649753623
  :]
;;

let gl8_w : float iarray =
  [: 0.10122853629037626
   ; 0.22238103445337447
   ; 0.31370664587788729
   ; 0.36268378337836198
   ; 0.36268378337836198
   ; 0.31370664587788729
   ; 0.22238103445337447
   ; 0.10122853629037626
  :]
;;

(* - energy grids section - *)

(* XMAS-172: 172 groups (173 bounds), exact CEA/WIMS table (NJOY ign=18). *)
let xmas_172_bounds_ev () : float array = Group_grids.xmas_172_bounds_ev ()

(* SHEM-361: 361 groups (362 bounds), exact CEA/EPM table (NJOY ign=26). *)
let shem_361_bounds_ev () : float array = Group_grids.shem_361_bounds_ev ()

(* - internal helpers section - *)

let validate_bounds (bounds : float array) : bool =
  let n = Array.length bounds in
  if n < 2
  then false
  else (
    let rec loop i =
      if i >= n
      then true
      else if (not (Float.is_finite bounds.(i)))
              || bounds.(i) <= 0.0
              || (i > 0 && not (bounds.(i) < bounds.(i - 1)))
      then false
      else loop (i + 1)
    in
    loop 0)
;;

let gl_pair (n : int) : float iarray * float iarray =
  if n <= 2
  then gl2_x, gl2_w
  else if n <= 4
  then gl4_x, gl4_w
  else if n <= 6
  then gl6_x, gl6_w
  else gl8_x, gl8_w
;;

let[@inline] maxwellian_flux ~(temp_k : float) (e_ev : float) : float =
  let kt = Float.max 1.0e-12 (Mf7_thermal.k_boltzmann_ev_per_k *. temp_k) in
  if e_ev <= 0.0
  then 0.0
  else (
    let x = e_ev /. kt in
    if x > 700.0 then 0.0 else e_ev *. exp (-.x))
;;

(* Build a [g x g] CSR scattering matrix directly from the compact thermal-only flat
   [n_l * nt * nt] buffer [dense_th] (index [((l * nt) + id) * nt + is]), avoiding
   allocating full [g * g] dense matrices when only [nt] thermal groups are active. *)
let csr_of_thermal_dense ~g ~(thermal_groups : int array) ~nt ~l (dense_th : float array)
  : Gendf.csr_scatter
  =
  let l_off = l * nt * nt in
  let indptr = Array.make (g + 1) 0 in
  let mutable nnz = 0 in
  for idx = l_off to l_off + (nt * nt) - 1 do
    if abs_float dense_th.(idx) > 0.0 then nnz <- nnz + 1
  done;
  let indices = Array.make nnz 0 in
  let values = Array.make nnz 0.0 in
  let mutable pos = 0 in
  let mutable cur_dst = 0 in
  for id = 0 to nt - 1 do
    let dst = thermal_groups.(id) in
    while cur_dst <= dst do
      indptr.(cur_dst) <- pos;
      cur_dst <- cur_dst + 1
    done;
    let row_off = l_off + (id * nt) in
    for is = 0 to nt - 1 do
      let v = dense_th.(row_off + is) in
      if abs_float v > 0.0
      then (
        indices.(pos) <- thermal_groups.(is);
        values.(pos) <- v;
        pos <- pos + 1)
    done
  done;
  while cur_dst <= g do
    indptr.(cur_dst) <- pos;
    cur_dst <- cur_dst + 1
  done;
  { Gendf.n_rows = g; n_cols = g; indptr; indices; values }
;;

let[@zero_alloc] count_upscatter_entries (csr : Gendf.csr_scatter) : int =
  let mutable count = 0 in
  for dst = 0 to csr.n_rows - 1 do
    for idx = csr.indptr.(dst) to csr.indptr.(dst + 1) - 1 do
      let src = csr.indices.(idx) in
      if dst < src && abs_float csr.values.(idx) > 0.0 then count <- count + 1
    done
  done;
  count
;;

let group_maxwellian_flux
  ~(bounds_ev : float array)
  ~(temp_k : float)
  ~(qx : float iarray)
  ~(qw : float iarray)
  (grp : int)
  : float
  =
  let e_hi = bounds_ev.(grp) in
  let e_lo = bounds_ev.(grp + 1) in
  let half = 0.5 *. (e_hi -. e_lo) in
  let mid = 0.5 *. (e_hi +. e_lo) in
  let mutable phi = #0.0 in
  for q = 0 to Iarray.length qx - 1 do
    let e = mid +. (half *. Iarray.get qx q) in
    let w = half *. Iarray.get qw q in
    phi <- F.add phi (F.of_float (w *. maxwellian_flux ~temp_k e))
  done;
  F.to_float phi
;;

let[@inline] [@zero_alloc] csr_get_u (csr : Gendf.csr_scatter) (row : int) (col : int)
  : float#
  =
  let mutable lo = csr.indptr.(row) in
  let mutable hi = csr.indptr.(row + 1) - 1 in
  let mutable res = #0.0 in
  while lo <= hi do
    let mid = (lo + hi) lsr 1 in
    let c = csr.indices.(mid) in
    if c = col
    then (
      res <- F.of_float csr.values.(mid);
      lo <- hi + 1)
    else if c < col
    then lo <- mid + 1
    else hi <- mid - 1
  done;
  res
;;

let max_detailed_balance_residual_with_phi
  ~(p0 : Gendf.csr_scatter)
  ~(bounds_ev : float array)
  ~(e_max_ev : float)
  ~(phi : float array)
  : float
  =
  let g = Array.length bounds_ev - 1 in
  let mutable max_err = 0.0 in
  for src = 0 to g - 1 do
    if bounds_ev.(src) <= e_max_ev && phi.(src) > 1.0e-300
    then
      for dst = 0 to src - 1 do
        if bounds_ev.(dst) <= e_max_ev && phi.(dst) > 1.0e-300
        then (
          let fwd = phi.(src) *. F.to_float (csr_get_u p0 dst src) in
          let rev = phi.(dst) *. F.to_float (csr_get_u p0 src dst) in
          let scale = Float.max (abs_float fwd) (abs_float rev) in
          if scale > 1.0e-300
          then (
            let rel = abs_float (fwd -. rev) /. scale in
            if rel > max_err then max_err <- rel))
      done
  done;
  max_err
;;

let max_detailed_balance_residual
  ~(p0 : Gendf.csr_scatter)
  ~(bounds_ev : float array)
  ~(temp_k : float)
  ~(e_max_ev : float)
  ?(n_energy_quad = 2)
  ()
  : float
  =
  let g = Array.length bounds_ev - 1 in
  if g <= 0 || p0.n_rows <> g || p0.n_cols <> g
  then 0.0
  else (
    let qx, qw = gl_pair n_energy_quad in
    let phi = Array.make g 0.0 in
    for grp = 0 to g - 1 do
      phi.(grp) <- group_maxwellian_flux ~bounds_ev ~temp_k ~qx ~qw grp
    done;
    max_detailed_balance_residual_with_phi ~p0 ~bounds_ev ~e_max_ev ~phi)
;;

(* - pointwise and multigroup thermal kernels section - *)

let sigma_inelastic
  (mt4 : Mf7_thermal.mt4_section)
  ~(temp_k : float)
  ~(e_ev : float)
  ?(e_max_ev = mt4.e_max_ev)
  ?(n_mu = 6)
  ()
  : float
  =
  if e_ev <= 0.0 || not (Float.is_finite e_ev)
  then 0.0
  else (
    let mx, mw = gl_pair n_mu in
    let e_hi = Float.max e_max_ev (e_ev *. 4.0) in
    let log_lo = log 1.0e-5 in
    let log_hi = log e_hi in
    let ne = 24 in
    let dlog = (log_hi -. log_lo) /. float_of_int ne in
    let mutable total = 0.0 in
    for ie = 0 to ne - 1 do
      let u = log_lo +. ((float_of_int ie +. 0.5) *. dlog) in
      let e_out = exp u in
      let de = e_out *. dlog in
      let mutable angular = 0.0 in
      for im = 0 to Iarray.length mx - 1 do
        let mu = Iarray.get mx im in
        let wm = Iarray.get mw im in
        let d2s =
          Mf7_thermal.double_diff_inelastic mt4 ~temp_k ~e_in_ev:e_ev ~e_out_ev:e_out ~mu
        in
        angular <- angular +. (wm *. d2s)
      done;
      total <- total +. (de *. angular)
    done;
    Float.max 0.0 total)
;;

let sigma_thermal_total
  (mat : Mf7_thermal.thermal_material)
  ~(temp_k : float)
  ~(e_ev : float)
  : float
  =
  let s_in = sigma_inelastic mat.inelastic ~temp_k ~e_ev () in
  let s_el =
    match mat.elastic with
    | None -> 0.0
    | Some mt2 -> Mf7_thermal.eval_mt2_xs mt2 ~temp_k ~e_ev
  in
  s_in +. s_el
;;

let build_thermal_transfer
  (mat : Mf7_thermal.thermal_material)
  ~(temp_k : float)
  ~(bounds_ev : float array)
  ~(max_l : int)
  ?(e_max_ev = mat.inelastic.e_max_ev)
  ?(n_energy_quad = 0)
  ?(n_mu_quad = 6)
  ()
  : (thermal_transfer_result, E.t) result
  =
  if not (validate_bounds bounds_ev)
  then Error E.Invalid_group_bounds
  else if max_l < 0
  then Error (E.Invalid_legendre_order max_l)
  else if (not (Float.is_finite temp_k)) || temp_k <= 0.0
  then Error (E.Invalid_weight_params "temperature must be positive")
  else (
    let g = Array.length bounds_ev - 1 in
    let n_l = max_l + 1 in
    let thermal_groups =
      let mutable cnt = 0 in
      for grp = 0 to g - 1 do
        if bounds_ev.(grp) <= e_max_ev then cnt <- cnt + 1
      done;
      let arr = Array.make cnt 0 in
      let mutable pos = 0 in
      for grp = 0 to g - 1 do
        if bounds_ev.(grp) <= e_max_ev
        then (
          arr.(pos) <- grp;
          pos <- pos + 1)
      done;
      arr
    in
    let nt = Array.length thermal_groups in
    let chosen_ne =
      if n_energy_quad > 0 then n_energy_quad else if nt <= 24 then 4 else 2
    in
    let qx, qw = gl_pair chosen_ne in
    let mx, mw = gl_pair n_mu_quad in
    let nt2 = nt * nt in
    let dense_th = Array.make (n_l * nt2) 0.0 in
    let sigma_inelastic_b = Array.make g 0.0 in
    let sigma_elastic_b = Array.make g 0.0 in
    let sigma_total_b = Array.make g 0.0 in
    let phi = Array.make g 0.0 in
    let nq = Iarray.length qx in
    let nm = Iarray.length mx in
    let nodes_e = Array.make (nt * nq) 0.0 in
    let nodes_w = Array.make (nt * nq) 0.0 in
    let nodes_m = Array.make (nt * nq) 0.0 in
    let nodes_sqrt_e = Array.make (nt * nq) 0.0 in
    for it = 0 to nt - 1 do
      let grp = thermal_groups.(it) in
      let e_hi = bounds_ev.(grp) in
      let e_lo = bounds_ev.(grp + 1) in
      let half = 0.5 *. (e_hi -. e_lo) in
      let mid = 0.5 *. (e_hi +. e_lo) in
      let base = it * nq in
      let mutable phi_g = #0.0 in
      for q = 0 to nq - 1 do
        let e = mid +. (half *. Iarray.get qx q) in
        let w = half *. Iarray.get qw q in
        let mv = maxwellian_flux ~temp_k e in
        nodes_e.(base + q) <- e;
        nodes_w.(base + q) <- w;
        nodes_m.(base + q) <- mv;
        nodes_sqrt_e.(base + q) <- sqrt e;
        phi_g <- F.add phi_g (F.of_float (w *. mv))
      done;
      phi.(grp) <- F.to_float phi_g
    done;
    (* Inelastic thermal scattering transfer: symmetric in (src, dst) after Maxwellian
       flux weighting, preserving exact detailed balance and upscatter (dst < src). *)
    let t_scale =
      if mat.inelastic.lat = 1 then Mf7_thermal.reference_temp_k else temp_k
    in
    let kt_scale = Float.max 1.0e-12 (Mf7_thermal.k_boltzmann_ev_per_k *. t_scale) in
    let kt_phys = Float.max 1.0e-12 (Mf7_thermal.k_boltzmann_ev_per_k *. temp_k) in
    let pref = mat.inelastic.bound_xs_b /. (2.0 *. kt_scale) in
    let pl_table =
      let tbl = Array.make (nm * n_l) 0.0 in
      for im = 0 to nm - 1 do
        let mu = Iarray.get mx im in
        let base = im * n_l in
        for l = 0 to n_l - 1 do
          tbl.(base + l) <- Mf4_angle.legendre_p l mu
        done
      done;
      tbl
    in
    let a0 = Float.max 1.0e-6 mat.inelastic.principal_a0 in
    let inv_a0_kt = 1.0 /. (a0 *. kt_scale) in
    let kt_phys_u = F.of_float kt_phys in
    let inv_a0_kt_u = F.of_float inv_a0_kt in
    let prep_mt4 = Mf7_thermal.prepare_mt4_temp mat.inelastic ~temp_k in
    let run_src_range is_lo is_hi =
      let acc = Array.make n_l 0.0 in
      let mutable out = [] in
      for is = is_lo to is_hi do
        let src = thermal_groups.(is) in
        let phi_s = phi.(src) in
        if phi_s > 0.0
        then (
          let s_base = is * nq in
          let col_vals = Array.make (n_l * nt) 0.0 in
          for id = 0 to nt - 1 do
            let d_base = id * nq in
            Array.fill acc 0 n_l 0.0;
            for q1 = 0 to nq - 1 do
              let e_in = nodes_e.(s_base + q1) in
              let w1_m1_pref = nodes_w.(s_base + q1) *. nodes_m.(s_base + q1) *. pref in
              let sq_in = nodes_sqrt_e.(s_base + q1) in
              let inv_sq_in = 1.0 /. sq_in in
              let two_sq_in = 2.0 *. sq_in in
              let e_in_u = F.of_float e_in in
              for q2 = 0 to nq - 1 do
                let e_out = nodes_e.(d_base + q2) in
                let sq_out = nodes_sqrt_e.(d_base + q2) in
                let sqrt_ratio = sq_out *. inv_sq_in in
                let beta_phys_u = F.div (F.sub e_in_u (F.of_float e_out)) kt_phys_u in
                let #(b_lo, b_hi, b_tb, exp_hb) =
                  Mf7_thermal.find_beta_bracket_u prep_mt4 ~beta:beta_phys_u
                in
                let common_u =
                  F.of_float (w1_m1_pref *. nodes_w.(d_base + q2) *. sqrt_ratio)
                in
                let e_sum_u = F.add e_in_u (F.of_float e_out) in
                let two_sqrt_ee_u = F.of_float (two_sq_in *. sq_out) in
                for im = 0 to nm - 1 do
                  let mu_u = F.of_float (Iarray.get mx im) in
                  let wm_u = F.of_float (Iarray.get mw im) in
                  let alpha_u =
                    F.max
                      #0.0
                      (F.mul (F.sub e_sum_u (F.mul mu_u two_sqrt_ee_u)) inv_a0_kt_u)
                  in
                  let s_val_u =
                    Mf7_thermal.eval_prepared_alpha_u
                      prep_mt4
                      ~lo:b_lo
                      ~hi:b_hi
                      ~tb:b_tb
                      ~exp_hb
                      ~alpha:alpha_u
                      ~beta:beta_phys_u
                  in
                  let kern = F.to_float (F.mul (F.mul common_u wm_u) s_val_u) in
                  let pl_off = im * n_l in
                  for l = 0 to n_l - 1 do
                    acc.(l) <- acc.(l) +. (kern *. pl_table.(pl_off + l))
                  done
                done
              done
            done;
            for l = 0 to n_l - 1 do
              col_vals.((l * nt) + id) <- acc.(l) /. phi_s
            done
          done;
          out <- (is, col_vals) :: out)
      done;
      out
    in
    let n_dom = Par_endf.default_domains () in
    if nt >= 32 && n_dom > 1
    then (
      (* Freeze immutable quadrature and MT=4 tables into iarrays for portable workers. *)
      let tg_i = Iarray.of_array thermal_groups in
      let phi_i = Iarray.of_array phi in
      let ne_i = Iarray.of_array nodes_e in
      let nw_i = Iarray.of_array nodes_w in
      let nm_i = Iarray.of_array nodes_m in
      let nse_i = Iarray.of_array nodes_sqrt_e in
      let plt_i = Iarray.of_array pl_table in
      let lasym = (mat.inelastic.lat * 0) + mat.inelastic.lasym in
      let nb = Array.length mat.inelastic.beta_tables in
      let b_vals_i =
        Iarray.of_array
          (Array.map
             (fun (bt : Mf7_thermal.beta_table) -> bt.beta)
             mat.inelastic.beta_tables)
      in
      let b_lo_t = if nb > 0 then Iarray.get b_vals_i 0 else 0.0 in
      let b_hi_t = if nb > 0 then Iarray.get b_vals_i (nb - 1) else -1.0 in
      let a_grid_i =
        if nb > 0 then Iarray.of_array mat.inelastic.beta_tables.(0).alphas else [::]
      in
      let na0 = Iarray.length a_grid_i in
      let a_lo_t = if na0 > 0 then Iarray.get a_grid_i 0 else 0.0 in
      let a_hi_t = if na0 > 0 then Iarray.get a_grid_i (na0 - 1) else -1.0 in
      let tbl_frozen =
        Iarray.of_array
          (Array.map
             (fun (bt : Mf7_thermal.beta_table) ->
               let alphas = Iarray.of_array bt.alphas in
               let temps = Iarray.of_array bt.temps_k in
               let vals = Iarray.of_array (Array.map Iarray.of_array bt.values) in
               alphas, temps, vals)
             mat.inelastic.beta_tables)
      in
      let b_it0_i, b_it1_i, b_tt_i =
        let i0 = Array.make nb 0 in
        let i1 = Array.make nb 0 in
        let tt = Array.make nb 0.0 in
        for ib = 0 to nb - 1 do
          let ts = mat.inelastic.beta_tables.(ib).temps_k in
          let m = Array.length ts in
          if m <= 1 || temp_k <= ts.(0)
          then (
            i0.(ib) <- 0;
            i1.(ib) <- 0;
            tt.(ib) <- 0.0)
          else if temp_k >= ts.(m - 1)
          then (
            i0.(ib) <- m - 1;
            i1.(ib) <- m - 1;
            tt.(ib) <- 0.0)
          else (
            let mutable lo = 0 in
            let mutable hi = m - 1 in
            while hi - lo > 1 do
              let mid = (lo + hi) lsr 1 in
              if ts.(mid) <= temp_k then lo <- mid else hi <- mid
            done;
            let t0 = ts.(lo) in
            let t1 = ts.(hi) in
            i0.(ib) <- lo;
            i1.(ib) <- hi;
            tt.(ib) <- (if t1 > t0 then (temp_k -. t0) /. (t1 -. t0) else 0.0))
        done;
        Iarray.of_array i0, Iarray.of_array i1, Iarray.of_array tt
      in
      let eval_portable_s ~alpha ~beta =
        let af = alpha in
        let bf = beta in
        if af <= 0.0 || (not (Float.is_finite af)) || not (Float.is_finite bf)
        then 0.0
        else (
          let beta_q = if lasym = 0 then abs_float bf else bf in
          if nb = 0 || beta_q < b_lo_t || beta_q > b_hi_t || af < a_lo_t || af > a_hi_t
          then Mf7_thermal.free_gas_s_alpha_beta ~alpha:af ~beta:bf
          else (
            let eval_bt ib =
              let alphas, _, vals = Iarray.get tbl_frozen ib in
              let na = Iarray.length alphas in
              let interp_row row_i =
                let row = Iarray.get vals row_i in
                if na = 0
                then 0.0
                else if na = 1 || af <= Iarray.get alphas 0
                then Iarray.get row 0
                else if af >= Iarray.get alphas (na - 1)
                then Iarray.get row (na - 1)
                else (
                  let mutable lo = 0 in
                  let mutable hi = na - 1 in
                  while hi - lo > 1 do
                    let mid = (lo + hi) lsr 1 in
                    if Iarray.get alphas mid <= af then lo <- mid else hi <- mid
                  done;
                  let x0 = Iarray.get alphas lo in
                  let x1 = Iarray.get alphas hi in
                  let t = if x1 > x0 then (af -. x0) /. (x1 -. x0) else 0.0 in
                  let y0 = Iarray.get row lo in
                  let y1 = Iarray.get row hi in
                  if y0 > 0.0 && y1 > 0.0
                  then exp (log y0 +. (t *. (log y1 -. log y0)))
                  else y0 +. (t *. (y1 -. y0)))
              in
              let t0 = Iarray.get b_it0_i ib in
              let t1 = Iarray.get b_it1_i ib in
              let s0 = interp_row t0 in
              if t0 = t1
              then s0
              else (
                let s1 = interp_row t1 in
                let wt = Iarray.get b_tt_i ib in
                if s0 > 0.0 && s1 > 0.0
                then exp (log s0 +. (wt *. (log s1 -. log s0)))
                else s0 +. (wt *. (s1 -. s0)))
            in
            let s =
              if nb = 1
              then eval_bt 0
              else (
                let mutable lo = 0 in
                let mutable hi = nb - 1 in
                while hi - lo > 1 do
                  let mid = (lo + hi) lsr 1 in
                  if Iarray.get b_vals_i mid <= beta_q then lo <- mid else hi <- mid
                done;
                let b0 = Iarray.get b_vals_i lo in
                let b1 = Iarray.get b_vals_i hi in
                let tb = if b1 > b0 then (beta_q -. b0) /. (b1 -. b0) else 0.0 in
                let s0 = eval_bt lo in
                let s1 = eval_bt hi in
                if s0 > 0.0 && s1 > 0.0
                then exp (log s0 +. (tb *. (log s1 -. log s0)))
                else s0 +. (tb *. (s1 -. s0)))
            in
            if lasym = 0
            then
              s
              *.
              if 0.5 *. bf < -700.0
              then 0.0
              else if 0.5 *. bf > 700.0
              then Float.exp 700.0
              else exp (0.5 *. bf)
            else s))
      in
      let n_chunks = min nt (min 8 n_dom) in
      let chunk_sz = (nt + n_chunks - 1) / n_chunks in
      let chunk_ids = Iarray.init n_chunks (fun c -> c) in
      let outcomes =
        Par_endf.map
          ~domains:n_chunks
          (fun c ->
            let is_lo = c * chunk_sz in
            let is_hi = min (nt - 1) (is_lo + chunk_sz - 1) in
            let acc = Array.make n_l 0.0 in
            let mutable cols = [] in
            for is = is_lo to is_hi do
              let src = Iarray.get tg_i is in
              let phi_s = Iarray.get phi_i src in
              if phi_s > 0.0
              then (
                let s_base = is * nq in
                let col_vals = Array.make (n_l * nt) 0.0 in
                for id = 0 to nt - 1 do
                  let d_base = id * nq in
                  Array.fill acc 0 n_l 0.0;
                  for q1 = 0 to nq - 1 do
                    let e_in = Iarray.get ne_i (s_base + q1) in
                    let w1_m1_pref =
                      Iarray.get nw_i (s_base + q1)
                      *. Iarray.get nm_i (s_base + q1)
                      *. pref
                    in
                    let sq_in = Iarray.get nse_i (s_base + q1) in
                    let inv_sq_in = 1.0 /. sq_in in
                    let two_sq_in = 2.0 *. sq_in in
                    for q2 = 0 to nq - 1 do
                      let e_out = Iarray.get ne_i (d_base + q2) in
                      let sq_out = Iarray.get nse_i (d_base + q2) in
                      let sqrt_ratio = sq_out *. inv_sq_in in
                      let beta_phys = (e_in -. e_out) /. kt_phys in
                      let common =
                        w1_m1_pref *. Iarray.get nw_i (d_base + q2) *. sqrt_ratio
                      in
                      let e_sum = e_in +. e_out in
                      let two_sqrt_ee = two_sq_in *. sq_out in
                      for im = 0 to nm - 1 do
                        let mu = Iarray.get mx im in
                        let wm = Iarray.get mw im in
                        let alpha =
                          Float.max 0.0 ((e_sum -. (mu *. two_sqrt_ee)) *. inv_a0_kt)
                        in
                        let s_val = eval_portable_s ~alpha ~beta:beta_phys in
                        let kern = common *. wm *. s_val in
                        let pl_off = im * n_l in
                        for l = 0 to n_l - 1 do
                          acc.(l) <- acc.(l) +. (kern *. Iarray.get plt_i (pl_off + l))
                        done
                      done
                    done
                  done;
                  for l = 0 to n_l - 1 do
                    col_vals.((l * nt) + id) <- acc.(l) /. phi_s
                  done
                done;
                cols <- (is, col_vals) :: cols)
            done;
            cols)
          chunk_ids
      in
      for c = 0 to Array.length outcomes - 1 do
        match outcomes.(c) with
        | Error exn -> raise exn
        | Ok cols ->
          List.iter
            (fun (is, col_vals) ->
              for l = 0 to n_l - 1 do
                let l_off = l * nt2 in
                let c_off = l * nt in
                for id = 0 to nt - 1 do
                  dense_th.(l_off + (id * nt) + is) <- col_vals.(c_off + id)
                done
              done)
            cols
      done)
    else
      List.iter
        (fun (is, col_vals) ->
          for l = 0 to n_l - 1 do
            let l_off = l * nt2 in
            let c_off = l * nt in
            for id = 0 to nt - 1 do
              dense_th.(l_off + (id * nt) + is) <- col_vals.(c_off + id)
            done
          done)
        (run_src_range 0 (nt - 1));
    (* Add thermal elastic (MT=2) strictly to the diagonal dst = src *)
    for it = 0 to nt - 1 do
      let grp = thermal_groups.(it) in
      let phi_g = phi.(grp) in
      let base = it * nq in
      let s_el_avg =
        match mat.elastic with
        | None -> 0.0
        | Some mt2 ->
          if phi_g <= 0.0
          then 0.0
          else (
            let mutable num = 0.0 in
            for q = 0 to nq - 1 do
              let e = nodes_e.(base + q) in
              let w = nodes_w.(base + q) in
              let m = nodes_m.(base + q) in
              num <- num +. (w *. m *. Mf7_thermal.eval_mt2_xs mt2 ~temp_k ~e_ev:e)
            done;
            num /. phi_g)
      in
      sigma_elastic_b.(grp) <- s_el_avg;
      let diag = (it * nt) + it in
      dense_th.(diag) <- dense_th.(diag) +. s_el_avg;
      let mutable s_in_sum = #0.0 in
      for id = 0 to nt - 1 do
        s_in_sum <- F.add s_in_sum (F.of_float dense_th.((id * nt) + it))
      done;
      let s_in_f = F.to_float s_in_sum in
      sigma_inelastic_b.(grp) <- Float.max 0.0 (s_in_f -. s_el_avg);
      sigma_total_b.(grp) <- s_in_f
    done;
    let scatter_l =
      Array.init n_l (fun l -> csr_of_thermal_dense ~g ~thermal_groups ~nt ~l dense_th)
    in
    let upscatter_entries = count_upscatter_entries scatter_l.(0) in
    let max_detailed_balance_err =
      max_detailed_balance_residual_with_phi ~p0:scatter_l.(0) ~bounds_ev ~e_max_ev ~phi
    in
    Ok
      { bounds_ev = Array.copy bounds_ev
      ; temp_k
      ; e_max_ev
      ; sigma_inelastic_b
      ; sigma_elastic_b
      ; sigma_total_b
      ; scatter_l
      ; upscatter_entries
      ; max_detailed_balance_err
      })
;;

(* - schema 3.0.0 config helper section - *)

let make_schema_3_0_0_config
  ?preset
  ?(upscatter_cutoff_ev = 4.0)
  ?(legendre_order_max = 3)
  ?(temperature_k = 293.6)
  ~grid
  ()
  : (thermal_upscatter_config, E.t) result
  =
  let grid_name, raw_bounds =
    match grid with
    | `Xmas_172 -> "XMAS-172", xmas_172_bounds_ev ()
    | `Shem_361 -> "SHEM-361", shem_361_bounds_ev ()
    | `Custom (name, b) -> name, Array.copy b
  in
  if not (validate_bounds raw_bounds)
  then Error E.Invalid_group_bounds
  else if legendre_order_max < 0
  then Error (E.Invalid_legendre_order legendre_order_max)
  else if (not (Float.is_finite upscatter_cutoff_ev)) || upscatter_cutoff_ev <= 0.0
  then Error (E.Invalid_weight_params "upscatter_cutoff_ev must be positive")
  else if (not (Float.is_finite temperature_k)) || temperature_k <= 0.0
  then Error (E.Invalid_weight_params "temperature_k must be positive")
  else
    Ok
      { schema_version = "3.0.0"
      ; allow_upscatter = true
      ; upscatter_cutoff_ev = Units.ev upscatter_cutoff_ev
      ; grid_name
      ; energy_bounds_ev = Units.ev_array raw_bounds
      ; moderator_preset = preset
      ; temperature_k = Units.kelvin temperature_k
      ; legendre_order_max
      ; detailed_balance_enforced = true
      }
;;

let schema_3_0_0_manifest_json (cfg : thermal_upscatter_config) : string =
  let preset_json =
    match cfg.moderator_preset with
    | None -> "null"
    | Some p -> Printf.sprintf "\"%s\"" (Mf7_thermal.preset_name p)
  in
  Printf.sprintf
    "{\"schema_version\":\"%s\",\"allow_upscatter\":%b,\"upscatter_cutoff_ev\":%.6g,\"grid_name\":\"%s\",\"n_groups\":%d,\"moderator_preset\":%s,\"temperature_k\":%.6g,\"legendre_order_max\":%d,\"detailed_balance_enforced\":%b}"
    cfg.schema_version
    cfg.allow_upscatter
    (Units.to_float cfg.upscatter_cutoff_ev)
    cfg.grid_name
    (Array.length cfg.energy_bounds_ev - 1)
    preset_json
    (Units.to_float cfg.temperature_k)
    cfg.legendre_order_max
    cfg.detailed_balance_enforced
;;

let to_groupr_config
  ?(sigma0_b = [| Units.barn 1.0e10 |])
  (cfg : thermal_upscatter_config)
  : Njoy_pipeline.groupr_config
  =
  { Njoy_pipeline.energy_bounds_ev = cfg.energy_bounds_ev
  ; legendre_order_max = cfg.legendre_order_max
  ; weight_mode = Njoy_pipeline.Iwt4_analytic Njoy_pipeline.default_iwt4_params
  ; temps_k = [| cfg.temperature_k |]
  ; sigma0_b
  }
;;
