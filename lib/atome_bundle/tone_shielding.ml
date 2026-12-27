(* SPDX-License-Identifier: MIT *)

(** Heterogeneous 2D annular pin-cell collision probability matrix [P_ij], Tone's method
    background cross-sections, and subgroup mutual-interference shielding for multi-ring
    fuel pellets (U-238 rim and Gd2O3 onion-ring burnable poisons). *)

(* - types section - *)

(** One annular cylindrical region inside a 2D pin cell. *)
type pin_ring =
  { r_outer_cm : float
  ; nuclide_densities : (int * float) list (** (ZAI, atom/b-cm) *)
  ; sigma_t_by_nuclide : (int * float) list (** infinite-dilute sigma_t [b] *)
  }

(** Result of Tone's method fixed-point shielding for one energy group. *)
type tone_result =
  { p_ij : float array (** flat [n_rings * n_rings] row-major collision probabilities *)
  ; p_esc : float array (** escape probability from each ring out of the pin cell *)
  ; volumes_cm2 : float array (** cross-sectional area per ring [cm^2] *)
  ; sigma0_by_ring_nuclide : (int * (int * float) list) array
  ; max_reciprocity_err : float
  ; max_row_sum_err : float
  ; iterations : int
  ; converged : bool
  }

(* - geometry helpers section - *)

(** Generates [n_rings] equal-area concentric outer radii up to [r_outer_cm]. *)
let equal_area_radii ~r_outer_cm ~n_rings : float array =
  if n_rings <= 0 || not (r_outer_cm > 0.0)
  then [||]
  else
    Array.init n_rings (fun k ->
      r_outer_cm *. Float.sqrt (Float.of_int (k + 1) /. Float.of_int n_rings))
;;

(** Computes [n]-point Gauss-Legendre nodes and weights on [[a, b]]. *)
let gauss_legendre ~n ~a ~b : float array * float array =
  let x = Array.make n 0.0 in
  let w = Array.make n 0.0 in
  let xm = 0.5 *. (b +. a) in
  let xl = 0.5 *. (b -. a) in
  let fn = Float.of_int n in
  for i = 0 to ((n + 1) / 2) - 1 do
    let mutable z = Float.cos (Float.pi *. (Float.of_int i +. 0.75) /. (fn +. 0.5)) in
    let mutable pp = 1.0 in
    let mutable dz = 1.0 in
    let mutable it = 0 in
    while Float.abs dz > 1e-15 && it < 80 do
      let mutable p1 = 1.0 in
      let mutable p2 = 0.0 in
      for j = 1 to n do
        let p3 = p2 in
        p2 <- p1;
        let fj = Float.of_int j in
        p1 <- ((((2.0 *. fj) -. 1.0) *. z *. p2) -. ((fj -. 1.0) *. p3)) /. fj
      done;
      pp <- fn *. ((z *. p1) -. p2) /. ((z *. z) -. 1.0);
      dz <- p1 /. pp;
      z <- z -. dz;
      it <- it + 1
    done;
    x.(i) <- xm -. (xl *. z);
    x.(n - 1 - i) <- xm +. (xl *. z);
    w.(i) <- 2.0 *. xl /. ((1.0 -. (z *. z)) *. pp *. pp);
    w.(n - 1 - i) <- w.(i)
  done;
  x, w
;;

(** Computes Bickley-Naylor [Ki_3(x)] via precomputed 24-point Gauss-Legendre rule. *)
let ki3_eval ~(cos_u : float array) ~(w_cos2 : float array) (x : float) : float =
  if x <= 0.0
  then 0.25 *. Float.pi
  else (
    let n = Array.length cos_u in
    let mutable s = 0.0 in
    for k = 0 to n - 1 do
      s <- s +. (w_cos2.(k) *. Float.exp (-.x /. cos_u.(k)))
    done;
    s)
;;

(* - collision probability matrix section - *)

(** Computes the 2D annular cylinder collision probability matrix [P_ij] and escape
    probabilities [P_esc] with exact reciprocity [V_i Sigma_i P_ij = V_j Sigma_j P_ji] and
    conservation [sum_j P_ij + P_esc_i = 1] using full-chord Gauss-Legendre Bickley [Ki_3]
    integration and white outer boundary albedo [dancoff]. *)
let annular_collision_probabilities
  ~(radii_cm : float array)
  ~(sigma_t_cm_inv : float array)
  ~(dancoff : float)
  : float array * float array * float array * float * float
  =
  let n = Array.length radii_cm in
  if n = 0
  then [||], [||], [||], 0.0, 0.0
  else (
    let r_in_arr = Array.init n (fun i -> if i = 0 then 0.0 else radii_cm.(i - 1)) in
    let vols =
      Array.init n (fun i ->
        Float.pi *. ((radii_cm.(i) *. radii_cm.(i)) -. (r_in_arr.(i) *. r_in_arr.(i))))
    in
    let r_max = radii_cm.(n - 1) in
    let ux, uw = gauss_legendre ~n:24 ~a:0.0 ~b:(0.5 *. Float.pi) in
    let cos_u = Array.map Float.cos ux in
    let w_cos2 = Array.mapi (fun k w -> w *. cos_u.(k) *. cos_u.(k)) uw in
    let ki3_0 = 0.25 *. Float.pi in
    let t_mat = Array.make (n * n) 0.0 in
    let s_esc = Array.make n 0.0 in
    let n_y = 24 in
    let max_m = (2 * n) - 1 in
    let seg_r = Array.make max_m 0 in
    let seg_tau = Array.make max_m 0.0 in
    let pref_tau = Array.make (max_m + 1) 0.0 in
    let sig_pos = Array.init n (fun i -> Float.max 1e-12 sigma_t_cm_inv.(i)) in
    (* Integrate impact parameter y over every radial subinterval [r_in(k), r_out(k)]. *)
    for k = 0 to n - 1 do
      let ys, wy = gauss_legendre ~n:n_y ~a:r_in_arr.(k) ~b:radii_cm.(k) in
      let m = (2 * (n - 1 - k)) + 1 in
      for iy = 0 to n_y - 1 do
        let y = ys.(iy) in
        let w = wy.(iy) in
        let y2 = y *. y in
        let mutable pos = 0 in
        for j = n - 1 downto k + 1 do
          let h_out = Float.sqrt (Float.max 0.0 ((radii_cm.(j) *. radii_cm.(j)) -. y2)) in
          let h_in = Float.sqrt (Float.max 0.0 ((r_in_arr.(j) *. r_in_arr.(j)) -. y2)) in
          seg_r.(pos) <- j;
          seg_tau.(pos) <- sig_pos.(j) *. (h_out -. h_in);
          pos <- pos + 1
        done;
        let h_k = Float.sqrt (Float.max 0.0 ((radii_cm.(k) *. radii_cm.(k)) -. y2)) in
        seg_r.(pos) <- k;
        seg_tau.(pos) <- sig_pos.(k) *. (2.0 *. h_k);
        pos <- pos + 1;
        for j = k + 1 to n - 1 do
          let h_out = Float.sqrt (Float.max 0.0 ((radii_cm.(j) *. radii_cm.(j)) -. y2)) in
          let h_in = Float.sqrt (Float.max 0.0 ((r_in_arr.(j) *. r_in_arr.(j)) -. y2)) in
          seg_r.(pos) <- j;
          seg_tau.(pos) <- sig_pos.(j) *. (h_out -. h_in);
          pos <- pos + 1
        done;
        pref_tau.(0) <- 0.0;
        for a = 0 to m - 1 do
          pref_tau.(a + 1) <- pref_tau.(a) +. seg_tau.(a)
        done;
        let tau_tot = pref_tau.(m) in
        for a = 0 to m - 1 do
          let ra = seg_r.(a) in
          let tau_a = seg_tau.(a) in
          let ki_a = ki3_eval ~cos_u ~w_cos2 tau_a in
          (* Self-collision inside segment a: 2 * w * (tau_a - (Ki_3(0) - Ki_3(tau_a))) *)
          let self_c = 2.0 *. w *. (tau_a -. (ki3_0 -. ki_a)) in
          t_mat.((ra * n) + ra) <- t_mat.((ra * n) + ra) +. self_c;
          (* Surface escape from segment a to left end (tau_L) and right end (tau_R). *)
          let tau_l = pref_tau.(a) in
          let tau_r = tau_tot -. pref_tau.(a + 1) in
          let esc_l =
            ki3_eval ~cos_u ~w_cos2 tau_l -. ki3_eval ~cos_u ~w_cos2 (tau_l +. tau_a)
          in
          let esc_r =
            ki3_eval ~cos_u ~w_cos2 tau_r -. ki3_eval ~cos_u ~w_cos2 (tau_r +. tau_a)
          in
          s_esc.(ra) <- s_esc.(ra) +. (w *. (esc_l +. esc_r));
          (* Transmission between distinct ordered segments a < b. *)
          for b = a + 1 to m - 1 do
            let rb = seg_r.(b) in
            let tau_b = seg_tau.(b) in
            let tau_ab = pref_tau.(b) -. pref_tau.(a + 1) in
            let c_ab =
              w
              *. (ki3_eval ~cos_u ~w_cos2 tau_ab
                  -. ki3_eval ~cos_u ~w_cos2 (tau_ab +. tau_a)
                  -. ki3_eval ~cos_u ~w_cos2 (tau_ab +. tau_b)
                  +. ki3_eval ~cos_u ~w_cos2 (tau_ab +. tau_a +. tau_b))
            in
            t_mat.((ra * n) + rb) <- t_mat.((ra * n) + rb) +. c_ab;
            t_mat.((rb * n) + ra) <- t_mat.((rb * n) + ra) +. c_ab
          done
        done
      done
    done;
    (* Apply white-boundary reflection with albedo beta = clamp(dancoff, 0.0, 1.0). *)
    let beta = Float.min 1.0 (Float.max 0.0 dancoff) in
    let b_surf = Float.max 1e-30 (0.5 *. Float.pi *. r_max) in
    let esc_sum = Array.fold_left ( +. ) 0.0 s_esc in
    let p_ss = Float.max 0.0 (1.0 -. (esc_sum /. b_surf)) in
    let denom_ref = Float.max 1e-12 (1.0 -. (beta *. p_ss)) in
    let t_tot = Array.make (n * n) 0.0 in
    let t_esc = Array.make n 0.0 in
    let v_sig_eff = Array.make n 0.0 in
    for i = 0 to n - 1 do
      let mutable row_t = 0.0 in
      for j = 0 to n - 1 do
        let refl = beta /. denom_ref *. (s_esc.(i) *. s_esc.(j) /. b_surf) in
        let v = Float.max 0.0 (t_mat.((i * n) + j) +. refl) in
        t_tot.((i * n) + j) <- v;
        row_t <- row_t +. v
      done;
      let ei = Float.max 0.0 ((1.0 -. beta) /. denom_ref *. s_esc.(i)) in
      t_esc.(i) <- ei;
      v_sig_eff.(i) <- Float.max 1e-30 (row_t +. ei)
    done;
    let p_ij = Array.make (n * n) 0.0 in
    let p_esc = Array.make n 0.0 in
    let mutable max_row_err = 0.0 in
    let mutable max_rec_err = 0.0 in
    for i = 0 to n - 1 do
      let inv_vs = 1.0 /. v_sig_eff.(i) in
      let mutable rs = 0.0 in
      for j = 0 to n - 1 do
        let pij = t_tot.((i * n) + j) *. inv_vs in
        p_ij.((i * n) + j) <- pij;
        rs <- rs +. pij
      done;
      let ei = t_esc.(i) *. inv_vs in
      p_esc.(i) <- ei;
      let re = Float.abs (rs +. ei -. 1.0) in
      if re > max_row_err then max_row_err <- re
    done;
    for i = 0 to n - 1 do
      for j = i + 1 to n - 1 do
        let lhs = v_sig_eff.(i) *. p_ij.((i * n) + j) in
        let rhs = v_sig_eff.(j) *. p_ij.((j * n) + i) in
        let scale = Float.max 1e-30 (Float.max (Float.abs lhs) (Float.abs rhs)) in
        let err = Float.abs (lhs -. rhs) /. scale in
        if err > max_rec_err then max_rec_err <- err
      done
    done;
    p_ij, p_esc, vols, max_rec_err, max_row_err)
;;

(* - tone method section - *)

(** Solves Tone's method heterogeneous background cross-section per annular ring [i] and
    nuclide [m]:
    [sigma0_{i,m} = (sum_j P_{ij} sum_{k != m in j} N_{k,j} sigma_{t,k,j} + P_esc_i Sigma_{t,i}) / sum_j P_{ij} N_{m,j}]
    using the supplied Bondarenko [f_total(ring, zai, sigma0)] callback. *)
let solve_tone_pincell
  ~(rings : pin_ring array)
  ~(dancoff : float)
  ~(f_total : ring:int -> zai:int -> sigma0_b:float -> float)
  ?(max_iters = 24)
  ?(tol_rel = 1e-5)
  ()
  : tone_result
  =
  let n = Array.length rings in
  if n = 0
  then
    { p_ij = [||]
    ; p_esc = [||]
    ; volumes_cm2 = [||]
    ; sigma0_by_ring_nuclide = [||]
    ; max_reciprocity_err = 0.0
    ; max_row_sum_err = 0.0
    ; iterations = 0
    ; converged = true
    }
  else (
    let radii = Array.map (fun r -> r.r_outer_cm) rings in
    let assoc_get key lst = Option.value ~default:0.0 (List.assoc_opt key lst) in
    let sigma0_tbl =
      Array.init n (fun i ->
        List.map (fun (z, _) -> z, 1.0e4) rings.(i).nuclide_densities)
    in
    let ring_sig_t = Array.make n 1e-6 in
    let mutable last_p = [||] in
    let mutable last_esc = [||] in
    let mutable last_vols = [||] in
    let mutable last_rec = 0.0 in
    let mutable last_row = 0.0 in
    let mutable iter = 0 in
    let mutable converged = false in
    while iter < max_iters && not converged do
      for i = 0 to n - 1 do
        let st =
          List.fold_left
            (fun acc (z, n_k) ->
              let s0 = assoc_get z sigma0_tbl.(i) in
              let ft = Float.max 1e-6 (f_total ~ring:i ~zai:z ~sigma0_b:s0) in
              acc +. (n_k *. ft *. assoc_get z rings.(i).sigma_t_by_nuclide))
            0.0
            rings.(i).nuclide_densities
        in
        ring_sig_t.(i) <- Float.max 1e-9 st
      done;
      let p_ij, p_esc, vols, rec_err, row_err =
        annular_collision_probabilities
          ~radii_cm:radii
          ~sigma_t_cm_inv:ring_sig_t
          ~dancoff
      in
      last_p <- p_ij;
      last_esc <- p_esc;
      last_vols <- vols;
      last_rec <- rec_err;
      last_row <- row_err;
      let next_tbl =
        Array.init n (fun i ->
          List.map
            (fun (m_zai, _) ->
              let mutable num = p_esc.(i) *. ring_sig_t.(i) in
              let mutable den = 0.0 in
              for j = 0 to n - 1 do
                let pij = p_ij.((i * n) + j) in
                let st_other, den_j =
                  List.fold_left
                    (fun (acc_s, acc_d) (z, n_k) ->
                      if z = m_zai
                      then acc_s, acc_d +. (pij *. n_k)
                      else (
                        let s0 = assoc_get z sigma0_tbl.(j) in
                        let ft = Float.max 1e-6 (f_total ~ring:j ~zai:z ~sigma0_b:s0) in
                        ( acc_s +. (n_k *. ft *. assoc_get z rings.(j).sigma_t_by_nuclide)
                        , acc_d )))
                    (0.0, 0.0)
                    rings.(j).nuclide_densities
                in
                den <- den +. den_j;
                num <- num +. (pij *. st_other)
              done;
              let s0_new = if den > 1e-30 then Float.max 1e-3 (num /. den) else 1.0e10 in
              m_zai, s0_new)
            rings.(i).nuclide_densities)
      in
      let mutable max_rel = 0.0 in
      for i = 0 to n - 1 do
        let rel_i =
          List.fold_left
            (fun acc (m_zai, s0_new) ->
              let s0_old = assoc_get m_zai sigma0_tbl.(i) in
              let rel =
                Float.abs (s0_new -. s0_old) /. Float.max 1e-12 (Float.abs s0_new)
              in
              Float.max acc rel)
            0.0
            next_tbl.(i)
        in
        if rel_i > max_rel then max_rel <- rel_i;
        sigma0_tbl.(i) <- next_tbl.(i)
      done;
      if max_rel < tol_rel then converged <- true;
      iter <- iter + 1
    done;
    { p_ij = last_p
    ; p_esc = last_esc
    ; volumes_cm2 = last_vols
    ; sigma0_by_ring_nuclide = Array.mapi (fun i lst -> i, lst) sigma0_tbl
    ; max_reciprocity_err = last_rec
    ; max_row_sum_err = last_row
    ; iterations = iter
    ; converged
    })
;;
