(* SPDX-License-Identifier: MIT *)

(** Generalized linear least-squares (GLLS / Bayesian assimilation) posterior covariance
    updater. *)

open Atome_units
open Atome_error.Covariance
module F = Stdlib_upstream_compatible.Float_u

(* - types section - *)

type update_result =
  { c_post : float array
  ; factor : float array
  ; delta_x : float array
  ; innovation_cond_diag_ratio : float
  ; clip_frobenius_rel : float
  ; n_negative : int
  ; min_eigenvalue : float
  ; factor_cholesky : bool
  ; llt_max_abs_err : float
  }

type nuclide_update =
  { cov : Types.nuclide_covariance
  ; delta_x : float array
  ; innovation_cond_diag_ratio : float
  ; n_negative : int
  ; min_eigenvalue : float
  ; factor_cholesky : bool
  ; llt_max_abs_err : float
  }

(* - internal helpers section - *)

let check_finite_array ~path ~zai arr =
  if Checks.all_finite arr
  then Ok ()
  else Error (Non_finite_cov_block { path; zai; mt1 = 0; mt2 = 0 })
;;

let check_shape ~zai ~got ~expected =
  if got = expected
  then Ok ()
  else Error (Attach_cov_group_mismatch { zai; got; expected })
;;

(** Computes [W = S * C_prior] where [S] is [m x n] and [C_prior] is [n x n], both
    row-major. *)
let matmul_mn_nn (s : float array) (c : float array) m n =
  let w = Array.make (m * n) 0.0 in
  for i = 0 to m - 1 do
    let ri = i * n in
    for j = 0 to n - 1 do
      let mutable acc = F.of_float 0.0 in
      for k = 0 to n - 1 do
        acc <- F.add acc (F.mul (F.of_float s.(ri + k)) (F.of_float c.((k * n) + j)))
      done;
      w.(ri + j) <- F.to_float acc
    done
  done;
  w
;;

(** Computes symmetric innovation matrix [V = 0.5 * (A + A^T)] where [A = W * S^T + C_exp]
    ([m x m]). *)
let build_innovation (w : float array) (s : float array) (c_exp : float array) m n =
  let v = Array.make (m * m) 0.0 in
  for i = 0 to m - 1 do
    let ri = i * n in
    let vi = i * m in
    for j = i to m - 1 do
      let rj = j * n in
      let mutable acc = F.of_float 0.0 in
      for k = 0 to n - 1 do
        acc <- F.add acc (F.mul (F.of_float w.(ri + k)) (F.of_float s.(rj + k)))
      done;
      let sym_exp = 0.5 *. (c_exp.(vi + j) +. c_exp.((j * m) + i)) in
      let entry = F.to_float acc +. sym_exp in
      v.(vi + j) <- entry;
      v.((j * m) + i) <- entry
    done
  done;
  v
;;

(** Strict SPD Cholesky factorization [V = L L^T] with fail-closed pivot check. Returns
    [(L, cond_diag_ratio)] on success. *)
let cholesky_spd ~zai ~rel_pivot_tol (v : float array) m =
  if not (Checks.all_finite v)
  then
    Error
      (Non_finite_cov_block { path = "posterior_cov:innovation"; zai; mt1 = 0; mt2 = 0 })
  else (
    let mutable max_diag = 0.0 in
    for i = 0 to m - 1 do
      let d = v.((i * m) + i) in
      if d > max_diag then max_diag <- d
    done;
    if (not (Float.is_finite max_diag)) || max_diag <= 0.0
    then
      Error
        (Negative_relative_variance
           { zai
           ; variance = F.of_float max_diag
           ; mt = 0
           ; group = 0
           ; max_diag = F.of_float 0.0
           })
    else (
      let tol = rel_pivot_tol *. max_diag in
      let l = Array.make (m * m) 0.0 in
      let mutable min_pivot = Float.infinity in
      let mutable failed = None in
      let mutable j = 0 in
      while j < m && Option.is_none failed do
        let rj = j * m in
        let mutable d = v.(rj + j) in
        for k = 0 to j - 1 do
          let x = l.(rj + k) in
          d <- d -. (x *. x)
        done;
        if (not (Float.is_finite d)) || d <= tol
        then
          failed
          <- Some
               (Negative_relative_variance
                  { zai
                  ; variance = F.of_float d
                  ; mt = 0
                  ; group = j
                  ; max_diag = F.of_float max_diag
                  })
        else (
          let ljj = Float.sqrt d in
          if ljj < min_pivot then min_pivot <- ljj;
          l.(rj + j) <- ljj;
          for i = j + 1 to m - 1 do
            let ri = i * m in
            let mutable s = v.(ri + j) in
            for k = 0 to j - 1 do
              s <- s -. (l.(ri + k) *. l.(rj + k))
            done;
            l.(ri + j) <- s /. ljj
          done);
        j <- j + 1
      done;
      match failed with
      | Some err -> Error err
      | None ->
        let cond_ratio = max_diag /. (min_pivot *. min_pivot) in
        Ok (l, cond_ratio)))
;;

(** Solves [(L L^T) x = b] into preallocated [z] and [x] using lower-triangular [L]
    ([m x m]). *)
let[@zero_alloc] solve_cholesky_into
  (l : float array)
  (b : float array)
  (z : float array)
  (x : float array)
  m
  =
  for i = 0 to m - 1 do
    let ri = i * m in
    let mutable s = F.of_float b.(i) in
    for k = 0 to i - 1 do
      s <- F.sub s (F.mul (F.of_float l.(ri + k)) (F.of_float z.(k)))
    done;
    z.(i) <- F.to_float (F.div s (F.of_float l.(ri + i)))
  done;
  for i = m - 1 downto 0 do
    let mutable s = F.of_float z.(i) in
    for k = i + 1 to m - 1 do
      s <- F.sub s (F.mul (F.of_float l.((k * m) + i)) (F.of_float x.(k)))
    done;
    x.(i) <- F.to_float (F.div s (F.of_float l.((i * m) + i)))
  done
;;

(** Solves [(L L^T) x = b] using lower-triangular [L] ([m x m]). *)
let solve_cholesky_vec (l : float array) (b : float array) m =
  let z = Array.make m 0.0 in
  let x = Array.make m 0.0 in
  solve_cholesky_into l b z x m;
  x
;;

(** Solves [L Z = W] and [L^T X = Z] where [W] is [m x n], returning [X = V^{-1} W].
    Reuses scratch vectors [col_b], [z], [col_x] across all [n] columns. *)
let solve_cholesky_matrix (l : float array) (w : float array) m n =
  let x = Array.make (m * n) 0.0 in
  let col_b = Array.make m 0.0 in
  let z = Array.make m 0.0 in
  let col_x = Array.make m 0.0 in
  for j = 0 to n - 1 do
    for i = 0 to m - 1 do
      col_b.(i) <- w.((i * n) + j)
    done;
    solve_cholesky_into l col_b z col_x m;
    for i = 0 to m - 1 do
      x.((i * n) + j) <- col_x.(i)
    done
  done;
  x
;;

let assimilate_matrix_with_zai
  ~zai
  ?(rel_pivot_tol = 1e-12)
  ~(c_prior : float array)
  ~(sensitivity : float array)
  ~(c_exp : float array)
  ?residual
  ~n_params
  ~n_exp
  ()
  =
  if n_params <= 0
  then Error (Attach_cov_group_mismatch { zai; got = n_params; expected = 1 })
  else if n_exp <= 0
  then Error (Attach_cov_group_mismatch { zai; got = n_exp; expected = 1 })
  else if (not (Float.is_finite rel_pivot_tol)) || rel_pivot_tol < 0.0
  then
    Error
      (Negative_relative_variance
         { zai
         ; variance = F.of_float rel_pivot_tol
         ; mt = 0
         ; group = 0
         ; max_diag = F.of_float 0.0
         })
  else (
    match
      check_shape ~zai ~got:(Array.length c_prior) ~expected:(n_params * n_params)
    with
    | Error _ as e -> e
    | Ok () ->
      (match
         check_shape ~zai ~got:(Array.length sensitivity) ~expected:(n_exp * n_params)
       with
       | Error _ as e -> e
       | Ok () ->
         (match check_shape ~zai ~got:(Array.length c_exp) ~expected:(n_exp * n_exp) with
          | Error _ as e -> e
          | Ok () ->
            let residual_check =
              match residual with
              | None -> Ok ()
              | Some y ->
                (match check_shape ~zai ~got:(Array.length y) ~expected:n_exp with
                 | Error _ as e -> e
                 | Ok () -> check_finite_array ~path:"posterior_cov:residual" ~zai y)
            in
            (match residual_check with
             | Error _ as e -> e
             | Ok () ->
               (match check_finite_array ~path:"posterior_cov:c_prior" ~zai c_prior with
                | Error _ as e -> e
                | Ok () ->
                  (match
                     check_finite_array ~path:"posterior_cov:sensitivity" ~zai sensitivity
                   with
                   | Error _ as e -> e
                   | Ok () ->
                     (match check_finite_array ~path:"posterior_cov:c_exp" ~zai c_exp with
                      | Error _ as e -> e
                      | Ok () ->
                        (* Symmetrize C_prior copy for clean GLLS update. *)
                        let c0 = Array.make (n_params * n_params) 0.0 in
                        for i = 0 to n_params - 1 do
                          let ri = i * n_params in
                          for j = i to n_params - 1 do
                            let v =
                              0.5 *. (c_prior.(ri + j) +. c_prior.((j * n_params) + i))
                            in
                            c0.(ri + j) <- v;
                            c0.((j * n_params) + i) <- v
                          done
                        done;
                        (* W = S * C_prior [M x N] *)
                        let w = matmul_mn_nn sensitivity c0 n_exp n_params in
                        (* V = W * S^T + C_exp [M x M] *)
                        let v = build_innovation w sensitivity c_exp n_exp n_params in
                        (match cholesky_spd ~zai ~rel_pivot_tol v n_exp with
                         | Error _ as e -> e
                         | Ok (l_v, cond_ratio) ->
                           (* X = V^{-1} W  [M x N] *)
                           let x = solve_cholesky_matrix l_v w n_exp n_params in
                           (* C_post_raw = C_prior - W^T X [N x N] *)
                           let c_raw = Array.make (n_params * n_params) 0.0 in
                           for i = 0 to n_params - 1 do
                             let ri = i * n_params in
                             for j = i to n_params - 1 do
                               let mutable delta = F.of_float 0.0 in
                               for k = 0 to n_exp - 1 do
                                 let rk = k * n_params in
                                 delta
                                 <- F.add
                                      delta
                                      (F.mul
                                         (F.of_float w.(rk + i))
                                         (F.of_float x.(rk + j)))
                               done;
                               let entry = c0.(ri + j) -. F.to_float delta in
                               c_raw.(ri + j) <- entry;
                               c_raw.((j * n_params) + i) <- entry
                             done
                           done;
                           (* delta_x = W^T (V^{-1} y)  [N] *)
                           let delta_x =
                             match residual with
                             | None -> [||]
                             | Some y ->
                               let alpha = solve_cholesky_vec l_v y n_exp in
                               let dx = Array.make n_params 0.0 in
                               for j = 0 to n_params - 1 do
                                 let mutable acc = 0.0 in
                                 for k = 0 to n_exp - 1 do
                                   acc <- acc +. (w.((k * n_params) + j) *. alpha.(k))
                                 done;
                                 dx.(j) <- acc
                               done;
                               dx
                           in
                           if not (Checks.all_finite delta_x)
                           then
                             Error
                               (Non_finite_cov_block
                                  { path = "posterior_cov:delta_x"
                                  ; zai
                                  ; mt1 = 0
                                  ; mt2 = 0
                                  })
                           else (
                             match Covariance.psd_clip c_raw n_params with
                             | Error _ as e -> e
                             | Ok cl ->
                               let fac = Covariance.factor_of_clip cl n_params in
                               let max_diag =
                                 Covariance.max_diagonal cl.clipped n_params
                               in
                               if not (fac.llt_max_abs_err <= 1e-10 *. max_diag)
                               then
                                 Error
                                   (Factor_residual_too_large
                                      { zai
                                      ; max_err = F.of_float fac.llt_max_abs_err
                                      ; max_diag = F.of_float max_diag
                                      })
                               else
                                 Ok
                                   { c_post = cl.clipped
                                   ; factor = fac.l
                                   ; delta_x
                                   ; innovation_cond_diag_ratio = cond_ratio
                                   ; clip_frobenius_rel = cl.frobenius_rel
                                   ; n_negative = cl.n_negative
                                   ; min_eigenvalue = cl.min_eigenvalue
                                   ; factor_cholesky = fac.cholesky
                                   ; llt_max_abs_err = fac.llt_max_abs_err
                                   })))))))))
;;

(* - functions section - *)

let assimilate_matrix
  ?rel_pivot_tol
  ~c_prior
  ~sensitivity
  ~c_exp
  ?residual
  ~n_params
  ~n_exp
  ()
  =
  assimilate_matrix_with_zai
    ~zai:0
    ?rel_pivot_tol
    ~c_prior
    ~sensitivity
    ~c_exp
    ?residual
    ~n_params
    ~n_exp
    ()
;;

let assimilate_nuclide
  ?rel_pivot_tol
  ~(prior : Types.nuclide_covariance)
  ~sensitivity
  ~c_exp
  ?residual
  ~n_exp
  ()
  =
  let zai = Nuclide_id.to_int prior.zai in
  let n_params = Array.length prior.reactions * prior.n_groups in
  if Array.length prior.reactions = 0 || prior.n_groups <= 0
  then Error (Attach_cov_group_mismatch { zai; got = n_params; expected = 1 })
  else (
    match
      assimilate_matrix_with_zai
        ~zai
        ?rel_pivot_tol
        ~c_prior:prior.rel_cov
        ~sensitivity
        ~c_exp
        ?residual
        ~n_params
        ~n_exp
        ()
    with
    | Error _ as e -> e
    | Ok r ->
      let cov : Types.nuclide_covariance =
        { zai = prior.zai
        ; reactions = Array.copy prior.reactions
        ; n_groups = prior.n_groups
        ; rel_cov = r.c_post
        ; factor = r.factor
        ; clip_frobenius_rel = r.clip_frobenius_rel
        }
      in
      Ok
        { cov
        ; delta_x = r.delta_x
        ; innovation_cond_diag_ratio = r.innovation_cond_diag_ratio
        ; n_negative = r.n_negative
        ; min_eigenvalue = r.min_eigenvalue
        ; factor_cholesky = r.factor_cholesky
        ; llt_max_abs_err = r.llt_max_abs_err
        })
;;

let apply_posterior_to_bundle
  ~(bundle : Types.bundle)
  ~(posterior : Types.nuclide_covariance)
  =
  let zai_i = Nuclide_id.to_int posterior.zai in
  let expected_groups = Array.length bundle.meta.energy_bounds_ev - 1 in
  let has_nuclide =
    Array.exists
      (fun (n : Types.nuclide_data) -> Nuclide_id.to_int n.zai = zai_i)
      bundle.nuclides
  in
  if not has_nuclide
  then Error (Attach_unknown_zai zai_i)
  else if posterior.n_groups <> expected_groups
  then
    Error
      (Attach_cov_group_mismatch
         { zai = zai_i; got = posterior.n_groups; expected = expected_groups })
  else (
    let n = Array.length posterior.reactions * posterior.n_groups in
    if Array.length posterior.reactions = 0
    then Error (Attach_cov_group_mismatch { zai = zai_i; got = 0; expected = 1 })
    else if Array.length posterior.rel_cov <> n * n
    then
      Error
        (Attach_cov_group_mismatch
           { zai = zai_i; got = Array.length posterior.rel_cov; expected = n * n })
    else if Array.length posterior.factor <> n * n
    then
      Error
        (Attach_cov_group_mismatch
           { zai = zai_i; got = Array.length posterior.factor; expected = n * n })
    else (
      let existing = bundle.covariances in
      let len = Array.length existing in
      let mutable found_idx = -1 in
      for i = 0 to len - 1 do
        if Nuclide_id.to_int existing.(i).zai = zai_i then found_idx <- i
      done;
      let updated =
        if found_idx >= 0
        then (
          let copy = Array.copy existing in
          copy.(found_idx) <- posterior;
          copy)
        else (
          let out = Array.make (len + 1) posterior in
          let mutable inserted = false in
          let mutable dst = 0 in
          for i = 0 to len - 1 do
            let e = existing.(i) in
            if (not inserted) && zai_i < Nuclide_id.to_int e.zai
            then (
              out.(dst) <- posterior;
              dst <- dst + 1;
              inserted <- true);
            out.(dst) <- e;
            dst <- dst + 1
          done;
          if not inserted then out.(dst) <- posterior;
          out)
      in
      Ok { bundle with covariances = updated }))
;;
