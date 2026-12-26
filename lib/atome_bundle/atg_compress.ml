(* SPDX-License-Identifier: MIT *)

(** Arithmetic Tensor Geometry (ATG) 4D Bondarenko [(rx, T, sigma0, g)] TT-SVD compression
    with exact L2-optimal PAV [sigma0] monotonicity projection and hard [0.85x] anti-bloat
    gating.

    Implementation notes:
    - [svd_thin] and [bipartition_svs_4d] form the smaller Gram matrix ([A A^T] when
      [m <= n], else [A^T A]) in a flat contiguous row-major [float array] and run
      in-place cyclic Jacobi sweeps ([jacobi_sym_eigen_inplace] /
      [jacobi_sym_eigen_evals_inplace]) using unboxed [Float_u] ([float#]) Givens
      rotations and [let mutable] accumulators.
    - Eigenvalue sorting uses in-place insertion sort with zero tuple allocation. *)

open Atome_units
module F = Stdlib_upstream_compatible.Float_u

(* - constants section - *)

let anti_bloat_ratio_cap = 0.85
let jacobi_max_sweeps = 60
let jacobi_rel_tol = 1.0e-13

(* - types section - *)

type bondarenko_atg_report =
  { zai : int
  ; rel_eps : float
  ; dims : int array
  ; best_perm : int array
  ; ranks : int array
  ; dense_params : int
  ; compressed_params : int
  ; compression_ratio : float
  ; accepted : bool
  ; max_rel_err : float
  ; mono_violations : int
  }

type bondarenko_atg_compressed =
  | Tt of
      { cores : float array * float array * float array * float array
      ; ranks : int array
      ; perm : int array
      ; dims : int array
      ; report : bondarenko_atg_report
      }
  | Dense_fallback of
      { data : float array
      ; report : bondarenko_atg_report
      }

type bundle_atg_report =
  { library_id : string
  ; bondarenko : bondarenko_atg_report list
  }

(* - internal helpers section - *)

let[@zero_alloc] l2_norm_u (v : float array) : float# =
  let mutable s = #0.0 in
  for i = 0 to Array.length v - 1 do
    let x = F.of_float v.(i) in
    s <- F.add s (F.mul x x)
  done;
  F.sqrt s
;;

let l2_norm v = F.to_float (l2_norm_u v)

let[@zero_alloc] jacobi_sym_eigen_evals_core (a : float array) n (evals : float array) =
  let mutable scale = 1.0e-30 in
  for i = 0 to Array.length a - 1 do
    let av = Float.abs a.(i) in
    if av > scale then scale <- av
  done;
  let tol = jacobi_rel_tol *. scale in
  let mutable sweep = 0 in
  let mutable converged = false in
  while sweep < jacobi_max_sweeps && not converged do
    sweep <- sweep + 1;
    let mutable max_off = 0.0 in
    for p = 0 to n - 1 do
      let rp = p * n in
      for q = p + 1 to n - 1 do
        let av = Float.abs a.(rp + q) in
        if av > max_off then max_off <- av
      done
    done;
    if max_off <= tol
    then converged <- true
    else
      for p = 0 to n - 1 do
        let rp = p * n in
        for q = p + 1 to n - 1 do
          let apq = a.(rp + q) in
          if Float.abs apq > tol
          then (
            let rq = q * n in
            let app = a.(rp + p) in
            let aqq = a.(rq + q) in
            let tau = (aqq -. app) /. (2.0 *. apq) in
            let h_tau = Float.hypot tau 1.0 in
            let t =
              if tau >= 0.0 then 1.0 /. (tau +. h_tau) else -1.0 /. (-.tau +. h_tau)
            in
            let c = 1.0 /. Float.hypot t 1.0 in
            let s = t *. c in
            a.(rp + p) <- app -. (t *. apq);
            a.(rq + q) <- aqq +. (t *. apq);
            a.(rp + q) <- 0.0;
            a.(rq + p) <- 0.0;
            let cu = F.of_float c in
            let su = F.of_float s in
            for r = 0 to n - 1 do
              if r <> p && r <> q
              then (
                let rr = r * n in
                let arp = F.of_float a.(rr + p) in
                let arq = F.of_float a.(rr + q) in
                let np = F.to_float (F.sub (F.mul cu arp) (F.mul su arq)) in
                let nq = F.to_float (F.add (F.mul su arp) (F.mul cu arq)) in
                a.(rr + p) <- np;
                a.(rp + r) <- np;
                a.(rr + q) <- nq;
                a.(rq + r) <- nq)
            done)
        done
      done
  done;
  for i = 0 to n - 1 do
    evals.(i) <- Float.max 0.0 a.((i * n) + i)
  done;
  (* Insertion sort descending — zero tuple allocations. *)
  for i = 1 to n - 1 do
    let key = evals.(i) in
    let mutable j = i - 1 in
    while j >= 0 && evals.(j) < key do
      evals.(j + 1) <- evals.(j);
      j <- j - 1
    done;
    evals.(j + 1) <- key
  done
;;

let jacobi_sym_eigen_evals_inplace (a : float array) n =
  let evals = Array.make n 0.0 in
  jacobi_sym_eigen_evals_core a n evals;
  evals
;;

let[@zero_alloc] jacobi_sym_eigen_core
  (a : float array)
  (v : float array)
  (order : int array)
  (diag : float array)
  (evals : float array)
  (evecs : float array)
  n
  =
  for i = 0 to n - 1 do
    v.((i * n) + i) <- 1.0
  done;
  let mutable scale = 1.0e-30 in
  for i = 0 to Array.length a - 1 do
    let av = Float.abs a.(i) in
    if av > scale then scale <- av
  done;
  let tol = jacobi_rel_tol *. scale in
  let mutable sweep = 0 in
  let mutable converged = false in
  while sweep < jacobi_max_sweeps && not converged do
    sweep <- sweep + 1;
    let mutable max_off = 0.0 in
    for p = 0 to n - 1 do
      let rp = p * n in
      for q = p + 1 to n - 1 do
        let av = Float.abs a.(rp + q) in
        if av > max_off then max_off <- av
      done
    done;
    if max_off <= tol
    then converged <- true
    else
      for p = 0 to n - 1 do
        let rp = p * n in
        for q = p + 1 to n - 1 do
          let apq = a.(rp + q) in
          if Float.abs apq > tol
          then (
            let rq = q * n in
            let app = a.(rp + p) in
            let aqq = a.(rq + q) in
            let tau = (aqq -. app) /. (2.0 *. apq) in
            let h_tau = Float.hypot tau 1.0 in
            let t =
              if tau >= 0.0 then 1.0 /. (tau +. h_tau) else -1.0 /. (-.tau +. h_tau)
            in
            let c = 1.0 /. Float.hypot t 1.0 in
            let s = t *. c in
            a.(rp + p) <- app -. (t *. apq);
            a.(rq + q) <- aqq +. (t *. apq);
            a.(rp + q) <- 0.0;
            a.(rq + p) <- 0.0;
            let cu = F.of_float c in
            let su = F.of_float s in
            for r = 0 to n - 1 do
              if r <> p && r <> q
              then (
                let rr = r * n in
                let arp = F.of_float a.(rr + p) in
                let arq = F.of_float a.(rr + q) in
                let np = F.to_float (F.sub (F.mul cu arp) (F.mul su arq)) in
                let nq = F.to_float (F.add (F.mul su arp) (F.mul cu arq)) in
                a.(rr + p) <- np;
                a.(rp + r) <- np;
                a.(rr + q) <- nq;
                a.(rq + r) <- nq)
            done;
            for r = 0 to n - 1 do
              let rr = r * n in
              let vrp = F.of_float v.(rr + p) in
              let vrq = F.of_float v.(rr + q) in
              v.(rr + p) <- F.to_float (F.sub (F.mul cu vrp) (F.mul su vrq));
              v.(rr + q) <- F.to_float (F.add (F.mul su vrp) (F.mul cu vrq))
            done)
        done
      done
  done;
  (* Insertion sort descending by eigenvalue — zero tuple allocations. *)
  for i = 0 to n - 1 do
    order.(i) <- i;
    diag.(i) <- a.((i * n) + i)
  done;
  for i = 1 to n - 1 do
    let key_v = diag.(i) in
    let key_i = order.(i) in
    let mutable j = i - 1 in
    while j >= 0 && diag.(j) < key_v do
      diag.(j + 1) <- diag.(j);
      order.(j + 1) <- order.(j);
      j <- j - 1
    done;
    diag.(j + 1) <- key_v;
    order.(j + 1) <- key_i
  done;
  for i = 0 to n - 1 do
    evals.(i) <- Float.max 0.0 diag.(i)
  done;
  for col_new = 0 to n - 1 do
    let col_old = order.(col_new) in
    for row = 0 to n - 1 do
      evecs.((row * n) + col_new) <- v.((row * n) + col_old)
    done
  done
;;

let jacobi_sym_eigen_inplace (a : float array) n =
  let v = Array.make (n * n) 0.0 in
  let order = Array.make n 0 in
  let diag = Array.make n 0.0 in
  let evals = Array.make n 0.0 in
  let evecs = Array.make (n * n) 0.0 in
  jacobi_sym_eigen_core a v order diag evals evecs n;
  evals, evecs
;;

let jacobi_sym_eigen a_in n = jacobi_sym_eigen_inplace (Array.copy a_in) n

let svd_thin a ~m ~n =
  let k = Int.min m n in
  if m <= n
  then (
    let gram = Array.make (m * m) 0.0 in
    for i = 0 to m - 1 do
      let ri = i * n in
      for j = i to m - 1 do
        let rj = j * n in
        let mutable sum = #0.0 in
        for c = 0 to n - 1 do
          sum <- F.add sum (F.mul (F.of_float a.(ri + c)) (F.of_float a.(rj + c)))
        done;
        let v = F.to_float sum in
        gram.((i * m) + j) <- v;
        gram.((j * m) + i) <- v
      done
    done;
    let evals, u = jacobi_sym_eigen_inplace gram m in
    let s = Array.make k 0.0 in
    for r = 0 to k - 1 do
      s.(r) <- Float.sqrt evals.(r)
    done;
    let s_floor = 1.0e-15 *. Float.max s.(0) 1.0e-30 in
    let vt = Array.make (k * n) 0.0 in
    for r = 0 to k - 1 do
      if s.(r) > s_floor
      then (
        let inv_s = 1.0 /. s.(r) in
        let r_off = r * n in
        for c = 0 to n - 1 do
          let mutable sum = #0.0 in
          for i = 0 to m - 1 do
            sum
            <- F.add sum (F.mul (F.of_float u.((i * m) + r)) (F.of_float a.((i * n) + c)))
          done;
          vt.(r_off + c) <- F.to_float sum *. inv_s
        done)
    done;
    u, s, vt, k)
  else (
    let gram = Array.make (n * n) 0.0 in
    for i = 0 to n - 1 do
      for j = i to n - 1 do
        let mutable sum = #0.0 in
        for r = 0 to m - 1 do
          let rr = r * n in
          sum <- F.add sum (F.mul (F.of_float a.(rr + i)) (F.of_float a.(rr + j)))
        done;
        let v = F.to_float sum in
        gram.((i * n) + j) <- v;
        gram.((j * n) + i) <- v
      done
    done;
    let evals, v = jacobi_sym_eigen_inplace gram n in
    let s = Array.make k 0.0 in
    for r = 0 to k - 1 do
      s.(r) <- Float.sqrt evals.(r)
    done;
    let s_floor = 1.0e-15 *. Float.max s.(0) 1.0e-30 in
    let vt = Array.make (k * n) 0.0 in
    let u = Array.make (m * k) 0.0 in
    for r = 0 to k - 1 do
      let r_off = r * n in
      for c = 0 to n - 1 do
        vt.(r_off + c) <- v.((c * n) + r)
      done;
      if s.(r) > s_floor
      then (
        let inv_s = 1.0 /. s.(r) in
        for i = 0 to m - 1 do
          let ri = i * n in
          let mutable sum = #0.0 in
          for c = 0 to n - 1 do
            sum <- F.add sum (F.mul (F.of_float a.(ri + c)) (F.of_float v.((c * n) + r)))
          done;
          u.((i * k) + r) <- F.to_float sum *. inv_s
        done)
    done;
    u, s, vt, k)
;;

let eps_rank sigmas rel_eps =
  let len = Array.length sigmas in
  if len = 0
  then 1
  else (
    let mutable total_sq = 0.0 in
    for i = 0 to len - 1 do
      total_sq <- total_sq +. (sigmas.(i) *. sigmas.(i))
    done;
    let thr_sq = rel_eps *. rel_eps *. total_sq in
    let mutable tail_sq = 0.0 in
    let mutable drop_c = 0 in
    let mutable i = len - 1 in
    let mutable stop = false in
    while i >= 0 && not stop do
      let next = tail_sq +. (sigmas.(i) *. sigmas.(i)) in
      if next <= thr_sq
      then (
        tail_sq <- next;
        drop_c <- drop_c + 1;
        i <- i - 1)
      else stop <- true
    done;
    Int.max 1 (len - drop_c))
;;

let delta_rank sigmas abs_delta =
  let len = Array.length sigmas in
  if len = 0
  then 1
  else (
    let thr_sq = abs_delta *. abs_delta in
    let mutable tail_sq = 0.0 in
    let mutable drop_c = 0 in
    let mutable i = len - 1 in
    let mutable stop = false in
    while i >= 0 && not stop do
      let next = tail_sq +. (sigmas.(i) *. sigmas.(i)) in
      if next <= thr_sq
      then (
        tail_sq <- next;
        drop_c <- drop_c + 1;
        i <- i - 1)
      else stop <- true
    done;
    Int.max 1 (len - drop_c))
;;

let idx4 dims i0 i1 i2 i3 = (((((i0 * dims.(1)) + i1) * dims.(2)) + i2) * dims.(3)) + i3

let bipartition_svs_4d data dims left_modes =
  let d0 = dims.(0) in
  let d1 = dims.(1) in
  let d2 = dims.(2) in
  let d3 = dims.(3) in
  let s3 = 1 in
  let s2 = d3 in
  let s1 = d2 * d3 in
  let s0 = d1 * s1 in
  let left_mask = Array.fold_left (fun acc m -> acc lor (1 lsl m)) 0 left_modes in
  let dims_a = [| d0; d1; d2; d3 |] in
  let strides_a = [| s0; s1; s2; s3 |] in
  let n_l = Array.length left_modes in
  let n_r = 4 - n_l in
  let right_modes = Array.make n_r 0 in
  let mutable rp = 0 in
  for m = 0 to 3 do
    if left_mask land (1 lsl m) = 0
    then (
      right_modes.(rp) <- m;
      rp <- rp + 1)
  done;
  (* Compute flat offset tables for the left and right unfold modes so the Gram matrix
     [A A^T] (when [rows <= cols]) or [A^T A] (when [rows > cols]) is built directly from
     [data] in the exact same summation order as [unfold_4d] + [svd_thin], without
     materializing the full [dense]-sized unfolded matrix, [U], or [V^T]. *)
  let rows =
    let mutable acc = 1 in
    for i = 0 to n_l - 1 do
      acc <- acc * dims_a.(left_modes.(i))
    done;
    acc
  in
  let cols =
    let mutable acc = 1 in
    for i = 0 to n_r - 1 do
      acc <- acc * dims_a.(right_modes.(i))
    done;
    acc
  in
  let fill_offsets modes len =
    let n_m = Array.length modes in
    let offs = Array.make len 0 in
    let idx = Array.make n_m 0 in
    for k = 0 to len - 1 do
      let mutable o = 0 in
      for p = 0 to n_m - 1 do
        o <- o + (idx.(p) * strides_a.(modes.(p)))
      done;
      offs.(k) <- o;
      let mutable p = n_m - 1 in
      let mutable carry = true in
      while p >= 0 && carry do
        let next = idx.(p) + 1 in
        if next < dims_a.(modes.(p))
        then (
          idx.(p) <- next;
          carry <- false)
        else (
          idx.(p) <- 0;
          p <- p - 1)
      done
    done;
    offs
  in
  let row_offs = fill_offsets left_modes rows in
  let col_offs = fill_offsets right_modes cols in
  let evals =
    if rows <= cols
    then (
      let gram = Array.make (rows * rows) 0.0 in
      for i = 0 to rows - 1 do
        let ro_i = row_offs.(i) in
        for j = i to rows - 1 do
          let ro_j = row_offs.(j) in
          let mutable sum = F.of_float 0.0 in
          for c = 0 to cols - 1 do
            let co = col_offs.(c) in
            sum
            <- F.add
                 sum
                 (F.mul (F.of_float data.(ro_i + co)) (F.of_float data.(ro_j + co)))
          done;
          let v = F.to_float sum in
          gram.((i * rows) + j) <- v;
          gram.((j * rows) + i) <- v
        done
      done;
      jacobi_sym_eigen_evals_inplace gram rows)
    else (
      let gram = Array.make (cols * cols) 0.0 in
      for i = 0 to cols - 1 do
        let co_i = col_offs.(i) in
        for j = i to cols - 1 do
          let co_j = col_offs.(j) in
          let mutable sum = F.of_float 0.0 in
          for r = 0 to rows - 1 do
            let ro = row_offs.(r) in
            sum
            <- F.add
                 sum
                 (F.mul (F.of_float data.(ro + co_i)) (F.of_float data.(ro + co_j)))
          done;
          let v = F.to_float sum in
          gram.((i * cols) + j) <- v;
          gram.((j * cols) + i) <- v
        done
      done;
      jacobi_sym_eigen_evals_inplace gram cols)
  in
  for r = 0 to Array.length evals - 1 do
    evals.(r) <- Float.sqrt evals.(r)
  done;
  evals
;;

let bipartition_eps_rank_4d data dims left_modes rel_eps =
  eps_rank (bipartition_svs_4d data dims left_modes) rel_eps
;;

let total_crofton_price_4d data dims rel_eps =
  let masks =
    [| [| 0 |]; [| 1 |]; [| 2 |]; [| 3 |]; [| 0; 1 |]; [| 0; 2 |]; [| 0; 3 |] |]
  in
  let mutable sum = 0.0 in
  for i = 0 to Array.length masks - 1 do
    let r = bipartition_eps_rank_4d data dims masks.(i) rel_eps in
    sum <- sum +. (Float.log (Float.of_int (Int.max 1 r)) /. Float.log 2.0)
  done;
  sum
;;

let mode_mul_4d data dims ~axis mat =
  let dm = dims.(axis) in
  let out = Array.make (Array.length data) 0.0 in
  let idx = Array.make 4 0 in
  let src = Array.make 4 0 in
  for i0 = 0 to dims.(0) - 1 do
    idx.(0) <- i0;
    for i1 = 0 to dims.(1) - 1 do
      idx.(1) <- i1;
      for i2 = 0 to dims.(2) - 1 do
        idx.(2) <- i2;
        for i3 = 0 to dims.(3) - 1 do
          idx.(3) <- i3;
          let row = idx.(axis) in
          src.(0) <- i0;
          src.(1) <- i1;
          src.(2) <- i2;
          src.(3) <- i3;
          let mutable sum = 0.0 in
          for col = 0 to dm - 1 do
            src.(axis) <- col;
            sum
            <- sum
               +. (mat.((row * dm) + col)
                   *. data.(idx4 dims src.(0) src.(1) src.(2) src.(3)))
          done;
          out.(idx4 dims i0 i1 i2 i3) <- sum
        done
      done
    done
  done;
  out
;;

let unique_tt_perms_4d_tbl =
  let mutable out = [] in
  for a = 0 to 3 do
    for b = 0 to 3 do
      if b <> a
      then
        for c = 0 to 3 do
          if c <> a && c <> b
          then (
            let d = 6 - a - b - c in
            if a < d then out <- [| a; b; c; d |] :: out)
        done
    done
  done;
  Array.of_list (List.rev out)
;;

let unique_tt_perms_4d () = unique_tt_perms_4d_tbl
let mask_of_modes modes = Array.fold_left (fun acc m -> acc lor (1 lsl m)) 0 modes

let permute_4d data dims perm =
  let dp0 = dims.(perm.(0)) in
  let dp1 = dims.(perm.(1)) in
  let dp2 = dims.(perm.(2)) in
  let dp3 = dims.(perm.(3)) in
  let dp = [| dp0; dp1; dp2; dp3 |] in
  let s3 = 1 in
  let s2 = dims.(3) in
  let s1 = dims.(2) * s2 in
  let s0 = dims.(1) * s1 in
  let strides = [| s0; s1; s2; s3 |] in
  let st0 = strides.(perm.(0)) in
  let st1 = strides.(perm.(1)) in
  let st2 = strides.(perm.(2)) in
  let st3 = strides.(perm.(3)) in
  let out = Array.make (Array.length data) 0.0 in
  let mutable dst = 0 in
  for i0 = 0 to dp0 - 1 do
    let o0 = i0 * st0 in
    for i1 = 0 to dp1 - 1 do
      let o1 = o0 + (i1 * st1) in
      for i2 = 0 to dp2 - 1 do
        let o2 = o1 + (i2 * st2) in
        for i3 = 0 to dp3 - 1 do
          out.(dst) <- data.(o2 + (i3 * st3));
          dst <- dst + 1
        done
      done
    done
  done;
  out, dp
;;

let tt_svd_4d data dims perm rel_eps =
  let tp, dp = permute_4d data dims perm in
  let delta = rel_eps *. l2_norm tp /. Float.sqrt 3.0 in
  let m0 = dp.(0) in
  let n0 = dp.(1) * dp.(2) * dp.(3) in
  let u0, s0, vt0, k0 = svd_thin tp ~m:m0 ~n:n0 in
  let r1 = delta_rank s0 delta in
  let c0 = Array.make (m0 * r1) 0.0 in
  for row = 0 to m0 - 1 do
    for col = 0 to r1 - 1 do
      c0.((row * r1) + col) <- u0.((row * k0) + col)
    done
  done;
  let rem1 = Array.make (r1 * n0) 0.0 in
  for row = 0 to r1 - 1 do
    for col = 0 to n0 - 1 do
      rem1.((row * n0) + col) <- s0.(row) *. vt0.((row * n0) + col)
    done
  done;
  let m1 = r1 * dp.(1) in
  let n1 = dp.(2) * dp.(3) in
  let u1, s1, vt1, k1 = svd_thin rem1 ~m:m1 ~n:n1 in
  let r2 = delta_rank s1 delta in
  let c1 = Array.make (m1 * r2) 0.0 in
  for row = 0 to m1 - 1 do
    for col = 0 to r2 - 1 do
      c1.((row * r2) + col) <- u1.((row * k1) + col)
    done
  done;
  let rem2 = Array.make (r2 * n1) 0.0 in
  for row = 0 to r2 - 1 do
    for col = 0 to n1 - 1 do
      rem2.((row * n1) + col) <- s1.(row) *. vt1.((row * n1) + col)
    done
  done;
  let m2 = r2 * dp.(2) in
  let n2 = dp.(3) in
  let u2, s2, vt2, k2 = svd_thin rem2 ~m:m2 ~n:n2 in
  let r3 = delta_rank s2 delta in
  let c2 = Array.make (m2 * r3) 0.0 in
  for row = 0 to m2 - 1 do
    for col = 0 to r3 - 1 do
      c2.((row * r3) + col) <- u2.((row * k2) + col)
    done
  done;
  let c3 = Array.make (r3 * n2) 0.0 in
  for row = 0 to r3 - 1 do
    for col = 0 to n2 - 1 do
      c3.((row * n2) + col) <- s2.(row) *. vt2.((row * n2) + col)
    done
  done;
  (c0, c1, c2, c3), [| r1; r2; r3 |], dp
;;

let reconstruct_tt_4d (c0, c1, c2, c3) ranks perm dims_orig dp =
  let d0, d1, d2, d3 = dp.(0), dp.(1), dp.(2), dp.(3) in
  let r1, r2, r3 = ranks.(0), ranks.(1), ranks.(2) in
  let t01 = Array.make (d0 * d1 * r2) 0.0 in
  for i0 = 0 to d0 - 1 do
    let c0_off = i0 * r1 in
    for i1 = 0 to d1 - 1 do
      let dst_row = ((i0 * d1) + i1) * r2 in
      for b = 0 to r2 - 1 do
        let mutable sum = #0.0 in
        for a = 0 to r1 - 1 do
          sum
          <- F.add
               sum
               (F.mul
                  (F.of_float c0.(c0_off + a))
                  (F.of_float c1.((((a * d1) + i1) * r2) + b)))
        done;
        t01.(dst_row + b) <- F.to_float sum
      done
    done
  done;
  let d23 = d2 * d3 in
  let t23 = Array.make (r2 * d23) 0.0 in
  for b = 0 to r2 - 1 do
    let b_t23 = b * d23 in
    for i2 = 0 to d2 - 1 do
      let c2_off = ((b * d2) + i2) * r3 in
      let row_t23 = b_t23 + (i2 * d3) in
      for i3 = 0 to d3 - 1 do
        let mutable sum = #0.0 in
        for c = 0 to r3 - 1 do
          sum
          <- F.add
               sum
               (F.mul (F.of_float c2.(c2_off + c)) (F.of_float c3.((c * d3) + i3)))
        done;
        t23.(row_t23 + i3) <- F.to_float sum
      done
    done
  done;
  let s3 = 1 in
  let s2 = dims_orig.(3) in
  let s1 = dims_orig.(2) * s2 in
  let s0 = dims_orig.(1) * s1 in
  let orig_strides = [| s0; s1; s2; s3 |] in
  let st0 = orig_strides.(perm.(0)) in
  let st1 = orig_strides.(perm.(1)) in
  let st2 = orig_strides.(perm.(2)) in
  let st3 = orig_strides.(perm.(3)) in
  let out = Array.make (d0 * d1 * d23) 0.0 in
  for i0 = 0 to d0 - 1 do
    let o0 = i0 * st0 in
    for i1 = 0 to d1 - 1 do
      let o1 = o0 + (i1 * st1) in
      let row01 = ((i0 * d1) + i1) * r2 in
      for i2 = 0 to d2 - 1 do
        let o2 = o1 + (i2 * st2) in
        let col_base = i2 * d3 in
        for i3 = 0 to d3 - 1 do
          let col23 = col_base + i3 in
          let mutable sum = #0.0 in
          for b = 0 to r2 - 1 do
            sum
            <- F.add
                 sum
                 (F.mul (F.of_float t01.(row01 + b)) (F.of_float t23.((b * d23) + col23)))
          done;
          out.(o2 + (i3 * st3)) <- F.to_float sum
        done
      done
    done
  done;
  out
;;

let count_mono_violations dims s0_order orig rec_f =
  let n_rx, n_t, n_s0, n_g = dims.(0), dims.(1), dims.(2), dims.(3) in
  if n_s0 < 2
  then 0
  else (
    let s0_offs = Array.make n_s0 0 in
    for k = 0 to n_s0 - 1 do
      s0_offs.(k) <- s0_order.(k) * n_g
    done;
    let stride_t = n_s0 * n_g in
    let stride_rx = n_t * stride_t in
    let mutable violations = 0 in
    for rx = 0 to n_rx - 1 do
      let rx_off = rx * stride_rx in
      for t = 0 to n_t - 1 do
        let rxt_off = rx_off + (t * stride_t) in
        for g = 0 to n_g - 1 do
          let base = rxt_off + g in
          let mutable inc = true in
          let mutable dec = true in
          for k = 0 to n_s0 - 2 do
            let a = orig.(base + s0_offs.(k)) in
            let b = orig.(base + s0_offs.(k + 1)) in
            if b < a -. 1.0e-12 then inc <- false;
            if b > a +. 1.0e-12 then dec <- false
          done;
          if inc || dec
          then
            for k = 0 to n_s0 - 2 do
              let a = rec_f.(base + s0_offs.(k)) in
              let b = rec_f.(base + s0_offs.(k + 1)) in
              if inc && b < a -. 1.0e-9 then violations <- violations + 1;
              if dec && b > a +. 1.0e-9 then violations <- violations + 1
            done
        done
      done
    done;
    violations)
;;

(* - public functions section - *)

let[@zero_alloc] pav_increasing_into ~vals ~wts ~cnts ~out y n =
  if n <= 0
  then ()
  else if n = 1
  then out.(0) <- y.(0)
  else (
    let mutable top = -1 in
    for i = 0 to n - 1 do
      top <- top + 1;
      vals.(top) <- y.(i);
      wts.(top) <- 1.0;
      cnts.(top) <- 1;
      while top > 0 && vals.(top - 1) > vals.(top) do
        let w_sum = wts.(top - 1) +. wts.(top) in
        vals.(top - 1)
        <- ((vals.(top - 1) *. wts.(top - 1)) +. (vals.(top) *. wts.(top))) /. w_sum;
        wts.(top - 1) <- w_sum;
        cnts.(top - 1) <- cnts.(top - 1) + cnts.(top);
        top <- top - 1
      done
    done;
    let mutable pos = 0 in
    for b = 0 to top do
      let v = vals.(b) in
      for _ = 1 to cnts.(b) do
        out.(pos) <- v;
        pos <- pos + 1
      done
    done)
;;

let pav_increasing y =
  let n = Array.length y in
  if n <= 1
  then Array.copy y
  else (
    let vals = Array.make n 0.0 in
    let wts = Array.make n 0.0 in
    let cnts = Array.make n 0 in
    let out = Array.make n 0.0 in
    pav_increasing_into ~vals ~wts ~cnts ~out y n;
    out)
;;

let pav_decreasing y =
  let n = Array.length y in
  if n <= 1
  then Array.copy y
  else (
    let neg = Array.make n 0.0 in
    for i = 0 to n - 1 do
      neg.(i) <- -.y.(i)
    done;
    let vals = Array.make n 0.0 in
    let wts = Array.make n 0.0 in
    let cnts = Array.make n 0 in
    let out = Array.make n 0.0 in
    pav_increasing_into ~vals ~wts ~cnts ~out neg n;
    for i = 0 to n - 1 do
      out.(i) <- -.out.(i)
    done;
    out)
;;

let project_monotone_sigma0_inplace dims s0_order orig out =
  let n_rx, n_t, n_s0, n_g = dims.(0), dims.(1), dims.(2), dims.(3) in
  if n_s0 >= 2
  then (
    let s0_offs = Array.make n_s0 0 in
    for k = 0 to n_s0 - 1 do
      s0_offs.(k) <- s0_order.(k) * n_g
    done;
    let stride_t = n_s0 * n_g in
    let stride_rx = n_t * stride_t in
    let slice_orig = Array.make n_s0 0.0 in
    let slice_rec = Array.make n_s0 0.0 in
    let vals = Array.make n_s0 0.0 in
    let wts = Array.make n_s0 0.0 in
    let cnts = Array.make n_s0 0 in
    let pav_out = Array.make n_s0 0.0 in
    for rx = 0 to n_rx - 1 do
      let rx_off = rx * stride_rx in
      for t = 0 to n_t - 1 do
        let rxt_off = rx_off + (t * stride_t) in
        for g = 0 to n_g - 1 do
          let base = rxt_off + g in
          let mutable inc = true in
          let mutable dec = true in
          let mutable lo_o = Float.infinity in
          let mutable hi_o = Float.neg_infinity in
          for k = 0 to n_s0 - 1 do
            let idx = base + s0_offs.(k) in
            let vo = orig.(idx) in
            slice_orig.(k) <- vo;
            slice_rec.(k) <- out.(idx);
            if vo < lo_o then lo_o <- vo;
            if vo > hi_o then hi_o <- vo
          done;
          for k = 0 to n_s0 - 2 do
            if slice_orig.(k + 1) < slice_orig.(k) -. 1.0e-12 then inc <- false;
            if slice_orig.(k + 1) > slice_orig.(k) +. 1.0e-12 then dec <- false
          done;
          if inc
          then (
            pav_increasing_into ~vals ~wts ~cnts ~out:pav_out slice_rec n_s0;
            for k = 0 to n_s0 - 1 do
              let v = Float.max lo_o (Float.min hi_o pav_out.(k)) in
              out.(base + s0_offs.(k)) <- v
            done)
          else if dec
          then (
            for k = 0 to n_s0 - 1 do
              slice_rec.(k) <- -.slice_rec.(k)
            done;
            pav_increasing_into ~vals ~wts ~cnts ~out:pav_out slice_rec n_s0;
            for k = 0 to n_s0 - 1 do
              let v = Float.max lo_o (Float.min hi_o (-.pav_out.(k))) in
              out.(base + s0_offs.(k)) <- v
            done)
        done
      done
    done)
;;

let project_monotone_sigma0 dims s0_order orig rec_f =
  let out = Array.copy rec_f in
  project_monotone_sigma0_inplace dims s0_order orig out;
  out
;;

let sorted_sigma0_order_arr (sigma0_grid_b : Units.barn Units.qty array) =
  let n_s0 = Int.max 1 (Array.length sigma0_grid_b) in
  let order = Array.make n_s0 0 in
  let vals = Array.make n_s0 0.0 in
  for i = 0 to n_s0 - 1 do
    order.(i) <- i;
    vals.(i) <- Units.to_float sigma0_grid_b.(i)
  done;
  for i = 1 to n_s0 - 1 do
    let kv = vals.(i) in
    let ki = order.(i) in
    let mutable j = i - 1 in
    while j >= 0 && vals.(j) > kv do
      vals.(j + 1) <- vals.(j);
      order.(j + 1) <- order.(j);
      j <- j - 1
    done;
    vals.(j + 1) <- kv;
    order.(j + 1) <- ki
  done;
  order
;;

let sorted_sigma0_order (b : Types.bundle) = sorted_sigma0_order_arr b.meta.sigma0_grid_b

let bipartition_masks_4d =
  [| [| 0 |]; [| 1 |]; [| 2 |]; [| 3 |]; [| 0; 1 |]; [| 0; 2 |]; [| 0; 3 |] |]
;;

let compress_bondarenko_4d_cached
  ~s0_order
  ~svs_opt
  ~rel_eps
  (b : Types.bundle)
  (nuc : Types.nuclide_data)
  =
  let n_rx = Int.max 1 (Array.length b.meta.rx_ss_names) in
  let n_t = Int.max 1 (Array.length b.meta.temperature_grid_k) in
  let n_s0 = Int.max 1 (Array.length b.meta.sigma0_grid_b) in
  let n_g = Int.max 1 (Array.length b.meta.energy_bounds_ev - 1) in
  let dims = [| n_rx; n_t; n_s0; n_g |] in
  let dense = n_rx * n_t * n_s0 * n_g in
  let zai = Nuclide_id.to_int nuc.zai in
  if Array.length nuc.f_factors <> dense || dense = 0
  then (
    let report =
      { zai
      ; rel_eps
      ; dims
      ; best_perm = [| 0; 1; 2; 3 |]
      ; ranks = [||]
      ; dense_params = dense
      ; compressed_params = dense
      ; compression_ratio = 1.0
      ; accepted = false
      ; max_rel_err = 0.0
      ; mono_violations = 0
      }
    in
    Dense_fallback { data = Array.copy nuc.f_factors; report })
  else (
    let rank_tbl = Array.make 16 1 in
    for i = 0 to Array.length bipartition_masks_4d - 1 do
      let modes = bipartition_masks_4d.(i) in
      let m = mask_of_modes modes in
      let r =
        match svs_opt with
        | Some svs -> eps_rank svs.(i) rel_eps
        | None -> bipartition_eps_rank_4d nuc.f_factors dims modes rel_eps
      in
      rank_tbl.(m) <- r;
      rank_tbl.(15 lxor m) <- r
    done;
    let perms = unique_tt_perms_4d () in
    let mutable best_perm = perms.(0) in
    let mutable best_params = max_int in
    for i = 0 to Array.length perms - 1 do
      let p = perms.(i) in
      let m1 = 1 lsl p.(0) in
      let m2 = m1 lor (1 lsl p.(1)) in
      let m3 = m2 lor (1 lsl p.(2)) in
      let r1, r2, r3 = rank_tbl.(m1), rank_tbl.(m2), rank_tbl.(m3) in
      let pred =
        (dims.(p.(0)) * r1)
        + (r1 * dims.(p.(1)) * r2)
        + (r2 * dims.(p.(2)) * r3)
        + (r3 * dims.(p.(3)))
      in
      if pred < best_params
      then (
        best_params <- pred;
        best_perm <- p)
    done;
    let cores, ranks, dp = tt_svd_4d nuc.f_factors dims best_perm rel_eps in
    let c0, c1, c2, c3 = cores in
    let actual_params =
      Array.length c0 + Array.length c1 + Array.length c2 + Array.length c3
    in
    let ratio = Float.of_int dense /. Float.of_int (Int.max 1 actual_params) in
    let accepted =
      Float.of_int actual_params /. Float.of_int (Int.max 1 dense) <= anti_bloat_ratio_cap
    in
    let rec_f = reconstruct_tt_4d cores ranks best_perm dims dp in
    project_monotone_sigma0_inplace dims s0_order nuc.f_factors rec_f;
    let mutable max_rel_err = 0.0 in
    for i = 0 to dense - 1 do
      let orig = nuc.f_factors.(i) in
      let rel = Float.abs (rec_f.(i) -. orig) /. Float.max (Float.abs orig) 1.0e-30 in
      if rel > max_rel_err then max_rel_err <- rel
    done;
    let mono_violations = count_mono_violations dims s0_order nuc.f_factors rec_f in
    let report =
      { zai
      ; rel_eps
      ; dims
      ; best_perm
      ; ranks
      ; dense_params = dense
      ; compressed_params = (if accepted then actual_params else dense)
      ; compression_ratio = (if accepted then ratio else 1.0)
      ; accepted
      ; max_rel_err = (if accepted then max_rel_err else 0.0)
      ; mono_violations = (if accepted then mono_violations else 0)
      }
    in
    if accepted
    then Tt { cores; ranks; perm = best_perm; dims; report }
    else Dense_fallback { data = Array.copy nuc.f_factors; report })
;;

let compress_bondarenko_4d ~rel_eps (b : Types.bundle) (nuc : Types.nuclide_data) =
  let s0_order = sorted_sigma0_order b in
  compress_bondarenko_4d_cached ~s0_order ~svs_opt:None ~rel_eps b nuc
;;

let reconstruct_bondarenko_4d ~sigma0_grid_b orig = function
  | Dense_fallback { data; _ } -> Array.copy data
  | Tt { cores; ranks; perm; dims; _ } ->
    let dp = [| dims.(perm.(0)); dims.(perm.(1)); dims.(perm.(2)); dims.(perm.(3)) |] in
    let rec_f = reconstruct_tt_4d cores ranks perm dims dp in
    let s0_order = sorted_sigma0_order_arr sigma0_grid_b in
    project_monotone_sigma0_inplace dims s0_order orig rec_f;
    rec_f
;;

let analyze_bondarenko_4d ~rel_eps (b : Types.bundle) (nuc : Types.nuclide_data) =
  match compress_bondarenko_4d ~rel_eps b nuc with
  | Tt { report; _ } | Dense_fallback { report; _ } -> report
;;

let analyze_bundle ~tolerances (b : Types.bundle) =
  let s0_order = sorted_sigma0_order b in
  let n_tols = Array.length tolerances in
  let n_nucs = Array.length b.nuclides in
  let n_rx = Int.max 1 (Array.length b.meta.rx_ss_names) in
  let n_t = Int.max 1 (Array.length b.meta.temperature_grid_k) in
  let n_s0 = Int.max 1 (Array.length b.meta.sigma0_grid_b) in
  let n_g = Int.max 1 (Array.length b.meta.energy_bounds_ev - 1) in
  let dims = [| n_rx; n_t; n_s0; n_g |] in
  let dense = n_rx * n_t * n_s0 * n_g in
  (* Compute the 7 bipartition singular-value spectra once per nuclide and reuse them
     across all tolerances (avoids repeating 7 Gram + Jacobi passes per tolerance). *)
  let svs_by_nuc =
    if n_tols <= 1
    then [||]
    else
      Array.init n_nucs (fun ni ->
        let nuc = b.nuclides.(ni) in
        if Array.length nuc.f_factors <> dense || dense = 0
        then None
        else
          Some
            (Array.map
               (fun modes -> bipartition_svs_4d nuc.f_factors dims modes)
               bipartition_masks_4d))
  in
  let mutable bond = [] in
  for ti = 0 to n_tols - 1 do
    let rel_eps = tolerances.(ti) in
    for ni = 0 to n_nucs - 1 do
      let nuc = b.nuclides.(ni) in
      let svs_opt = if n_tols <= 1 then None else svs_by_nuc.(ni) in
      let report =
        match compress_bondarenko_4d_cached ~s0_order ~svs_opt ~rel_eps b nuc with
        | Tt { report; _ } | Dense_fallback { report; _ } -> report
      in
      bond <- report :: bond
    done
  done;
  { library_id = b.meta.library_id; bondarenko = List.rev bond }
;;

let format_csv (rep : bundle_atg_report) =
  let buf = Buffer.create 1024 in
  Buffer.add_string
    buf
    "kind,zai,rel_eps,perm,ranks,dense_params,compressed_params,ratio,accepted,max_rel_err,mono_violations\n";
  let add_int_array buf arr =
    for i = 0 to Array.length arr - 1 do
      if i > 0 then Buffer.add_char buf ' ';
      Buffer.add_string buf (string_of_int arr.(i))
    done
  in
  List.iter
    (fun r ->
      Buffer.add_string buf "bondarenko_4d,";
      Buffer.add_string buf (string_of_int r.zai);
      Buffer.add_char buf ',';
      Buffer.add_string buf (Printf.sprintf "%.1e" r.rel_eps);
      Buffer.add_string buf ",\"[";
      add_int_array buf r.best_perm;
      Buffer.add_string buf "]\",\"[";
      add_int_array buf r.ranks;
      Buffer.add_string buf "]\",";
      Buffer.add_string
        buf
        (Printf.sprintf
           "%d,%d,%.3f,%b,%.3e,%d\n"
           r.dense_params
           r.compressed_params
           r.compression_ratio
           r.accepted
           r.max_rel_err
           r.mono_violations))
    rep.bondarenko;
  Buffer.contents buf
;;

let write_csv ~path rep =
  let oc = open_out path in
  output_string oc (format_csv rep);
  close_out oc
;;
