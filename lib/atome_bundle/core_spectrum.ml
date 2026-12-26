(* SPDX-License-Identifier: MIT *)

open Import
module F = Stdlib_upstream_compatible.Float_u
module E = Atome_error.Core_spectrum

(* - types section - *)

type zone =
  | Inner_core
  | Outer_core
  | Radial_blanket
  | Control_rod
  | Shutdown_rod
  | Diluent
  | Neutron_guide
  | Reflector

type assembly =
  { q : int
  ; r : int
  ; zone : zone
  }

type layout =
  { pitch_cm : float
  ; cols : assembly array
  ; z_edges_cm : float array
  ; node_region : int array
  }

type region_data =
  { sig_rem : float array
  ; diff : float array
  ; nu_sig_f : float array
  ; chi : float array
  ; scat_indptr : int array
  ; scat_src : int array
  ; scat_val : float array
  }

type solution =
  { k_eff : float
  ; outers : int
  ; region_flux : float array array
  ; region_current : float array array
  ; region_current_axial : float array array
  ; region_current_radial : float array array
  ; region_current_face : float array array
  ; region_volume : float array
  ; node_phi : float array array
  }

(* Node connectivity: 6 radial directions (axis k = d / 2, sign + for even d) then down
   and up. [nb] is [-1] on a vacuum face; [nb_pad] maps vacuum faces to sentinel index [n]
   so branchless CG matvec can read [p.(n) = 0.0] without branch mispredictions. *)
type mesh =
  { n : int
  ; nb : int array (** [n * 8] *)
  ; nb_pad : int array (** [n * 8], vacuum faces mapped to [n] *)
  ; vol : float array (** [n] *)
  ; area : float array (** [n * 8] face area *)
  ; half : float array (** [n * 8] centre-to-face distance *)
  ; region_nodes : int array array (** node lists per region *)
  }

(* - internal helpers section - *)

let n_dir = 8

(* Axial-coordinate steps of the radial directions: axis 0 (1, 0), axis 1 (0, 1), axis 2
   (1, -1), each followed by its opposite. *)
let[@inline always] [@zero_alloc strict] radial_dq = function
  | 0 -> 1
  | 1 -> -1
  | 2 | 3 -> 0
  | 4 -> 1
  | _ -> -1
;;

let[@inline always] [@zero_alloc strict] radial_dr = function
  | 0 | 1 -> 0
  | 2 -> 1
  | 3 -> -1
  | 4 -> -1
  | _ -> 1
;;

(* In-plane angle of each axis: the six neighbours (1,0), (0,1), (-1,1), (-1,0), (0,-1),
   (1,-1) lie 60 degrees apart, so axis 1 is at +60 and axis 2 at -60 degrees. *)
let axis_angle = function
  | 0 -> 0.0
  | 1 -> Float.pi /. 3.0
  | _ -> -.Float.pi /. 3.0
;;

let zone_of_string = function
  | "InnerCoreMox" -> Some Inner_core
  | "OuterCoreMox" -> Some Outer_core
  | "RadialBlanket" -> Some Radial_blanket
  | "MainControlRod" -> Some Control_rod
  | "BackupShutdown" -> Some Shutdown_rod
  | "SteelDiluent" -> Some Diluent
  | "NeutronGuide" -> Some Neutron_guide
  | "SteelReflector" -> Some Reflector
  | _ -> None
;;

type axial_kind =
  | Lower_plenum
  | Lower_blanket
  | Active
  | Upper_blanket
  | Upper_plenum

(* Region name of a zone in an axial layer, all rods withdrawn (matches [atome-nuclear]'s
   [build_core_regions_3d] with zero insertion: absorber above the active core, follower
   in and below it). *)
let region_name zone ax =
  match zone, ax with
  | (Inner_core | Outer_core | Radial_blanket), (Lower_plenum | Upper_plenum) ->
    "na_plenum"
  | Inner_core, Active -> "ic_mox"
  | Outer_core, Active -> "oc_mox"
  | (Inner_core | Outer_core), (Lower_blanket | Upper_blanket) -> "ax_blanket"
  | Radial_blanket, (Lower_blanket | Active | Upper_blanket) -> "rad_blanket"
  | Control_rod, (Upper_blanket | Upper_plenum) -> "scp_abs"
  | Shutdown_rod, (Upper_blanket | Upper_plenum) -> "sac_abs"
  | (Control_rod | Shutdown_rod), (Lower_plenum | Lower_blanket | Active) -> "scp_foll"
  | Diluent, _ -> "dimep_dil"
  | Neutron_guide, _ -> "neutron_guide"
  | Reflector, _ -> "steel_refl"
;;

let build_mesh (l : layout) ~n_regions =
  let n_col = Array.length l.cols in
  let nz = Array.length l.z_edges_cm - 1 in
  let n = n_col * nz in
  (* Resolve radial column connectivity once per column rather than repeating across all
     [nz] axial layers. *)
  let col_of = Hashtbl.create (2 * n_col) in
  for c = 0 to n_col - 1 do
    let a = l.cols.(c) in
    Hashtbl.replace col_of (a.q, a.r) c
  done;
  let col_nb = Array.make (n_col * 6) (-1) in
  for c = 0 to n_col - 1 do
    let a = l.cols.(c) in
    let base = c * 6 in
    for d = 0 to 5 do
      match Hashtbl.find_opt col_of (a.q + radial_dq d, a.r + radial_dr d) with
      | Some c2 -> col_nb.(base + d) <- c2
      | None -> ()
    done
  done;
  let p = l.pitch_cm in
  let hex_area = 0.5 *. Float.sqrt 3.0 *. p *. p in
  let side = p /. Float.sqrt 3.0 in
  let half_p = 0.5 *. p in
  let nb = Array.make (n * n_dir) (-1) in
  let vol = Array.make n 0.0 in
  let area = Array.make (n * n_dir) 0.0 in
  let half = Array.make (n * n_dir) 0.0 in
  for iz = 0 to nz - 1 do
    let dz = l.z_edges_cm.(iz + 1) -. l.z_edges_cm.(iz) in
    let rad_area = side *. dz in
    let half_dz = 0.5 *. dz in
    let layer_off = iz * n_col in
    let dn_off = (iz - 1) * n_col in
    let up_off = (iz + 1) * n_col in
    for c = 0 to n_col - 1 do
      let i = layer_off + c in
      vol.(i) <- hex_area *. dz;
      let i_base = i * n_dir in
      let c_base = c * 6 in
      for d = 0 to 5 do
        let c2 = col_nb.(c_base + d) in
        if c2 >= 0 then nb.(i_base + d) <- layer_off + c2;
        area.(i_base + d) <- rad_area;
        half.(i_base + d) <- half_p
      done;
      if iz > 0 then nb.(i_base + 6) <- dn_off + c;
      if iz < nz - 1 then nb.(i_base + 7) <- up_off + c;
      area.(i_base + 6) <- hex_area;
      half.(i_base + 6) <- half_dz;
      area.(i_base + 7) <- hex_area;
      half.(i_base + 7) <- half_dz
    done
  done;
  let counts = Array.make n_regions 0 in
  for i = 0 to Array.length l.node_region - 1 do
    let r = l.node_region.(i) in
    counts.(r) <- counts.(r) + 1
  done;
  let region_nodes = Array.init n_regions (fun r -> Array.make counts.(r) 0) in
  let fill = Array.make n_regions 0 in
  for i = 0 to Array.length l.node_region - 1 do
    let r = l.node_region.(i) in
    let pos = fill.(r) in
    region_nodes.(r).(pos) <- i;
    fill.(r) <- pos + 1
  done;
  let nb_pad = Array.make (n * n_dir) n in
  for k = 0 to (n * n_dir) - 1 do
    let j = nb.(k) in
    if j >= 0 then nb_pad.(k) <- j
  done;
  { n; nb; nb_pad; vol; area; half; region_nodes }
;;

let[@inline always] [@zero_alloc strict] opp_dir d = d lxor 1
let[@cold] fail_short msg = invalid_arg msg

(* Allocate [nrows] contiguous [ncols]-element float rows for public [solution] outputs. *)
let make_rows ~nrows ~ncols : float array array =
  Array.init nrows (fun _ -> Array.make ncols 0.0)
;;

(* Face couplings of one group: [coef.(i * 8 + d)] = [A / (h_i / D_i + h_j / D_j)], or
   [A / (h_i / D_i + 2)] on a vacuum face (Marshak [J = phi / 2]); [diag.(i)] =
   [V_i rem_i + sum_d coef]. Exploits face symmetry ([coef.(i, d) = coef.(j, opp d)] for
   [j < i], bit-exact since IEEE-754 [+] is commutative and [build_mesh] assigns identical
   face area to opposite faces) and hoists per-node radial/axial [h / D_i]. *)
let[@zero_alloc] fill_couplings
  m
  ~(node_region : int array)
  ~(d_reg : float array)
  ~(rem_reg : float array)
  (coef : float array)
  (diag : float array)
  =
  let n = m.n in
  let nr = Array.length d_reg in
  let nb = m.nb in
  let area = m.area in
  let half = m.half in
  let vol = m.vol in
  if nr <= 0
     || Array.length rem_reg < nr
     || Array.length node_region < n
     || Array.length coef < n * n_dir
     || Array.length diag < n
     || Array.length nb < n * n_dir
     || Array.length area < n * n_dir
     || Array.length half < n * n_dir
     || Array.length vol < n
  then fail_short "Core_spectrum.fill_couplings: buffer too short";
  for i = 0 to n - 1 do
    (* ------------------------------- UNSAFE ------------------------------- *)
    (* SAFETY: [i < n <= Array.length node_region]; region index is validated against
       [nr]; [nr <= Array.length d_reg, rem_reg]; all [k < n * n_dir] and [j < n]. *)
    let ri = Array.unsafe_get node_region i in
    if ri < 0 || ri >= nr then fail_short "Core_spectrum: region out of range";
    let di = F.of_float (Array.unsafe_get d_reg ri) in
    let base = i * n_dir in
    let h_rad_di = F.div (F.of_float (Array.unsafe_get half base)) di in
    let mutable s = #0.0 in
    for d = 0 to 5 do
      let k = base + d in
      let j = Array.unsafe_get nb k in
      let c =
        if j >= 0
        then
          if j < i
          then F.of_float (Array.unsafe_get coef ((j * n_dir) + opp_dir d))
          else (
            let rj = Array.unsafe_get node_region j in
            let dj = F.of_float (Array.unsafe_get d_reg rj) in
            let k_opp = (j * n_dir) + opp_dir d in
            let h_opp = F.of_float (Array.unsafe_get half k_opp) in
            let ak = F.of_float (Array.unsafe_get area k) in
            F.div ak (F.add h_rad_di (F.div h_opp dj)))
        else (
          let ak = F.of_float (Array.unsafe_get area k) in
          F.div ak (F.add h_rad_di #2.0))
      in
      Array.unsafe_set coef k (F.to_float c);
      s <- F.add s c
    done;
    let h_ax_di = F.div (F.of_float (Array.unsafe_get half (base + 6))) di in
    for d = 6 to 7 do
      let k = base + d in
      let j = Array.unsafe_get nb k in
      let c =
        if j >= 0
        then
          if j < i
          then F.of_float (Array.unsafe_get coef ((j * n_dir) + opp_dir d))
          else (
            let rj = Array.unsafe_get node_region j in
            let dj = F.of_float (Array.unsafe_get d_reg rj) in
            let k_opp = (j * n_dir) + opp_dir d in
            let h_opp = F.of_float (Array.unsafe_get half k_opp) in
            let ak = F.of_float (Array.unsafe_get area k) in
            F.div ak (F.add h_ax_di (F.div h_opp dj)))
        else (
          let ak = F.of_float (Array.unsafe_get area k) in
          F.div ak (F.add h_ax_di #2.0))
      in
      Array.unsafe_set coef k (F.to_float c);
      s <- F.add s c
    done;
    let d_val =
      F.add
        (F.mul
           (F.of_float (Array.unsafe_get vol i))
           (F.of_float (Array.unsafe_get rem_reg ri)))
        s
    in
    Array.unsafe_set diag i (F.to_float d_val)
    (* ------------------------------- UNSAFE ------------------------------- *)
  done
;;

(* y = A x for the coupling matrix of [fill_couplings]. *)
let[@zero_alloc] matvec
  m
  (coef : float array)
  (diag : float array)
  (x : float array)
  (y : float array)
  =
  let n = m.n in
  let nb = m.nb in
  if Array.length coef < n * n_dir
     || Array.length nb < n * n_dir
     || Array.length diag < n
     || Array.length x < n
     || Array.length y < n
  then fail_short "Core_spectrum.matvec: buffer too short";
  for i = 0 to n - 1 do
    (* ------------------------------- UNSAFE ------------------------------- *)
    (* SAFETY: Lengths checked above; [build_mesh] guarantees [nb.(k) < n]. *)
    let mutable s =
      F.mul (F.of_float (Array.unsafe_get diag i)) (F.of_float (Array.unsafe_get x i))
    in
    let base = i * n_dir in
    for d = 0 to n_dir - 1 do
      let k = base + d in
      let j = Array.unsafe_get nb k in
      if j >= 0
      then
        s
        <- F.sub
             s
             (F.mul
                (F.of_float (Array.unsafe_get coef k))
                (F.of_float (Array.unsafe_get x j)))
    done;
    Array.unsafe_set y i (F.to_float s)
    (* ------------------------------- UNSAFE ------------------------------- *)
  done
;;

(* Branchless unrolled fused y = A x and dot product [x^T y] in one streaming pass over
   nodes. Requires [Array.length x >= m.n + 1] with sentinel [x.(m.n) = 0.0]; vacuum faces
   in [m.nb_pad] point to [m.n] so [s - coef * 0.0 = s] is bit-identical to skipping them
   while eliminating every branch inside the innermost CG loop. *)
let[@zero_alloc] matvec_dot_u
  m
  (coef : float array)
  (diag : float array)
  (x : float array)
  (y : float array)
  : float#
  =
  let n = m.n in
  let nb_pad = m.nb_pad in
  if Array.length coef < n * n_dir
     || Array.length nb_pad < n * n_dir
     || Array.length diag < n
     || Array.length x <= n
     || Array.length y < n
  then fail_short "Core_spectrum.matvec_dot_u: buffer too short";
  let mutable dot = #0.0 in
  for i = 0 to n - 1 do
    (* ------------------------------- UNSAFE ------------------------------- *)
    (* SAFETY: Lengths checked above; [build_mesh] guarantees [0 <= nb_pad.(k) <= n] and
       [Array.length x > n] with sentinel [x.(n) = 0.0]. *)
    let xi = F.of_float (Array.unsafe_get x i) in
    let base = i * n_dir in
    let s = F.mul (F.of_float (Array.unsafe_get diag i)) xi in
    let s =
      F.sub
        s
        (F.mul
           (F.of_float (Array.unsafe_get coef base))
           (F.of_float (Array.unsafe_get x (Array.unsafe_get nb_pad base))))
    in
    let s =
      F.sub
        s
        (F.mul
           (F.of_float (Array.unsafe_get coef (base + 1)))
           (F.of_float (Array.unsafe_get x (Array.unsafe_get nb_pad (base + 1)))))
    in
    let s =
      F.sub
        s
        (F.mul
           (F.of_float (Array.unsafe_get coef (base + 2)))
           (F.of_float (Array.unsafe_get x (Array.unsafe_get nb_pad (base + 2)))))
    in
    let s =
      F.sub
        s
        (F.mul
           (F.of_float (Array.unsafe_get coef (base + 3)))
           (F.of_float (Array.unsafe_get x (Array.unsafe_get nb_pad (base + 3)))))
    in
    let s =
      F.sub
        s
        (F.mul
           (F.of_float (Array.unsafe_get coef (base + 4)))
           (F.of_float (Array.unsafe_get x (Array.unsafe_get nb_pad (base + 4)))))
    in
    let s =
      F.sub
        s
        (F.mul
           (F.of_float (Array.unsafe_get coef (base + 5)))
           (F.of_float (Array.unsafe_get x (Array.unsafe_get nb_pad (base + 5)))))
    in
    let s =
      F.sub
        s
        (F.mul
           (F.of_float (Array.unsafe_get coef (base + 6)))
           (F.of_float (Array.unsafe_get x (Array.unsafe_get nb_pad (base + 6)))))
    in
    let s =
      F.sub
        s
        (F.mul
           (F.of_float (Array.unsafe_get coef (base + 7)))
           (F.of_float (Array.unsafe_get x (Array.unsafe_get nb_pad (base + 7)))))
    in
    Array.unsafe_set y i (F.to_float s);
    dot <- F.add dot (F.mul xi s)
    (* ------------------------------- UNSAFE ------------------------------- *)
  done;
  dot
;;

(* Jacobi-preconditioned conjugate gradients on [A x = b], [x] holding the start value.
   The matrix is symmetric positive definite (diagonally dominant, positive removal or
   vacuum leakage). Returns the iteration count. *)
let[@zero_alloc] cg
  m
  (coef : float array)
  (diag : float array)
  ~(b : float array)
  ~(x : float array)
  ~work:((r, z, p, ap) : float array * float array * float array * float array)
  =
  let n = m.n in
  if Array.length diag < n
     || Array.length b < n
     || Array.length x < n
     || Array.length r < n
     || Array.length z < n
     || Array.length p <= n
     || Array.length ap < n
  then fail_short "Core_spectrum.cg: buffer too short";
  (* ------------------------------- UNSAFE ------------------------------- *)
  (* SAFETY: [Array.length p > n] checked above; sentinel for [matvec_dot_u]. *)
  Array.unsafe_set p n 0.0;
  (* ------------------------------- UNSAFE ------------------------------- *)
  matvec m coef diag x ap;
  let mutable bnorm = #0.0 in
  let mutable rz = #0.0 in
  for i = 0 to n - 1 do
    (* ------------------------------- UNSAFE ------------------------------- *)
    (* SAFETY: All vector lengths checked [>= n] above. *)
    let bi = F.of_float (Array.unsafe_get b i) in
    let ri = F.sub bi (F.of_float (Array.unsafe_get ap i)) in
    let zi = F.div ri (F.of_float (Array.unsafe_get diag i)) in
    Array.unsafe_set r i (F.to_float ri);
    Array.unsafe_set z i (F.to_float zi);
    Array.unsafe_set p i (F.to_float zi);
    rz <- F.add rz (F.mul ri zi);
    bnorm <- F.add bnorm (F.mul bi bi)
    (* ------------------------------- UNSAFE ------------------------------- *)
  done;
  let tol2 = F.mul #1e-20 bnorm in
  let mutable rr = F.add tol2 #1.0 in
  let mutable it = 0 in
  let mutable broken = false in
  while
    it < 400 && (not broken) && F.to_float rr > F.to_float tol2 && F.to_float rz > 0.0
  do
    let pap = matvec_dot_u m coef diag p ap in
    let pap_f = F.to_float pap in
    if not (pap_f > 0.0 && pap_f < Float.infinity)
    then broken <- true
    else (
      let alpha = F.div rz pap in
      let mutable rz_new = #0.0 in
      let mutable rr_new = #0.0 in
      for i = 0 to n - 1 do
        (* ----------------------------- UNSAFE ----------------------------- *)
        (* SAFETY: All vector lengths checked [>= n] above. *)
        let xi =
          F.add
            (F.of_float (Array.unsafe_get x i))
            (F.mul alpha (F.of_float (Array.unsafe_get p i)))
        in
        let ri =
          F.sub
            (F.of_float (Array.unsafe_get r i))
            (F.mul alpha (F.of_float (Array.unsafe_get ap i)))
        in
        let zi = F.div ri (F.of_float (Array.unsafe_get diag i)) in
        Array.unsafe_set x i (F.to_float xi);
        Array.unsafe_set r i (F.to_float ri);
        Array.unsafe_set z i (F.to_float zi);
        rz_new <- F.add rz_new (F.mul ri zi);
        rr_new <- F.add rr_new (F.mul ri ri)
        (* ----------------------------- UNSAFE ----------------------------- *)
      done;
      let beta = F.div rz_new rz in
      for i = 0 to n - 1 do
        (* ----------------------------- UNSAFE ----------------------------- *)
        (* SAFETY: All vector lengths checked [>= n] above. *)
        let pi =
          F.add
            (F.of_float (Array.unsafe_get z i))
            (F.mul beta (F.of_float (Array.unsafe_get p i)))
        in
        Array.unsafe_set p i (F.to_float pi)
        (* ----------------------------- UNSAFE ----------------------------- *)
      done;
      rz <- rz_new;
      rr <- rr_new;
      it <- it + 1)
  done;
  for i = 0 to n - 1 do
    (* ------------------------------- UNSAFE ------------------------------- *)
    (* SAFETY: [x] length checked [>= n] above. *)
    if Array.unsafe_get x i < 0.0
    then
      Array.unsafe_set x i 0.0
      (* ------------------------------- UNSAFE ------------------------------- *)
  done;
  it
;;

(* One multigroup problem ([ng] groups, [nr] regions) on the mesh. Per-region scalar cross
   sections are zero-copy views of [region_data] rows ([nr][ng]); hot group loops gather
   one [nr]-element slice per group into L1-resident scratch buffers in [state]. *)
type problem =
  { nr : int
  ; ng : int
  ; rem : float array array (** [nr][ng] *)
  ; dif : float array array (** [nr][ng] *)
  ; nuf : float array array (** [nr][ng] *)
  ; chi : float array array (** [nr][ng] *)
  ; s_ptr : int array array (** [nr][ng + 1] *)
  ; s_src : int array array
  ; s_val : float array array
  }

let problem_of_regions ng (regions : region_data array) =
  { nr = Array.length regions
  ; ng
  ; rem = Array.map (fun (x : region_data) -> x.sig_rem) regions
  ; dif = Array.map (fun (x : region_data) -> x.diff) regions
  ; nuf = Array.map (fun (x : region_data) -> x.nu_sig_f) regions
  ; chi = Array.map (fun (x : region_data) -> x.chi) regions
  ; s_ptr = Array.map (fun (x : region_data) -> x.scat_indptr) regions
  ; s_src = Array.map (fun (x : region_data) -> x.scat_src) regions
  ; s_val = Array.map (fun (x : region_data) -> x.scat_val) regions
  }
;;

(* Broad-group problem: fine groups split into [nb] contiguous blocks, collapsed per
   region with the weights [w] ([R][G]); used only for the starting spatial shape. Reuses
   a single flat 1D [nb * nb] transfer scratch buffer across all regions (zero
   [Array.make_matrix] and zero intermediate lists). *)
let broad_problem (pr : problem) ~(w : float array array) ~nb =
  let g = pr.ng in
  let nr = pr.nr in
  let[@inline always] block f = Int.min (nb - 1) (f * nb / g) in
  let rem = make_rows ~nrows:nr ~ncols:nb in
  let dif = make_rows ~nrows:nr ~ncols:nb in
  let nuf = make_rows ~nrows:nr ~ncols:nb in
  let chi = make_rows ~nrows:nr ~ncols:nb in
  let tr = Array.make (nb * nb) 0.0 in
  let ws = Array.make nb 0.0 in
  let s_ptr = Array.make nr [||] in
  let s_src = Array.make nr [||] in
  let s_val = Array.make nr [||] in
  for r = 0 to nr - 1 do
    let wr = w.(r) in
    let rem_r = rem.(r) in
    let dif_r = dif.(r) in
    let nuf_r = nuf.(r) in
    let chi_r = chi.(r) in
    let pr_rem_r = pr.rem.(r) in
    let pr_dif_r = pr.dif.(r) in
    let pr_nuf_r = pr.nuf.(r) in
    let pr_chi_r = pr.chi.(r) in
    Array.fill ws 0 nb 0.0;
    Array.fill tr 0 (nb * nb) 0.0;
    for f = 0 to g - 1 do
      let b = block f in
      ws.(b) <- ws.(b) +. wr.(f)
    done;
    for b = 0 to nb - 1 do
      if ws.(b) < 1e-300 then ws.(b) <- 1e-300
    done;
    let s_ptr_r = pr.s_ptr.(r) in
    let s_src_r = pr.s_src.(r) in
    let s_val_r = pr.s_val.(r) in
    for f = 0 to g - 1 do
      let b = block f in
      let wf = wr.(f) /. ws.(b) in
      rem_r.(b) <- rem_r.(b) +. (wf *. pr_rem_r.(f));
      dif_r.(b) <- dif_r.(b) +. (wf *. pr_dif_r.(f));
      nuf_r.(b) <- nuf_r.(b) +. (wf *. pr_nuf_r.(f));
      chi_r.(b) <- chi_r.(b) +. pr_chi_r.(f);
      let tr_b = b * nb in
      for k = s_ptr_r.(f) to s_ptr_r.(f + 1) - 1 do
        let src = s_src_r.(k) in
        let bs = block src in
        let idx = tr_b + bs in
        tr.(idx) <- tr.(idx) +. (s_val_r.(k) *. wr.(src) /. ws.(bs))
      done
    done;
    (* In-block transfers leave the broad group's removal. *)
    for b = 0 to nb - 1 do
      let diag_idx = (b * nb) + b in
      rem_r.(b) <- Float.max 1e-12 (rem_r.(b) -. tr.(diag_idx));
      tr.(diag_idx) <- 0.0
    done;
    let ptr = Array.make (nb + 1) 0 in
    let mutable nnz = 0 in
    for idx = 0 to (nb * nb) - 1 do
      if tr.(idx) <> 0.0 then nnz <- nnz + 1
    done;
    let src_arr = Array.make nnz 0 in
    let val_arr = Array.make nnz 0.0 in
    let mutable cnt = 0 in
    for b = 0 to nb - 1 do
      let tr_b = b * nb in
      for bs = 0 to nb - 1 do
        let v = tr.(tr_b + bs) in
        if v <> 0.0
        then (
          src_arr.(cnt) <- bs;
          val_arr.(cnt) <- v;
          cnt <- cnt + 1)
      done;
      ptr.(b + 1) <- cnt
    done;
    s_ptr.(r) <- ptr;
    s_src.(r) <- src_arr;
    s_val.(r) <- val_arr
  done;
  { nr; ng = nb; rem; dif; nuf; chi; s_ptr; s_src; s_val }
;;

(* Workspace of the power iteration. [phi.(g)] is the node flux of group g. *)
type state =
  { phi : float array array
  ; fis : float array (** node production [sum_g nuf phi] *)
  ; rhs : float array
  ; coef : float array
  ; diag : float array
  ; d_reg : float array
  ; rem_reg : float array
  ; nuf_reg : float array
  ; chi_reg : float array
  ; work : float array * float array * float array * float array
  }

let make_state m ng =
  let nr = Array.length m.region_nodes in
  { phi = Array.init ng (fun _ -> Array.make m.n 0.0)
  ; fis = Array.make m.n 0.0
  ; rhs = Array.make m.n 0.0
  ; coef = Array.make (m.n * n_dir) 0.0
  ; diag = Array.make m.n 0.0
  ; d_reg = Array.make nr 0.0
  ; rem_reg = Array.make nr 0.0
  ; nuf_reg = Array.make nr 0.0
  ; chi_reg = Array.make nr 0.0
  ; work =
      Array.make m.n 0.0, Array.make m.n 0.0, Array.make (m.n + 1) 0.0, Array.make m.n 0.0
  }
;;

let[@zero_alloc] load_group_params (pr : problem) g st =
  let nr = Array.length st.d_reg in
  if Array.length st.rem_reg < nr
     || Array.length pr.dif < nr
     || Array.length pr.rem < nr
     || g < 0
     || g >= pr.ng
  then fail_short "Core_spectrum.load_group_params: buffer too short";
  for r = 0 to nr - 1 do
    (* ------------------------------- UNSAFE ------------------------------- *)
    (* SAFETY: Bounds verified above; every row in [pr.dif], [pr.rem] has length [pr.ng]. *)
    Array.unsafe_set st.d_reg r (Array.unsafe_get (Array.unsafe_get pr.dif r) g);
    Array.unsafe_set st.rem_reg r (Array.unsafe_get (Array.unsafe_get pr.rem r) g)
    (* ------------------------------- UNSAFE ------------------------------- *)
  done
;;

(* Total fission production [sum_i V_i sum_g nuf_{r(i), g} phi_{g, i}]. Streams [phi.(g)]
   sequentially at unit stride (group outer, node inner) while preserving exact IEEE-754
   summation order [g = 0 .. ng - 1] per node [i]. *)
let[@zero_alloc] production_u m (pr : problem) ~(node_region : int array) st : float# =
  let n = m.n in
  let ng = pr.ng in
  let nr = pr.nr in
  let fis = st.fis in
  let phi = st.phi in
  let nuf = pr.nuf in
  let nuf_reg = st.nuf_reg in
  let vol = m.vol in
  if Array.length fis < n
     || Array.length vol < n
     || Array.length node_region < n
     || Array.length phi < ng
     || Array.length nuf < nr
     || Array.length nuf_reg < nr
  then fail_short "Core_spectrum.production_u: buffer too short";
  for i = 0 to n - 1 do
    (* ------------------------------- UNSAFE ------------------------------- *)
    (* SAFETY: [fis] length checked [>= n] above. *)
    Array.unsafe_set fis i 0.0
    (* ------------------------------- UNSAFE ------------------------------- *)
  done;
  for g = 0 to ng - 1 do
    (* ------------------------------- UNSAFE ------------------------------- *)
    (* SAFETY: [phi] length checked [>= ng]; [nuf] and [nuf_reg] checked [>= nr]; [phi_g]
       checked [>= n]; every row [nuf.(r)] has length [ng]. *)
    let mutable any_nuf = false in
    for r = 0 to nr - 1 do
      let c = Array.unsafe_get (Array.unsafe_get nuf r) g in
      Array.unsafe_set nuf_reg r c;
      if c <> 0.0 then any_nuf <- true
    done;
    if any_nuf
    then (
      let phi_g = Array.unsafe_get phi g in
      if Array.length phi_g < n then fail_short "Core_spectrum.production_u: phi_g short";
      for i = 0 to n - 1 do
        let r = Array.unsafe_get node_region i in
        let c = Array.unsafe_get nuf_reg r in
        if c <> 0.0
        then
          Array.unsafe_set
            fis
            i
            (Array.unsafe_get fis i +. (c *. Array.unsafe_get phi_g i))
      done)
    (* ------------------------------- UNSAFE ------------------------------- *)
  done;
  let mutable tot = #0.0 in
  for i = 0 to n - 1 do
    (* ------------------------------- UNSAFE ------------------------------- *)
    (* SAFETY: [vol] and [fis] lengths checked [>= n] above. *)
    tot
    <- F.add
         tot
         (F.mul
            (F.of_float (Array.unsafe_get vol i))
            (F.of_float (Array.unsafe_get fis i)))
    (* ------------------------------- UNSAFE ------------------------------- *)
  done;
  tot
;;

(* One outer iteration: downward Gauss-Seidel sweep over the groups with the fission
   source [chi F / k] of the current production. Returns the CG iteration total. *)
let[@zero_alloc] sweep m (pr : problem) ~(node_region : int array) ~(k : float#) st : int =
  let n = m.n in
  let ng = pr.ng in
  let nr = pr.nr in
  let rhs = st.rhs in
  let fis = st.fis in
  let vol = m.vol in
  let chi = pr.chi in
  let chi_reg = st.chi_reg in
  let phi = st.phi in
  let region_nodes = m.region_nodes in
  if Array.length rhs < n
     || Array.length fis < n
     || Array.length vol < n
     || Array.length node_region < n
     || Array.length phi < ng
     || Array.length chi < nr
     || Array.length chi_reg < nr
     || Array.length region_nodes < nr
     || Array.length pr.s_ptr < nr
     || Array.length pr.s_src < nr
     || Array.length pr.s_val < nr
  then fail_short "Core_spectrum.sweep: buffer too short";
  let mutable its = 0 in
  for g = 0 to ng - 1 do
    for r = 0 to nr - 1 do
      (* ------------------------------ UNSAFE ------------------------------ *)
      (* SAFETY: [r < nr]; [chi.(r)] has length [ng]; [chi_reg] checked [>= nr]. *)
      Array.unsafe_set chi_reg r (Array.unsafe_get (Array.unsafe_get chi r) g)
      (* ------------------------------ UNSAFE ------------------------------ *)
    done;
    for i = 0 to n - 1 do
      (* ------------------------------ UNSAFE ------------------------------ *)
      (* SAFETY: Lengths verified above; [0 <= r < nr]. *)
      let r = Array.unsafe_get node_region i in
      let c = F.of_float (Array.unsafe_get chi_reg r) in
      let fi = F.of_float (Array.unsafe_get fis i) in
      Array.unsafe_set rhs i (F.to_float (F.div (F.mul c fi) k))
      (* ------------------------------ UNSAFE ------------------------------ *)
    done;
    for r = 0 to nr - 1 do
      (* ------------------------------ UNSAFE ------------------------------ *)
      (* SAFETY: [r < nr]; CSR indices validated against [ng]; [nodes.(t) < n]. *)
      let nodes = Array.unsafe_get region_nodes r in
      let n_nodes = Array.length nodes in
      let ptr = Array.unsafe_get pr.s_ptr r in
      let s_src_r = Array.unsafe_get pr.s_src r in
      let s_val_r = Array.unsafe_get pr.s_val r in
      let e_start = Array.unsafe_get ptr g in
      let e_end = Array.unsafe_get ptr (g + 1) - 1 in
      for e = e_start to e_end do
        let v = F.of_float (Array.unsafe_get s_val_r e) in
        let src_phi = Array.unsafe_get phi (Array.unsafe_get s_src_r e) in
        for t = 0 to n_nodes - 1 do
          let i = Array.unsafe_get nodes t in
          rhs.(i) <- rhs.(i) +. (F.to_float v *. src_phi.(i))
        done
      done
      (* ------------------------------ UNSAFE ------------------------------ *)
    done;
    for i = 0 to n - 1 do
      (* ------------------------------ UNSAFE ------------------------------ *)
      (* SAFETY: [rhs] and [vol] lengths checked [>= n] above. *)
      Array.unsafe_set rhs i (Array.unsafe_get rhs i *. Array.unsafe_get vol i)
      (* ------------------------------ UNSAFE ------------------------------ *)
    done;
    load_group_params pr g st;
    fill_couplings m ~node_region ~d_reg:st.d_reg ~rem_reg:st.rem_reg st.coef st.diag;
    (* ------------------------------- UNSAFE ------------------------------- *)
    (* SAFETY: [0 <= g < ng <= Array.length phi]. *)
    its <- its + cg m st.coef st.diag ~b:rhs ~x:(Array.unsafe_get phi g) ~work:st.work
    (* ------------------------------- UNSAFE ------------------------------- *)
  done;
  its
;;

(* Volume-integrated region spectra accumulated into pre-allocated [nr][ng] rows [dst],
   streaming [phi.(g)] sequentially per group with zero allocation. *)
let[@zero_alloc] fill_region_spectra
  m
  ~nr
  ~ng
  (phi : float array array)
  (dst : float array array)
  =
  let vol = m.vol in
  let region_nodes = m.region_nodes in
  if Array.length phi < ng
     || Array.length region_nodes < nr
     || Array.length dst < nr
     || Array.length vol < m.n
  then fail_short "Core_spectrum.fill_region_spectra: buffer too short";
  for r = 0 to nr - 1 do
    (* ------------------------------- UNSAFE ------------------------------- *)
    (* SAFETY: [r < nr <= Array.length dst]. *)
    if Array.length (Array.unsafe_get dst r) < ng
    then
      fail_short "Core_spectrum.fill_region_spectra: dst row short"
      (* ------------------------------- UNSAFE ------------------------------- *)
  done;
  for g = 0 to ng - 1 do
    (* ------------------------------- UNSAFE ------------------------------- *)
    (* SAFETY: Lengths checked above; [build_mesh] guarantees [nodes.(t) < m.n]. *)
    let phi_g = Array.unsafe_get phi g in
    if Array.length phi_g < m.n then fail_short "Core_spectrum.fill_region_spectra: phi_g";
    for r = 0 to nr - 1 do
      let nodes = Array.unsafe_get region_nodes r in
      let n_nodes = Array.length nodes in
      let mutable s = #0.0 in
      for t = 0 to n_nodes - 1 do
        let i = Array.unsafe_get nodes t in
        s
        <- F.add
             s
             (F.mul
                (F.of_float (Array.unsafe_get vol i))
                (F.of_float (Array.unsafe_get phi_g i)))
      done;
      Array.unsafe_set (Array.unsafe_get dst r) g (F.to_float s)
    done
    (* ------------------------------- UNSAFE ------------------------------- *)
  done
;;

(* Largest L1 change between normalized [nr][ng] region spectra [a] and [b]. *)
let[@zero_alloc] spectra_change_u ~nr ~ng (a : float array array) (b : float array array)
  : float#
  =
  if Array.length a < nr || Array.length b < nr
  then fail_short "Core_spectrum.spectra_change_u: buffer too short";
  let mutable worst = #0.0 in
  for r = 0 to nr - 1 do
    (* ------------------------------- UNSAFE ------------------------------- *)
    (* SAFETY: [r < nr <= Array.length a, b]; row lengths verified below. *)
    let ar = Array.unsafe_get a r in
    let br = Array.unsafe_get b r in
    if Array.length ar < ng || Array.length br < ng
    then fail_short "Core_spectrum.spectra_change_u: row too short";
    let mutable sa = #0.0 in
    let mutable sb = #0.0 in
    for g = 0 to ng - 1 do
      sa <- F.add sa (F.of_float (Array.unsafe_get ar g));
      sb <- F.add sb (F.of_float (Array.unsafe_get br g))
    done;
    if F.to_float sa > 0.0 && F.to_float sb > 0.0
    then (
      let mutable d = #0.0 in
      for g = 0 to ng - 1 do
        let na = F.div (F.of_float (Array.unsafe_get ar g)) sa in
        let nb = F.div (F.of_float (Array.unsafe_get br g)) sb in
        d <- F.add d (F.abs (F.sub na nb))
      done;
      if F.to_float d > F.to_float worst then worst <- d)
    (* ------------------------------- UNSAFE ------------------------------- *)
  done;
  worst
;;

(* Unboxed per-node Cartesian current vector [(jx, jy, jz)] returning unboxed
   [#(float# * float# * float#)] so the streaming passes over [G * N] stay zero-alloc. *)
let[@inline always] [@zero_alloc] node_j_u
  ~(nb : int array)
  ~(area : float array)
  ~(coef : float array)
  ~(phi : float array)
  ~(cosa0 : float#)
  ~(cosa1 : float#)
  ~(cosa2 : float#)
  ~(sina0 : float#)
  ~(sina1 : float#)
  ~(sina2 : float#)
  i
  : #(float# * float# * float#)
  =
  let base = i * n_dir in
  (* -------------------------------- UNSAFE -------------------------------- *)
  (* SAFETY: Caller verified [0 <= i < m.n], [Array.length phi >= m.n],
     [Array.length nb, area, coef >= m.n * n_dir], and [nb.(k) < m.n]. *)
  let phi_i = F.of_float (Array.unsafe_get phi i) in
  let[@inline always] along d =
    let k = base + d in
    let j = Array.unsafe_get nb k in
    let phi_j = if j >= 0 then F.of_float (Array.unsafe_get phi j) else #0.0 in
    let out = F.mul (F.of_float (Array.unsafe_get coef k)) (F.sub phi_i phi_j) in
    if d land 1 = 0 then out else F.neg out
  in
  let j0 = F.mul #0.5 (F.add (along 0) (along 1)) in
  let j1 = F.mul #0.5 (F.add (along 2) (along 3)) in
  let j2 = F.mul #0.5 (F.add (along 4) (along 5)) in
  let two_thirds = F.div #2.0 #3.0 in
  let jx =
    F.mul two_thirds (F.add (F.add (F.mul j0 cosa0) (F.mul j1 cosa1)) (F.mul j2 cosa2))
  in
  let jy =
    F.mul two_thirds (F.add (F.add (F.mul j0 sina0) (F.mul j1 sina1)) (F.mul j2 sina2))
  in
  let k6 = base + 6 in
  let k7 = base + 7 in
  let j6 = Array.unsafe_get nb k6 in
  let j7 = Array.unsafe_get nb k7 in
  let out_dn =
    F.mul
      (F.of_float (Array.unsafe_get coef k6))
      (F.sub phi_i (if j6 >= 0 then F.of_float (Array.unsafe_get phi j6) else #0.0))
  in
  let out_up =
    F.mul
      (F.of_float (Array.unsafe_get coef k7))
      (F.sub phi_i (if j7 >= 0 then F.of_float (Array.unsafe_get phi j7) else #0.0))
  in
  let jz = F.mul #0.5 (F.sub out_up out_dn) in
  let ar = F.of_float (Array.unsafe_get area base) in
  let az = F.of_float (Array.unsafe_get area k6) in
  (* -------------------------------- UNSAFE -------------------------------- *)
  #(F.div jx ar, F.div jy ar, F.div jz az)
;;

(* Unboxed per-node 3D face-resolved RMS current density
   [sqrt((1/3) sum_{d=0..5} J_{i,d}^2 + (1/2) (J_{i,6}^2 + J_{i,7}^2))]. Equals [||J_i||]
   for any uniform gradient (O(2)-invariant) without cancelling opposing radial face
   currents inside symmetric single-assembly channels. *)
let[@inline always] [@zero_alloc] node_face_j_u
  ~(nb : int array)
  ~(area : float array)
  ~(coef : float array)
  ~(phi : float array)
  i
  : float#
  =
  let base = i * n_dir in
  let third = F.div #1.0 #3.0 in
  (* -------------------------------- UNSAFE -------------------------------- *)
  (* SAFETY: Caller verified [0 <= i < m.n], [Array.length phi >= m.n],
     [Array.length nb, area, coef >= m.n * n_dir], and [nb.(k) < m.n]. *)
  let phi_i = F.of_float (Array.unsafe_get phi i) in
  let mutable rad_sum2 = #0.0 in
  for d = 0 to 5 do
    let k = base + d in
    let j = Array.unsafe_get nb k in
    let phi_j = if j >= 0 then F.of_float (Array.unsafe_get phi j) else #0.0 in
    let jd =
      F.div
        (F.mul (F.of_float (Array.unsafe_get coef k)) (F.sub phi_i phi_j))
        (F.of_float (Array.unsafe_get area k))
    in
    rad_sum2 <- F.add rad_sum2 (F.mul jd jd)
  done;
  let k6 = base + 6 in
  let j6_idx = Array.unsafe_get nb k6 in
  let phi_j6 = if j6_idx >= 0 then F.of_float (Array.unsafe_get phi j6_idx) else #0.0 in
  let j6 =
    F.div
      (F.mul (F.of_float (Array.unsafe_get coef k6)) (F.sub phi_i phi_j6))
      (F.of_float (Array.unsafe_get area k6))
  in
  let k7 = base + 7 in
  let j7_idx = Array.unsafe_get nb k7 in
  let phi_j7 = if j7_idx >= 0 then F.of_float (Array.unsafe_get phi j7_idx) else #0.0 in
  let j7 =
    F.div
      (F.mul (F.of_float (Array.unsafe_get coef k7)) (F.sub phi_i phi_j7))
      (F.of_float (Array.unsafe_get area k7))
  in
  let rad2 = F.mul third rad_sum2 in
  let ax2 = F.mul #0.5 (F.add (F.mul j6 j6) (F.mul j7 j7)) in
  (* -------------------------------- UNSAFE -------------------------------- *)
  F.sqrt (F.add rad2 ax2)
;;

let[@zero_alloc] accum_currents_pass1
  m
  ~(coef : float array)
  ~(phi : float array)
  ~(tx : float array)
  ~(ty : float array)
  ~(tz : float array)
  ~(tf : float array)
  ~(cosa0 : float#)
  ~(cosa1 : float#)
  ~(cosa2 : float#)
  ~(sina0 : float#)
  ~(sina1 : float#)
  ~(sina2 : float#)
  =
  let n = m.n in
  let nb = m.nb in
  let area = m.area in
  if Array.length nb < n * n_dir
     || Array.length area < n * n_dir
     || Array.length coef < n * n_dir
     || Array.length phi < n
     || Array.length tx < n
     || Array.length ty < n
     || Array.length tz < n
     || Array.length tf < n
  then fail_short "Core_spectrum.accum_currents_pass1: buffer too short";
  for i = 0 to n - 1 do
    let #(jx, jy, jz) =
      node_j_u ~nb ~area ~coef ~phi ~cosa0 ~cosa1 ~cosa2 ~sina0 ~sina1 ~sina2 i
    in
    let jf = node_face_j_u ~nb ~area ~coef ~phi i in
    (* ------------------------------- UNSAFE ------------------------------- *)
    (* SAFETY: Lengths of [tx], [ty], [tz], [tf] checked [>= n] above. *)
    Array.unsafe_set tx i (F.to_float (F.add (F.of_float (Array.unsafe_get tx i)) jx));
    Array.unsafe_set ty i (F.to_float (F.add (F.of_float (Array.unsafe_get ty i)) jy));
    Array.unsafe_set tz i (F.to_float (F.add (F.of_float (Array.unsafe_get tz i)) jz));
    Array.unsafe_set tf i (F.to_float (F.add (F.of_float (Array.unsafe_get tf i)) jf))
    (* ------------------------------- UNSAFE ------------------------------- *)
  done
;;

(* Fused pass-2 projection accumulating [s_all], [s_ax], [s_rad], and volume-weighted
   [s_face] across [nodes] in a single pass. *)
let[@zero_alloc] project_region_all_pass2
  m
  ~(coef : float array)
  ~(phi : float array)
  ~(nodes : int array)
  ~(ux_arr : float array)
  ~(uy_arr : float array)
  ~(sz_arr : float array)
  ~(vx_arr : float array)
  ~(vy_arr : float array)
  ~(vz_arr : float array)
  ~(cosa0 : float#)
  ~(cosa1 : float#)
  ~(cosa2 : float#)
  ~(sina0 : float#)
  ~(sina1 : float#)
  ~(sina2 : float#)
  : #(float# * float# * float# * float#)
  =
  let n = m.n in
  let nb = m.nb in
  let area = m.area in
  let vol = m.vol in
  if Array.length nb < n * n_dir
     || Array.length area < n * n_dir
     || Array.length coef < n * n_dir
     || Array.length phi < n
     || Array.length vol < n
     || Array.length ux_arr < n
     || Array.length uy_arr < n
     || Array.length sz_arr < n
     || Array.length vx_arr < n
     || Array.length vy_arr < n
     || Array.length vz_arr < n
  then fail_short "Core_spectrum.project_region_all_pass2: buffer too short";
  let n_nodes = Array.length nodes in
  let mutable s_rad = #0.0 in
  let mutable s_ax = #0.0 in
  let mutable s_all = #0.0 in
  let mutable s_face = #0.0 in
  for t = 0 to n_nodes - 1 do
    (* ------------------------------- UNSAFE ------------------------------- *)
    (* SAFETY: [0 <= t < n_nodes = Array.length nodes]; [build_mesh] guarantees
       [0 <= i < m.n]; all weight and volume arrays verified [>= n] above. *)
    let i = Array.unsafe_get nodes t in
    let #(jx, jy, jz) =
      node_j_u ~nb ~area ~coef ~phi ~cosa0 ~cosa1 ~cosa2 ~sina0 ~sina1 ~sina2 i
    in
    let jf = node_face_j_u ~nb ~area ~coef ~phi i in
    let ux = F.of_float (Array.unsafe_get ux_arr i) in
    let uy = F.of_float (Array.unsafe_get uy_arr i) in
    let sz = F.of_float (Array.unsafe_get sz_arr i) in
    let vx = F.of_float (Array.unsafe_get vx_arr i) in
    let vy = F.of_float (Array.unsafe_get vy_arr i) in
    let vz = F.of_float (Array.unsafe_get vz_arr i) in
    s_rad <- F.add s_rad (F.add (F.mul ux jx) (F.mul uy jy));
    s_ax <- F.add s_ax (F.mul sz jz);
    s_all <- F.add s_all (F.add (F.add (F.mul vx jx) (F.mul vy jy)) (F.mul vz jz));
    s_face <- F.add s_face (F.mul (F.of_float (Array.unsafe_get vol i)) jf)
    (* ------------------------------- UNSAFE ------------------------------- *)
  done;
  #(s_all, s_ax, s_rad, s_face)
;;

let[@zero_alloc] fill_currents_pass2
  m
  (pr : problem)
  ~(node_region : int array)
  st
  ~(ux_arr : float array)
  ~(uy_arr : float array)
  ~(sz_arr : float array)
  ~(vx_arr : float array)
  ~(vy_arr : float array)
  ~(vz_arr : float array)
  ~(cosa0 : float#)
  ~(cosa1 : float#)
  ~(cosa2 : float#)
  ~(sina0 : float#)
  ~(sina1 : float#)
  ~(sina2 : float#)
  ~(all : float array array)
  ~(ax : float array array)
  ~(rad : float array array)
  ~(face : float array array)
  =
  let ng = pr.ng in
  let nr = pr.nr in
  let region_nodes = m.region_nodes in
  let phi_all = st.phi in
  if Array.length phi_all < ng
     || Array.length region_nodes < nr
     || Array.length all < nr
     || Array.length ax < nr
     || Array.length rad < nr
     || Array.length face < nr
  then fail_short "Core_spectrum.fill_currents_pass2: buffer too short";
  for r = 0 to nr - 1 do
    (* ------------------------------- UNSAFE ------------------------------- *)
    (* SAFETY: [r < nr <= Array.length all, ax, rad, face]. *)
    if Array.length (Array.unsafe_get all r) < ng
       || Array.length (Array.unsafe_get ax r) < ng
       || Array.length (Array.unsafe_get rad r) < ng
       || Array.length (Array.unsafe_get face r) < ng
    then
      fail_short "Core_spectrum.fill_currents_pass2: row too short"
      (* ------------------------------- UNSAFE ------------------------------- *)
  done;
  for g = 0 to ng - 1 do
    load_group_params pr g st;
    fill_couplings m ~node_region ~d_reg:st.d_reg ~rem_reg:st.rem_reg st.coef st.diag;
    (* ------------------------------- UNSAFE ------------------------------- *)
    (* SAFETY: Lengths verified above; [0 <= g < ng], [0 <= r < nr]. *)
    let phi = Array.unsafe_get phi_all g in
    for r = 0 to nr - 1 do
      let nodes = Array.unsafe_get region_nodes r in
      let #(s_all, s_ax, s_rad, s_face) =
        project_region_all_pass2
          m
          ~coef:st.coef
          ~phi
          ~nodes
          ~ux_arr
          ~uy_arr
          ~sz_arr
          ~vx_arr
          ~vy_arr
          ~vz_arr
          ~cosa0
          ~cosa1
          ~cosa2
          ~sina0
          ~sina1
          ~sina2
      in
      Array.unsafe_set (Array.unsafe_get rad r) g (F.to_float s_rad);
      Array.unsafe_set (Array.unsafe_get ax r) g (F.to_float s_ax);
      Array.unsafe_set (Array.unsafe_get all r) g (F.to_float s_all);
      Array.unsafe_set (Array.unsafe_get face r) g (F.to_float s_face)
    done
    (* ------------------------------- UNSAFE ------------------------------- *)
  done
;;

(* Sign-weighted current spectra per region (all, axial, radial) and 3D face-resolved RMS
   current spectra from the converged fluxes using two zero-alloc streaming passes over
   energy groups so peak memory is O(N) rather than O(G * N). *)
let currents m (pr : problem) ~node_region st =
  let ng = pr.ng in
  let n = m.n in
  let nr = pr.nr in
  let cosa0 = F.of_float (Float.cos (axis_angle 0)) in
  let cosa1 = F.of_float (Float.cos (axis_angle 1)) in
  let cosa2 = F.of_float (Float.cos (axis_angle 2)) in
  let sina0 = F.of_float (Float.sin (axis_angle 0)) in
  let sina1 = F.of_float (Float.sin (axis_angle 1)) in
  let sina2 = F.of_float (Float.sin (axis_angle 2)) in
  let tx = Array.make n 0.0 in
  let ty = Array.make n 0.0 in
  let tz = Array.make n 0.0 in
  let tf = Array.make n 0.0 in
  (* Pass 1: integrate group currents per node to determine sign-weighting directions. *)
  for g = 0 to ng - 1 do
    load_group_params pr g st;
    fill_couplings m ~node_region ~d_reg:st.d_reg ~rem_reg:st.rem_reg st.coef st.diag;
    accum_currents_pass1
      m
      ~coef:st.coef
      ~phi:st.phi.(g)
      ~tx
      ~ty
      ~tz
      ~tf
      ~cosa0
      ~cosa1
      ~cosa2
      ~sina0
      ~sina1
      ~sina2
  done;
  (* Compute per-node unit direction weights using each region's peak current norm. *)
  let ux_arr = Array.make n 0.0 in
  let uy_arr = Array.make n 0.0 in
  let sz_arr = Array.make n 0.0 in
  let vx_arr = Array.make n 0.0 in
  let vy_arr = Array.make n 0.0 in
  let vz_arr = Array.make n 0.0 in
  for r = 0 to nr - 1 do
    let nodes = m.region_nodes.(r) in
    let n_nodes = Array.length nodes in
    let mutable max_j_r = 0.0 in
    let mutable max_f_r = 0.0 in
    for t = 0 to n_nodes - 1 do
      let i = nodes.(t) in
      let n3 = Float.hypot (Float.hypot tx.(i) ty.(i)) tz.(i) in
      if n3 > max_j_r then max_j_r <- n3;
      if tf.(i) > max_f_r then max_f_r <- tf.(i)
    done;
    (* [1e-9 * max_f_r] sits just above the CG linear-solver floor
       ([sqrt(1e-20) = 1e-10]), suppressing opposing-face floating-point cancellation
       noise while staying identical ([1e-6 * max_j_r]) on every region with genuine net
       current ([>= 1e-3 * max_f_r]). *)
    let eps_j = Float.max (1e-6 *. max_j_r) (1e-9 *. max_f_r) in
    for t = 0 to n_nodes - 1 do
      let i = nodes.(t) in
      let vol = m.vol.(i) in
      let txi = tx.(i) in
      let tyi = ty.(i) in
      let tzi = tz.(i) in
      let rn = Float.hypot txi tyi in
      let n3 = Float.hypot rn tzi in
      if rn > eps_j
      then (
        ux_arr.(i) <- vol *. (txi /. rn);
        uy_arr.(i) <- vol *. (tyi /. rn));
      if Float.abs tzi > eps_j then sz_arr.(i) <- (vol *. if tzi >= 0.0 then 1.0 else -1.0);
      if n3 > eps_j
      then (
        vx_arr.(i) <- vol *. (txi /. n3);
        vy_arr.(i) <- vol *. (tyi /. n3);
        vz_arr.(i) <- vol *. (tzi /. n3))
    done
  done;
  (* Pass 2: project each group's node currents directly into output [nr][ng] rows. *)
  let all = make_rows ~nrows:nr ~ncols:ng in
  let ax = make_rows ~nrows:nr ~ncols:ng in
  let rad = make_rows ~nrows:nr ~ncols:ng in
  let face = make_rows ~nrows:nr ~ncols:ng in
  fill_currents_pass2
    m
    pr
    ~node_region
    st
    ~ux_arr
    ~uy_arr
    ~sz_arr
    ~vx_arr
    ~vy_arr
    ~vz_arr
    ~cosa0
    ~cosa1
    ~cosa2
    ~sina0
    ~sina1
    ~sina2
    ~all
    ~ax
    ~rad
    ~face;
  all, ax, rad, face
;;

let[@zero_alloc] prolong_warm
  ~n
  ~ng
  ~nb
  ~(node_region : int array)
  ~(old_broad : float array)
  ~(bst_phi : float array array)
  ~(bsum : float array)
  ~(init : float array array)
  ~(st_phi : float array array)
  =
  if Array.length node_region < n
     || Array.length old_broad < nb * n
     || Array.length bst_phi < nb
     || Array.length st_phi < ng
  then fail_short "Core_spectrum.prolong_warm: buffer too short";
  for f = 0 to ng - 1 do
    let b = Int.min (nb - 1) (f * nb / ng) in
    let ob_off = b * n in
    (* ------------------------------- UNSAFE ------------------------------- *)
    (* SAFETY: [0 <= b < nb <= Array.length bst_phi],
       [0 <= f < ng <= Array.length st_phi],
       [ob_off + i < nb * n <= Array.length old_broad]. *)
    let nb_phi = Array.unsafe_get bst_phi b in
    let dst = Array.unsafe_get st_phi f in
    for i = 0 to n - 1 do
      let obi = Array.unsafe_get old_broad (ob_off + i) in
      let nb_i = Array.unsafe_get nb_phi i in
      if obi > 0.0
      then Array.unsafe_set dst i (Array.unsafe_get dst i *. (nb_i /. obi))
      else (
        let r = Array.unsafe_get node_region i in
        let s = Array.unsafe_get bsum ((r * nb) + b) in
        Array.unsafe_set
          dst
          i
          (if s > 0.0
           then nb_i *. Array.unsafe_get (Array.unsafe_get init r) f /. s
           else 0.0))
    done
    (* ------------------------------- UNSAFE ------------------------------- *)
  done
;;

let[@zero_alloc] prolong_cold
  ~n
  ~ng
  ~nb
  ~(node_region : int array)
  ~(bst_phi : float array array)
  ~(bsum : float array)
  ~(init : float array array)
  ~(st_phi : float array array)
  =
  if Array.length node_region < n || Array.length bst_phi < nb || Array.length st_phi < ng
  then fail_short "Core_spectrum.prolong_cold: buffer too short";
  for f = 0 to ng - 1 do
    let b = Int.min (nb - 1) (f * nb / ng) in
    (* ------------------------------- UNSAFE ------------------------------- *)
    (* SAFETY: [0 <= b < nb], [0 <= f < ng], [0 <= i < n]. *)
    let nb_phi = Array.unsafe_get bst_phi b in
    let dst = Array.unsafe_get st_phi f in
    for i = 0 to n - 1 do
      let r = Array.unsafe_get node_region i in
      let s = Array.unsafe_get bsum ((r * nb) + b) in
      Array.unsafe_set
        dst
        i
        (if s > 0.0
         then
           Array.unsafe_get nb_phi i *. Array.unsafe_get (Array.unsafe_get init r) f /. s
         else 0.0)
    done
    (* ------------------------------- UNSAFE ------------------------------- *)
  done
;;

let[@zero_alloc] compute_region_volumes m (out : float array) =
  let nr = Array.length m.region_nodes in
  let vol = m.vol in
  if Array.length out < nr || Array.length vol < m.n
  then fail_short "Core_spectrum.compute_region_volumes: buffer too short";
  for r = 0 to nr - 1 do
    (* ------------------------------- UNSAFE ------------------------------- *)
    (* SAFETY: Lengths verified above; [build_mesh] guarantees [nodes.(t) < m.n]. *)
    let nodes = Array.unsafe_get m.region_nodes r in
    let n_nodes = Array.length nodes in
    let mutable s = #0.0 in
    for t = 0 to n_nodes - 1 do
      let i = Array.unsafe_get nodes t in
      s <- F.add s (F.of_float (Array.unsafe_get vol i))
    done;
    Array.unsafe_set out r (F.to_float s)
    (* ------------------------------- UNSAFE ------------------------------- *)
  done
;;

(* - functions section - *)

let spx_layout
  ?(n_active = 8)
  ?(n_blanket = 3)
  ?(n_plenum = 2)
  ~pitch_cm
  ~region
  (cols : assembly array)
  =
  if n_active < 1
  then Error (E.Invalid_n_active n_active)
  else if n_blanket < 1
  then Error (E.Invalid_n_blanket n_blanket)
  else if n_plenum < 1
  then Error (E.Invalid_n_plenum n_plenum)
  else (
    let nz = (2 * n_plenum) + (2 * n_blanket) + n_active in
    let z_edges_cm = Array.make (nz + 1) 0.0 in
    let ax_zone = Array.make nz Lower_plenum in
    let dz_pl = 20.0 /. Float.of_int n_plenum in
    let dz_bl = 30.0 /. Float.of_int n_blanket in
    let dz_ac = 100.0 /. Float.of_int n_active in
    let mutable k = 0 in
    for _ = 1 to n_plenum do
      z_edges_cm.(k + 1) <- z_edges_cm.(k) +. dz_pl;
      ax_zone.(k) <- Lower_plenum;
      k <- k + 1
    done;
    for _ = 1 to n_blanket do
      z_edges_cm.(k + 1) <- z_edges_cm.(k) +. dz_bl;
      ax_zone.(k) <- Lower_blanket;
      k <- k + 1
    done;
    for _ = 1 to n_active do
      z_edges_cm.(k + 1) <- z_edges_cm.(k) +. dz_ac;
      ax_zone.(k) <- Active;
      k <- k + 1
    done;
    for _ = 1 to n_blanket do
      z_edges_cm.(k + 1) <- z_edges_cm.(k) +. dz_bl;
      ax_zone.(k) <- Upper_blanket;
      k <- k + 1
    done;
    for _ = 1 to n_plenum do
      z_edges_cm.(k + 1) <- z_edges_cm.(k) +. dz_pl;
      ax_zone.(k) <- Upper_plenum;
      k <- k + 1
    done;
    let n_col = Array.length cols in
    let mutable missing = None in
    let node_region = Array.make (nz * n_col) 0 in
    for i = 0 to (nz * n_col) - 1 do
      let name = region_name cols.(i mod n_col).zone ax_zone.(i / n_col) in
      (* Match [atome-nuclear]: a bundle without a neutron-guide region uses the
         diluent's. *)
      let found =
        match region name, name with
        | None, "neutron_guide" -> region "dimep_dil"
        | r, _ -> r
      in
      match found with
      | Some r -> node_region.(i) <- r
      | None -> missing <- Some name
    done;
    match missing with
    | Some name -> Error (E.Missing_bundle_region name)
    | None -> Ok { pitch_cm; cols; z_edges_cm; node_region })
;;

let solve
  ?(log = Atome_log.noop)
  ?(max_outer = 60)
  ?(tol = 1e-5)
  ?init_phi
  (l : layout)
  regions
  ~init
  =
  let nr = Array.length regions in
  if nr = 0 || Array.length init <> nr
  then Error E.Empty_or_mismatched_regions
  else (
    let ng = Array.length regions.(0).sig_rem in
    let m = build_mesh l ~n_regions:nr in
    let node_region = l.node_region in
    let pr = problem_of_regions ng regions in
    let st = make_state m ng in
    let mutable k = 1.0 in
    let warm_started =
      match init_phi with
      | Some p0
        when Array.length p0 = ng
             && (ng = 0 || Array.length p0.(0) = m.n)
             && Array.for_all (fun row -> Array.length row = m.n) p0 ->
        for f = 0 to ng - 1 do
          Array.blit p0.(f) 0 st.phi.(f) 0 m.n
        done;
        [%log.t.info log "core spectrum warm-started from previous node flux"];
        true
      | _ -> false
    in
    (* 1. Broad-group solve: converged spatial shape and k in 12 blocks of the fine
          groups. Always run so a warm-started perturbed branch gets the new branch's k
          and global spatial tilt in <1 s instead of converging them at 1968G. *)
    let nb = Int.min 12 ng in
    let[@inline always] block f = Int.min (nb - 1) (f * nb / ng) in
    let bp = broad_problem pr ~w:init ~nb in
    let bst = make_state m nb in
    let old_broad =
      if warm_started
      then (
        let ob = Array.make (nb * m.n) 0.0 in
        for f = 0 to ng - 1 do
          let b = block f in
          let ob_off = b * m.n in
          let src = st.phi.(f) in
          for i = 0 to m.n - 1 do
            ob.(ob_off + i) <- ob.(ob_off + i) +. src.(i)
          done
        done;
        for b = 0 to nb - 1 do
          Array.blit ob (b * m.n) bst.phi.(b) 0 m.n
        done;
        ob)
      else (
        for g = 0 to nb - 1 do
          Array.fill bst.phi.(g) 0 m.n 1.0
        done;
        [||])
    in
    let mutable p_old = F.to_float (production_u m bp ~node_region bst) in
    let mutable solve_err =
      if p_old > 0.0 && Float.is_finite p_old
      then None
      else Some E.Zero_fission_production
    in
    let mutable it_b = 0 in
    let mutable dk = 1.0 in
    while Option.is_none solve_err && it_b < 2000 && dk > 1e-8 do
      ignore (sweep m bp ~node_region ~k:(F.of_float k) bst);
      let p_new = F.to_float (production_u m bp ~node_region bst) in
      if not (p_new > 0.0 && Float.is_finite p_new)
      then solve_err <- Some E.Zero_fission_production
      else (
        let k_new = k *. p_new /. p_old in
        if not (k_new > 0.0 && Float.is_finite k_new)
        then solve_err <- Some E.Non_finite_solution
        else (
          dk <- Float.abs (k_new -. k);
          k <- k_new;
          p_old <- p_new;
          it_b <- it_b + 1))
    done;
    match solve_err with
    | Some e -> Error e
    | None ->
      let broad_iterations = it_b in
      let broad_k = k in
      [%log.t.info
        log "core spectrum broad start" (broad_iterations : int) (broad_k : float)];
      (* 2. Prolongation: scale warm-started fine flux by the broad spatial ratio, or on a
         cold start multiply the broad flux by the region's fine shape in the block. *)
      let bsum = Array.make (nr * nb) 0.0 in
      for r = 0 to nr - 1 do
        let ir = init.(r) in
        let r_off = r * nb in
        for f = 0 to ng - 1 do
          let idx = r_off + block f in
          bsum.(idx) <- bsum.(idx) +. ir.(f)
        done
      done;
      if warm_started
      then
        prolong_warm
          ~n:m.n
          ~ng
          ~nb
          ~node_region
          ~old_broad
          ~bst_phi:bst.phi
          ~bsum
          ~init
          ~st_phi:st.phi
      else
        prolong_cold
          ~n:m.n
          ~ng
          ~nb
          ~node_region
          ~bst_phi:bst.phi
          ~bsum
          ~init
          ~st_phi:st.phi;
      (* 3. Fine-group outer iterations until the region spectra stop changing. Ping-pong
         two pre-allocated [nr][ng] buffers so outer iterations allocate zero heap memory
         and [spec_old] is returned directly without an extra copy. *)
      let mutable p_old = F.to_float (production_u m pr ~node_region st) in
      let mutable spec_old = make_rows ~nrows:nr ~ncols:ng in
      let mutable spec_cur = make_rows ~nrows:nr ~ncols:ng in
      fill_region_spectra m ~nr ~ng st.phi spec_old;
      let mutable outer = 0 in
      let mutable fine_done = false in
      let mutable fine_err =
        if p_old > 0.0 && Float.is_finite p_old
        then None
        else Some E.Zero_fission_production
      in
      while Option.is_none fine_err && outer < max_outer && not fine_done do
        let cg_its = sweep m pr ~node_region ~k:(F.of_float k) st in
        let p_new = F.to_float (production_u m pr ~node_region st) in
        if not (p_new > 0.0 && Float.is_finite p_new)
        then fine_err <- Some E.Zero_fission_production
        else (
          let k_new = k *. p_new /. p_old in
          if not (k_new > 0.0 && Float.is_finite k_new)
          then fine_err <- Some E.Non_finite_solution
          else (
            fill_region_spectra m ~nr ~ng st.phi spec_cur;
            let change = F.to_float (spectra_change_u ~nr ~ng spec_cur spec_old) in
            let dk = Float.abs (k_new -. k) in
            let iteration = outer in
            [%log.t.info
              log
                "core spectrum outer"
                (iteration : int)
                (k_new : float)
                (dk : float)
                (change : float)
                (cg_its : int)];
            k <- k_new;
            p_old <- p_new;
            let tmp = spec_old in
            spec_old <- spec_cur;
            spec_cur <- tmp;
            outer <- outer + 1;
            if dk < tol && change < 10.0 *. tol then fine_done <- true))
      done;
      (match fine_err with
       | Some e -> Error e
       | None ->
         let all, ax, rad, face = currents m pr ~node_region st in
         let region_volume = Array.make nr 0.0 in
         compute_region_volumes m region_volume;
         Ok
           { k_eff = k
           ; outers = outer
           ; region_flux = spec_old
           ; region_current = all
           ; region_current_axial = ax
           ; region_current_radial = rad
           ; region_current_face = face
           ; region_volume
           ; node_phi = st.phi
           }))
;;
