(* SPDX-License-Identifier: MIT *)

module E = Atome_error.Mf456
module R = Atome_error.Endf_record
module EG = Atome_error.Groupr
module F = Stdlib_upstream_compatible.Float_u

(* - constants section - *)

let electron_rest_mass_ev = 510998.95
let pair_threshold_ev = 2.0 *. electron_rest_mass_ev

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

(* - types section - *)

type kerma_reaction =
  { mt : int
  ; q_ev : float
  ; sigma_b : float
  ; avg_e_neutron_out_ev : float
  ; avg_e_gamma_out_ev : float
  ; mu_bar_cm : float
  }

type kerma_result =
  { energy_ev : float
  ; mt301_total_ev_b : float
  ; mt443_kinematic_ev_b : float
  ; elastic_recoil_ev_b : float
  }

type damage_result =
  { recoil_energy_ev : float
  ; damage_energy_ev : float
  ; nrt_displacements : float
  ; mt444_damage_xs_ev_b : float
  ; dpa_xs_b : float
  }

type photon_entry =
  { eg_ev : float
  ; es_ev : float
  ; lp : int
  ; lf : int
  ; table : Endf_tab.tab1
  }

type mf12_section =
  { mt : int
  ; za : int
  ; awr : float
  ; lo : int
  ; total_yield : Endf_tab.tab1 option
  ; entries : photon_entry array
  }

type mf13_section =
  { mt : int
  ; za : int
  ; awr : float
  ; total_xs : Endf_tab.tab1 option
  ; entries : photon_entry array
  }

type mf15_subsection =
  { lf : int
  ; p_e : Endf_tab.tab1
  ; spectrum : Endf_tab.tab2
  }

type mf15_section =
  { mt : int
  ; za : int
  ; awr : float
  ; subsections : mf15_subsection array
  }

type gaminr_collapse_result =
  { neutron_bounds_ev : float array
  ; photon_bounds_ev : float array
  ; transfer_csr : Gendf.csr_scatter
  ; emitted_photon_energy_ev_b : float array
  ; collapsed_photon_energy_ev_b : float array
  ; gamma_heating_ev_b : float array
  }

(* - internal helpers section - *)

let[@cold] err_endf e : ('a, E.t) result = Error (E.Endf_error e)
let[@cold] err_tab e : ('a, E.t) result = Error (E.Endf_tab_error e)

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

let[@inline] [@zero_alloc] find_group_desc_idx (bounds : float array) (e : float) : int =
  let g = Array.length bounds - 1 in
  if g <= 0 || e > bounds.(0) || e < bounds.(g)
  then -1
  else if e = bounds.(g)
  then g - 1
  else (
    let mutable lo = 0 in
    let mutable hi = g in
    while hi - lo > 1 do
      let mid = (lo + hi) lsr 1 in
      if bounds.(mid) >= e then lo <- mid else hi <- mid
    done;
    lo)
;;

let csr_of_dense ~rows ~cols (dense : float array) : Gendf.csr_scatter =
  let indptr = Array.make (rows + 1) 0 in
  let mutable nnz = 0 in
  for r = 0 to rows - 1 do
    for c = 0 to cols - 1 do
      if abs_float dense.((r * cols) + c) > 0.0 then nnz <- nnz + 1
    done
  done;
  let indices = Array.make nnz 0 in
  let values = Array.make nnz 0.0 in
  let mutable pos = 0 in
  for r = 0 to rows - 1 do
    indptr.(r) <- pos;
    for c = 0 to cols - 1 do
      let v = dense.((r * cols) + c) in
      if abs_float v > 0.0
      then (
        indices.(pos) <- c;
        values.(pos) <- v;
        pos <- pos + 1)
    done
  done;
  indptr.(rows) <- pos;
  { Gendf.n_rows = rows; n_cols = cols; indptr; indices; values }
;;

let eval_tab1_clamped (t : Endf_tab.tab1) (x : float) : float =
  match Endf_tab.eval_tab1 t x with
  | Ok v -> Float.max 0.0 v
  | Error _ ->
    let n = Array.length t.x in
    if n = 0
    then 0.0
    else if x < t.x.(0)
    then 0.0
    else if x > t.x.(n - 1)
    then 0.0
    else Float.max 0.0 t.y.(n - 1)
;;

(* - HEATR KERMA and NRT Lindhard section - *)

let[@inline] [@zero_alloc] elastic_recoil_kerma_u
  ~(awr : float#)
  ~(energy_ev : float#)
  ~(mu_bar_cm : float#)
  ~(sigma_el_b : float#)
  : float#
  =
  if F.to_float awr <= 0.0 || F.to_float energy_ev <= 0.0 || F.to_float sigma_el_b <= 0.0
  then #0.0
  else (
    let ap1 = F.add awr #1.0 in
    let factor = F.div (F.mul #2.0 awr) (F.mul ap1 ap1) in
    let mu_c = F.max (F.of_float (-1.0)) (F.min #1.0 mu_bar_cm) in
    F.mul (F.mul (F.mul factor (F.sub #1.0 mu_c)) energy_ev) sigma_el_b)
;;

let[@inline] elastic_recoil_kerma
  ~(awr : float)
  ~(energy_ev : float)
  ~(mu_bar_cm : float)
  ~(sigma_el_b : float)
  : float
  =
  F.to_float
    (elastic_recoil_kerma_u
       ~awr:(F.of_float awr)
       ~energy_ev:(F.of_float energy_ev)
       ~mu_bar_cm:(F.of_float mu_bar_cm)
       ~sigma_el_b:(F.of_float sigma_el_b))
;;

let compute_kerma ~(awr : float) ~(energy_ev : float) (reactions : kerma_reaction list)
  : kerma_result
  =
  let rec loop rs mt301 mt443 el_kerma =
    match rs with
    | [] ->
      { energy_ev
      ; mt301_total_ev_b = mt301
      ; mt443_kinematic_ev_b = mt443
      ; elastic_recoil_ev_b = el_kerma
      }
    | (r : kerma_reaction) :: rest ->
      if r.sigma_b <= 0.0
      then loop rest mt301 mt443 el_kerma
      else if r.mt = 2
      then (
        let ke =
          elastic_recoil_kerma
            ~awr
            ~energy_ev
            ~mu_bar_cm:r.mu_bar_cm
            ~sigma_el_b:r.sigma_b
        in
        loop rest (mt301 +. ke) (mt443 +. ke) (el_kerma +. ke))
      else (
        let e_tot = energy_ev +. r.q_ev -. r.avg_e_neutron_out_ev in
        let e_kin = e_tot -. r.avg_e_gamma_out_ev in
        loop
          rest
          (mt301 +. (Float.max 0.0 e_tot *. r.sigma_b))
          (mt443 +. (Float.max 0.0 e_kin *. r.sigma_b))
          el_kerma)
  in
  loop reactions 0.0 0.0 0.0
;;

let[@inline] lindhard_eval ~inv_e_l ~k_l (recoil_energy_ev : float) : float =
  if recoil_energy_ev <= 0.0
  then 0.0
  else (
    let eps = recoil_energy_ev *. inv_e_l in
    let g_eps = eps +. (0.40244 *. (eps ** 0.75)) +. (3.4008 *. (eps ** (1.0 /. 6.0))) in
    recoil_energy_ev /. (1.0 +. (k_l *. g_eps)))
;;

let lindhard_damage_energy ~(z : int) ~(a : float) ~(recoil_energy_ev : float) : float =
  if recoil_energy_ev <= 0.0 || z <= 0 || a <= 0.0
  then 0.0
  else (
    let zf = float_of_int z in
    let e_l = 86.931 *. (zf ** (7.0 /. 3.0)) in
    let k_l = 0.1337 *. (zf ** (1.0 /. 6.0)) *. sqrt (zf /. a) in
    lindhard_eval ~inv_e_l:(1.0 /. e_l) ~k_l recoil_energy_ev)
;;

let[@inline] [@zero_alloc] nrt_displacements_u
  ~(ed_ev : float#)
  ~(damage_energy_ev : float#)
  : float#
  =
  let ed = F.to_float ed_ev in
  let td = F.to_float damage_energy_ev in
  if ed <= 0.0 || td < ed
  then #0.0
  else if td < 2.5 *. ed
  then #1.0
  else F.div (F.mul (F.of_float 0.8) damage_energy_ev) (F.mul #2.0 ed_ev)
;;

let[@inline] nrt_displacements ~(ed_ev : float) ~(damage_energy_ev : float) : float =
  F.to_float
    (nrt_displacements_u
       ~ed_ev:(F.of_float ed_ev)
       ~damage_energy_ev:(F.of_float damage_energy_ev))
;;

let elastic_damage_mt444
  ~(z : int)
  ~(a : float)
  ~(ed_ev : float)
  ~(energy_ev : float)
  ~(sigma_el_b : float)
  ?(mu_bar_cm = 0.0)
  ()
  : damage_result
  =
  let ap1 = a +. 1.0 in
  let factor = 2.0 *. a /. (ap1 *. ap1) in
  let avg_recoil = factor *. (1.0 -. mu_bar_cm) *. energy_ev in
  let valid_za = z > 0 && a > 0.0 in
  let inv_e_l, k_l =
    if valid_za
    then (
      let zf = float_of_int z in
      ( 1.0 /. (86.931 *. (zf ** (7.0 /. 3.0)))
      , 0.1337 *. (zf ** (1.0 /. 6.0)) *. sqrt (zf /. a) ))
    else 0.0, 0.0
  in
  let avg_t_dam = if valid_za then lindhard_eval ~inv_e_l ~k_l avg_recoil else 0.0 in
  let nrt_d = nrt_displacements ~ed_ev ~damage_energy_ev:avg_t_dam in
  let mutable td_sum = 0.0 in
  if valid_za
  then
    for i = 0 to Iarray.length gl8_x - 1 do
      let mu = Iarray.get gl8_x i in
      let w = Iarray.get gl8_w i in
      let p_mu = 0.5 *. (1.0 +. (3.0 *. mu_bar_cm *. mu)) in
      let t_rec = factor *. (1.0 -. mu) *. energy_ev in
      let t_dam = lindhard_eval ~inv_e_l ~k_l t_rec in
      td_sum <- td_sum +. (w *. Float.max 0.0 p_mu *. t_dam)
    done;
  let mt444 = Float.max 0.0 (td_sum *. sigma_el_b) in
  let dpa_xs_b = if ed_ev > 0.0 then 0.8 *. mt444 /. (2.0 *. ed_ev) else 0.0 in
  { recoil_energy_ev = avg_recoil
  ; damage_energy_ev = avg_t_dam
  ; nrt_displacements = nrt_d
  ; mt444_damage_xs_ev_b = mt444
  ; dpa_xs_b
  }
;;

(* - GAMINR MF=12/13/15 parser section - *)

let parse_photon_entries (tape : Endf_record.tape) ~(start_idx : int) ~(nk : int)
  : (Endf_tab.tab1 option * photon_entry array * int, E.t) result
  =
  let n = Endf_record.tape_length tape in
  let parse_one idx =
    if idx >= n
    then err_endf R.Unexpected_eof_list_header
    else (
      match Endf_tab.parse_tab1_tape tape idx with
      | Error e -> err_tab e
      | Ok (t1, next_idx) ->
        Ok ({ eg_ev = t1.c1; es_ev = t1.c2; lp = t1.l1; lf = t1.l2; table = t1 }, next_idx))
  in
  let total_res =
    if nk > 1
    then
      if start_idx >= n
      then err_endf R.Unexpected_eof_list_header
      else (
        match Endf_tab.parse_tab1_tape tape start_idx with
        | Error e -> err_tab e
        | Ok (tot, next_idx) -> Ok (Some tot, next_idx))
    else Ok (None, start_idx)
  in
  match total_res with
  | Error e -> Error e
  | Ok (total_opt, cur0) ->
    let rec loop k cur acc =
      if k >= nk
      then Ok (total_opt, Array.of_list (List.rev acc), cur)
      else (
        match parse_one cur with
        | Error e -> Error e
        | Ok (entry, next_idx) -> loop (k + 1) next_idx (entry :: acc))
    in
    loop 0 cur0 []
;;

let skip_to_send (tape : Endf_record.tape) (idx : int) ~(mf : int) ~(mt : int) : int =
  let n = Endf_record.tape_length tape in
  let rec loop i =
    if i >= n then n else if tape.mf.(i) = mf && tape.mt.(i) = mt then loop (i + 1) else i
  in
  loop idx
;;

let parse_mf12_tape (tape : Endf_record.tape) : (mf12_section list, E.t) result =
  let n = Endf_record.tape_length tape in
  let rec loop i acc =
    if i >= n
    then Ok (List.rev acc)
    else (
      let mf = tape.mf.(i) in
      let mt = tape.mt.(i) in
      if mf <> 12 || mt = 0
      then loop (i + 1) acc
      else (
        match Endf_record.parse_cont_tape tape i with
        | Error e -> err_endf e
        | Ok head ->
          let za = int_of_float (Float.round head.c1) in
          let awr = head.c2 in
          let lo = head.l1 in
          let nk = head.n1 in
          if lo = 1
          then (
            match parse_photon_entries tape ~start_idx:(i + 1) ~nk with
            | Error e -> Error e
            | Ok (total_yield, entries, next_idx) ->
              loop next_idx ({ mt; za; awr; lo; total_yield; entries } :: acc))
          else if lo = 2
          then (
            let next_idx = skip_to_send tape (i + 1) ~mf:12 ~mt in
            loop next_idx ({ mt; za; awr; lo; total_yield = None; entries = [||] } :: acc))
          else Error (E.Unsupported_law { mf = 12; law = lo })))
  in
  loop 0 []
;;

let parse_mf13_tape (tape : Endf_record.tape) : (mf13_section list, E.t) result =
  let n = Endf_record.tape_length tape in
  let rec loop i acc =
    if i >= n
    then Ok (List.rev acc)
    else (
      let mf = tape.mf.(i) in
      let mt = tape.mt.(i) in
      if mf <> 13 || mt = 0
      then loop (i + 1) acc
      else (
        match Endf_record.parse_cont_tape tape i with
        | Error e -> err_endf e
        | Ok head ->
          let za = int_of_float (Float.round head.c1) in
          let awr = head.c2 in
          let nk = head.n1 in
          (match parse_photon_entries tape ~start_idx:(i + 1) ~nk with
           | Error e -> Error e
           | Ok (total_xs, entries, next_idx) ->
             loop next_idx ({ mt; za; awr; total_xs; entries } :: acc))))
  in
  loop 0 []
;;

let parse_mf15_tape (tape : Endf_record.tape) : (mf15_section list, E.t) result =
  let n = Endf_record.tape_length tape in
  let rec loop i acc =
    if i >= n
    then Ok (List.rev acc)
    else (
      let mf = tape.mf.(i) in
      let mt = tape.mt.(i) in
      if mf <> 15 || mt = 0
      then loop (i + 1) acc
      else (
        match Endf_record.parse_cont_tape tape i with
        | Error e -> err_endf e
        | Ok head ->
          let za = int_of_float (Float.round head.c1) in
          let awr = head.c2 in
          let nc = head.n1 in
          let rec read_subs k cur sub_acc =
            if k >= nc
            then Ok (Array.of_list (List.rev sub_acc), cur)
            else if cur >= n
            then err_endf R.Unexpected_eof_list_header
            else (
              match Endf_tab.parse_tab1_tape tape cur with
              | Error e -> err_tab e
              | Ok (p_e, t2_idx) ->
                let lf = p_e.l2 in
                if lf <> 1
                then Error (E.Unsupported_law { mf = 15; law = lf })
                else if t2_idx >= n
                then err_endf R.Unexpected_eof_list_header
                else (
                  match Endf_tab.parse_tab2_tape tape t2_idx with
                  | Error e -> err_tab e
                  | Ok (spectrum, next_idx) ->
                    read_subs (k + 1) next_idx ({ lf; p_e; spectrum } :: sub_acc)))
          in
          (match read_subs 0 (i + 1) [] with
           | Error e -> Error e
           | Ok (subsections, next_idx) ->
             loop next_idx ({ mt; za; awr; subsections } :: acc))))
  in
  loop 0 []
;;

let parse_gaminr_string (s : string)
  : (mf12_section list * mf13_section list * mf15_section list, E.t) result
  =
  match Endf_record.read_tape s with
  | Error e -> err_endf e
  | Ok tape ->
    (match parse_mf12_tape tape with
     | Error e -> Error e
     | Ok m12 ->
       (match parse_mf13_tape tape with
        | Error e -> Error e
        | Ok m13 ->
          (match parse_mf15_tape tape with
           | Error e -> Error e
           | Ok m15 -> Ok (m12, m13, m15))))
;;

(* - GAMINR collapse and gamma heating section - *)

let klein_nishina_energy_transfer_fraction ~(e_gamma_ev : float) : float =
  if e_gamma_ev <= 0.0 || not (Float.is_finite e_gamma_ev)
  then 0.0
  else (
    let alpha = e_gamma_ev /. electron_rest_mass_ev in
    if alpha < 1.0e-5
    then alpha
    else (
      (* Integrate Klein-Nishina differential XS over mu in [-1, 1] with 8-pt GL *)
      let mutable sig_c = #0.0 in
      let mutable sig_tr = #0.0 in
      for i = 0 to Iarray.length gl8_x - 1 do
        let mu = Iarray.get gl8_x i in
        let w = Iarray.get gl8_w i in
        let om = 1.0 -. mu in
        let p = 1.0 /. (1.0 +. (alpha *. om)) in
        let dkn = p *. p *. (p +. (1.0 /. p) -. (1.0 -. (mu *. mu))) in
        sig_c <- F.add sig_c (F.of_float (w *. dkn));
        sig_tr <- F.add sig_tr (F.of_float (w *. dkn *. (1.0 -. p)))
      done;
      let sc = F.to_float sig_c in
      if sc > 0.0 then F.to_float sig_tr /. sc else 0.0))
;;

let gamma_kerma
  ~(e_gamma_ev : float)
  ~(sigma_pe_b : float)
  ~(sigma_compton_b : float)
  ~(sigma_pair_b : float)
  : float
  =
  if e_gamma_ev <= 0.0
  then 0.0
  else (
    let k_pe = e_gamma_ev *. Float.max 0.0 sigma_pe_b in
    let f_kn = klein_nishina_energy_transfer_fraction ~e_gamma_ev in
    let k_c = e_gamma_ev *. f_kn *. Float.max 0.0 sigma_compton_b in
    let k_pp =
      if e_gamma_ev > pair_threshold_ev
      then (e_gamma_ev -. pair_threshold_ev) *. Float.max 0.0 sigma_pair_b
      else 0.0
    in
    k_pe +. k_c +. k_pp)
;;

let collapse_continuum_mf15
  (sub : mf15_subsection)
  ~(e_in_ev : float)
  ~(photon_bounds_ev : float array)
  : float array * float
  =
  let gg = Array.length photon_bounds_ev - 1 in
  let out = Array.make gg 0.0 in
  let mutable norm = #0.0 in
  let mutable e_mean = #0.0 in
  for pg = 0 to gg - 1 do
    let e_hi = photon_bounds_ev.(pg) in
    let e_lo = photon_bounds_ev.(pg + 1) in
    let half = 0.5 *. (e_hi -. e_lo) in
    let mid = 0.5 *. (e_hi +. e_lo) in
    let mutable grp_int = #0.0 in
    let mutable grp_e = #0.0 in
    for q = 0 to Iarray.length gl8_x - 1 do
      let eg = mid +. (half *. Iarray.get gl8_x q) in
      let w = half *. Iarray.get gl8_w q in
      let g_val =
        match Endf_tab.eval_tab2 sub.spectrum e_in_ev eg with
        | Ok v -> Float.max 0.0 v
        | Error _ -> 0.0
      in
      grp_int <- F.add grp_int (F.of_float (w *. g_val));
      grp_e <- F.add grp_e (F.of_float (w *. g_val *. eg))
    done;
    let gi = F.to_float grp_int in
    out.(pg) <- gi;
    norm <- F.add norm grp_int;
    e_mean <- F.add e_mean grp_e
  done;
  let norm = F.to_float norm in
  let e_mean = F.to_float e_mean in
  if norm > 0.0
  then (
    for pg = 0 to gg - 1 do
      out.(pg) <- out.(pg) /. norm
    done;
    out, e_mean /. norm)
  else out, 0.0
;;

let collapse_gaminr
  ~(neutron_bounds_ev : float array)
  ~(photon_bounds_ev : float array)
  ?(mf3_xs = [])
  ?(mf12 = [])
  ?(mf13 = [])
  ?(mf15 = [])
  ?photon_xs
  ()
  : (gaminr_collapse_result, EG.t) result
  =
  if (not (validate_bounds neutron_bounds_ev)) || not (validate_bounds photon_bounds_ev)
  then Error EG.Invalid_group_bounds
  else (
    let gn = Array.length neutron_bounds_ev - 1 in
    let gg = Array.length photon_bounds_ev - 1 in
    let dense = Array.make (gg * gn) 0.0 in
    let emitted = Array.make gn 0.0 in
    let collapsed = Array.make gn 0.0 in
    let find_mf3 mt = List.assoc_opt mt mf3_xs in
    let find_mf15 mt = List.find_opt (fun (s : mf15_section) -> s.mt = mt) mf15 in
    let add_entry ~awr ~mt ~src ~e_in ~prod_xs (ent : photon_entry) =
      if prod_xs > 0.0
      then
        if ent.lf = 2
        then (
          let eg =
            if ent.lp = 2 then ent.eg_ev +. (awr /. (awr +. 1.0) *. e_in) else ent.eg_ev
          in
          emitted.(src) <- emitted.(src) +. (eg *. prod_xs);
          let pg = find_group_desc_idx photon_bounds_ev eg in
          if pg >= 0 then dense.((pg * gn) + src) <- dense.((pg * gn) + src) +. prod_xs)
        else (
          match find_mf15 mt with
          | None -> ()
          | Some s15 ->
            Array.iter
              (fun sub ->
                let p_sub = eval_tab1_clamped sub.p_e e_in in
                if p_sub > 0.0
                then (
                  let w = prod_xs *. p_sub in
                  let frac, e_mean =
                    collapse_continuum_mf15 sub ~e_in_ev:e_in ~photon_bounds_ev
                  in
                  emitted.(src) <- emitted.(src) +. (w *. e_mean);
                  for pg = 0 to gg - 1 do
                    dense.((pg * gn) + src) <- dense.((pg * gn) + src) +. (w *. frac.(pg))
                  done))
              s15.subsections)
    in
    for src = 0 to gn - 1 do
      let e_hi = neutron_bounds_ev.(src) in
      let e_lo = neutron_bounds_ev.(src + 1) in
      let e_in = sqrt (e_hi *. e_lo) in
      List.iter
        (fun (s12 : mf12_section) ->
          match find_mf3 s12.mt with
          | None -> ()
          | Some sig_fn ->
            let sig_r = Float.max 0.0 (sig_fn e_in) in
            if sig_r > 0.0
            then
              Array.iter
                (fun ent ->
                  let y = eval_tab1_clamped ent.table e_in in
                  add_entry ~awr:s12.awr ~mt:s12.mt ~src ~e_in ~prod_xs:(y *. sig_r) ent)
                s12.entries)
        mf12;
      List.iter
        (fun (s13 : mf13_section) ->
          Array.iter
            (fun ent ->
              let xs = eval_tab1_clamped ent.table e_in in
              add_entry ~awr:s13.awr ~mt:s13.mt ~src ~e_in ~prod_xs:xs ent)
            s13.entries)
        mf13;
      let mutable c_e = 0.0 in
      for pg = 0 to gg - 1 do
        let eg_mid = 0.5 *. (photon_bounds_ev.(pg) +. photon_bounds_ev.(pg + 1)) in
        c_e <- c_e +. (eg_mid *. dense.((pg * gn) + src))
      done;
      collapsed.(src) <- c_e
    done;
    let gamma_heating_ev_b =
      match photon_xs with
      | None -> Array.make gg 0.0
      | Some fn ->
        Array.init gg (fun pg ->
          let eg_mid = 0.5 *. (photon_bounds_ev.(pg) +. photon_bounds_ev.(pg + 1)) in
          let pe, comp, pp = fn eg_mid in
          gamma_kerma
            ~e_gamma_ev:eg_mid
            ~sigma_pe_b:pe
            ~sigma_compton_b:comp
            ~sigma_pair_b:pp)
    in
    Ok
      { neutron_bounds_ev = Array.copy neutron_bounds_ev
      ; photon_bounds_ev = Array.copy photon_bounds_ev
      ; transfer_csr = csr_of_dense ~rows:gg ~cols:gn dense
      ; emitted_photon_energy_ev_b = emitted
      ; collapsed_photon_energy_ev_b = collapsed
      ; gamma_heating_ev_b
      })
;;
