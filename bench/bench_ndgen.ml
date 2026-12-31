(* SPDX-License-Identifier: MIT *)

(** In-process OxCaml kernel microbenchmark suite for [atome-ndgen].

    Measures exact wall-clock latency distributions ([min], [median], [p95], [mean]),
    throughput, live GC allocation ([minor_words/call], [major_words/call]) proving
    zero-allocation on compiler-checked [[@zero_alloc]] unboxed [float#]/[int64_u]
    kernels, and multi-domain scaling ([1, 2, 4, 8] domains) for [RECONR] and [BROADR] on
    real ENDF/B-VIII.0 [Pu-241] data. *)

open Atome_units
open Atome_endf
open Atome_bundle
module F = Stdlib_upstream_compatible.Float_u
module I64 = Stdlib_upstream_compatible.Int64_u

(* - timing and allocation harness section - *)

type bench_row =
  { name : string
  ; scale : string
  ; iters : int
  ; min_us : float
  ; median_us : float
  ; p95_us : float
  ; mean_us : float
  ; throughput : float
  ; unit : string
  ; minor_words : float
  ; major_words : float
  ; detail : string
  }

type domain_row =
  { kernel : string
  ; domains : int
  ; knots : int
  ; median_ms : float
  ; kknots_per_s : float
  ; speedup_vs_1d : float
  ; efficiency_pct : float
  }

let now_s () : float = Unix.gettimeofday ()

let percentile_sorted (arr : float array) (q : float) : float =
  let n = Array.length arr in
  if n = 0
  then 0.0
  else (
    let idx = Int.of_float (Float.floor (q *. Float.of_int (n - 1))) in
    let idx = if idx < 0 then 0 else if idx >= n then n - 1 else idx in
    arr.(idx))
;;

let median_sorted (arr : float array) : float =
  let n = Array.length arr in
  if n = 0
  then 0.0
  else if n mod 2 = 1
  then arr.(n / 2)
  else 0.5 *. (arr.((n / 2) - 1) +. arr.(n / 2))
;;

let measure_alloc (n_calls : int) (f : int -> unit) : float * float =
  let n = if n_calls < 1 then 1 else n_calls in
  f n;
  let before = Gc.quick_stat () in
  f n;
  let after = Gc.quick_stat () in
  let inv = 1.0 /. Float.of_int n in
  ( Float.max 0.0 ((after.minor_words -. before.minor_words) *. inv)
  , Float.max 0.0 ((after.major_words -. before.major_words) *. inv) )
;;

let bench_kernel
  ~(name : string)
  ~(scale : string)
  ~(min_ms : float)
  ~(samples : int)
  ~(fixed_batch : int option)
  ~(ops_per_call : float)
  ~(unit : string)
  ~(detail : string)
  ?(alloc_calls : int = 0)
  (f : int -> unit)
  : bench_row
  =
  let target_sample_s = Float.max 0.005 (min_ms *. 1e-3 /. Float.of_int samples) in
  let batch =
    match fixed_batch with
    | Some b -> Int.max 1 b
    | None ->
      f 1;
      let mutable b = 1 in
      let mutable done_calib = false in
      while not done_calib do
        let t0 = now_s () in
        f b;
        let dt = now_s () -. t0 in
        if dt >= target_sample_s || b >= 1_000_000 then done_calib <- true else b <- b * 2
      done;
      b
  in
  (* Warmup batch before collecting sample distribution. *)
  f batch;
  let times_us = Array.make samples 0.0 in
  let mutable sum_us = 0.0 in
  for s = 0 to samples - 1 do
    let t0 = now_s () in
    f batch;
    let dt_us = (now_s () -. t0) *. 1.0e6 /. Float.of_int batch in
    times_us.(s) <- dt_us;
    sum_us <- sum_us +. dt_us
  done;
  Array.sort Float.compare times_us;
  let med_us = median_sorted times_us in
  let min_us = times_us.(0) in
  let p95_us = percentile_sorted times_us 0.95 in
  let mean_us = sum_us /. Float.of_int samples in
  let throughput = if med_us > 0.0 then ops_per_call *. 1.0e6 /. med_us else 0.0 in
  let a_calls = if alloc_calls > 0 then alloc_calls else Int.min batch 10_000 in
  let minor_w, major_w = measure_alloc a_calls f in
  let row =
    { name
    ; scale
    ; iters = batch
    ; min_us
    ; median_us = med_us
    ; p95_us
    ; mean_us
    ; throughput
    ; unit
    ; minor_words = minor_w
    ; major_words = major_w
    ; detail
    }
  in
  Printf.printf
    "  %-28s med=%10.4f us  min=%10.4f  p95=%10.4f  thr=%12.2f %-10s alloc=%.2f/%.2f w\n\
     %!"
    row.name
    row.median_us
    row.min_us
    row.p95_us
    row.throughput
    row.unit
    row.minor_words
    row.major_words;
  row
;;

(* - fixture builders section - *)

let build_noisy_monotone_signal (n : int) : float array =
  let denom = Float.of_int (Int.max 1 n) in
  Array.init n (fun i ->
    let idx = Float.of_int i in
    let wave = (Float.sin (idx *. 0.17) *. 0.08) +. (Float.cos (idx *. 0.53) *. 0.04) in
    (idx /. denom) +. wave)
;;

let build_sym_matrix (n : int) : float array =
  let a = Array.make (n * n) 0.0 in
  for i = 0 to n - 1 do
    for j = 0 to n - 1 do
      let fi = Float.of_int i in
      let fj = Float.of_int j in
      let v =
        if i = j
        then 4.0 +. (0.15 *. fi)
        else 0.08 *. Float.exp (-0.25 *. Float.abs (fi -. fj))
      in
      a.((i * n) + j) <- v
    done
  done;
  a
;;

let build_cov_matrix_with_neg_mode (n : int) : float array =
  let a = build_sym_matrix n in
  (* Inject a small negative eigenvalue perturbation to exercise PSD clipping. *)
  a.(0) <- -0.35;
  a.((n * 1) + 1) <- -0.15;
  a
;;

let build_sample_urr () : Mf2_resonance.unresolved_range =
  let pts : Mf2_resonance.urr_energy_point array =
    Array.init 10 (fun i ->
      let e = 1.0e4 *. Float.pow 1.35 (Float.of_int i) in
      { Mf2_resonance.energy_ev = Units.ev e
      ; d_ev = 20.0 +. (0.5 *. Float.of_int i)
      ; gx_ev = 0.0
      ; gn_ev = 0.0025
      ; gg_ev = 0.023
      ; gf_ev = 0.0
      })
  in
  let grp : Mf2_resonance.urr_j_group =
    { Mf2_resonance.l = 0
    ; aj = 0.5
    ; awri = 236.0
    ; amux = 0.0
    ; amun = 1.0
    ; amug = 0.0
    ; amuf = 0.0
    ; interp = Endf_tab.Log_log
    ; points = pts
    }
  in
  { Mf2_resonance.e_lo_ev = Units.ev 1.0e4
  ; e_hi_ev = Units.ev 1.5e5
  ; lrf = 1
  ; lssf = 1
  ; spin = 0.0
  ; ap_1e12cm = 0.94
  ; points = pts
  ; groups = [| grp |]
  }
;;

let build_mox_10ring_pincell () : Tone_shielding.pin_ring array =
  let radii = Tone_shielding.equal_area_radii ~r_outer_cm:0.41 ~n_rings:10 in
  Array.init 10 (fun i ->
    let rim = if i >= 8 then 1.15 else 1.0 in
    { Tone_shielding.r_outer_cm = radii.(i)
    ; nuclide_densities = [ 922380, 0.016 *. rim; 942390, 0.004; 80160, 0.044 ]
    ; sigma_t_by_nuclide = [ 922380, 12.5; 942390, 14.2; 80160, 3.8 ]
    })
;;

let unwrap_ok_exn (label : string) (to_s : 'e -> string) (r : ('a, 'e) result) : 'a =
  match r with
  | Ok v -> v
  | Error e -> failwith (Printf.sprintf "%s failed: %s" label (to_s e))
;;

(* - benchmark suite section - *)

let run_suite ~(fixtures : string) ~(min_ms : float) ~(samples : int)
  : bench_row list * domain_row list
  =
  let rows = ref [] in
  let dom_rows = ref [] in
  let add r = rows := r :: !rows in
  let pu_path = Filename.concat fixtures "endfb80_pu241_real.endf" in
  let err_path = Filename.concat fixtures "errorr_mini_4g.tape" in
  let pu_text = Endf_record.read_file_string pu_path in
  let pu_bytes = Float.of_int (String.length pu_text) in
  let err_text = Endf_record.read_file_string err_path in
  let err_bytes = Float.of_int (String.length err_text) in
  let pu_tape =
    unwrap_ok_exn
      "read_tape(pu241)"
      Atome_error.Endf_record.to_string
      (Endf_record.read_tape pu_text)
  in
  let pu_cards_count = Float.of_int (Endf_record.tape_length pu_tape) in
  let mf2_list =
    unwrap_ok_exn
      "mf2.parse_tape(pu241)"
      Atome_error.Mf2_resonance.to_string
      (Mf2_resonance.parse_tape pu_tape)
  in
  let mf2_sec =
    match mf2_list with
    | s :: _ -> s
    | [] -> failwith "no MF=2 section in endfb80_pu241_real.endf"
  in
  let mf3_list =
    unwrap_ok_exn
      "mf3.parse_tape(pu241)"
      Atome_error.Endf_tab.to_string
      (Mf3_xs.parse_tape pu_tape)
  in
  let mf2_prep =
    unwrap_ok_exn
      "mf2.prepare_section"
      Atome_error.Mf2_resonance.to_string
      (Mf2_resonance.prepare_section mf2_sec)
  in
  let cfg_r =
    { Njoy_pipeline.err = 0.005; err_floor_b = 1.0e-8; temp_k = Units.kelvin 0.0 }
  in
  let pu_recon =
    unwrap_ok_exn
      "reconr(pu241)"
      Atome_error.Reconr.to_string
      (Reconr.reconstruct_resolved ~mf2:(Some mf2_sec) ~mf3:mf3_list ~cfg:cfg_r)
  in
  let recon_knots = Array.length pu_recon.total.grid.energies_ev in
  let cfg_b =
    { Njoy_pipeline.err = 0.005
    ; emax_ev = Units.ev 1.0e3
    ; temps_k = [| Units.kelvin 300.0 |]
    }
  in
  let pu_broad =
    unwrap_ok_exn
      "broadr(pu241)"
      Atome_error.Broadr.to_string
      (Broadr.broaden_nuclide
         ~awr:mf2_sec.awr
         ~t_ref_k:0.0
         ~t_target_k:300.0
         ~cfg:cfg_b
         pu_recon)
  in
  let broad_knots = Array.length pu_broad.total.grid.energies_ev in
  Printf.printf
    "atome-ndgen in-process OxCaml microbench (Pu-241: %.1f KiB, %.0f cards, reconr=%d \
     knots, broadr=%d knots)\n\
     %!"
    (pu_bytes /. 1024.0)
    pu_cards_count
    recon_knots
    broad_knots;
  Printf.printf
    "  \
     -----------------------------------------------------------------------------------------------------\n\
     %!";
  (* 1. ENDF-6 parsing *)
  add
    (bench_kernel
       ~name:"endf_read_tape_pu241"
       ~scale:(Printf.sprintf "%.0fB" pu_bytes)
       ~min_ms
       ~samples
       ~fixed_batch:None
       ~ops_per_call:(pu_bytes /. 1.0e6)
       ~unit:"MB/s"
       ~detail:(Printf.sprintf "cards=%.0f" pu_cards_count)
       (fun n ->
          for _ = 1 to n do
            ignore (Sys.opaque_identity (Endf_record.read_tape pu_text))
          done));
  let numeric_fields =
    Array.init 4096 (fun i ->
      let v = 1.234567 +. (Float.of_int (i mod 97) *. 0.013) in
      let exp = (i mod 13) - 6 in
      Printf.sprintf "%11.6f%+d" v exp)
  in
  let float_dst = Array.make 4096 0.0 in
  add
    (bench_kernel
       ~name:"endf_parse_float_into_4096"
       ~scale:"4096_fields"
       ~min_ms
       ~samples
       ~fixed_batch:None
       ~ops_per_call:(4096.0 /. 1.0e6)
       ~unit:"Mfloat/s"
       ~detail:"zero_alloc fast_endf_float"
       ~alloc_calls:16
       (fun n ->
          for _ = 1 to n do
            for k = 0 to 4095 do
              ignore
                (Sys.opaque_identity
                   (Endf_record.parse_endf_float_into numeric_fields.(k) float_dst k))
            done
          done));
  add
    (bench_kernel
       ~name:"endf_parse_mf2_pu241"
       ~scale:"pu241"
       ~min_ms
       ~samples
       ~fixed_batch:None
       ~ops_per_call:1.0
       ~unit:"ops/s"
       ~detail:"MF=2/MT=151"
       (fun n ->
          for _ = 1 to n do
            ignore (Sys.opaque_identity (Mf2_resonance.parse_tape pu_tape))
          done));
  add
    (bench_kernel
       ~name:"endf_parse_mf3_pu241"
       ~scale:"pu241"
       ~min_ms
       ~samples
       ~fixed_batch:None
       ~ops_per_call:1.0
       ~unit:"ops/s"
       ~detail:(Printf.sprintf "sections=%d" (List.length mf3_list))
       (fun n ->
         for _ = 1 to n do
           ignore (Sys.opaque_identity (Mf3_xs.parse_tape pu_tape))
         done));
  (* 2. Zero-alloc hot kernels *)
  let scratch = Mf2_resonance.make_eval_scratch () in
  let mf2_out = Array.make 3 0.0 in
  let mf2_energies = Array.init 256 (fun i -> 0.25 +. (0.45 *. Float.of_int i)) in
  add
    (bench_kernel
       ~name:"mf2_eval_prepared_u_256"
       ~scale:"256_energies"
       ~min_ms
       ~samples
       ~fixed_batch:None
       ~ops_per_call:(256.0 /. 1.0e6)
       ~unit:"Meval/s"
       ~detail:"zero_alloc prepared SoA"
       ~alloc_calls:16
       (fun n ->
          for _ = 1 to n do
            for i = 0 to 255 do
              ignore
                (Sys.opaque_identity
                   (Mf2_resonance.eval_prepared_into_arr
                      scratch
                      mf2_prep
                      (F.of_float mf2_energies.(i))
                      mf2_out
                      ~offset:0))
            done
          done));
  let grid_lookup = pu_recon.total.grid in
  let e_lo = grid_lookup.energies_ev.(0) in
  let e_hi = grid_lookup.energies_ev.(recon_knots - 1) in
  let log_span = Float.log (Float.max 1.01 (e_hi /. Float.max 1.0e-5 e_lo)) in
  let lookup_e =
    Array.init 1024 (fun i ->
      let t = Float.of_int i /. 1023.0 in
      Float.max 1.0e-5 e_lo *. Float.exp (t *. log_span))
  in
  add
    (bench_kernel
       ~name:"reconr_eval_linear_u_1024"
       ~scale:(Printf.sprintf "%d_knots" recon_knots)
       ~min_ms
       ~samples
       ~fixed_batch:None
       ~ops_per_call:(1024.0 /. 1.0e6)
       ~unit:"Mlookup/s"
       ~detail:"zero_alloc float# binary search"
       ~alloc_calls:64
       (fun n ->
          let mutable acc = F.of_float 0.0 in
          for _ = 1 to n do
            for i = 0 to 1023 do
              acc
              <- F.add acc (Reconr.eval_linear_u grid_lookup (F.of_float lookup_e.(i)))
            done
          done;
          ignore (Sys.opaque_identity (F.to_float acc))));
  let seed_u = I64.of_int64 0x9e3779b97f4a7c15L in
  add
    (bench_kernel
       ~name:"purr_uniform_draw_u_4096"
       ~scale:"4096_draws"
       ~min_ms
       ~samples
       ~fixed_batch:None
       ~ops_per_call:(4096.0 /. 1.0e6)
       ~unit:"Mdraw/s"
       ~detail:"zero_alloc SplitMix64 int64_u"
       ~alloc_calls:64
       (fun n ->
          let mutable acc = F.of_float 0.0 in
          for r = 0 to n - 1 do
            let base = r * 4096 in
            for i = 0 to 4095 do
              let c = I64.of_int64 (Int64.of_int (base + i)) in
              acc <- F.add acc (Purr.uniform_draw_u seed_u c)
            done
          done;
          ignore (Sys.opaque_identity (F.to_float acc))));
  let h2o = Mf7_thermal.make_preset Mf7_thermal.H2O in
  add
    (bench_kernel
       ~name:"mf7_eval_sab_u_1024"
       ~scale:"h2o_293K"
       ~min_ms
       ~samples
       ~fixed_batch:None
       ~ops_per_call:(1024.0 /. 1.0e6)
       ~unit:"Meval/s"
       ~detail:"zero_alloc S(alpha,beta,T)"
       ~alloc_calls:32
       (fun n ->
          let tk = F.of_float 293.6 in
          let mutable acc = F.of_float 0.0 in
          for _ = 1 to n do
            for i = 0 to 1023 do
              let fi = Float.of_int i in
              let a = F.of_float (0.2 +. (0.004 *. fi)) in
              let b = F.of_float (-2.0 +. (0.006 *. fi)) in
              acc
              <- F.add
                   acc
                   (Mf7_thermal.eval_s_alpha_beta_u
                      h2o.inelastic
                      ~temp_k:tk
                      ~alpha:a
                      ~beta:b)
            done
          done;
          ignore (Sys.opaque_identity (F.to_float acc))));
  add
    (bench_kernel
       ~name:"mf4_legendre_p_u_4096"
       ~scale:"L=5"
       ~min_ms
       ~samples
       ~fixed_batch:None
       ~ops_per_call:(4096.0 /. 1.0e6)
       ~unit:"Meval/s"
       ~detail:"zero_alloc Legendre float#"
       ~alloc_calls:64
       (fun n ->
          let mutable acc = F.of_float 0.0 in
          for _ = 1 to n do
            for i = 0 to 4095 do
              let mu = F.of_float (-1.0 +. (2.0 *. Float.of_int i /. 4095.0)) in
              acc <- F.add acc (Mf4_angle.legendre_p_u 5 mu)
            done
          done;
          ignore (Sys.opaque_identity (F.to_float acc))));
  (* 3. RECONR & BROADR + multi-domain scaling (1, 2, 4, 8) *)
  let r1_ms = ref 0.0 in
  List.iter
    (fun d ->
      let r =
        bench_kernel
          ~name:(Printf.sprintf "reconr_pu241_d%d" d)
          ~scale:(Printf.sprintf "%d_knots" recon_knots)
          ~min_ms
          ~samples:5
          ~fixed_batch:(Some 1)
          ~ops_per_call:(Float.of_int recon_knots /. 1000.0)
          ~unit:"kknot/s"
          ~detail:(Printf.sprintf "domains=%d err=0.005" d)
          ~alloc_calls:1
          (fun n ->
            for _ = 1 to n do
              ignore
                (Sys.opaque_identity
                   (Reconr.reconstruct_resolved_par
                      ~domains:d
                      ~mf2:(Some mf2_sec)
                      ~mf3:mf3_list
                      ~cfg:cfg_r))
            done)
      in
      add r;
      let ms = r.median_us /. 1000.0 in
      if d = 1 then r1_ms := ms;
      let spd = if ms > 0.0 then !r1_ms /. ms else 0.0 in
      dom_rows
      := { kernel = "reconr_pu241"
         ; domains = d
         ; knots = recon_knots
         ; median_ms = ms
         ; kknots_per_s = r.throughput
         ; speedup_vs_1d = spd
         ; efficiency_pct = spd /. Float.of_int d *. 100.0
         }
         :: !dom_rows)
    [ 1; 2; 4; 8 ];
  let broadr_energies = Array.init 64 (fun i -> 1.0 +. (0.8 *. Float.of_int i)) in
  add
    (bench_kernel
       ~name:"broadr_point_sigma1_64"
       ~scale:"64_points"
       ~min_ms
       ~samples
       ~fixed_batch:None
       ~ops_per_call:64.0
       ~unit:"pt/s"
       ~detail:"exact SIGMA1 H0..H4 unboxed"
       ~alloc_calls:4
       (fun n ->
          let mutable acc = 0.0 in
          for _ = 1 to n do
            for i = 0 to 63 do
              acc
              <- acc
                 +. Broadr.broaden_point
                      ~awr:mf2_sec.awr
                      ~delta_t_k:300.0
                      pu_recon.total.grid
                      broadr_energies.(i)
            done
          done;
          ignore (Sys.opaque_identity acc)));
  let b1_ms = ref 0.0 in
  List.iter
    (fun d ->
      let r =
        bench_kernel
          ~name:(Printf.sprintf "broadr_pu241_d%d" d)
          ~scale:(Printf.sprintf "%d_knots" broad_knots)
          ~min_ms
          ~samples:5
          ~fixed_batch:(Some 1)
          ~ops_per_call:(Float.of_int broad_knots /. 1000.0)
          ~unit:"kknot/s"
          ~detail:(Printf.sprintf "domains=%d 0->300K" d)
          ~alloc_calls:1
          (fun n ->
            for _ = 1 to n do
              ignore
                (Sys.opaque_identity
                   (Broadr.broaden_nuclide_par
                      ~domains:d
                      ~awr:mf2_sec.awr
                      ~t_ref_k:0.0
                      ~t_target_k:300.0
                      ~cfg:cfg_b
                      pu_recon))
            done)
      in
      add r;
      let ms = r.median_us /. 1000.0 in
      if d = 1 then b1_ms := ms;
      let spd = if ms > 0.0 then !b1_ms /. ms else 0.0 in
      dom_rows
      := { kernel = "broadr_pu241"
         ; domains = d
         ; knots = broad_knots
         ; median_ms = ms
         ; kknots_per_s = r.throughput
         ; speedup_vs_1d = spd
         ; efficiency_pct = spd /. Float.of_int d *. 100.0
         }
         :: !dom_rows)
    [ 1; 2; 4; 8 ];
  (* 4. PURR probability tables & Bondarenko self-shielding *)
  let urr =
    if Array.length mf2_sec.unresolved > 0
    then mf2_sec.unresolved.(0)
    else build_sample_urr ()
  in
  let purr_cfg = { Njoy_pipeline.default_purr_config with n_bins = 20; n_ladders = 32 } in
  let urr_tables =
    unwrap_ok_exn
      "purr.generate_urr_tables"
      Atome_error.Purr.to_string
      (Purr.generate_urr_tables
         ~zai:mf2_sec.zai
         ~temp_idx:0
         ~temp_k:600.0
         ~cfg:purr_cfg
         urr)
  in
  add
    (bench_kernel
       ~name:"purr_generate_urr_tables"
       ~scale:(Printf.sprintf "%d_knots" (Array.length urr_tables))
       ~min_ms
       ~samples:5
       ~fixed_batch:(Some 1)
       ~ops_per_call:(Float.of_int (Array.length urr_tables))
       ~unit:"tbl/s"
       ~detail:"20 bins x 32 ladders"
       ~alloc_calls:1
       (fun n ->
         for _ = 1 to n do
           ignore
             (Sys.opaque_identity
                (Purr.generate_urr_tables
                   ~zai:mf2_sec.zai
                   ~temp_idx:0
                   ~temp_k:600.0
                   ~cfg:purr_cfg
                   urr))
         done));
  let tbl0 = urr_tables.(0) in
  add
    (bench_kernel
       ~name:"purr_bondarenko_u_4096"
       ~scale:"20_bins"
       ~min_ms
       ~samples
       ~fixed_batch:None
       ~ops_per_call:(4096.0 /. 1.0e6)
       ~unit:"Meval/s"
       ~detail:"zero_alloc float# -> #(f#*4)"
       ~alloc_calls:64
       (fun n ->
          let mutable acc = F.of_float 0.0 in
          for _ = 1 to n do
            for i = 0 to 4095 do
              let s0 = F.of_float (1.0 +. (0.5 *. Float.of_int i)) in
              let #(t, e, fi, c) = Purr.bondarenko_shielded_u tbl0 ~sigma0_b:s0 in
              acc <- F.add acc (F.add (F.add t e) (F.add fi c))
            done
          done;
          ignore (Sys.opaque_identity (F.to_float acc))));
  (* 5. GROUPR ECCO-33, THERMR XMAS-172, HEATR, Tone pin cell *)
  let ecco_bounds = Group_grids.ecco_33_bounds_ev () |> Array.map Units.ev in
  let gcfg : Njoy_pipeline.groupr_config =
    { energy_bounds_ev = ecco_bounds
    ; legendre_order_max = 1
    ; weight_mode = Iwt4_analytic Njoy_pipeline.default_iwt4_params
    ; temps_k = [| Units.kelvin 300.0 |]
    ; sigma0_b = [| Units.barn 1.0e10; Units.barn 100.0; Units.barn 10.0 |]
    }
  in
  let ti : Groupr.temp_inputs =
    { temp_k = Units.kelvin 300.0; xs = pu_broad; urr_tables = [||] }
  in
  let ni : Groupr.nuclide_inputs =
    { zai = mf2_sec.zai
    ; awr = mf2_sec.awr
    ; temps = [| ti |]
    ; nubars = []
    ; mf4 = []
    ; mf5 = []
    ; mf6 = []
    }
  in
  add
    (bench_kernel
       ~name:"groupr_collapse_ecco33_pu241"
       ~scale:"33G_P1_3s0"
       ~min_ms
       ~samples:5
       ~fixed_batch:(Some 1)
       ~ops_per_call:1.0
       ~unit:"nucl/s"
       ~detail:(Printf.sprintf "%d_knots" broad_knots)
       ~alloc_calls:1
       (fun n ->
          for _ = 1 to n do
            ignore
              (Sys.opaque_identity
                 (Groupr.collapse_temp_block ~cfg:gcfg ni ti ~is_lowest_temp:true))
          done));
  let xmas_bounds = Thermr.xmas_172_bounds_ev () in
  add
    (bench_kernel
       ~name:"thermr_h2o_xmas172"
       ~scale:"172G_P1"
       ~min_ms
       ~samples:5
       ~fixed_batch:(Some 1)
       ~ops_per_call:1.0
       ~unit:"mat/s"
       ~detail:"H2O S(a,b) upscatter"
       ~alloc_calls:1
       (fun n ->
          for _ = 1 to n do
            ignore
              (Sys.opaque_identity
                 (Thermr.build_thermal_transfer
                    h2o
                    ~temp_k:293.6
                    ~bounds_ev:xmas_bounds
                    ~max_l:1
                    ()))
          done));
  add
    (bench_kernel
       ~name:"heatr_kerma_dpa_1024"
       ~scale:"1024_energies"
       ~min_ms
       ~samples
       ~fixed_batch:None
       ~ops_per_call:(1024.0 /. 1.0e6)
       ~unit:"Meval/s"
       ~detail:"KERMA + Lindhard + NRT"
       ~alloc_calls:32
       (fun n ->
          let mutable acc = 0.0 in
          for _ = 1 to n do
            for i = 0 to 1023 do
              let e = 1.0e3 +. (1.0e4 *. Float.of_int i) in
              let k =
                Heatr_gaminr.elastic_recoil_kerma
                  ~awr:55.845
                  ~energy_ev:e
                  ~mu_bar_cm:0.0
                  ~sigma_el_b:3.0
              in
              let td =
                Heatr_gaminr.lindhard_damage_energy
                  ~z:26
                  ~a:55.845
                  ~recoil_energy_ev:(e *. 0.03)
              in
              let dpa = Heatr_gaminr.nrt_displacements ~ed_ev:40.0 ~damage_energy_ev:td in
              acc <- acc +. k +. dpa
            done
          done;
          ignore (Sys.opaque_identity acc)));
  let pin_rings = build_mox_10ring_pincell () in
  let f_total ~ring:_ ~zai:_ ~sigma0_b =
    1.0 /. (1.0 +. (5.0 /. Float.max 1.0 sigma0_b))
  in
  add
    (bench_kernel
       ~name:"tone_pincell_10ring"
       ~scale:"10_rings"
       ~min_ms
       ~samples
       ~fixed_batch:None
       ~ops_per_call:1.0
       ~unit:"grp/s"
       ~detail:"Bickley Ki3 + Tone FP"
       ~alloc_calls:8
       (fun n ->
          for _ = 1 to n do
            ignore
              (Sys.opaque_identity
                 (Tone_shielding.solve_tone_pincell
                    ~rings:pin_rings
                    ~dancoff:0.32
                    ~f_total
                    ()))
          done));
  (* 6. ATG compression, Jacobi, Covariance & ERRORR — incl. Rust Criterion parity signal *)
  let pav_sig = build_noisy_monotone_signal 1024 in
  add
    (bench_kernel
       ~name:"atg_pav_increasing_1024"
       ~scale:"N=1024"
       ~min_ms
       ~samples
       ~fixed_batch:None
       ~ops_per_call:1.0
       ~unit:"ops/s"
       ~detail:"matches atome-core Criterion"
       ~alloc_calls:64
       (fun n ->
          for _ = 1 to n do
            ignore (Sys.opaque_identity (Atg_compress.pav_increasing pav_sig))
          done));
  let sym33 = build_sym_matrix 33 in
  add
    (bench_kernel
       ~name:"atg_jacobi_eigen_33x33"
       ~scale:"33x33"
       ~min_ms
       ~samples
       ~fixed_batch:None
       ~ops_per_call:1.0
       ~unit:"solves/s"
       ~detail:"cyclic Jacobi unboxed"
       ~alloc_calls:8
       (fun n ->
          for _ = 1 to n do
            ignore (Sys.opaque_identity (Atg_compress.jacobi_sym_eigen sym33 33))
          done));
  let synth_bundle = Synthetic.make_ecco33_smoke () in
  let synth_nuc = synth_bundle.nuclides.(0) in
  add
    (bench_kernel
       ~name:"atg_bondarenko_4d_compress"
       ~scale:"33G_4D_TT"
       ~min_ms
       ~samples:5
       ~fixed_batch:None
       ~ops_per_call:1.0
       ~unit:"nucl/s"
       ~detail:"rel_eps=1e-4 + PAV"
       ~alloc_calls:4
       (fun n ->
          for _ = 1 to n do
            ignore
              (Sys.opaque_identity
                 (Atg_compress.compress_bondarenko_4d
                    ~rel_eps:1.0e-4
                    synth_bundle
                    synth_nuc))
          done));
  let cov33 = build_cov_matrix_with_neg_mode 33 in
  add
    (bench_kernel
       ~name:"cov_psd_clip_factor_33x33"
       ~scale:"33x33"
       ~min_ms
       ~samples
       ~fixed_batch:None
       ~ops_per_call:1.0
       ~unit:"mats/s"
       ~detail:"PSD clip + Cholesky"
       ~alloc_calls:8
       (fun n ->
          for _ = 1 to n do
            match Covariance.psd_clip cov33 33 with
            | Ok clip -> ignore (Sys.opaque_identity (Covariance.factor_of_clip clip 33))
            | Error _ -> ()
          done));
  add
    (bench_kernel
       ~name:"errorr_parse_4g"
       ~scale:(Printf.sprintf "%.0fB" err_bytes)
       ~min_ms
       ~samples
       ~fixed_batch:None
       ~ops_per_call:(err_bytes /. 1.0e6)
       ~unit:"MB/s"
       ~detail:"ERRORR 4G tape"
       ~alloc_calls:16
       (fun n ->
          for _ = 1 to n do
            ignore (Sys.opaque_identity (Errorr.parse_string err_text))
          done));
  List.rev !rows, List.rev !dom_rows
;;

(* - CSV export and CLI section - *)

let write_rows_csv (path : string) (rows : bench_row list) : unit =
  let oc = open_out path in
  Fun.protect
    ~finally:(fun () -> close_out oc)
    (fun () ->
      output_string
        oc
        "kernel,scale,iters,min_us,median_us,p95_us,mean_us,throughput,unit,minor_words_per_call,major_words_per_call,detail\n";
      List.iter
        (fun r ->
          Printf.fprintf
            oc
            "%s,%s,%d,%.4f,%.4f,%.4f,%.4f,%.2f,%s,%.2f,%.4f,\"%s\"\n"
            r.name
            r.scale
            r.iters
            r.min_us
            r.median_us
            r.p95_us
            r.mean_us
            r.throughput
            r.unit
            r.minor_words
            r.major_words
            r.detail)
        rows)
;;

let write_domains_csv (path : string) (rows : domain_row list) : unit =
  let oc = open_out path in
  Fun.protect
    ~finally:(fun () -> close_out oc)
    (fun () ->
      output_string
        oc
        "kernel,domains,knots,median_ms,kknots_per_s,speedup_vs_1d,efficiency_pct\n";
      List.iter
        (fun r ->
          Printf.fprintf
            oc
            "%s,%d,%d,%.3f,%.2f,%.3f,%.1f\n"
            r.kernel
            r.domains
            r.knots
            r.median_ms
            r.kknots_per_s
            r.speedup_vs_1d
            r.efficiency_pct)
        rows)
;;

let () =
  let mutable fixtures = "test/fixtures" in
  let mutable out_csv = "" in
  let mutable domains_csv = "" in
  let mutable min_ms = 250.0 in
  let mutable samples = 7 in
  let args = Sys.argv in
  let mutable i = 1 in
  while i < Array.length args do
    match args.(i) with
    | "--fixtures" when i + 1 < Array.length args ->
      fixtures <- args.(i + 1);
      i <- i + 2
    | "--out-csv" when i + 1 < Array.length args ->
      out_csv <- args.(i + 1);
      i <- i + 2
    | "--domains-csv" when i + 1 < Array.length args ->
      domains_csv <- args.(i + 1);
      i <- i + 2
    | "--min-ms" when i + 1 < Array.length args ->
      min_ms <- Float.of_string args.(i + 1);
      i <- i + 2
    | "--samples" when i + 1 < Array.length args ->
      samples <- Int.max 3 (int_of_string args.(i + 1));
      i <- i + 2
    | other ->
      Printf.eprintf
        "usage: bench_ndgen [--fixtures DIR] [--out-csv PATH] [--domains-csv PATH] \
         [--min-ms MS] [--samples N]\n\
         unknown: %s\n"
        other;
      exit 2
  done;
  let rows, dom_rows = run_suite ~fixtures ~min_ms ~samples in
  if not (String.equal out_csv "") then write_rows_csv out_csv rows;
  if not (String.equal domains_csv "") then write_domains_csv domains_csv dom_rows;
  Printf.printf
    "Wrote %d kernel rows and %d domain-scaling rows.\n%!"
    (List.length rows)
    (List.length dom_rows)
;;
