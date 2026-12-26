@@ (* SPDX-License-Identifier: MIT *) portable

(** Deterministic [PURR] unresolved-resonance probability-table generator (native OxCaml
    replacement for [NJOY2016 PURR]).

    Uses the exact counter-based [SplitMix64] PRNG (bit-identical to [atome-core] and
    [atome-mc]) with Wigner level spacing and Porter-Thomas width sampling to produce
    reproducible probability tables across macOS and Linux.

    Hot-path architecture: the [*_u] primitives operate on unboxed [int64_u] and [float#]
    under [[@@zero_alloc]] so inner resonance-ladder sampling loops keep every PRNG word,
    Box-Muller variate, and Voigt quadrature sum in CPU registers with zero minor-heap
    allocation. Boxed wrappers are provided for ergonomic callers.

    {[
      match
        Purr.generate_table ~zai ~temp_idx:0 ~e_idx:0 ~temp_k:600.0 ~energy_ev:1e4 ~cfg ur
      with
      | Ok tbl -> Purr.bondarenko_shielded tbl ~sigma0_b:50.0
      | Error _ -> 0.0, 0.0, 0.0, 0.0
    ]} *)

open Atome_units

(* - SplitMix64 section - *)

(** Exact [SplitMix64] finalizer matching [atome-core] [uq_sampler::splitmix64]. *)
val splitmix64 : int64 -> int64

(** Allocation-free unboxed [SplitMix64] finalizer ([int64_u]). *)
val splitmix64_u : int64_u -> int64_u
[@@zero_alloc]

(** Counter-based random word [splitmix64 (splitmix64 seed lxor counter)]. *)
val draw_word : int64 -> int64 -> int64

(** Allocation-free unboxed counter-based random word ([int64_u]). *)
val draw_word_u : int64_u -> int64_u -> int64_u
[@@zero_alloc]

(** Uniform [[0, 1)] variate (53 random bits). *)
val uniform_draw : int64 -> int64 -> float

(** Allocation-free unboxed uniform [[0, 1)] variate ([float#]). *)
val uniform_draw_u : int64_u -> int64_u -> float#
[@@zero_alloc]

(* - probability-table generation section - *)

(** Generates one deterministic URR probability table at [(energy_ev, temp_k)] from an
    [Mf2_resonance.unresolved_range]. *)
val generate_table
  :  zai:Nuclide_id.t
  -> temp_idx:int
  -> e_idx:int
  -> temp_k:float
  -> energy_ev:float
  -> cfg:Njoy_pipeline.purr_config
  -> Mf2_resonance.unresolved_range
  -> (Njoy_pipeline.prob_table, Atome_error.Purr.t) result

(** Generates probability tables over every energy knot of [ur] at [temp_k]. *)
val generate_urr_tables
  :  zai:Nuclide_id.t
  -> temp_idx:int
  -> temp_k:float
  -> cfg:Njoy_pipeline.purr_config
  -> Mf2_resonance.unresolved_range
  -> (Njoy_pipeline.prob_table array, Atome_error.Purr.t) result

(** Zero-alloc unboxed Bondarenko self-shielded cross sections [#(tot, ela, fis, cap)]. *)
val bondarenko_shielded_u
  :  Njoy_pipeline.prob_table
  -> sigma0_b:float#
  -> #(float# * float# * float# * float#)
[@@zero_alloc]

(** Computes Bondarenko self-shielded cross sections [(tot, ela, fis, cap)] in barns at
    background dilution [sigma0_b] from a probability table. *)
val bondarenko_shielded
  :  Njoy_pipeline.prob_table
  -> sigma0_b:float
  -> float * float * float * float

(** Zero-alloc unboxed current-weighted ([P1]) Bondarenko self-shielded cross sections
    [#(tot_p1, ela_p1)] using weight [prob / (t + sigma0_b)^2]. *)
val bondarenko_shielded_p1_u
  :  Njoy_pipeline.prob_table
  -> sigma0_b:float#
  -> #(float# * float#)
[@@zero_alloc]

(** Computes current-weighted ([P1]) Bondarenko self-shielded cross sections
    [(tot_p1, ela_p1)] in barns at background dilution [sigma0_b] from a probability
    table. *)
val bondarenko_shielded_p1 : Njoy_pipeline.prob_table -> sigma0_b:float -> float * float
