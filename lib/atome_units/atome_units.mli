@@ (* SPDX-License-Identifier: MIT *) portable

(** Phantom-typed physical units, energy-group indices, and canonical nuclide IDs.

    Every value is [portable]: the OxCaml mode checker verifies that none captures shared
    mutable state, so the parsers and collapse pipelines built on them may run safely on
    any parallel domain.

    Runtime representation: ['u Units.qty] is defined privately as [float], and
    [Group_idx.{src,dst}] / [Nuclide_id.t] are private [int]s, so all unit/index tags are
    erased at compile time with zero heap boxing. *)

(* - modules section - *)

module Units : sig
  (* types *)
  type barn
  type cm_inv
  type atom_per_b_cm
  type kelvin
  type ev
  type s_inv

  (** Phantom-tagged scalar quantity; zero runtime boxing overhead over [float]. *)
  type 'u qty = private float

  (* constructors *)
  external barn : float -> barn qty = "%identity"
  external cm_inv : float -> cm_inv qty = "%identity"
  external atom_per_b_cm : float -> atom_per_b_cm qty = "%identity"
  external kelvin : float -> kelvin qty = "%identity"
  external ev : float -> ev qty = "%identity"
  external s_inv : float -> s_inv qty = "%identity"

  (* zero-cost array coercions *)

  (** Zero-copy phantom-unit array coercions ([%identity]).

      Because ['u qty] is privately [float], OCaml stores ['u qty array] identically to a
      flat unboxed [float array] ([Double_array_tag]). These coercions attach or strip the
      compile-time physical unit tag with zero allocation and zero element copying.
      Aliasing caveat: the returned array shares backing storage with its input. *)
  external barn_array : float array -> barn qty array = "%identity"

  external float_array_of_barn : barn qty array -> float array = "%identity"
  external cm_inv_array : float array -> cm_inv qty array = "%identity"
  external float_array_of_cm_inv : cm_inv qty array -> float array = "%identity"
  external atom_per_b_cm_array : float array -> atom_per_b_cm qty array = "%identity"

  external float_array_of_atom_per_b_cm
    :  atom_per_b_cm qty array
    -> float array
    = "%identity"

  external kelvin_array : float array -> kelvin qty array = "%identity"
  external float_array_of_kelvin : kelvin qty array -> float array = "%identity"
  external ev_array : float array -> ev qty array = "%identity"
  external float_array_of_ev : ev qty array -> float array = "%identity"
  external s_inv_array : float array -> s_inv qty array = "%identity"
  external float_array_of_s_inv : s_inv qty array -> float array = "%identity"
  external to_float_array : 'u qty array -> float array = "%identity"

  (* functions *)

  (** Strips the phantom unit tag with zero runtime overhead. *)
  external to_float : 'u qty -> float = "%identity"

  (** Adds two quantities with identical physical units. *)
  val add : 'u qty -> 'u qty -> 'u qty

  (** Subtracts two quantities with identical physical units. *)
  val sub : 'u qty -> 'u qty -> 'u qty

  (** Multiplies a unit-tagged quantity by a dimensionless scalar factor. *)
  val scale : float -> 'u qty -> 'u qty

  (** Microscopic XS [barn] * number density [atom/b-cm] -> macroscopic XS [cm^-1]. *)
  val mul_density_xs : atom_per_b_cm qty -> barn qty -> cm_inv qty

  (** Square root of a temperature [K] for Bondarenko [sqrt(T)] interpolation grids. *)
  val sqrt_kelvin : kelvin qty -> float
end

(** Distinct source/destination energy-group indices (0 = highest energy). *)
module Group_idx : sig
  (* types *)
  type src = private int
  type dst = private int

  (* constructors *)
  external of_int_src : int -> src = "%identity"
  external of_int_dst : int -> dst = "%identity"

  (* functions *)
  external to_int_src : src -> int = "%identity"
  external to_int_dst : dst -> int = "%identity"
end

module Nuclide_id : sig
  (* types *)
  (** Canonical ZAI integer: [z * 10000 + a * 10 + isomer] or LFP [9900000..9909999]. *)
  type t = private int

  (* constructors *)

  (** Zero-alloc fast constructor returning OxCaml unboxed [t or_null] ([This id] or
      [Null]) when bounds are violated, avoiding [option]/[result] heap allocation on hot
      parsing paths. [[@@zero_alloc strict]] forbids allocation even on error exits. *)
  val make_or_null : z:int -> a:int -> isomer:int -> t or_null
  [@@zero_alloc strict]

  (** Validates [z in 0..118], [a in 0..300], [isomer in 0..9] and packs into canonical
      ZAI. *)
  val make : z:int -> a:int -> isomer:int -> (t, Atome_error.Nuclide_id.t) result

  (** Validates and wraps a lumped fission product ZAI ([9900000..9909999]). *)
  val make_lfp : int -> (t, Atome_error.Nuclide_id.t) result

  (* functions *)

  (** Decodes [(z, a, isomer)], or [None] for lumped fission products. *)
  val z_a_m : t -> (int * int * int) option

  (** [true] iff [t] is a lumped fission product ZAI. *)
  val is_lfp : t -> bool
  [@@zero_alloc]

  external to_int : t -> int = "%identity"

  (** HDF5 group name: ["{Z}_{A}_{M}"] or ["lfp/{zai}"]. *)
  val to_hdf5_group : t -> string
end
