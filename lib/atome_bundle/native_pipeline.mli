(* SPDX-License-Identifier: MIT *)

(** Native end-to-end OxCaml nuclear-data compilation pipelines (continuous-energy and
    multigroup):
    - [build_ce_from_json]: [ENDF-6] -> [Reconr] -> [Broadr] -> [Purr] ->
      [Schema 3.0.0-ce]
    - [build_native_mg_from_json]: [ENDF-6] -> [Reconr] -> [Broadr] -> [Purr] -> [Groupr]
      (+ optional [Errorr_native]) -> [Schema 2.0.0] HDF5 bundle. *)

(* - functions section - *)

(** Compiles raw [ENDF-6] tapes specified in [cfg_path] into a SHA-256-sealed
    [Schema 3.0.0-ce] bundle at [out_dir]. *)
val build_ce_from_json
  :  log:Atome_log.t
  -> cfg_path:string
  -> out_dir:string
  -> (string, Atome_error.App.t) result

(** Compiles raw [ENDF-6] tapes specified in [cfg_path] into a validated [Schema 2.0.0]
    multigroup bundle at [out_dir] using native OxCaml modules exclusively. *)
val build_native_mg_from_json
  :  log:Atome_log.t
  -> cfg_path:string
  -> out_dir:string
  -> (string, Atome_error.App.t) result
