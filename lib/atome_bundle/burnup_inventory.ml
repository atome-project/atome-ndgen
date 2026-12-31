(* SPDX-License-Identifier: MIT *)

(* Canonical burnup nuclide inventory and multi-library build-config generator. *)

open Atome_units

(* - types section - *)

type category =
  | Actinide
  | Fission_product
  | Structural
  | Coolant
  | Absorber
  | Moderator

type library =
  | Jeff33
  | Jeff40
  | Endfb81
  | Jendl5

type energy_grid =
  | Ecco33
  | Ecco1968
  | Xmas172
  | Shem281
  | Shem361

type schema_version =
  | V2_0_0
  | V3_0_0
  | V3_0_0_ce

type nuclide_entry =
  { zai : Nuclide_id.t
  ; z : int
  ; a : int
  ; isomer : int
  ; symbol : string
  ; category : category
  }

type library_file_entry =
  { entry : nuclide_entry
  ; library : library
  ; mat : int
  ; filename : string
  }

type thermal_mf7_config =
  { enabled : bool
  ; moderators : string list
  ; max_upscatter_ev : float
  }

type build_config_spec =
  { library : library
  ; schema : schema_version
  ; energy_grid : energy_grid
  ; allow_upscatter : bool
  ; thermal_mf7 : thermal_mf7_config
  ; data_dir : string
  ; region_ids : string list
  ; temp_grid_k : float list
  ; sigma0_grid_b : float list
  ; include_covariances : bool
  ; njoy_version : string
  ; openmc_version : string
  ; hdf5_version : string
  ; nuclides : nuclide_entry list
  }

(* - constants section - *)

let all_libraries = [ Jeff33; Jeff40; Endfb81; Jendl5 ]
let all_energy_grids = [ Ecco33; Ecco1968; Xmas172; Shem281; Shem361 ]
let all_schema_versions = [ V2_0_0; V3_0_0; V3_0_0_ce ]

(* Compile-time constant table constructor; fails fast only if a static entry above is
   malformed. *)
let make_entry ~z ~a ~isomer ~symbol ~category =
  match Nuclide_id.make ~z ~a ~isomer with
  | Ok zai -> { zai; z; a; isomer; symbol; category }
  | Error e ->
    failwith
      ("Burnup_inventory: invalid static nuclide: " ^ Atome_error.Nuclide_id.to_string e)
;;

(* 40 structural, coolant, absorber, and moderator isotopes (Z = 1..28). *)
let structural_coolant_absorber_moderator =
  [ make_entry ~z:1 ~a:1 ~isomer:0 ~symbol:"H-1" ~category:Moderator
  ; make_entry ~z:1 ~a:2 ~isomer:0 ~symbol:"H-2" ~category:Moderator
  ; make_entry ~z:1 ~a:3 ~isomer:0 ~symbol:"H-3" ~category:Coolant
  ; make_entry ~z:2 ~a:4 ~isomer:0 ~symbol:"He-4" ~category:Coolant
  ; make_entry ~z:3 ~a:6 ~isomer:0 ~symbol:"Li-6" ~category:Absorber
  ; make_entry ~z:3 ~a:7 ~isomer:0 ~symbol:"Li-7" ~category:Coolant
  ; make_entry ~z:4 ~a:9 ~isomer:0 ~symbol:"Be-9" ~category:Moderator
  ; make_entry ~z:5 ~a:10 ~isomer:0 ~symbol:"B-10" ~category:Absorber
  ; make_entry ~z:5 ~a:11 ~isomer:0 ~symbol:"B-11" ~category:Absorber
  ; make_entry ~z:6 ~a:12 ~isomer:0 ~symbol:"C-12" ~category:Moderator
  ; make_entry ~z:6 ~a:13 ~isomer:0 ~symbol:"C-13" ~category:Moderator
  ; make_entry ~z:7 ~a:14 ~isomer:0 ~symbol:"N-14" ~category:Structural
  ; make_entry ~z:7 ~a:15 ~isomer:0 ~symbol:"N-15" ~category:Structural
  ; make_entry ~z:8 ~a:16 ~isomer:0 ~symbol:"O-16" ~category:Coolant
  ; make_entry ~z:8 ~a:17 ~isomer:0 ~symbol:"O-17" ~category:Coolant
  ; make_entry ~z:9 ~a:19 ~isomer:0 ~symbol:"F-19" ~category:Coolant
  ; make_entry ~z:11 ~a:23 ~isomer:0 ~symbol:"Na-23" ~category:Coolant
  ; make_entry ~z:12 ~a:24 ~isomer:0 ~symbol:"Mg-24" ~category:Structural
  ; make_entry ~z:13 ~a:27 ~isomer:0 ~symbol:"Al-27" ~category:Structural
  ; make_entry ~z:14 ~a:28 ~isomer:0 ~symbol:"Si-28" ~category:Structural
  ; make_entry ~z:14 ~a:29 ~isomer:0 ~symbol:"Si-29" ~category:Structural
  ; make_entry ~z:14 ~a:30 ~isomer:0 ~symbol:"Si-30" ~category:Structural
  ; make_entry ~z:17 ~a:35 ~isomer:0 ~symbol:"Cl-35" ~category:Coolant
  ; make_entry ~z:17 ~a:37 ~isomer:0 ~symbol:"Cl-37" ~category:Coolant
  ; make_entry ~z:22 ~a:48 ~isomer:0 ~symbol:"Ti-48" ~category:Structural
  ; make_entry ~z:23 ~a:51 ~isomer:0 ~symbol:"V-51" ~category:Structural
  ; make_entry ~z:24 ~a:50 ~isomer:0 ~symbol:"Cr-50" ~category:Structural
  ; make_entry ~z:24 ~a:52 ~isomer:0 ~symbol:"Cr-52" ~category:Structural
  ; make_entry ~z:24 ~a:53 ~isomer:0 ~symbol:"Cr-53" ~category:Structural
  ; make_entry ~z:24 ~a:54 ~isomer:0 ~symbol:"Cr-54" ~category:Structural
  ; make_entry ~z:25 ~a:55 ~isomer:0 ~symbol:"Mn-55" ~category:Structural
  ; make_entry ~z:26 ~a:54 ~isomer:0 ~symbol:"Fe-54" ~category:Structural
  ; make_entry ~z:26 ~a:56 ~isomer:0 ~symbol:"Fe-56" ~category:Structural
  ; make_entry ~z:26 ~a:57 ~isomer:0 ~symbol:"Fe-57" ~category:Structural
  ; make_entry ~z:26 ~a:58 ~isomer:0 ~symbol:"Fe-58" ~category:Structural
  ; make_entry ~z:27 ~a:59 ~isomer:0 ~symbol:"Co-59" ~category:Structural
  ; make_entry ~z:28 ~a:58 ~isomer:0 ~symbol:"Ni-58" ~category:Structural
  ; make_entry ~z:28 ~a:60 ~isomer:0 ~symbol:"Ni-60" ~category:Structural
  ; make_entry ~z:28 ~a:61 ~isomer:0 ~symbol:"Ni-61" ~category:Structural
  ; make_entry ~z:28 ~a:62 ~isomer:0 ~symbol:"Ni-62" ~category:Structural
  ]
;;

(* 110 fission products spanning Ge-72 through Gd-160 (Z = 32..64). *)
let fission_products =
  [ make_entry ~z:32 ~a:72 ~isomer:0 ~symbol:"Ge-72" ~category:Fission_product
  ; make_entry ~z:32 ~a:74 ~isomer:0 ~symbol:"Ge-74" ~category:Fission_product
  ; make_entry ~z:33 ~a:75 ~isomer:0 ~symbol:"As-75" ~category:Fission_product
  ; make_entry ~z:34 ~a:78 ~isomer:0 ~symbol:"Se-78" ~category:Fission_product
  ; make_entry ~z:34 ~a:79 ~isomer:0 ~symbol:"Se-79" ~category:Fission_product
  ; make_entry ~z:34 ~a:80 ~isomer:0 ~symbol:"Se-80" ~category:Fission_product
  ; make_entry ~z:34 ~a:82 ~isomer:0 ~symbol:"Se-82" ~category:Fission_product
  ; make_entry ~z:35 ~a:81 ~isomer:0 ~symbol:"Br-81" ~category:Fission_product
  ; make_entry ~z:36 ~a:83 ~isomer:0 ~symbol:"Kr-83" ~category:Fission_product
  ; make_entry ~z:36 ~a:84 ~isomer:0 ~symbol:"Kr-84" ~category:Fission_product
  ; make_entry ~z:36 ~a:85 ~isomer:0 ~symbol:"Kr-85" ~category:Fission_product
  ; make_entry ~z:36 ~a:86 ~isomer:0 ~symbol:"Kr-86" ~category:Fission_product
  ; make_entry ~z:37 ~a:85 ~isomer:0 ~symbol:"Rb-85" ~category:Fission_product
  ; make_entry ~z:37 ~a:87 ~isomer:0 ~symbol:"Rb-87" ~category:Fission_product
  ; make_entry ~z:38 ~a:88 ~isomer:0 ~symbol:"Sr-88" ~category:Fission_product
  ; make_entry ~z:38 ~a:89 ~isomer:0 ~symbol:"Sr-89" ~category:Fission_product
  ; make_entry ~z:38 ~a:90 ~isomer:0 ~symbol:"Sr-90" ~category:Fission_product
  ; make_entry ~z:39 ~a:89 ~isomer:0 ~symbol:"Y-89" ~category:Fission_product
  ; make_entry ~z:39 ~a:91 ~isomer:0 ~symbol:"Y-91" ~category:Fission_product
  ; make_entry ~z:40 ~a:90 ~isomer:0 ~symbol:"Zr-90" ~category:Fission_product
  ; make_entry ~z:40 ~a:91 ~isomer:0 ~symbol:"Zr-91" ~category:Fission_product
  ; make_entry ~z:40 ~a:92 ~isomer:0 ~symbol:"Zr-92" ~category:Fission_product
  ; make_entry ~z:40 ~a:93 ~isomer:0 ~symbol:"Zr-93" ~category:Fission_product
  ; make_entry ~z:40 ~a:94 ~isomer:0 ~symbol:"Zr-94" ~category:Fission_product
  ; make_entry ~z:40 ~a:96 ~isomer:0 ~symbol:"Zr-96" ~category:Fission_product
  ; make_entry ~z:41 ~a:93 ~isomer:0 ~symbol:"Nb-93" ~category:Fission_product
  ; make_entry ~z:41 ~a:95 ~isomer:0 ~symbol:"Nb-95" ~category:Fission_product
  ; make_entry ~z:42 ~a:95 ~isomer:0 ~symbol:"Mo-95" ~category:Fission_product
  ; make_entry ~z:42 ~a:96 ~isomer:0 ~symbol:"Mo-96" ~category:Fission_product
  ; make_entry ~z:42 ~a:97 ~isomer:0 ~symbol:"Mo-97" ~category:Fission_product
  ; make_entry ~z:42 ~a:98 ~isomer:0 ~symbol:"Mo-98" ~category:Fission_product
  ; make_entry ~z:42 ~a:99 ~isomer:0 ~symbol:"Mo-99" ~category:Fission_product
  ; make_entry ~z:42 ~a:100 ~isomer:0 ~symbol:"Mo-100" ~category:Fission_product
  ; make_entry ~z:43 ~a:99 ~isomer:0 ~symbol:"Tc-99" ~category:Fission_product
  ; make_entry ~z:44 ~a:100 ~isomer:0 ~symbol:"Ru-100" ~category:Fission_product
  ; make_entry ~z:44 ~a:101 ~isomer:0 ~symbol:"Ru-101" ~category:Fission_product
  ; make_entry ~z:44 ~a:102 ~isomer:0 ~symbol:"Ru-102" ~category:Fission_product
  ; make_entry ~z:44 ~a:103 ~isomer:0 ~symbol:"Ru-103" ~category:Fission_product
  ; make_entry ~z:44 ~a:104 ~isomer:0 ~symbol:"Ru-104" ~category:Fission_product
  ; make_entry ~z:44 ~a:106 ~isomer:0 ~symbol:"Ru-106" ~category:Fission_product
  ; make_entry ~z:45 ~a:103 ~isomer:0 ~symbol:"Rh-103" ~category:Fission_product
  ; make_entry ~z:45 ~a:105 ~isomer:0 ~symbol:"Rh-105" ~category:Fission_product
  ; make_entry ~z:46 ~a:105 ~isomer:0 ~symbol:"Pd-105" ~category:Fission_product
  ; make_entry ~z:46 ~a:106 ~isomer:0 ~symbol:"Pd-106" ~category:Fission_product
  ; make_entry ~z:46 ~a:107 ~isomer:0 ~symbol:"Pd-107" ~category:Fission_product
  ; make_entry ~z:46 ~a:108 ~isomer:0 ~symbol:"Pd-108" ~category:Fission_product
  ; make_entry ~z:46 ~a:110 ~isomer:0 ~symbol:"Pd-110" ~category:Fission_product
  ; make_entry ~z:47 ~a:107 ~isomer:0 ~symbol:"Ag-107" ~category:Fission_product
  ; make_entry ~z:47 ~a:109 ~isomer:0 ~symbol:"Ag-109" ~category:Fission_product
  ; make_entry ~z:48 ~a:111 ~isomer:0 ~symbol:"Cd-111" ~category:Fission_product
  ; make_entry ~z:48 ~a:112 ~isomer:0 ~symbol:"Cd-112" ~category:Fission_product
  ; make_entry ~z:48 ~a:113 ~isomer:0 ~symbol:"Cd-113" ~category:Fission_product
  ; make_entry ~z:48 ~a:114 ~isomer:0 ~symbol:"Cd-114" ~category:Fission_product
  ; make_entry ~z:49 ~a:115 ~isomer:0 ~symbol:"In-115" ~category:Fission_product
  ; make_entry ~z:50 ~a:119 ~isomer:0 ~symbol:"Sn-119" ~category:Fission_product
  ; make_entry ~z:50 ~a:120 ~isomer:0 ~symbol:"Sn-120" ~category:Fission_product
  ; make_entry ~z:50 ~a:126 ~isomer:0 ~symbol:"Sn-126" ~category:Fission_product
  ; make_entry ~z:51 ~a:121 ~isomer:0 ~symbol:"Sb-121" ~category:Fission_product
  ; make_entry ~z:51 ~a:125 ~isomer:0 ~symbol:"Sb-125" ~category:Fission_product
  ; make_entry ~z:52 ~a:128 ~isomer:0 ~symbol:"Te-128" ~category:Fission_product
  ; make_entry ~z:52 ~a:130 ~isomer:0 ~symbol:"Te-130" ~category:Fission_product
  ; make_entry ~z:52 ~a:132 ~isomer:0 ~symbol:"Te-132" ~category:Fission_product
  ; make_entry ~z:53 ~a:127 ~isomer:0 ~symbol:"I-127" ~category:Fission_product
  ; make_entry ~z:53 ~a:129 ~isomer:0 ~symbol:"I-129" ~category:Fission_product
  ; make_entry ~z:53 ~a:131 ~isomer:0 ~symbol:"I-131" ~category:Fission_product
  ; make_entry ~z:53 ~a:135 ~isomer:0 ~symbol:"I-135" ~category:Fission_product
  ; make_entry ~z:54 ~a:131 ~isomer:0 ~symbol:"Xe-131" ~category:Fission_product
  ; make_entry ~z:54 ~a:132 ~isomer:0 ~symbol:"Xe-132" ~category:Fission_product
  ; make_entry ~z:54 ~a:134 ~isomer:0 ~symbol:"Xe-134" ~category:Fission_product
  ; make_entry ~z:54 ~a:135 ~isomer:0 ~symbol:"Xe-135" ~category:Fission_product
  ; make_entry ~z:54 ~a:136 ~isomer:0 ~symbol:"Xe-136" ~category:Fission_product
  ; make_entry ~z:55 ~a:133 ~isomer:0 ~symbol:"Cs-133" ~category:Fission_product
  ; make_entry ~z:55 ~a:134 ~isomer:0 ~symbol:"Cs-134" ~category:Fission_product
  ; make_entry ~z:55 ~a:135 ~isomer:0 ~symbol:"Cs-135" ~category:Fission_product
  ; make_entry ~z:55 ~a:137 ~isomer:0 ~symbol:"Cs-137" ~category:Fission_product
  ; make_entry ~z:56 ~a:137 ~isomer:0 ~symbol:"Ba-137" ~category:Fission_product
  ; make_entry ~z:56 ~a:138 ~isomer:0 ~symbol:"Ba-138" ~category:Fission_product
  ; make_entry ~z:57 ~a:139 ~isomer:0 ~symbol:"La-139" ~category:Fission_product
  ; make_entry ~z:58 ~a:140 ~isomer:0 ~symbol:"Ce-140" ~category:Fission_product
  ; make_entry ~z:58 ~a:141 ~isomer:0 ~symbol:"Ce-141" ~category:Fission_product
  ; make_entry ~z:58 ~a:142 ~isomer:0 ~symbol:"Ce-142" ~category:Fission_product
  ; make_entry ~z:58 ~a:144 ~isomer:0 ~symbol:"Ce-144" ~category:Fission_product
  ; make_entry ~z:59 ~a:141 ~isomer:0 ~symbol:"Pr-141" ~category:Fission_product
  ; make_entry ~z:59 ~a:143 ~isomer:0 ~symbol:"Pr-143" ~category:Fission_product
  ; make_entry ~z:60 ~a:143 ~isomer:0 ~symbol:"Nd-143" ~category:Fission_product
  ; make_entry ~z:60 ~a:144 ~isomer:0 ~symbol:"Nd-144" ~category:Fission_product
  ; make_entry ~z:60 ~a:145 ~isomer:0 ~symbol:"Nd-145" ~category:Fission_product
  ; make_entry ~z:60 ~a:146 ~isomer:0 ~symbol:"Nd-146" ~category:Fission_product
  ; make_entry ~z:60 ~a:148 ~isomer:0 ~symbol:"Nd-148" ~category:Fission_product
  ; make_entry ~z:60 ~a:150 ~isomer:0 ~symbol:"Nd-150" ~category:Fission_product
  ; make_entry ~z:61 ~a:147 ~isomer:0 ~symbol:"Pm-147" ~category:Fission_product
  ; make_entry ~z:61 ~a:148 ~isomer:0 ~symbol:"Pm-148" ~category:Fission_product
  ; make_entry ~z:61 ~a:148 ~isomer:1 ~symbol:"Pm-148m" ~category:Fission_product
  ; make_entry ~z:62 ~a:147 ~isomer:0 ~symbol:"Sm-147" ~category:Fission_product
  ; make_entry ~z:62 ~a:148 ~isomer:0 ~symbol:"Sm-148" ~category:Fission_product
  ; make_entry ~z:62 ~a:149 ~isomer:0 ~symbol:"Sm-149" ~category:Fission_product
  ; make_entry ~z:62 ~a:150 ~isomer:0 ~symbol:"Sm-150" ~category:Fission_product
  ; make_entry ~z:62 ~a:151 ~isomer:0 ~symbol:"Sm-151" ~category:Fission_product
  ; make_entry ~z:62 ~a:152 ~isomer:0 ~symbol:"Sm-152" ~category:Fission_product
  ; make_entry ~z:62 ~a:154 ~isomer:0 ~symbol:"Sm-154" ~category:Fission_product
  ; make_entry ~z:63 ~a:151 ~isomer:0 ~symbol:"Eu-151" ~category:Fission_product
  ; make_entry ~z:63 ~a:153 ~isomer:0 ~symbol:"Eu-153" ~category:Fission_product
  ; make_entry ~z:63 ~a:154 ~isomer:0 ~symbol:"Eu-154" ~category:Fission_product
  ; make_entry ~z:63 ~a:155 ~isomer:0 ~symbol:"Eu-155" ~category:Fission_product
  ; make_entry ~z:64 ~a:154 ~isomer:0 ~symbol:"Gd-154" ~category:Fission_product
  ; make_entry ~z:64 ~a:155 ~isomer:0 ~symbol:"Gd-155" ~category:Fission_product
  ; make_entry ~z:64 ~a:156 ~isomer:0 ~symbol:"Gd-156" ~category:Fission_product
  ; make_entry ~z:64 ~a:157 ~isomer:0 ~symbol:"Gd-157" ~category:Fission_product
  ; make_entry ~z:64 ~a:158 ~isomer:0 ~symbol:"Gd-158" ~category:Fission_product
  ; make_entry ~z:64 ~a:160 ~isomer:0 ~symbol:"Gd-160" ~category:Fission_product
  ]
;;

(* 30 actinides spanning Th-230 through Cm-248 (Z = 90..96). *)
let actinides =
  [ make_entry ~z:90 ~a:230 ~isomer:0 ~symbol:"Th-230" ~category:Actinide
  ; make_entry ~z:90 ~a:232 ~isomer:0 ~symbol:"Th-232" ~category:Actinide
  ; make_entry ~z:91 ~a:231 ~isomer:0 ~symbol:"Pa-231" ~category:Actinide
  ; make_entry ~z:91 ~a:233 ~isomer:0 ~symbol:"Pa-233" ~category:Actinide
  ; make_entry ~z:92 ~a:232 ~isomer:0 ~symbol:"U-232" ~category:Actinide
  ; make_entry ~z:92 ~a:233 ~isomer:0 ~symbol:"U-233" ~category:Actinide
  ; make_entry ~z:92 ~a:234 ~isomer:0 ~symbol:"U-234" ~category:Actinide
  ; make_entry ~z:92 ~a:235 ~isomer:0 ~symbol:"U-235" ~category:Actinide
  ; make_entry ~z:92 ~a:236 ~isomer:0 ~symbol:"U-236" ~category:Actinide
  ; make_entry ~z:92 ~a:237 ~isomer:0 ~symbol:"U-237" ~category:Actinide
  ; make_entry ~z:92 ~a:238 ~isomer:0 ~symbol:"U-238" ~category:Actinide
  ; make_entry ~z:93 ~a:237 ~isomer:0 ~symbol:"Np-237" ~category:Actinide
  ; make_entry ~z:93 ~a:239 ~isomer:0 ~symbol:"Np-239" ~category:Actinide
  ; make_entry ~z:94 ~a:236 ~isomer:0 ~symbol:"Pu-236" ~category:Actinide
  ; make_entry ~z:94 ~a:238 ~isomer:0 ~symbol:"Pu-238" ~category:Actinide
  ; make_entry ~z:94 ~a:239 ~isomer:0 ~symbol:"Pu-239" ~category:Actinide
  ; make_entry ~z:94 ~a:240 ~isomer:0 ~symbol:"Pu-240" ~category:Actinide
  ; make_entry ~z:94 ~a:241 ~isomer:0 ~symbol:"Pu-241" ~category:Actinide
  ; make_entry ~z:94 ~a:242 ~isomer:0 ~symbol:"Pu-242" ~category:Actinide
  ; make_entry ~z:95 ~a:241 ~isomer:0 ~symbol:"Am-241" ~category:Actinide
  ; make_entry ~z:95 ~a:242 ~isomer:0 ~symbol:"Am-242" ~category:Actinide
  ; make_entry ~z:95 ~a:242 ~isomer:1 ~symbol:"Am-242m" ~category:Actinide
  ; make_entry ~z:95 ~a:243 ~isomer:0 ~symbol:"Am-243" ~category:Actinide
  ; make_entry ~z:96 ~a:242 ~isomer:0 ~symbol:"Cm-242" ~category:Actinide
  ; make_entry ~z:96 ~a:243 ~isomer:0 ~symbol:"Cm-243" ~category:Actinide
  ; make_entry ~z:96 ~a:244 ~isomer:0 ~symbol:"Cm-244" ~category:Actinide
  ; make_entry ~z:96 ~a:245 ~isomer:0 ~symbol:"Cm-245" ~category:Actinide
  ; make_entry ~z:96 ~a:246 ~isomer:0 ~symbol:"Cm-246" ~category:Actinide
  ; make_entry ~z:96 ~a:247 ~isomer:0 ~symbol:"Cm-247" ~category:Actinide
  ; make_entry ~z:96 ~a:248 ~isomer:0 ~symbol:"Cm-248" ~category:Actinide
  ]
;;

let catalog = structural_coolant_absorber_moderator @ fission_products @ actinides

(* - internal helpers section - *)

let element_symbol_of_entry entry =
  match String.index_opt entry.symbol '-' with
  | Some idx -> String.sub entry.symbol 0 idx
  | None -> entry.symbol
;;

(* Canonical ENDF-6 MAT numbers for well-known structural, coolant, absorber, moderator,
   and actinide isotopes; remaining isotopes use the deterministic ENDF-6 sequence rule
   [100 * Z + 25 + 3 * rank + isomer] within each element. *)
let canonical_mat_override zai =
  match zai with
  | 10010 -> Some 125
  | 10020 -> Some 128
  | 10030 -> Some 131
  | 20040 -> Some 228
  | 30060 -> Some 325
  | 30070 -> Some 328
  | 40090 -> Some 425
  | 50100 -> Some 525
  | 50110 -> Some 528
  | 60120 -> Some 625
  | 60130 -> Some 628
  | 70140 -> Some 725
  | 70150 -> Some 728
  | 80160 -> Some 825
  | 80170 -> Some 828
  | 90190 -> Some 925
  | 110230 -> Some 1125
  | 120240 -> Some 1225
  | 130270 -> Some 1325
  | 140280 -> Some 1425
  | 140290 -> Some 1428
  | 140300 -> Some 1431
  | 170350 -> Some 1725
  | 170370 -> Some 1731
  | 220480 -> Some 2231
  | 230510 -> Some 2328
  | 240500 -> Some 2425
  | 240520 -> Some 2431
  | 240530 -> Some 2434
  | 240540 -> Some 2437
  | 250550 -> Some 2525
  | 260540 -> Some 2625
  | 260560 -> Some 2631
  | 260570 -> Some 2634
  | 260580 -> Some 2637
  | 270590 -> Some 2725
  | 280580 -> Some 2825
  | 280600 -> Some 2831
  | 280610 -> Some 2834
  | 280620 -> Some 2837
  | 400900 -> Some 4025
  | 400910 -> Some 4028
  | 400920 -> Some 4031
  | 400930 -> Some 4034
  | 400940 -> Some 4037
  | 400960 -> Some 4043
  | 410930 -> Some 4125
  | 410950 -> Some 4131
  | 420950 -> Some 4234
  | 420960 -> Some 4237
  | 420970 -> Some 4240
  | 420980 -> Some 4243
  | 420990 -> Some 4246
  | 421000 -> Some 4249
  | 430990 -> Some 4325
  | 451030 -> Some 4525
  | 451050 -> Some 4531
  | 541310 -> Some 5437
  | 541320 -> Some 5440
  | 541340 -> Some 5446
  | 541350 -> Some 5449
  | 541360 -> Some 5452
  | 551330 -> Some 5525
  | 551340 -> Some 5528
  | 551350 -> Some 5531
  | 551370 -> Some 5537
  | 601430 -> Some 6028
  | 601440 -> Some 6031
  | 601450 -> Some 6034
  | 601460 -> Some 6037
  | 601480 -> Some 6043
  | 601500 -> Some 6049
  | 621470 -> Some 6234
  | 621480 -> Some 6237
  | 621490 -> Some 6240
  | 621500 -> Some 6243
  | 621510 -> Some 6246
  | 621520 -> Some 6249
  | 621540 -> Some 6255
  | 902300 -> Some 9034
  | 902320 -> Some 9040
  | 912310 -> Some 9131
  | 912330 -> Some 9137
  | 922320 -> Some 9219
  | 922330 -> Some 9222
  | 922340 -> Some 9225
  | 922350 -> Some 9228
  | 922360 -> Some 9231
  | 922370 -> Some 9234
  | 922380 -> Some 9237
  | 932370 -> Some 9346
  | 932390 -> Some 9352
  | 942360 -> Some 9428
  | 942380 -> Some 9434
  | 942390 -> Some 9437
  | 942400 -> Some 9440
  | 942410 -> Some 9443
  | 942420 -> Some 9446
  | 952410 -> Some 9543
  | 952420 -> Some 9546
  | 952421 -> Some 9547
  | 952430 -> Some 9549
  | 962420 -> Some 9631
  | 962430 -> Some 9634
  | 962440 -> Some 9637
  | 962450 -> Some 9640
  | 962460 -> Some 9643
  | 962470 -> Some 9646
  | 962480 -> Some 9649
  | _ -> None
;;

(* Computes a collision-free ENDF-6 MAT ID for any entry in [catalog]. *)
let base_mat_of_entry (entry : nuclide_entry) =
  let zai_i = Nuclide_id.to_int entry.zai in
  match canonical_mat_override zai_i with
  | Some m -> m
  | None ->
    (* Count distinct lower-mass ground states for the same element in [catalog] so every
       isotope within an element receives a unique ENDF-6 slot [(100 * Z + 25 + 3 * k)]. *)
    let rank =
      List.fold_left
        (fun acc (other : nuclide_entry) ->
          if other.z = entry.z && other.isomer = 0 && other.a < entry.a
          then acc + 1
          else acc)
        0
        catalog
    in
    let slot = 25 + (3 * rank) + entry.isomer in
    (100 * entry.z) + slot
;;

let is_positive_finite x = Float.is_finite x && x > 0.0

let is_strictly_ascending_floats xs =
  let rec loop prev = function
    | [] -> true
    | x :: rest -> is_positive_finite x && x > prev && loop x rest
  in
  match xs with
  | [] -> false
  | x :: rest -> is_positive_finite x && loop x rest
;;

let is_strictly_monotonic_pos_floats xs =
  match xs with
  | [] -> false
  | [ x ] -> is_positive_finite x
  | x0 :: x1 :: rest ->
    if (not (is_positive_finite x0)) || not (is_positive_finite x1)
    then false
    else if x1 > x0
    then (
      let rec inc prev = function
        | [] -> true
        | x :: tl -> is_positive_finite x && x > prev && inc x tl
      in
      inc x1 rest)
    else if x1 < x0
    then (
      let rec dec prev = function
        | [] -> true
        | x :: tl -> is_positive_finite x && x < prev && dec x tl
      in
      dec x1 rest)
    else false
;;

let config_err detail =
  Error (Atome_error.Pipeline.Config_json_error { path = "burnup_inventory"; detail })
;;

(* - catalog functions section - *)

let catalog_by_category cat = List.filter (fun e -> e.category = cat) catalog
let count_by_category cat = List.length (catalog_by_category cat)
let find_by_zai zai_i = List.find_opt (fun e -> Nuclide_id.to_int e.zai = zai_i) catalog

let is_strictly_ascending_unique entries =
  let rec loop prev = function
    | [] -> true
    | (e : nuclide_entry) :: rest ->
      let cur = Nuclide_id.to_int e.zai in
      cur > prev && loop cur rest
  in
  match entries with
  | [] -> true
  | e :: rest -> loop (Nuclide_id.to_int e.zai) rest
;;

(* - metadata functions section - *)

let category_name = function
  | Actinide -> "actinide"
  | Fission_product -> "fission_product"
  | Structural -> "structural"
  | Coolant -> "coolant"
  | Absorber -> "absorber"
  | Moderator -> "moderator"
;;

let library_id = function
  | Jeff33 -> "JEFF-3.3"
  | Jeff40 -> "JEFF-4.0"
  | Endfb81 -> "ENDF/B-VIII.1"
  | Jendl5 -> "JENDL-5"
;;

let library_slug = function
  | Jeff33 -> "jeff33"
  | Jeff40 -> "jeff40"
  | Endfb81 -> "endfb81"
  | Jendl5 -> "jendl5"
;;

let energy_grid_name = function
  | Ecco33 -> "ECCO-33"
  | Ecco1968 -> "ECCO-1968"
  | Xmas172 -> "XMAS-172"
  | Shem281 -> "SHEM-281"
  | Shem361 -> "SHEM-361"
;;

let energy_grid_groups = function
  | Ecco33 -> 33
  | Ecco1968 -> 1968
  | Xmas172 -> 172
  | Shem281 -> 281
  | Shem361 -> 361
;;

let schema_version_string = function
  | V2_0_0 -> "2.0.0"
  | V3_0_0 -> "3.0.0"
  | V3_0_0_ce -> "3.0.0-ce"
;;

let mat_for_library lib entry =
  (* All four libraries follow the ENDF-6 MAT numbering convention; keep the [lib]
     parameter explicit so library-specific overrides remain localized here. *)
  match lib, Nuclide_id.to_int entry.zai with
  | Jeff33, _ | Jeff40, _ | Endfb81, _ | Jendl5, _ -> base_mat_of_entry entry
;;

let filename_for_library lib entry =
  let sym = element_symbol_of_entry entry in
  let mat = mat_for_library lib entry in
  match lib with
  | Jeff33 ->
    let state = if entry.isomer = 0 then "g" else "m" in
    Printf.sprintf "%d-%s-%d%s.jeff33" entry.z sym entry.a state
  | Jeff40 ->
    let state = if entry.isomer = 0 then "g" else "m" in
    Printf.sprintf "%d-%s-%d%s.jeff40" entry.z sym entry.a state
  | Endfb81 ->
    let state = if entry.isomer = 0 then "" else Printf.sprintf "m%d" entry.isomer in
    Printf.sprintf "n-%03d_%s_%03d%s.endf" entry.z sym entry.a state
  | Jendl5 ->
    let state = if entry.isomer = 0 then "" else "m" in
    Printf.sprintf "n_%03d-%s-%03d%s_%04d.dat" entry.z sym entry.a state mat
;;

let resolve_library_files lib entries =
  List.map
    (fun entry ->
      { entry
      ; library = lib
      ; mat = mat_for_library lib entry
      ; filename = filename_for_library lib entry
      })
    entries
;;

(* - config generation functions section - *)

let default_thermal_mf7_config ~enabled =
  if enabled
  then
    { enabled = true
    ; moderators = [ "H-1_in_H2O"; "H-2_in_D2O"; "C_in_graphite"; "Be_in_BeO" ]
    ; max_upscatter_ev = 4.0
    }
  else { enabled = false; moderators = []; max_upscatter_ev = 0.0 }
;;

let default_config_spec
  ?schema
  ?(energy_grid = Ecco33)
  ?thermal_mf7
  ?(data_dir = "data/endf")
  ?(nuclides = catalog)
  library
  =
  let default_mf7_enabled =
    match energy_grid with
    | Xmas172 | Shem281 | Shem361 -> true
    | Ecco33 | Ecco1968 -> false
  in
  let thermal_mf7 =
    match thermal_mf7 with
    | Some cfg -> cfg
    | None -> default_thermal_mf7_config ~enabled:default_mf7_enabled
  in
  let schema =
    match schema with
    | Some s -> s
    | None ->
      if thermal_mf7.enabled
         || energy_grid = Xmas172
         || energy_grid = Shem281
         || energy_grid = Shem361
      then V3_0_0
      else V2_0_0
  in
  { library
  ; schema
  ; energy_grid
  ; allow_upscatter = thermal_mf7.enabled
  ; thermal_mf7
  ; data_dir
  ; region_ids = [ "fuel"; "coolant"; "structure"; "absorber" ]
  ; temp_grid_k = [ 293.6; 600.0; 900.0; 1200.0; 1500.0; 1800.0; 2500.0 ]
  ; sigma0_grid_b = [ 1.0e10; 1.0e4; 1.0e3; 3.0e2; 1.0e2; 3.0e1; 1.0e1; 1.0 ]
  ; include_covariances = true
  ; njoy_version = "native-oxcaml"
  ; openmc_version = "0.15.0"
  ; hdf5_version = "1.14"
  ; nuclides
  }
;;

let validate_spec (spec : build_config_spec) =
  if spec.nuclides = []
  then config_err "nuclides list must not be empty"
  else if not (is_strictly_ascending_unique spec.nuclides)
  then config_err "nuclides must have strictly ascending unique ZAIs"
  else if spec.region_ids = []
  then config_err "region_ids must not be empty"
  else if not (is_strictly_ascending_floats spec.temp_grid_k)
  then config_err "temp_grid_k must be non-empty, positive, and strictly ascending"
  else if not (is_strictly_monotonic_pos_floats spec.sigma0_grid_b)
  then config_err "sigma0_grid_b must be non-empty, positive, and strictly monotonic"
  else if spec.thermal_mf7.enabled
          && not (is_positive_finite spec.thermal_mf7.max_upscatter_ev)
  then config_err "thermal_mf7.max_upscatter_ev must be positive and finite when enabled"
  else if spec.thermal_mf7.enabled && spec.thermal_mf7.moderators = []
  then config_err "thermal_mf7.moderators must not be empty when enabled"
  else Ok ()
;;

let to_yojson (spec : build_config_spec) =
  match validate_spec spec with
  | Error _ as e -> e
  | Ok () ->
    let files = resolve_library_files spec.library spec.nuclides in
    let slug = library_slug spec.library in
    let lib_dir = Filename.concat spec.data_dir slug in
    let endf_files_json =
      List.map
        (fun (f : library_file_entry) ->
          `Assoc
            [ "zai", `Int (Nuclide_id.to_int f.entry.zai)
            ; "z", `Int f.entry.z
            ; "a", `Int f.entry.a
            ; "isomer", `Int f.entry.isomer
            ; "symbol", `String f.entry.symbol
            ; "category", `String (category_name f.entry.category)
            ; "mat", `Int f.mat
            ; "filename", `String f.filename
            ; "path", `String (Filename.concat lib_dir f.filename)
            ])
        files
    in
    let gendf_paths_json =
      List.map
        (fun (f : library_file_entry) ->
          `String (Filename.concat lib_dir (f.filename ^ ".gendf")))
        files
    in
    let json : Yojson.Safe.t =
      `Assoc
        [ "library_id", `String (library_id spec.library)
        ; "library_slug", `String slug
        ; "schema_version", `String (schema_version_string spec.schema)
        ; "energy_grid", `String (energy_grid_name spec.energy_grid)
        ; "energy_group_count", `Int (energy_grid_groups spec.energy_grid)
        ; "njoy_version", `String spec.njoy_version
        ; "openmc_version", `String spec.openmc_version
        ; "hdf5_version", `String spec.hdf5_version
        ; "allow_upscatter", `Bool spec.allow_upscatter
        ; "include_covariances", `Bool spec.include_covariances
        ; ( "thermal_mf7"
          , `Assoc
              [ "enabled", `Bool spec.thermal_mf7.enabled
              ; ( "moderators"
                , `List (List.map (fun m -> `String m) spec.thermal_mf7.moderators) )
              ; "max_upscatter_ev", `Float spec.thermal_mf7.max_upscatter_ev
              ] )
        ; "region_ids", `List (List.map (fun r -> `String r) spec.region_ids)
        ; "temperature_grid_k", `List (List.map (fun t -> `Float t) spec.temp_grid_k)
        ; "sigma0_grid_b", `List (List.map (fun s -> `Float s) spec.sigma0_grid_b)
        ; "nuclide_count", `Int (List.length spec.nuclides)
        ; "endf_files", `List endf_files_json
        ; "gendf_files", `List gendf_paths_json
        ]
    in
    Ok json
;;

let emit_config_json (spec : build_config_spec) =
  match to_yojson spec with
  | Error _ as e -> e
  | Ok json -> Ok (Yojson.Safe.pretty_to_string json)
;;
