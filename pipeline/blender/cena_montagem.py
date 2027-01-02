"""Render de uma montagem sobre o osso do atlas.
Uso: python cena_montagem.py <glb_ossos_descompactado> umero|femur|patela|sindesmose|fibula|ponte|volar|dorsal|ponte_punho|artrodese|ulna|encurtamento <saida.png> [--res 1400] [--am 64]"""
import json, os, sys
import bpy
from mathutils import Vector
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import estudio, materiais_loader as mat


MAO = ["radius", "ulna", "scaphoid", "lunate", "triquetrum", "pisiform", "trapezium", "trapezoid", "capitate", "hamate"] + [f"{n}_metacarpal" for n in ("first", "second", "third", "fourth", "fifth")]
DEDOS = ("first", "second", "third", "fourth", "fifth")
MAOS = MAO + [f"{p}_phalanx_of_{n}_finger_of_hand" for p in ("proximal", "middle", "distal") for n in DEDOS]
DEMAIS = ("placa_de_colo_no_metacarpo_5", "placa_de_rotacao_no_metacarpo_4", "placa_em_grade_no_metacarpo_2", "placa_na_base_do_metacarpo_1", "placa_reta_na_falange", "placa_em_T_na_falange", "placa_em_T_pequena_na_falange_media", "placa_em_Y_na_falange", "placa_em_Z_na_falange", "placa_gancho_na_falange")
# cena: (ossos, montagem, direção da câmera, sobra em z nos dois sentidos)
COTO = ["humerus", "ulna", "radius"]
OMBRO = ["clavicle", "scapula"]
PV = ["hip_bone", "contra", "sacrum", "femur"]                                 # "contra" e "sacrum" vêm do segundo arquivo: --contexto
PE = ["tibia", "fibula", "talus", "calcaneus", "navicular", "cuboid", "sesamoid_bones_of_foot"] + [f"{n}_cuneiform" for n in ("medial", "intermediate", "lateral")] + [f"{n}_metatarsal" for n in DEDOS] + [f"{p}_phalanx_of_{n}_finger_of_foot" for p in ("proximal", "middle", "distal") for n in DEDOS]
PELVE = ["hip_bone", "sacrum", "contra"]
ANTE = ["ulna", "radius"]
LOTE_04 = {
    "volar": (MAO, "placa_volar_no_radio", (-.25, -1, .1), .012), "dorsal": (MAO, "placas_dorsais_no_radio", (-.38, 1, .12), .012), "dorsal_t": (MAO, "placa_dorsal_T_no_radio", (-.2, 1, .12), .014),
    "ponte_punho": (MAO, "placa_ponte_no_punho", (-.12, 1, .1), .004), "artrodese": (MAO, "artrodese_do_punho", (-.3, 1, .1), .006), "ulna": (MAO, "placa_gancho_na_ulna", (1, -.35, -.05), .006),
    "encurtamento": (MAO, "encurtamento_da_ulna", (.3, -1, .05), .012),
    "clav_sup": (OMBRO, "placa_superior_na_clavicula", (.25, -.6, 1), .004), "clav_lat": (OMBRO, "placa_lateral_na_clavicula", (.1, -.5, 1), .004),
    "gancho": (OMBRO, "placa_gancho_na_clavicula", (-.35, 1, .55), .01), "gancho_lado": (OMBRO, "placa_gancho_na_clavicula", (-.6, -.8, -.45), .01),
    "escapula": (OMBRO[1:], "placa_lateral_na_escapula", (-.45, 1, .12), .006), "acromio": (OMBRO[1:], "placa_no_acromio", (-.6, .7, .6), .012), "glenoide": (OMBRO[1:], "placa_na_glenoide", (-.75, .75, .1), .016),
    "umero_dist": (COTO[:1], "placas_no_umero_distal", (.25, 1, .1), .01), "umero_dist_med": (COTO[:1], "placas_no_umero_distal", (1, .45, .05), .01), "apoio": (COTO[:1], "placa_posterolateral_com_apoio", (-.75, .8, .05), .01),
    "extra": (COTO[:1], "placa_extra_articular_no_umero", (-.15, 1, .05), .012), "olecrano": (COTO[1:], "placa_no_olecrano", (.2, 1, .15), .008), "olecrano_lado": (COTO, "placa_no_olecrano", (-1, .25, .05), .012),
    "coronoide": (COTO[1:], "placa_no_coronoide", (.8, -.75, .15), .022), "colo": (COTO[1:], "placa_no_colo_do_radio", (-1, .1, .05), .018), "borda": (COTO[1:], "placa_na_borda_da_cabeca_do_radio", (-1, .1, .05), .012),
    "protese": (COTO, "protese_cabeca_radio_22", (-1, -.25, .05), .022),
    "mc3": (MAOS, "placa_reta_no_metacarpo_3", (-.05, 1, -.1), .012), "mc5": (MAOS, "placa_de_colo_no_metacarpo_5", (.35, 1, -.1), .014), "mc4": (MAOS, "placa_de_rotacao_no_metacarpo_4", (.1, 1, -.1), .014),
    "mc2": (MAOS, "placa_em_grade_no_metacarpo_2", (-.3, 1, -.1), .016), "mc1": (MAOS, "placa_na_base_do_metacarpo_1", (-1, .7, .3), .014), "fp4": (MAOS, "placa_reta_na_falange", (.1, 1, -.5), .012),
    "fp2": (MAOS, "placa_em_T_na_falange", (-.25, 1, -.4), .012), "fm2": (MAOS, "placa_em_T_pequena_na_falange_media", (-.35, .8, -.5), .012), "fp3": (MAOS, "placa_em_Y_na_falange", (.05, 1, -.5), .012),
    "fp5": (MAOS, "placa_em_Z_na_falange", (.15, 1, -.4), .012), "condilar": (MAOS, "placa_condilar_na_falange", (-1, .1, -.1), .012), "gancho_dedo": (MAOS, "placa_gancho_na_falange", (-.15, 1, -.5), .012),
    "mao": (MAOS, "placa_reta_no_metacarpo_3", (-.05, 1, -.25), .002),
    "dhs": (["femur"], "dhs_no_femur", (-.55, -1, .1), .012), "dhs_lado": (["femur"], "dhs_no_femur", (-1, -.15, .05), .03), "dhs_lamina": (["femur"], "dhs_com_lamina_helicoidal", (-.35, -1, .1), .012),
    "trocanterica": (["femur"], "dhs_com_placa_trocanterica", (-1, -.45, .12), .012), "trocanterica_rx": (["femur"], "dhs_com_placa_trocanterica", (-.35, -1, .1), .012), "dcs": (["femur"], "dcs_no_femur", (-.45, -1, .1), .012),
    "lam95": (["femur"], "placa_lamina_95_no_femur", (-.45, -1, .1), .012), "lam130": (["femur"], "placa_lamina_130_no_femur", (-.45, -1, .1), .012), "colo_f": (["femur"], "sistema_de_colo_no_femur", (-.45, -1, .1), .012),
    "prox": (["femur"], "placa_proximal_no_femur", (-1, -.45, .1), .012), "prox_rx": (["femur"], "placa_proximal_no_femur", (-.35, -1, .1), .012), "gancho_f": (["femur"], "placa_gancho_no_femur", (-1, -.45, .15), .012), "gancho_rx": (["femur"], "placa_gancho_no_femur", (-.35, -1, .1), .012),
    "fd_lat": (["femur", "tibia", "fibula"], "placa_lateral_no_femur_distal", (-1, -0.35, 0.08), 0.02),
    "fd_rx": (["femur", "tibia", "fibula"], "placa_lateral_no_femur_distal", (-0.2, -1, 0.08), 0.02),
    "fd_med": (["femur", "tibia", "fibula"], "placa_medial_no_femur_distal", (1, -0.5, 0.08), 0.02),
    "ost_f": (["femur", "tibia", "fibula"], "osteotomia_medial_do_femur", (1, -0.5, 0.08), 0.02),
    "oito": (["femur", "tibia", "fibula"], "placa_oito_no_femur_distal", (1, -0.35, 0.08), 0.05),
    "tl35": (["femur", "tibia", "fibula"], "placa_lateral_3p5_no_plato", (-1, -0.7, 0.1), 0.02),
    "tl35_rx": (["tibia", "fibula"], "placa_lateral_3p5_no_plato", (-0.1, -1, 0.12), 0.016),
    "tl45": (["femur", "tibia", "fibula"], "placa_lateral_4p5_no_plato", (-1, -0.7, 0.1), 0.02),
    "tl45_rx": (["tibia", "fibula"], "placa_lateral_4p5_no_plato", (-0.1, -1, 0.12), 0.016),
    "tm": (["femur", "tibia", "fibula"], "placa_medial_no_plato", (1, -0.7, 0.1), 0.02),
    "ost_t": (["femur", "tibia", "fibula"], "osteotomia_de_abertura_da_tibia", (1, -0.7, 0.1), 0.02),
    "ost_t_rx": (["tibia", "fibula"], "osteotomia_de_abertura_da_tibia", (0.1, -1, 0.12), 0.016),
    "tpm": (["femur", "tibia", "fibula"], "placa_posteromedial_no_plato", (0.8, 0.8, 0.08), 0.02),
    "tpost": (["femur", "tibia", "fibula"], "placa_posterior_no_plato", (-0.15, 1, 0.08), 0.03),
    "pat_m": (["patella", "femur", "tibia", "fibula"], "placa_em_malha_na_patela", (-0.15, -1, 0.1), 0.02),
    "pat_b": (["patella", "femur", "tibia", "fibula"], "placa_de_borda_na_patela", (-1, -0.3, 0.1), 0.02),
    "td_al": (PE, "placa_anterolateral_na_tibia_distal", (-0.75, -0.9, 0.1), 0.02),
    "td_med": (PE, "placa_medial_na_tibia_distal", (1, -0.6, 0.1), 0.02),
    "td_post": (PE, "placa_posterior_na_tibia_distal", (0.1, 1, 0.1), 0.02),
    "fi_lat": (PE, "placa_lateral_na_fibula_distal", (-1, -0.1, 0.05), 0.02),
    "fi_post": (PE, "placa_posterolateral_na_fibula_distal", (-0.5, 1, 0.05), 0.02),
    "ga_lat": (PE, "placa_gancho_no_maleolo_lateral", (-1, -0.3, 0.05), 0.02),
    "ga_med": (PE, "placa_gancho_no_maleolo_medial", (1, -0.5, 0.05), 0.02),
    "cal_p": (PE, "placa_perimetral_no_calcaneo", (-1, 0.1, 0.1), 0.02),
    "cal_s": (PE, "placa_do_seio_do_tarso_no_calcaneo", (-1, 0.1, 0.1), 0.02),
    "tal": (PE, "placa_no_colo_do_talus", (-0.9, -0.5, 0.7), 0.02),
    "nav": (PE, "placa_no_navicular", (0.2, -0.7, 1), 0.02),
    "cub": (PE, "placa_no_cuboide", (-0.8, -0.5, 0.8), 0.02),
    "tmt1": (PE, "placa_na_primeira_tarsometatarsal", (0.6, -0.5, 0.9), 0.02),
    "tmt2": (PE, "placa_na_segunda_tarsometatarsal", (0, -0.5, 1), 0.02),
    "mtf": (PE, "artrodese_metatarsofalangica_do_halux", (0.2, -0.4, 1), 0.02),
    "hal": (PE, "osteotomia_proximal_do_primeiro_metatarso", (1, -0.2, 0.5), 0.02),
    "td_al_rx": (["tibia", "fibula", "talus"], "placa_anterolateral_na_tibia_distal", (0.1, -1, 0.05), 0.016),
    "fi_rx": (["tibia", "fibula", "talus"], "placa_lateral_na_fibula_distal", (0, -1, 0.05), 0.016),
    "cal_rx": (["calcaneus"], "placa_perimetral_no_calcaneo", (0.1, -0.1, 1), 0.016),
    "mtf_rx": (["first_metatarsal", "proximal_phalanx_of_first_finger_of_foot", "distal_phalanx_of_first_finger_of_foot"], "artrodese_metatarsofalangica_do_halux", (1, 0, 0.1), 0.016),
    "pat_rx": (["patella", "femur", "tibia", "fibula"], "placa_em_malha_na_patela", (-1, -0.1, 0.1), 0.01),
    "sinf4": (PV, "placa_na_sinfise", (0.15, -1, 0.9), 0.04),
    "sinf6": (PV, "placa_de_6_furos_na_sinfise", (-0.15, -1, 0.9), 0.03),
    "borda": (PV, "placa_na_borda_pelvica", (0.45, -1, 0.9), 0.02),
    "colant": (PV, "placa_na_coluna_anterior", (0.35, -1, 0.9), 0.02),
    "supraf": (PV, "placa_suprapectinea_flexivel_no_acetabulo", (1, -0.75, 0.75), 0.02),
    "supra": (PV, "placa_suprapectinea_no_acetabulo", (1, -0.75, 0.75), 0.02),
    "infra": (["hip_bone", "femur"], "placa_infrapectinea_no_acetabulo", (1, 0.1, 0.25), 0.02),
    "sacroil": (PV, "placa_sacroiliaca_anterior", (0.25, -1, 0.7), 0.05),
    "parede": (["hip_bone", "femur"], "placa_na_parede_posterior", (-0.6, 1, 0.1), 0.02),
    "mola3": (["hip_bone", "femur"], "placa_mola_na_parede_posterior", (-0.6, 1, 0.1), 0.02),
    "mola2": (["hip_bone", "femur"], "placa_mola_de_2_furos_na_parede_posterior", (-0.6, 1, 0.1), 0.02),
    "h_troc": (["femur"], "haste_femoral_trocanterica_no_femur", (0.1, -1, 0.05), 0.01),
    "h_recon": (["femur", "hip_bone"], "haste_femoral_em_modo_reconstrucao", (0.1, -1, 0.05), 0.01),
    "h_piri": (["femur"], "haste_femoral_piriforme_no_femur", (0.1, -1, 0.05), 0.01),
    "k_c1": (["femur"], "cefalomedular_passo_1_abrir_entrada", (-0.25, -1, 0.12), 0.0),
    "k_c2": (["femur"], "cefalomedular_passo_2_fresar_canal", (-0.1, -1, 0.05), 0.0),
    "k_c3": (["femur"], "cefalomedular_passo_3_fio_no_colo", (-0.3, -1, 0.15), 0.0),
    "k_c4": (["femur"], "cefalomedular_passo_4_abrir_cortical", (-0.3, -1, 0.15), 0.0),
    "k_c5": (["femur"], "cefalomedular_passo_5_lamina", (-0.3, -1, 0.15), 0.0),
    "k_c6": (["femur"], "cefalomedular_passo_6_bloqueio_distal", (-0.3, -1, 0.15), 0.0),
    "k_t1": (["tibia", "fibula"], "tibia_passo_1_iniciador", (0.8, -1, 0.15), 0.0),
    "k_t2": (["tibia", "fibula"], "tibia_passo_2_fio_e_fresa", (0.1, -1, 0.05), 0.0),
    "k_t3": (["tibia", "fibula"], "tibia_passo_3_bloqueio_proximal", (0.55, -1, 0.25), 0.0),
    "k_t4": (["tibia", "fibula"], "tibia_passo_4_martelo_fenestrado", (0.9, -1, 0.15), 0.0),
    "k_d1": (["femur"], "dhs_passo_1_guia_angulado", (-0.45, -1, 0.12), 0.0),
    "k_d2": (["femur"], "dhs_passo_2_fresa_tripla", (-0.35, -1, 0.1), 0.0),
    "k_d3": (["femur"], "dhs_passo_3_parafuso", (-0.35, -1, 0.1), 0.0),
    "k_d4": (["femur"], "dhs_passo_4_impactar_placa", (-0.6, -1, 0.15), 0.0),
    "k_pc1": (["femur", *PELVE], "cefalomedular_passo_1_abrir_entrada", (-0.35, -1, 0.25), 0.0),                     # as mesmas etapas com os ossos vizinhos em posição cirúrgica
    "k_pc5": (["femur", *PELVE], "cefalomedular_passo_5_lamina", (-0.3, -1, 0.15), 0.0),
    "k_pt1": (["tibia", "fibula", "femur", "patella"], "tibia_passo_1_iniciador", (0.9, -0.8, 0.2), 0.0),
    "k_pt4": (["tibia", "fibula", "femur", "patella"], "tibia_passo_4_martelo_fenestrado", (0.9, -0.8, 0.15), 0.0),
    "k_u0": (ANTE, "placa_reta_na_ulna", (-1, 1, 0.2), 0.02),
    "k_u8": (ANTE, "placa_reta_na_ulna", (-0.35, -1, 0.05), 0.02),
    "k_u1": (ANTE, "ulna_passo_1_reduzir_com_pontas", (-0.95, 0.35, 0.2), 0.0),
    "k_u2": (ANTE, "ulna_passo_2_segurar_a_placa", (-0.95, 0.35, 0.2), 0.0),
    "k_u3": (ANTE, "ulna_passo_3_brocar_com_guia_universal", (-1, -0.25, 0.3), 0.0),
    "k_u4": (ANTE, "ulna_passo_4_medir", (-1, -0.15, 0.25), 0.0),
    "k_u5": (ANTE, "ulna_passo_5_parafuso_cortical", (-1, -0.15, 0.25), 0.0),
    "k_u6": (ANTE, "ulna_passo_6_brocar_para_bloqueado", (-1, -0.25, 0.3), 0.0),
    "k_u7": (ANTE, "ulna_passo_7_parafuso_bloqueado", (-1, -0.15, 0.25), 0.0),
    "k_f1": (["femur"], "femur_passo_1_segurar_com_lane", (-1, -0.7, 0.2), 0.0),
    "k_f2": (["femur"], "femur_passo_2_brocar_para_bloqueado", (-0.3, -1, 0.15), 0.0),
    "k_f3": (["femur"], "femur_passo_3_parafuso_bloqueado", (-0.3, -1, 0.15), 0.0),
    "x_t1": (["femur", "tibia", "fibula"], "tibia_osteotomia_passo_1_expor", (0.75, -1, 0.25), 0.0),                    # lote 16: afastadores e corte
    "x_t2": (["femur", "tibia", "fibula"], "tibia_osteotomia_passo_2_serra", (0.35, -1, 0.25), 0.0),
    "x_t3": (["femur", "tibia", "fibula"], "tibia_osteotomia_passo_3_osteotomo", (0.35, -1, 0.25), 0.0),
    "x_t4": (["femur", "tibia", "fibula"], "tibia_osteotomia_passo_1_expor", (0.55, -1, 0.3), 0.0),                       # cunha aberta
    "x_fb": (["femur", "hip_bone"], "femur_via_lateral_com_bennett", (-1, -0.75, 0.25), 0.0),
    "x_fg": (["femur"], "femur_serra_de_gigli", (-0.3, -1, 0.7), 0.0),
    "x_c1": (["hip_bone", "femur", "sacrum"], "crista_iliaca_passo_1_osteotomo", (-0.8, -1, 0.35), 0.0),
    "x_c2": (["hip_bone", "femur", "sacrum"], "crista_iliaca_passo_2_cureta", (-0.8, -1, 0.35), 0.0),
    "x_p5": (PE, "quinto_raio_cortador_de_osso", (-0.8, -0.7, 0.9), 0.0),
    "x_om": (["scapula", "humerus", "clavicle"], "ombro_fukuda_na_glenoide", (-0.3, -1, 0.15), 0.0),
    "h_cefa": (["femur", "hip_bone"], "haste_cefalomedular_longa_no_femur", (0.1, -1, 0.05), 0.01),
    "h_cefa_lat": (["femur"], "haste_cefalomedular_longa_no_femur", (-1, -0.1, 0.05), 0.01),
    "h_retro": (["femur", "tibia", "patella"], "haste_retrograda_no_femur", (0.1, -1, 0.05), 0.01),
    "h_retro_c": (["femur", "tibia"], "haste_retrograda_curta_no_femur", (0.1, -1, 0.05), 0.02),
    "h_tib": (["tibia", "fibula"], "haste_na_tibia", (0.1, -1, 0.05), 0.01),
    "h_tib_lat": (["tibia", "fibula"], "haste_na_tibia", (1, -0.1, 0.05), 0.01),
    "h_torn": (PE, "haste_de_artrodese_no_tornozelo", (-1, -0.15, 0.05), 0.02),
    "h_torn_ap": (PE, "haste_de_artrodese_no_tornozelo", (0.1, -1, 0.05), 0.02),
    "h_ume_c": (["humerus", "scapula", "clavicle"], "haste_umeral_curta_no_umero", (-0.3, -1, 0.05), 0.02),
    "h_ume": (["humerus"], "haste_umeral_longa_no_umero", (-0.3, -1, 0.05), 0.01),
    "h_fib": (["fibula", "tibia", "talus"], "haste_na_fibula", (-0.35, -1, 0.05), 0.02),
    "h_ulna": (["ulna", "radius", "humerus"], "haste_na_ulna", (0.5, -1, 0.05), 0.02),
    "x_uni": (["tibia", "fibula"], "fixador_uniplanar_na_tibia", (-.25, -1, .12), 0.02),
    "x_mod": (["tibia", "fibula"], "fixador_modular_na_tibia", (-.25, -1, .12), 0.02),
    "x_pin": (["tibia", "fibula"], "fixador_com_pinca_multipino_na_tibia", (-.1, -1, .2), 0.02),
    "x_fem": (["femur", "patella"], "fixador_no_femur", (-.45, -1, .12), 0.03),
    "x_joe": (["femur", "tibia", "fibula", "patella"], "fixador_de_joelho_em_ponte", (-.55, -1, .15), 0.02),
    "x_joe_l": (["femur", "tibia", "fibula", "patella"], "fixador_de_joelho_em_ponte", (-1, -.15, .1), 0.02),
    "x_tor": (PE, "fixador_de_tornozelo_em_delta", (.55, -1, .3), 0.0),
    "x_tor_l": (PE, "fixador_de_tornozelo_em_delta", (1, -.25, .15), 0.0),
    "x_sup": (["hip_bone", "sacrum", "contra"], "fixador_pelvico_supra_acetabular", (.25, -1, .25), 0.0),
    "x_sup_l": (["hip_bone", "sacrum", "contra"], "fixador_pelvico_supra_acetabular", (-1, -.45, .35), 0.0),
    "x_cri": (["hip_bone", "sacrum", "contra"], "fixador_pelvico_na_crista", (.25, -1, .25), 0.0),
    "x_pun": (MAOS + ["triquetrum", "pisiform"] + [f"{n}_metacarpal" for n in DEDOS], "fixador_de_punho_em_ponte", (-.9, .2, .1), 0.0),
    "x_pun_d": (MAOS + [f"{n}_metacarpal" for n in DEDOS], "fixador_de_punho_em_ponte", (-.1, 1, .1), 0.0),
    "sobre": (["hip_bone", "femur"], "placa_da_parede_posterior_sobre_mola", (-0.6, 1, 0.1), 0.02),
    "reb_e": (["hip_bone", "femur"], "placa_de_rebordo_posterior", (-0.6, 1, 0.1), 0.02),
    "reb_l": (["hip_bone", "femur"], "placa_larga_de_rebordo_posterior", (-0.6, 1, 0.1), 0.02),
    "iliossacral": (["hip_bone", "sacrum", "contra"], "parafuso_iliossacral", (-0.75, 1, 0.25), 0.05),
    "ilio_rx": (["hip_bone", "sacrum", "contra"], "parafuso_iliossacral", (0, -1, 0.7), 0.05),
    "sinf_rx": (["hip_bone", "contra"], "placa_na_sinfise", (0, -1, 0.1), 0.03),
    "supra_rx": (["hip_bone", "femur"], "placa_suprapectinea_no_acetabulo", (0.1, -1, 0.1), 0.03),
    "parede_rx": (["hip_bone", "femur"], "placa_na_parede_posterior", (1, 0.1, 0.05), 0.03),
    "x_t5": (["femur", "tibia", "fibula", "patella"], "osteotomia_da_tibia_com_cunha_aberta", (1, -.75, .12), 0.02),
    "x_t6": (["tibia", "fibula"], "osteotomia_da_tibia_com_cunha_aberta", (.15, -1, .12), 0.02),
    "a_nc": (['femur', 'hip_bone', 'contra', 'sacrum'], "quadril_artro_nao_cimentada", (-0.45, -1, 0.12), 0.02),
    "a_ncs": (['femur'], "quadril_artro_nao_cimentada", (-0.2, -1, 0.05), 0.01),
    "a_co": (['femur', 'hip_bone', 'contra', 'sacrum'], "quadril_artro_com_colar", (-0.45, -1, 0.12), 0.02),
    "a_ci": (['femur', 'hip_bone', 'contra', 'sacrum'], "quadril_artro_cimentada", (-0.45, -1, 0.12), 0.02),
    "a_cis": (['femur'], "quadril_artro_cimentada", (-0.2, -1, 0.05), 0.01),
    "a_bi": (['femur', 'hip_bone', 'contra', 'sacrum'], "quadril_artro_bipolar", (-0.45, -1, 0.12), 0.02),
    "a_th": (['femur', 'hip_bone', 'contra', 'sacrum'], "quadril_artro_thompson", (-0.45, -1, 0.12), 0.02),
    "a_mo": (['femur', 'hip_bone', 'contra', 'sacrum'], "quadril_artro_moore", (-0.45, -1, 0.12), 0.02),
    "a_mos": (['femur'], "quadril_artro_moore", (-0.2, -1, 0.05), 0.01),
    "a_dm": (['femur', 'hip_bone', 'contra', 'sacrum'], "quadril_artro_dupla_mobilidade", (-0.45, -1, 0.12), 0.02),
    "a_rv": (['femur', 'hip_bone', 'contra', 'sacrum'], "quadril_artro_revisao", (-0.45, -1, 0.12), 0.02),
    "a_rvs": (['femur'], "quadril_artro_revisao", (-0.2, -1, 0.05), 0.01),
    "a_an": (['hip_bone', 'contra', 'sacrum'], "quadril_artro_anel_de_reforco", (-1, -0.55, -0.1), 0.02),
    "a_ga": (['hip_bone', 'contra', 'sacrum'], "quadril_artro_gaiola", (-1, -0.35, 0.0), 0.02),
    "a_gt": (["hip_bone", "contra", "sacrum"], "quadril_artro_gaiola", (-0.75, 1, -0.25), 0.02),
    "a_cu": (['hip_bone', 'contra', 'sacrum'], "quadril_artro_cunha", (-1, -0.55, -0.1), 0.02),
    "a_cp": (['hip_bone', 'contra', 'sacrum'], "quadril_artro_passo_4_inserto", (-1, -0.6, -0.35), 0.02),
    "a_p1": (['femur', 'hip_bone', 'contra', 'sacrum'], "quadril_artro_passo_1_retirar_a_cabeca", (-0.5, -1, 0.1), 0.01),
    "a_p2": (['femur', 'hip_bone', 'contra', 'sacrum'], "quadril_artro_passo_2_fresar", (-0.5, -1, 0.15), 0.01),
    "a_p3": (['femur', 'hip_bone', 'contra', 'sacrum'], "quadril_artro_passo_3_impactar_a_copa", (-0.5, -1, 0.15), 0.01),
    "a_p5": (['femur'], "quadril_artro_passo_5_raspar", (-0.3, -1, 0.1), 0.01),
    "a_p6": (['femur', 'hip_bone', 'contra', 'sacrum'], "quadril_artro_passo_6_provas", (-0.45, -1, 0.12), 0.02),
    "a_p7": (['femur'], "quadril_artro_passo_7_impactar_a_cabeca", (-0.3, -1, 0.1), 0.01),
    "a_p8": (['femur'], "quadril_artro_passo_8_cimentar", (-0.3, -1, 0.1), 0.01),
    "j_cr": (['femur', 'tibia', 'fibula', 'patella'], "joelho_artro_cr", (-0.45, -1, 0.15), 0.01),
    "j_crp": (['femur', 'tibia', 'fibula'], "joelho_artro_cr", (0.5, 1, 0.1), 0.01),
    "j_cra": (['femur', 'tibia', 'fibula'], "joelho_artro_cr", (-0.25, -1, 0.1), 0.01),
    "j_cro": (['femur', 'tibia', 'fibula', 'patella'], "joelho_artro_cr", (-1, -0.12, 0.05), 0.01),
    "j_ps": (['femur', 'tibia', 'fibula'], "joelho_artro_ps", (0.25, 1, 0.1), 0.01),
    "j_uc": (['femur', 'tibia', 'fibula'], "joelho_artro_ultracongruente", (-0.5, -1, 0.2), 0.01),
    "j_ro": (['femur', 'tibia', 'fibula'], "joelho_artro_rotatoria", (-0.3, -1, 0.12), 0.01),
    "j_un": (['femur', 'tibia', 'fibula'], "joelho_artro_unicompartimental", (0.45, -1, -0.2), 0.035),
    "j_pf": (['femur', 'tibia', 'fibula', 'patella'], "joelho_artro_patelofemoral", (-0.75, -1, 0.25), 0.02),
    "j_pfs": (['femur', 'tibia', 'fibula'], "joelho_artro_patelofemoral", (-0.25, -1, 0.1), 0.02),
    "j_rv": (['femur', 'tibia', 'fibula'], "joelho_artro_revisao", (0.3, -1, 0.1), 0.01),
    "j_rvs": (['femur', 'tibia', 'fibula'], "joelho_artro_revisao", (0.12, -1, 0.05), 0.01),
    "j_cos": (['femur', 'tibia', 'fibula'], "joelho_artro_cones", (0.12, -1, 0.05), 0.01),
    "j_dbs": (['femur', 'tibia', 'fibula'], "joelho_artro_dobradica", (0.12, -1, 0.05), 0.01),
    "j_db": (['femur', 'tibia', 'fibula'], "joelho_artro_dobradica", (0.6, 1, 0.1), 0.01),
    "j_p1": (['femur', 'tibia', 'fibula'], "joelho_artro_passo_guia_femoral", (-0.7, -1, 0.2), 0.0),
    "j_p2": (['femur', 'tibia', 'fibula'], "joelho_artro_passo_corte_distal", (-0.7, -1, 0.25), 0.03),
    "j_p3": (['femur', 'tibia', 'fibula'], "joelho_artro_passo_medidor", (-0.6, -1, 0.25), 0.01),
    "j_p4": (['femur', 'tibia', 'fibula'], "joelho_artro_passo_4_em_1", (-0.6, -1, 0.3), 0.01),
    "j_p5": (['femur', 'tibia', 'fibula'], "joelho_artro_passo_guia_caixa", (-0.6, -1, 0.35), 0.01),
    "j_p6": (['tibia', 'fibula'], "joelho_artro_passo_guia_tibial", (-0.6, -1, 0.2), 0.0),
    "j_p7": (['tibia', 'fibula'], "joelho_artro_passo_corte_tibial", (-0.45, -1, 0.6), 0.03),
    "j_p8": (['tibia', 'fibula'], "joelho_artro_passo_broca_tibial", (-0.4, -1, 0.35), 0.01),
    "j_p9": (['tibia', 'fibula'], "joelho_artro_passo_raspa_tibial", (-0.4, -1, 0.35), 0.01),
    "j_pa": (['femur', 'tibia', 'fibula'], "joelho_artro_passo_espacador", (-0.55, -1, 0.15), 0.01),
    "j_pb": (['patella'], "joelho_artro_passo_pinca_patelar", (0.5, 1, 0.45), 0.0),
    "j_pc": (['femur', 'tibia', 'fibula', 'patella'], "joelho_artro_passo_provas", (-0.5, -1, 0.15), 0.0),
    "j_pd": (['femur', 'tibia', 'fibula'], "joelho_artro_passo_impactor_femoral", (-0.7, -1, 0.25), 0.0),
    "j_pe": (['tibia', 'fibula'], "joelho_artro_passo_impactor_tibial", (-0.4, -1, 0.3), 0.0),
    "z_il": (["tibia", "fibula"], "ilizarov_na_tibia", (.45, -1, .35), 0.0),
    "z_il_l": (["tibia", "fibula"], "ilizarov_na_tibia", (1, .1, .2), 0.0),
    "z_te": (["tibia", "fibula"], "ilizarov_tensionar_fio", (.55, -1, .6), 0.0),
    "z_hx": (["tibia", "fibula"], "hexapode_na_tibia", (.45, -1, .3), 0.0),
    "z_hx_l": (["tibia", "fibula"], "hexapode_na_tibia", (1, -.1, .2), 0.0),
    "z_gc": (["hip_bone", "sacrum", "contra"], "grampo_em_c_na_bacia", (-.22, -1, .6), 0.0),
    "z_gc_s": (["hip_bone", "sacrum", "contra"], "grampo_em_c_na_bacia", (-.15, -.35, 1), 0.0),
    "z_mc": (MAOS + [f"{n}_metacarpal" for n in DEDOS], "minifixador_no_quinto_metacarpo", (.55, 1, .15), 0.0),
    "z_fa": (MAOS + [f"{n}_metacarpal" for n in DEDOS], "minifixador_na_falange_proximal", (-.25, 1, .15), 0.0),
    "tuberculo": (["humerus"], "placa_no_tuberculo_maior", (-1, -.35, .12), .014),
}


POSICAO = {"x_om": "umero_afastado", "k_pc": "quadril_em_aducao", "k_pt": "joelho_fletido"}


def mat_osso(alfa=1.0, borda=.85):
    m = bpy.data.materials.new("osso"); m.use_nodes = True; nt = m.node_tree; n = nt.nodes; b = n["Principled BSDF"]
    ns, rp, bp = n.new("ShaderNodeTexNoise"), n.new("ShaderNodeValToRGB"), n.new("ShaderNodeBump")
    ns.inputs["Scale"].default_value = 90; ns.inputs["Detail"].default_value = 8
    rp.color_ramp.elements[0].color = (.50, .36, .21, 1); rp.color_ramp.elements[1].color = (.80, .71, .54, 1)
    rp.color_ramp.elements[0].position, rp.color_ramp.elements[1].position = .30, .62
    nt.links.new(ns.outputs["Fac"], rp.inputs[0]); nt.links.new(rp.outputs[0], b.inputs["Base Color"])
    nt.links.new(ns.outputs["Fac"], bp.inputs["Height"]); nt.links.new(bp.outputs[0], b.inputs["Normal"])
    bp.inputs["Strength"].default_value = .25; bp.inputs["Distance"].default_value = .0006
    b.inputs["Roughness"].default_value = .5; b.inputs["Subsurface Weight"].default_value = .08; b.inputs["Subsurface Scale"].default_value = .004
    if alfa < 1:
        tr, mx, fr = n.new("ShaderNodeBsdfTransparent"), n.new("ShaderNodeMixShader"), n.new("ShaderNodeLayerWeight")
        ma = n.new("ShaderNodeMapRange"); ma.inputs["To Min"].default_value, ma.inputs["To Max"].default_value = alfa, borda
        fr.inputs["Blend"].default_value = .35; nt.links.new(fr.outputs["Facing"], ma.inputs["Value"])
        nt.links.new(ma.outputs[0], mx.inputs[0]); nt.links.new(tr.outputs[0], mx.inputs[1]); nt.links.new(b.outputs[0], mx.inputs[2])
        nt.links.new(mx.outputs[0], n["Material Output"].inputs[0])
    return m


def main():
    a = sys.argv[1:]; op = lambda k, d: type(d)(a[a.index(k) + 1]) if k in a else d
    bpy.ops.wm.read_factory_settings(use_empty=True)
    r = op("--res", 1200); estudio.preparar((int(r * .8), r), op("--am", 64)); bpy.context.scene.cycles.transparent_max_bounces = 64
    bpy.ops.import_scene.gltf(filepath=a[0])
    if "--contexto" in a: bpy.ops.import_scene.gltf(filepath=op("--contexto", ""))
    q = a[1]; alvo = {"umero": ["humerus"], "femur": ["femur"], "patela": ["patella", "femur", "tibia"], "sindesmose": ["tibia", "fibula", "talus", "calcaneus"], "fibula": ["tibia", "fibula", "talus", "calcaneus"], "ponte": ["femur"], **{k: v[0] for k, v in LOTE_04.items()}}[q]
    ossos = []
    for o in list(bpy.data.objects):
        if o.type == "MESH":
            if o.name in [f"bone.{x}.R" for x in alvo]: ossos.append(o)
            else: bpy.data.objects.remove(o)
    for o in ossos:
        o.data.materials.clear(); o.data.materials.append(mat_osso(.16 if "--raiox" in a else 1.0, .4 if q.startswith("h_") else .85)); o.data.shade_smooth()
        w = o.modifiers.new("w", "WELD"); w.merge_threshold = 1e-5
        s = o.modifiers.new("s", "SUBSURF"); s.render_levels = s.levels = 2; s.subdivision_type = "CATMULL_CLARK"
    if q == "protese": mat.cortar("protese_cabeca_radio_22")
    ims = mat.encaixar(LOTE_04[q][1]) if q == "protese" else mat.montar("osteossintese_umero_proximal") if q == "umero" else mat.montar({"fibula": "terco_de_tubo_na_fibula", "ponte": "placa_ponte_no_femur", **{k: v[1] for k, v in LOTE_04.items()}}[q]) if q in ("fibula", "ponte", *LOTE_04) else mat.encaixar({"femur": "haste_cefalomedular_curta_240", "patela": "banda_tensao_patela", "sindesmose": "botao_sindesmose"}[q])
    if q == "escapula": ims += mat.montar("placa_medial_na_escapula")
    if q == "mao": ims += [o for m in DEMAIS for o in mat.montar(m)]
    if q == "artrodese": mat.posar("punho_em_extensao")
    if q in ("mtf", "mtf_rx"): mat.posar("halux_em_artrodese")
    if q[:4] in POSICAO: mat.posar(POSICAO[q[:4]])
    if q in ("x_t2", "x_t3", "x_t4", "x_t5", "x_t6"): mat.serrar("osteotomia_medial_da_tibia", ate=op("--ate", 1.0))
    if q == "x_t4":
        mat.abrir_cunha("osteotomia_medial_da_tibia", op("--cunha", 10.0))
        for o in ims: o.hide_render = True
    if q in ("x_t5", "x_t6"): mat.abrir_cunha("osteotomia_medial_da_tibia", 10.0)
    if q.startswith("a_") and "--inteiro" not in a:                      # artroplastia: osso preparado só na cena; final "s" abre o fêmur em corte
        M_ = LOTE_04[q][1]
        if q == "a_p1": mat.cortar_colo(M_, ficar="cabeca")
        elif "femur" in alvo: mat.preparar_quadril(M_)
        else:
            b_ = mat.fresar_acetabulo(M_)
            if "cunha" in M_ or "gaiola" in M_: mat.abrir_cavidade(M_, "R", b_)
        if "femur" in alvo and q[-1] == "s" or q == "a_p8":
            c_ = json.load(open(f"{mat.RAIZ}/catalogo/encaixes.json"))["_artroplastia"][M_]["corte"]["matriz_mm"]; M0 = mat._matriz(c_); E_ = [list((M0 @ Vector((-.034, 0, z))) * 1000) for z in (.08, -.03, -.19, -.30)]; mat.abrir([o for o in bpy.data.objects if o.name.startswith("bone.femur.R.")], E_, (0, -1, 0))
            for o in ims:
                if o.name.startswith(("manto", "restr")) or "cimento" in o.name: mat.abrir([o], E_, (0, -1, 0))
    if q.startswith("j_") and "--inteiro" not in a:                      # artroplastia de joelho: cortes só na cena; final "s" abre fêmur e tíbia de frente
        M_ = LOTE_04[q][1]; pr_ = mat.preparar_joelho(M_)
        if "patella" not in alvo:                                        # sem patela na cena, o botão também sai
            for o in [o for o in ims if o.name.startswith(("botao_patelar", "prova_patelar"))]: ims.remove(o); bpy.data.objects.remove(o)
        if q in ("j_rvs", "j_cos", "j_dbs"):
            H_ = [i for i in json.load(open(f"{mat.RAIZ}/catalogo/encaixes.json"))["_montagens"][M_] if i["peca"].startswith("extensao")]
            for n_, i_ in zip(("femur", "tibia"), H_): X_ = mat._matriz(i_["matriz_mm"]); mat.abrir(pr_[n_], [list((X_ @ Vector((0, 0, z))) * 1000) for z in ((-.03, .03, .08, .16) if n_ == "femur" else (-.028, .03, .08, .16))], (0, -1, 0))
    if "--canal" in a:                                                    # osso com canal, aberto de frente para a câmera; --vazio sem implante, --fresa F só fresado até F
        M_ = LOTE_04[q][1]; n_ = LOTE_04[q][0][0]; T_ = json.load(open(f"{mat.RAIZ}/catalogo/encaixes.json"))["_trajetos"][M_]; novos = mat.osso_com_canal(n_); fr = op("--fresa", 1.0 if "--vazio" not in a else 0.0)
        for o in list(bpy.data.objects):
            if o.name == f"bone.{n_}.R": bpy.data.objects.remove(o)
        if fr: mat.fresar(novos, M_, ate=fr)
        if "--inteiro" not in a: mat.abrir(novos, T_[3:], LOTE_04[q][2])
        if "--vazio" in a:
            for o in ims: o.hide_render = True
    if q.startswith("h_") and "--raiox" in a:                                                # haste dentro do osso: brilho próprio leve, para não sumir na sombra
        for m in {m for o in ims for m in o.data.materials if m and m.use_nodes}:
            b = m.node_tree.nodes.get("Principled BSDF")
            if b: b.inputs["Emission Color"].default_value = tuple(min(1, .35 + .75 * c) for c in b.inputs["Base Color"].default_value[:3]) + (1,); b.inputs["Emission Strength"].default_value = .45
    bpy.context.view_layer.update()
    P = [o.matrix_world @ Vector(c) for o in ims for c in o.bound_box]
    if q in ("j_p1", "j_p6"): P = [p for p in P if p.z > (-.62 if q == "j_p1" else -.80)]
    if q == "umero": P += [Vector((.024, -.02, .024)), Vector((-.03, .02, -.11))]; d = (-.80, -.85, .18)
    elif q in LOTE_04: d, f = LOTE_04[q][2:]; P += [p + Vector((0, 0, s)) for p in P for s in (-f, f)]
    elif q == "fibula": d = (-1, -.55, .15); P += [p + Vector((0, 0, s)) for p in P for s in (-.012, .012)]
    elif q == "ponte": d = (-.75, -1, .12)
    elif q == "patela": d = (-.16, -1, .12)
    elif q == "sindesmose": d = (-.75, -.9, .12); P += [p + Vector((0, 0, s)) for p in P for s in (-.035, .035)]
    else: P += [Vector((.025, 0, .028)), Vector((-.06, 0, 0))]; d = (-.22, -1, .08)
    if q.startswith("k_"):                                                # passos: o enquadramento ignora a sobra longa de fio guia
        qb = q.replace("k_p", "k_"); z0 = min(min((o.matrix_world @ Vector(c)).z for c in o.bound_box) for o in ims if "fio_guia" not in o.name); P = [o.matrix_world @ Vector(c) for o in ims if "fio_guia" not in o.name and "fio_kirsch" not in o.name for c in o.bound_box]
        if qb == "k_c2": P = [p for p in P if p.z < .1] + [Vector((-.05, 0, .12)), Vector((0, 0, -.4))]
        if qb == "k_t2": P = [p for p in P if p.z < -.34] + [Vector((0, 0, -.33)), Vector((.02, 0, -.79))]
        if qb in ("k_c1", "k_c3", "k_c4", "k_c5", "k_d1", "k_d2", "k_d3", "k_d4"): P += [Vector((.03, 0, .03)), Vector((-.03, 0, -.16))]
        if qb in ("k_t1", "k_t3", "k_t4"): P += [Vector((.03, 0, -.52))]
    PERTO = {"k_u1": 95, "k_u2": 105, "k_u3": 135, "k_u4": 105, "k_u5": 125, "k_u6": 150, "k_u7": 145, "k_f2": 200, "k_f3": 230, "x_t1": 190, "x_t2": 210, "x_t3": 340, "x_t4": 95, "x_fb": 200, "x_c1": 250, "x_c2": 160, "x_p5": 130, "x_om": 130, "z_te": 210}                       # raio do quadro, em mm, em volta do ponto de trabalho
    if q == "x_t4": C_ = mat._corte("osteotomia_medial_da_tibia", "R"); P = [C_[1] + C_[2] * .03 + Vector(v) * .075 for v in ((1, 0, 0), (-1, 0, 0), (0, 0, 1), (0, 0, -1))]
    elif q in PERTO:
        alvo_ = next((o for o in ims if o.name.startswith(("broca", "chave", "ponteira", "medidor"))), ims[0]).matrix_world.translation.copy(); P = [p for p in (o.matrix_world @ v.co for o in ims for v in list(o.data.vertices)[::9]) if (p - alvo_).length < PERTO[q] / 1000] + [alvo_ + Vector((0, 0, k * PERTO[q] / 2000)) for k in (-1, 1)]
    c = sum(P, Vector()) / len(P); T = max((p - c).length for p in P)
    estudio.enquadrar(P, d, 1.14)
    V = Vector(d).normalized(); lado = V.cross(Vector((0, 0, 1))).normalized()
    estudio.area(c + (V * 1.6 + lado * 1.8 + Vector((0, 0, 1.8))) * T, c, 1.6 * T, 75 * T * T, (1, .96, .9))
    estudio.area(c + (V * 1.0 - lado * 2.4 + Vector((0, 0, .5))) * T, c, 1.4 * T, 40 * T * T, (.8, .9, 1))
    estudio.area(c + (-V * 2.0 + lado * 1.2 + Vector((0, 0, 1.6))) * T, c, 1.0 * T, 45 * T * T, (.75, .9, 1))
    if q in ("fibula", "ponte", *LOTE_04): estudio.area(c + (V * 3.0 + Vector((0, 0, .9))) * T, c, 3.2 * T, 60 * T * T)     # placa polida de frente para a câmera
    if q in LOTE_04 and d[1] > 0: estudio.area(c + (V * 3.0 - Vector((0, 0, 1.5))) * T, c, 3.2 * T, 55 * T * T)          # luz baixa para a face dorsal
    if {"femur", "tibia", "hip_bone"} & set(alvo) and q in LOTE_04:                                  # placa polida: luz grande onde a face externa reflete a câmera
        n = (ims[0].matrix_world.to_3x3() @ Vector((0, 0, 1))).normalized(); n = n if n.dot(V) > 0 else -n; rf = (2 * n.dot(V) * n - V).normalized(); estudio.area(c + rf * 3.0 * T, c, 3.4 * T, 70 * T * T)
    bpy.context.scene.render.filepath = a[2]; bpy.ops.render.render(write_still=True); print("RENDER", a[2])


main()
