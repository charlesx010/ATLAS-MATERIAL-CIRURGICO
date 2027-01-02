"""Malha, medidas, orçamento web e encaixes. Uso: python testes/testar_geometria.py"""
import csv, glob, json, os, re, sys
import numpy as np, trimesh
R = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
falhas, n = [], 0
def ok(c, msg):
    global n; n += 1
    if not c: falhas.append(msg)
fichas = {f["id"]: f for f in (json.load(open(p, encoding="utf-8")) for p in glob.glob(R + "/catalogo/fichas/*.json"))}
ids = {q: {os.path.basename(p)[:-4] for p in glob.glob(f"{R}/modelos/{q}/*.glb")} for q in ("hi", "web")}
ok(ids["hi"] == ids["web"], f"hi e web diferentes: {ids['hi'] ^ ids['web']}")
for q in ids:
    for pid in ids[q]:
        sc = trimesh.load(f"{R}/modelos/{q}/{pid}.glb"); tri = 0; B = []
        for g in sc.geometry.values():
            m = trimesh.Trimesh(g.vertices * 1000, g.faces, process=False)
            m.merge_vertices(merge_tex=True, merge_norm=True, digits_vertex=4); tri += len(m.faces)
            ok(len(m.faces) > 0 and m.is_winding_consistent, f"{q}/{pid}: orientação das faces")
            ok(m.volume > 0, f"{q}/{pid}: volume não positivo (normais invertidas)")
            B.append(m.bounds)
        if q == "web": ok(tri < 30000, f"{pid}: {tri} triângulos no web (limite 30 mil)")
        t = np.sort(np.max([b[1] for b in B], 0) - np.min([b[0] for b in B], 0))[::-1]
        f = fichas.get(pid)
        if f and "caixa_mm" in f:
            ok(np.allclose(t, np.sort(f["caixa_mm"])[::-1], atol=.6), f"{q}/{pid}: caixa {t.round(1)} difere da ficha {f['caixa_mm']}")
# malhas-fonte (antes do GLB dividir vértices) precisam ser estanques
for p in glob.glob(R + "/build/*/*/*.npz"):
    d = np.load(p); e = np.sort(np.vstack([d["t"][:, [0, 1]], d["t"][:, [1, 2]], d["t"][:, [2, 0]]]), 1)
    ok((np.unique(e, axis=0, return_counts=True)[1] == 2).all(), f"{p}: malha aberta")
enc = json.load(open(R + "/catalogo/encaixes.json", encoding="utf-8"))
pl = enc["placa_umero_proximal_3f"][0]
for pid in ("placa_lamina_95_9f", "placa_lamina_130_4f"): ok(min(enc[pid][0]["bordas_da_lamina_ao_colo_mm"]) >= 2, f"{pid}: borda da lâmina a {min(enc[pid][0]['bordas_da_lamina_ao_colo_mm'])} mm da cortical do colo")
ok(pl["folga_min_mm"] >= 0, "placa penetra no osso"); ok(pl["folga_media_mm"] <= 1.5, "placa longe do osso")
ok(enc["haste_cefalomedular_curta_240"][0]["distancia_lamina_alvo_mm"] < 1, "lâmina fora do centro da cabeça")
ok(enc["haste_cefalomedular_curta_240"][0]["folga_haste_superficie_mm"] >= 3, "haste perfura ou encosta na cortical do fêmur")
for i in enc["_montagens"]["osteossintese_umero_proximal"][1:]:
    ok(i["peca"] in ids["hi"], f"montagem usa peça inexistente {i['peca']}")
    ok(i["folga_ponta_mm"] >= 4 if i["local"] == "cabeca" else -3 <= i["folga_ponta_mm"] <= 0, f"ponta fora do alvo: {i['peca']} {i['folga_ponta_mm']}")
ok(7.8 <= pl["distancia_tuberculo_maior_mm"] <= 8.8, f"placa a {pl['distancia_tuberculo_maior_mm']} mm do tubérculo maior (alvo 8)")
b = enc["banda_tensao_patela"][0]
ok(b["fio_osso_dentro_mm"] <= 0, "cerclagem entra na patela"); ok(b["fio_cruzamento_mm"] >= 1.25, "cerclagem atravessa a si mesma"); ok(min(b["fio_k_dentro_mm"]) >= 25, "fio de Kirschner fora da patela")
bt = trimesh.load(R + "/modelos/hi/botao_sindesmose.glb"); za = [g.bounds[:, 1] * 1000 for k, g in bt.geometry.items() if "medial" in k][0]
ok(abs(-za[1] - enc["botao_sindesmose"][0]["vao_mm"]) < .2, f"vão do botão {za} difere do osso {enc['botao_sindesmose'][0]['vao_mm']}")
for nome, pid, mg in (("terco_de_tubo_na_fibula", "placa_terco_tubo_3p5_6f_fibula", 3), ("placa_ponte_no_femur", "placa_bloqueada_4p5_larga_14f", 6), ("placa_reta_na_ulna", "placa_reta_bloqueada_3p5_7f_ulna", 3)):
    ok(enc[pid][0]["folga_min_mm"] >= 0, f"{pid} penetra no osso"); ok(enc[pid][0]["folga_media_mm"] <= 3.5, f"{pid} longe do osso")
    for i in enc["_montagens"][nome][1:]:
        ok(i["peca"] in ids["hi"], f"montagem usa peça inexistente {i['peca']}"); ok(i["margem_lateral_mm"] >= mg, f"{nome}: {i['peca']} passa fora do centro do osso")
        ok(i["sobra_ponta_mm"] < -2 if i["local"] == "unicortical" else 0 <= i["sobra_ponta_mm"] <= 3, f"{nome}: ponta de {i['peca']} a {i['sobra_ponta_mm']} mm")
# lote 04: folga média máxima, margem lateral mínima do parafuso. O estiloide da ulna só tem 5 mm de largura.
L4 = {"placa_volar_no_radio": (1.2, 3), "placas_dorsais_no_radio": (1.2, 1.9), "placa_dorsal_T_no_radio": (1.8, 2.5), "placa_gancho_na_ulna": (1.8, 1.1), "placa_ponte_no_punho": (5, 2.2), "artrodese_do_punho": (4, 1.5), "encurtamento_da_ulna": (1.6, 2.9),
      "placa_superior_na_clavicula": (1.5, 2.5), "placa_lateral_na_clavicula": (1.6, 2.5), "placa_gancho_na_clavicula": (2.2, 2.5), "placa_lateral_na_escapula": (1.6, 1.5), "placa_medial_na_escapula": (1.2, .6),
      "placa_na_glenoide": (2, 3), "placa_no_acromio": (1.8, 1.5), "placa_no_tuberculo_maior": (1.6, 5),
      "placas_no_umero_distal": (1.9, 2.2), "placa_posterolateral_com_apoio": (2.7, 2.3), "placa_extra_articular_no_umero": (2.1, 2.9), "placa_no_olecrano": (1.9, 2.3), "placa_no_coronoide": (2, 2.5), "placa_no_colo_do_radio": (1.1, 2.9), "placa_na_borda_da_cabeca_do_radio": (1.2, 2.8),
      "placa_reta_no_metacarpo_3": (.8, 2.4), "placa_de_colo_no_metacarpo_5": (.9, 1.5), "placa_de_rotacao_no_metacarpo_4": (1, 1.8), "placa_em_grade_no_metacarpo_2": (.9, 2), "placa_na_base_do_metacarpo_1": (.9, 2.5),
      "placa_reta_na_falange": (.4, 1.9), "placa_em_T_na_falange": (.4, 2.1), "placa_em_T_pequena_na_falange_media": (.4, 1.3), "placa_em_Y_na_falange": (.4, 1.8), "placa_em_Z_na_falange": (.5, 1.3), "placa_condilar_na_falange": (.4, .9), "placa_gancho_na_falange": (.4, 1.5)}
L4.update({"dhs_no_femur": (2.3, 8), "dhs_com_lamina_helicoidal": (2.3, 8), "dhs_com_placa_trocanterica": (2.9, 8), "dcs_no_femur": (4.3, 8), "placa_lamina_95_no_femur": (4.3, 7), "placa_lamina_130_no_femur": (1.3, 8),
           "sistema_de_colo_no_femur": (1.5, 10), "placa_proximal_no_femur": (3.2, 6), "placa_gancho_no_femur": (3.4, 6)})       # placas retas sobre a saliência do trocânter: folga maior que nas moldadas
L9 = {"placa_lateral_no_femur_distal": (3.4, 2), "placa_medial_no_femur_distal": (3.5, 2), "osteotomia_medial_do_femur": (3, 1.6), "placa_oito_no_femur_distal": (1, 5), "placa_lateral_3p5_no_plato": (2.7, 4), "placa_lateral_4p5_no_plato": (3.1, 3.8), "placa_medial_no_plato": (1.9, 4),
      "osteotomia_de_abertura_da_tibia": (1.9, 2.5), "osteotomia_da_tibia_com_cunha_aberta": (1.9, 2.5), "placa_posteromedial_no_plato": (1.9, 2.5), "placa_posterior_no_plato": (2.1, 5), "placa_em_malha_na_patela": (1.1, 1.9), "placa_de_borda_na_patela": (1.4, 2)}
L10 = {"placa_anterolateral_na_tibia_distal": (1.8, 2.9), "placa_medial_na_tibia_distal": (2.1, 2.1), "placa_posterior_na_tibia_distal": (1.4, 3.0), "placa_lateral_na_fibula_distal": (1.9, 1.6), "placa_posterolateral_na_fibula_distal": (1.6, 1.2), "placa_gancho_no_maleolo_lateral": (1.5, 3.4), "placa_gancho_no_maleolo_medial": (1.1, 3.9), "placa_perimetral_no_calcaneo": (1.7, 2.3), "placa_do_seio_do_tarso_no_calcaneo": (1.9, 4.0), "placa_no_colo_do_talus": (1.6, 3.0), "placa_no_navicular": (1.3, 1.5), "placa_no_cuboide": (1.0, 3.7), "placa_na_primeira_tarsometatarsal": (1.5, 3.1), "placa_na_segunda_tarsometatarsal": (1.2, 1.9), "artrodese_metatarsofalangica_do_halux": (1.8, 1.4), "osteotomia_proximal_do_primeiro_metatarso": (1.3, 2.7)}
L4.update(L9); L4.update(L10)
L11 = {"placa_da_parede_posterior_sobre_mola": (2.5, 2.6), "placa_na_sinfise": (0.9, 3.9), "placa_de_6_furos_na_sinfise": (1.2, 4.1), "placa_na_borda_pelvica": (1.4, 4.0), "placa_na_coluna_anterior": (1.3, 2.4), "placa_suprapectinea_flexivel_no_acetabulo": (1.3, 2.9), "placa_suprapectinea_no_acetabulo": (1.6, 2.6), "placa_infrapectinea_no_acetabulo": (1.4, 2.3), "placa_sacroiliaca_anterior": (1.3, 2.5), "placa_na_parede_posterior": (1.9, 4.0), "placa_mola_na_parede_posterior": (0.9, 3.6), "placa_mola_de_2_furos_na_parede_posterior": (0.9, 5.2), "placa_de_rebordo_posterior": (0.8, 4.1), "placa_larga_de_rebordo_posterior": (1.0, 4.4)}
L4.update(L11)
sys.path.insert(0, os.path.join(R, 'pipeline/geometria')); import anatomicas as _an, joelho as _jo                                        # cantos das placas do joelho sem dobra: raio de curvatura do molde
for p_, d_ in _jo.D.items():
    if "patela" in p_: continue
    if "folga_fibula_mm" in enc[p_][0] or "tibia" in p_: ok(enc[p_][0].get("folga_fibula_mm", -1) >= 1.5, f"{p_}: placa a {enc[p_][0].get('folga_fibula_mm')} mm da fíbula")
    Q = np.array([(x + r * np.cos(t), y + r * np.sin(t)) for g in d_["blocos"] for x, y, r in g for t in np.linspace(0, 6.28, 9)]); c_ = _an.molde(p_); k_ = 0
    for dx, dy in ((1, 0), (0, 1), (.707, .707), (.707, -.707)):
        h_ = lambda s: _an.altura(c_, Q[:, 0] + s * dx * .5, Q[:, 1] + s * dy * .5)[0]; k_ = max(k_, float(np.abs(h_(1) - 2 * h_(0) + h_(-1)).max() / .25))
    ok(1 / max(k_, 1e-6) > (6 if "posterior" in p_ else 13), f"{p_}: canto dobrado, raio {1 / k_:.1f} mm")
    ok(np.abs(Q[:, 1]).max() <= 1.15 * c_["ey"], f"{p_}: cabeça fora da faixa do molde")
import pe as _pe                                                       # lote 10: placas e parafusos livres dos ossos vizinhos, cantos sem dobra
for p_, d_ in _pe.D.items():
    f_ = enc[p_][0]; ok(f_["osso_vizinho_mais_perto"][1] >= .4, f"{p_}: placa encosta em outro osso {f_['osso_vizinho_mais_perto']}"); ok(f_["parafuso_osso_vizinho_mm"][0] >= .5, f"{p_}: parafuso encosta em outro osso {f_['parafuso_osso_vizinho_mm']}")
    if "gancho" in p_: ok(min(f_["ganchos_dentro_do_osso_mm"]) >= 1.2, f"{p_}: gancho solto do maléolo")
    Q = np.array([(x + r * np.cos(t), y + r * np.sin(t)) for g in d_["blocos"] for x, y, r in g for t in np.linspace(0, 6.28, 9)]); c_ = _an.molde(p_); k_ = 0
    for dx, dy in ((1, 0), (0, 1), (.707, .707), (.707, -.707)):
        h_ = lambda s: _an.altura(c_, Q[:, 0] + s * dx * .5, Q[:, 1] + s * dy * .5)[0]; k_ = max(k_, float(np.abs(h_(1) - 2 * h_(0) + h_(-1)).max() / .25))
    ok(1 / max(k_, 1e-6) > 5, f"{p_}: canto dobrado, raio {1 / k_:.1f} mm")
import pelve as _pv                                                    # lote 11: furos a distância certa sobre a placa dobrada, longe do fêmur e do sacro, cantos sem dobra
for p_, d_ in _pv.D.items():
    f_ = enc[p_][0]; ok(f_["osso_vizinho_mais_perto"][1] >= 2, f"{p_}: placa encosta em outro osso {f_['osso_vizinho_mais_perto']}"); ok(f_["parafuso_osso_vizinho_mm"][0] >= 1, f"{p_}: parafuso perto do quadril ou de outro osso {f_['parafuso_osso_vizinho_mm']}")
    c_ = _an.molde(p_); Q = np.array([(float(_pv._arco(c_, x)) + r * np.cos(t), y + r * np.sin(t)) for g in d_["blocos"] for x, y, r in g for t in np.linspace(0, 6.28, 9)]); k_ = 0
    for dx, dy in ((1, 0), (0, 1), (.707, .707), (.707, -.707)):
        h_ = lambda s: _an.altura(c_, Q[:, 0] + s * dx * .5, Q[:, 1] + s * dy * .5)[0]; k_ = max(k_, float(np.abs(h_(1) - 2 * h_(0) + h_(-1)).max() / .25))
    ok(1 / max(k_, 1e-6) > 5, f"{p_}: canto dobrado, raio {1 / k_:.1f} mm")
    passo_ = 16 if "sinfise" in p_ or "r88" in p_ else 12 if "borda" in p_ or "coluna" in p_ else 10 if "mola" in p_ else 0
    if passo_:
        F_ = _an._pontos(c_, np.array([[h[0], h[1], 0] for h in _pv.plano(p_)["furos"] if h[2] != "K"])); D_ = np.linalg.norm(np.diff(F_, axis=0), axis=1); alvo_ = np.full(len(D_), passo_, float)
        if "sinfise" in p_: alvo_[len(D_) // 2] = 18
        ok(np.abs(D_ - alvo_).max() < .2, f"{p_}: distância entre furos {D_.round(1)}")
ok(enc["_montagens"]["parafuso_iliossacral"][0]["margem_lateral_mm"] >= 2, "parafuso iliossacral perto da cortical")
import hastes as _ha                                                   # lote 12: hastes dentro do osso, parafusos no furo, sem colisão
LIM12 = {"haste_fibula_3p0x145": 1.2, "haste_ulna_3p6x230": 1.2}
H12 = [(k, v) for k, v in enc["_montagens"].items() if v[0]["peca"] in _ha.D and "_passo_" not in k]; ok(len(H12) == 12, f"montagens com haste: {len(H12)}")
for p_ in _ha.D: ok(enc[p_][0]["folga_cortical_mm"] >= LIM12.get(p_, 2.4), f"{p_}: haste a {enc[p_][0]['folga_cortical_mm']} mm da superfície do osso"); ok(enc[p_][0]["osso_vizinho_mais_perto"][1] >= 1, f"{p_}: perto de outro osso {enc[p_][0]['osso_vizinho_mais_perto']}")
for k_, v_ in H12:
    h_ = _ha.D[v_[0]["peca"]]; Mh = np.array(v_[0]["matriz_mm"])
    for i in v_[1:]:
        ok(i["peca"] in ids["hi"], f"montagem usa peça inexistente {i['peca']}")
        if i.get("local") != "bloqueio": continue
        M = np.array(i["matriz_mm"]); cs_, d_, _ = _ha.furo(h_, h_["furos"][i["furo"]]); d_ = Mh[:3, :3] @ d_; a_ = [Mh[:3, :3] @ c + Mh[:3, 3] for c in cs_]; f_ = [float(np.linalg.norm(np.cross(a - M[:3, 3], d_))) for a in a_]
        ok(float(d_ @ M[:3, 2]) > .9999 and min(f_) < (.05 if len(a_) == 1 else 6), f"{k_}: {i['peca']} fora do furo {f_}")
        ok(i["osso_vizinho_mm"] >= .8, f"{k_}: {i['peca']} perto de outro osso"); ok(i["outro_parafuso_mm"] >= .7, f"{k_}: {i['peca']} toca outro parafuso ({i['outro_parafuso_mm']})"); ok(i["passa_da_cortical_mm"] <= 6 or k_ == "haste_na_fibula", f"{k_}: {i['peca']} passa {i['passa_da_cortical_mm']} mm da cortical")
        if "reconstrucao" in i["peca"] or "lamina" in i["peca"]: ok(-12.5 <= i["passa_da_cortical_mm"] <= -6, f"{k_}: ponta de {i['peca']} na cabeça")
import externo as _ex                            # lote 13: conectores abraçam pinos e barras de verdade
X13 = {k: v for k, v in enc["_montagens"].items() if k.startswith("fixador_")}; ok(len(X13) == 9, f"fixadores: {len(X13)}")
for k_, v_ in X13.items():
    ok(v_[0]["quadro_ao_osso_mm"] >= 15, f"{k_}: quadro a {v_[0]['quadro_ao_osso_mm']} mm do osso"); eixos_ = []
    for i in v_:
        M = np.array(i["matriz_mm"]); p_, l_ = i["peca"], i["local"]; ok(p_ in ids["hi"] and p_ in ids["web"], f"{k_}: {p_} sem modelo"); ok(abs(np.linalg.det(M[:3, :3]) - 1) < 1e-3, f"{k_}: {p_} matriz não rígida")
        if l_ in ("pino", "barra"): eixos_.append((M[:3, 3], M[:3, 2], float(p_.split("x")[-1]), (-1, 0) if l_ == "pino" else (-.5, .5), _ex.PINOS[p_.rsplit("x", 1)[0]]["d"] if "schanz" in p_ else 5.0 if l_ == "pino" else float(p_.split("_")[-1].split("x")[0])))
        if l_ == "pinca": a_ = np.radians(_ex.POSTE["ang"]); eixos_ += [(M[:3, :3] @ [0, s_ * _ex.POSTE["y"], _ex.POSTE["z"]] + M[:3, 3], M[:3, :3] @ [0, s_ * np.cos(a_), np.sin(a_)], _ex.POSTE["comp"], (0, 1), 11.0) for s_ in (1, -1)]
        if l_ == "pino": ok(i["dentro_mm"] >= 9.5, f"{k_}: {p_} só {i['dentro_mm']} mm no osso"); ok(i.get("passa_da_cortical_mm", 0) <= 2.5, f"{k_}: {p_} passa demais")
    for i in v_:
        if i["local"] != "garra": continue
        M = np.array(i["matriz_mm"]); g_ = _ex.GARRAS[i["peca"].split("garra_")[1].rsplit("_", 1)[0]]; c_ = M[:3, :3] @ [g_["a"], 0, g_["h"]] + M[:3, 3]; y_ = M[:3, 1]
        bom = [n_ for n_, (o_, d_, L_, (a_, b_), dm_) in enumerate(eixos_) if abs(abs(d_ @ y_) - 1) < 3e-4 and np.linalg.norm(np.cross(c_ - o_, d_)) < .05 and abs(dm_ - 2 * g_["r"]) < .01 and a_ * L_ + 5 <= (c_ - o_) @ d_ <= b_ * L_ - 5]; ok(len(bom) == 1, f"{k_}: {i['peca']} não prende nada ({bom})")
RAIZ = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
import kit_hastes as _kt, hastes as _ht, trimesh as _tm                  # lote 14: instrumento no eixo do furo da haste, camisas que cabem umas nas outras, fio e fresa curvados no canal
sys.path.insert(0, os.path.join(RAIZ, "pipeline")); from curvar import curvar as _cv
K14 = {k: v for k, v in enc["_montagens"].items() if "_passo_" in k and k.split("_")[0] not in ("ulna", "femur", "crista") and "osteotomia" not in k and not k.startswith(("quadril_artro", "joelho_artro"))}; ok(len(K14) == 14, f"passos: {len(K14)}"); _c = _kt._curta()
for k_, v_ in K14.items():
    for i in v_:
        M = np.array(i["matriz_mm"]); p_ = i["peca"]; ok(p_ in ids["hi"] and p_ in ids["web"], f"{k_}: {p_} sem modelo"); ok(abs(np.linalg.det(M[:3, :3]) - 1) < 1e-3, f"{k_}: {p_} matriz não rígida")
        if "longe_do_osso_mm" in i: ok(i["longe_do_osso_mm"] >= 20, f"{k_}: {p_} a {i['longe_do_osso_mm']} mm do osso")
        if "ate_subcondral_mm" in i: ok(5 <= i["ate_subcondral_mm"] <= 13, f"{k_}: {p_} a {i['ate_subcondral_mm']} mm da superfície da cabeça")
        if "passa_da_cortical_mm" in i and p_.startswith("broca"): ok(1 <= i["passa_da_cortical_mm"] <= 5, f"{k_}: broca passa {i['passa_da_cortical_mm']} mm")
        if "trajeto" in i:
            T_ = np.array(enc["_trajetos"][i["trajeto"]])[:, :3]; parte = "fresa" if "fresa" in p_ else "fio"; V = np.load(f"{RAIZ}/build/web/{p_}/{parte}.npz")["v"]; L_ = V[:, 2].max(); W = _cv(V, T_, i["avanco_mm"], L_); s_ = np.r_[0, np.cumsum(np.linalg.norm(np.diff(T_, axis=0), axis=1))]; X_ = np.stack([np.interp(np.linspace(0, s_[-1], 800), s_, T_[:, j]) for j in range(3)], 1)
            d_ = np.linalg.norm(W[V[:, 2] < i["avanco_mm"]][:, None] - X_[None], axis=-1).min(1); r_ = np.hypot(V[:, 0], V[:, 1]).max(); ok(d_.max() < r_ + .6, f"{k_}: {p_} sai {d_.max() - r_:.2f} mm do trajeto")
            a_, b_ = _cv([[0, 0, z] for z in np.linspace(0, L_, 400)], T_, i["avanco_mm"], L_), L_; ok(abs(np.linalg.norm(np.diff(a_, axis=0), axis=1).sum() - b_) < .004 * b_, f"{k_}: {p_} muda de comprimento ao curvar")
    eixo = None if k_.startswith("dhs") or k_[-1].isalpha() and not any(x in k_ for x in ("colo", "cortical", "lamina", "distal", "proximal")) else _c["distal"] if "distal" in k_ else _kt.eixo_tibial("estatico") if "proximal" in k_ else _c["lamina"]
    if eixo:
        T = np.array(v_[0]["matriz_mm"]); o_, d_ = T[:3, :3] @ eixo[0] + T[:3, 3], T[:3, :3] @ eixo[1]; f_ = np.load(f"{RAIZ}/build/hi/{v_[0]['peca']}/haste.npz"); m_ = _tm.Trimesh(f_["v"], f_["t"], process=False); ok(not len(m_.ray.intersects_location([eixo[0] + eixo[1] * 60], [-eixo[1]])[0]), f"{k_}: o furo da haste não está livre no eixo da mira")
        for i in v_:
            if i["peca"].split("_")[0] in ("camisa", "broca", "insersor") or i["peca"] == "fio_guia_3p2x400": M = np.array(i["matriz_mm"]); ok(np.linalg.norm(np.cross(M[:3, 3] - o_, d_)) < .05 and M[:3, 2] @ d_ > .99999, f"{k_}: {i['peca']} fora do eixo do furo")
_r = lambda p, n, f: f(np.hypot(*np.load(f"{RAIZ}/build/hi/{p}/{n}.npz")["v"][:, :2].T))
def _tubo(p, n): v = np.load(f"{RAIZ}/build/hi/{p}/{n}.npz")["v"]; c = v[(v[:, 2] > 20) & (v[:, 2] < v[:, 2].max() - 25)]; return np.hypot(c[:, 0], c[:, 1]) if len(c) else np.hypot(v[:, 0], v[:, 1])
for fora, n1, dentro, n2 in (("camisa_entrada_20_17", "camisa", "broca_entrada_17", "broca"), ("camisa_lamina_16_11", "camisa", "camisa_lamina_11_3p2", "camisa"), ("camisa_lamina_16_11", "camisa", "broca_lamina_11", "broca"), ("camisa_bloqueio_11_8", "camisa", "camisa_bloqueio_8_4", "camisa"), ("camisa_bloqueio_8_4", "camisa", "broca_bloqueio_4p0x300", "broca"), ("camisa_lamina_11_3p2", "camisa", "fio_guia_3p2x400", "fio")):
    v = np.load(f"{RAIZ}/build/hi/{dentro}/{n2}.npz")["v"]; v = v[v[:, 2] < 90]; a_, b_ = _r(fora, n1, np.min), np.hypot(v[:, 0], v[:, 1]).max(); ok(0 < a_ - b_ < .35, f"{dentro} em {fora}: folga {a_ - b_:.2f} mm")
import kit_trauma as _k5, trauma; from nucleo import QUALIDADE                                                   # lote 15: ferramenta que entra na peça certa, pinça fechada na medida do osso
K15 = {k: v for k, v in enc["_montagens"].items() if "_passo_" in k and k.split("_")[0] in ("ulna", "femur")}; ok(len(K15) == 10, f"passos do lote 15: {len(K15)}")
for k_, v_ in K15.items():
    for i in v_:
        p_ = i["peca"]; M = np.array(i["matriz_mm"]); ok(p_ in ids["hi"], f"{k_}: {p_} sem modelo"); ok(abs(np.linalg.det(M[:3, :3]) - 1) < 1e-3, f"{k_}: {p_} matriz não rígida")
        if "abertura_graus" in i: ok(4 < i["abertura_graus"] < 30 and -3 < min(i["braco_a_ao_osso_mm"], i["braco_b_ao_osso_mm"]) < 1, f"{k_}: {p_} {i['abertura_graus']} graus, {i['braco_a_ao_osso_mm']} e {i['braco_b_ao_osso_mm']} mm")
        if "passa_da_cortical_mm" in i: ok(1 <= i["passa_da_cortical_mm"] <= 4, f"{k_}: broca")
        if p_.startswith("guia_"): ok(-.1 <= i["ao_osso_mm"] < 5, f"{k_}: {p_} a {i['ao_osso_mm']} mm")
        if p_.startswith("perfurador"): ok(i["ao_osso_mm"] > 40, f"{k_}: perfurador a {i['ao_osso_mm']} mm")
_v = lambda p, n: np.load(f"{RAIZ}/build/hi/{p}/{n}.npz")["v"]
for b_, g_, n_ in (("broca_2p5x110", "guia_duplo_2p5_3p5", "guia"), ("broca_2p5x110", "guia_universal_3p5", "ponta"), ("broca_3p2x145", "guia_duplo_3p2_4p5", "guia"), ("broca_3p2x145", "guia_universal_4p5", "ponta"), ("broca_2p8x165", "guia_rosqueada_2p8", "guia"), ("broca_4p3x180", "guia_rosqueada_4p3", "guia")):
    v = _v(b_, "broca"); v = v[v[:, 2] < 40]; f_ = np.hypot(*_v(g_, n_)[:, :2].T).min() - np.hypot(*v[:, :2].T).max(); ok(0 < f_ < .2, f"{b_} em {g_}: folga {f_:.2f} mm")
_rn = lambda p, n: (lambda v: np.hypot(*v[v[:, 2] < -.5][:, :2].T))(_v(p, n))
for c_, n_, par_ in (("chave_hexagonal_2p5", "chave", "parafuso_cortical_3p5x20"), ("chave_hexagonal_3p5", "chave", "parafuso_cortical_4p5x36"), ("chave_estrelada_T15", "chave", "parafuso_bloqueado_3p5x20"), ("ponteira_estrelada_T25x165", "ponteira", "parafuso_bloqueado_5p0x36")):
    d_ = _k5.obter(c_)(QUALIDADE["web"])[n_][0]; s_ = trauma.obter(par_)(QUALIDADE["web"])["parafuso"][0]; x_ = (d_ ^ s_).volume(); ok(x_ < .2, f"{c_} não entra em {par_}: cruza {x_:.2f} mm3"); r_ = _rn(c_, n_).max(); ok(r_ > 1, f"{c_}: sem nariz")
for p_ in _k5.PINCAS:
    d_ = _k5.obter(p_)(QUALIDADE["web"])
    for g_ in (0, 6, 14, 22, 28): x_ = (d_["braco_a"][0].rotate([0, -g_ / 2, 0]) ^ d_["braco_b"][0].rotate([0, g_ / 2, 0])).volume(); ok(x_ < .3, f"{p_}: braços se cruzam com {g_} graus ({x_:.2f} mm3)")
for p_, L_ in (("pinca_pontas_130", 130), ("pinca_pontas_205", 205), ("pinca_serrilhada_143", 143), ("pinca_verbrugge_240", 240), ("pinca_lane_330", 330), ("gancho_osso_230", 230), ("empurrador_esfera_300", 300), ("entortador_placa_190", 190)):
    z_ = np.concatenate([np.load(a)["v"][:, 2] for a in glob.glob(f"{RAIZ}/build/hi/{p_}/*.npz")]); ok(abs(np.ptp(z_) - L_) < 3, f"{p_}: comprimento {np.ptp(z_):.1f}")
# lote 16: afastadores e corte
import kit_corte as _k6, zlib
ok(len(_k6.PECAS) == 46, f"peças do lote 16: {len(_k6.PECAS)}")
for p_ in _k6.ARTICULADAS:
    d_ = _k6.obter(p_)(QUALIDADE["web"])
    for g_ in (0, 6, 14, 20): x_ = (d_["braco_a"][0].rotate([0, -g_ / 2, 0]) ^ d_["braco_b"][0].rotate([0, g_ / 2, 0])).volume(); ok(x_ < .3, f"{p_}: braços se cruzam com {g_} graus ({x_:.2f} mm3)")
for p_ in ("goiva_dupla_acao_23", "cortador_osso_dupla_acao_18"):               # dupla ação: as quatro alavancas ligadas pelos pinos, sem cruzar
    d_ = {a: b[0] for a, b in _k6.obter(p_)(QUALIDADE["web"]).items()}; (X_, Z_), Zp_ = _k6.PQ, _k6.P2Z; gir_ = lambda m, a, c: m.translate([0, 0, -c]).rotate([0, a, 0]).translate([0, 0, c]); lp_ = np.hypot(X_, Zp_ - Z_)
    for g_ in (0, 6, 12, 20):
        t_ = np.radians(g_ / 2); x_, z_ = X_ * np.cos(t_) - Z_ * np.sin(t_), X_ * np.sin(t_) + Z_ * np.cos(t_); zp_ = z_ + np.sqrt(lp_ ** 2 - x_ ** 2); da_ = np.degrees(np.arctan2(X_, Zp_ - Z_) - np.arctan2(x_, zp_ - z_)); L_ = [gir_(d_["mandibula_a"], -g_ / 2, 0), gir_(d_["mandibula_b"], g_ / 2, 0), gir_(d_["cabo_a"], da_, Zp_).translate([0, 0, zp_ - Zp_]), gir_(d_["cabo_b"], -da_, Zp_).translate([0, 0, zp_ - Zp_])]
        for i in range(4):
            for j in range(i): x_ = (L_[i] ^ L_[j]).volume(); ok(x_ < .3, f"{p_}: partes {j} e {i} se cruzam com {g_} graus ({x_:.2f} mm3)")
_bx = lambda p: np.ptp(np.concatenate([np.load(a)["v"] for a in glob.glob(f"{RAIZ}/build/hi/{p}/*.npz")]), 0)
for p_, e_, L_ in (("afastador_farabeuf_12", 0, 120), ("afastador_farabeuf_15", 0, 150), ("afastador_langenbeck_30x7", 0, 210), ("afastador_volkmann_4", 0, 220), ("afastador_senn_miller_16", 0, 160), ("afastador_weitlaner_16p5", 2, 165), ("afastador_weitlaner_20", 2, 200), ("afastador_gelpi_17", 2, 170), ("afastador_bennett_45", 2, 240), ("afastador_bennett_45", 1, 45), ("afastador_bennett_64", 1, 64), ("afastador_fukuda", 1, 33), ("lamina_bisturi_11", 2, 40), ("lamina_bisturi_15", 2, 38), ("lamina_bisturi_22", 2, 57), ("tesoura_mayo_reta_17", 2, 170), ("tesoura_mayo_curva_17", 2, 170), ("tesoura_metzenbaum_18", 2, 180), ("pinca_anatomica_14p5", 2, 145), ("pinca_dente_de_rato_14p5", 2, 145), ("pinca_adson_12", 2, 120), ("pinca_adson_dente_12", 2, 120), ("pinca_mosquito_curva_12p5", 2, 125), ("pinca_kelly_curva_14", 2, 140), ("pinca_kocher_14", 2, 140), ("porta_agulha_mayo_hegar_18", 2, 180), ("osteotomo_10", 2, 200), ("osteotomo_25", 1, 25), ("formao_20", 1, 20), ("cureta_4p4", 2, 170), ("goiva_dupla_acao_23", 2, 230), ("cortador_osso_dupla_acao_18", 2, 180), ("martelo_osseo_540g", 2, 225), ("raspa_ossea_22", 2, 220), ("raspa_ossea_22", 1, 20), ("rugina_lambotte_20", 2, 210), ("rugina_lambotte_20", 1, 20), ("lamina_serra_90x19", 2, 90), ("lamina_serra_90x19", 1, 19), ("fio_gigli_50", 2, 500)):
    ok(abs(_bx(p_)[e_] - L_) < max(.35, .018 * L_), f"{p_}: mede {_bx(p_)[e_]:.1f}, esperado {L_}")
m_ = _k6.martelo(QUALIDADE["hi"])["martelo"][0].volume() * .0079; ok(abs(m_ - 540) < 10, f"martelo: {m_:.0f} g")
for c_, ls_ in ((3, (10, 11, 15)), (4, (22,))):                            # o nariz do cabo passa pela fenda da lâmina
    for l_ in ls_: x_ = (_k6.cabo_bisturi(QUALIDADE["hi"], c_)["cabo"][0] ^ _k6.lamina_bisturi(QUALIDADE["hi"], l_)["lamina"][0]).volume(); ok(x_ < 3.5, f"cabo {c_} com lâmina {l_}: cruza {x_:.2f} mm3")
_q6 = QUALIDADE["web"]; _s6 = _k6.serra_sagital(_q6); x_ = sum((m ^ _k6.lamina_serra(_q6)["lamina"][0]).volume() for m, _ in _s6.values()); ok(x_ < .5, f"lâmina cruza a serra ({x_:.2f} mm3)")
K16 = {k: v for k, v in enc["_montagens"].items() if k.startswith(("tibia_osteotomia_passo", "crista_iliaca_passo", "femur_via_lateral", "femur_serra", "quinto_raio", "ombro_fukuda"))}; ok(len(K16) == 9, f"cenas do lote 16: {len(K16)}")
for k_, v_ in K16.items():
    for i in v_:
        ok(i["peca"] in ids["hi"], f"{k_}: {i['peca']} sem modelo")
        if "matriz_mm" in i: ok(abs(np.linalg.det(np.array(i["matriz_mm"])[:3, :3]) - 1) < 1e-3, f"{k_}: matriz não rígida")
        if "ao_osso_mm" in i: ok(0 <= i["ao_osso_mm"] < 12, f"{k_}: {i['peca']} a {i['ao_osso_mm']} mm do osso")
        if i["peca"].startswith("martelo_osseo"):                             # a face bate no centro da cabeça do osteótomo, sem entrar
            A, B = np.array(i["matriz_mm"]), next(np.array(j["matriz_mm"]) for j in v_ if j["peca"].startswith("osteotomo")); t_ = B[:3, 3] + B[:3, 2] * 200; ok(abs(A[:3, 0] @ B[:3, 2]) > .9999 and abs(np.linalg.norm(A[:3, 3] - t_) - 26) < .05, f"{k_}: martelo fora do eixo")
        if "dobradica_mm" in i: ok(8 <= i["dobradica_mm"] <= 15, f"{k_}: dobradiça lateral de {i['dobradica_mm']} mm")
for i in enc["_montagens"]["osteotomia_da_tibia_com_cunha_aberta"][1:]: ok(i["ao_corte_mm"] >= 2, f"cunha aberta: {i['peca']} a {i['ao_corte_mm']} mm do corte")
# lote 17: fixadores especiais
import especiais as _e7
ok(len(_e7.PECAS) == 55, f"peças do lote 17: {len(_e7.PECAS)}"); _q7 = QUALIDADE["web"]
for p_ in _e7.ids_lote():                                                 # nenhuma parte entra na outra
    d_ = [(a, b[0]) for a, b in _e7.obter(p_)(_q7).items()]
    for i in range(len(d_)):
        for j in range(i): x_ = (d_[i][1] ^ d_[j][1]).volume(); ok(x_ < .3, f"{p_}: {d_[j][0]} e {d_[i][0]} se cruzam ({x_:.2f} mm3)")
for t_, (L_, lo_, hi_) in _e7.HASTES_HEX.items():                         # a haste corre no curso inteiro, sem bater nem soltar do tubo
    d_ = {a: b[0] for a, b in _e7.obter(f"haste_hexapode_{t_}")(_q7).items()}
    for x in (lo_, hi_): h_ = d_["haste"].translate([0, 0, x - L_]); x_ = sum((h_ ^ d_[n]).volume() for n in ("olhal_a", "tubo", "anel_ajuste")); ok(x_ < .3 and h_.bounding_box()[2] < d_["tubo"].bounding_box()[5], f"haste hexápode {t_} em {x} mm: cruza {x_:.2f} mm3")
for d_ in (140, 160, 180, 200):                                           # os dois meios anéis fecham no degrau, com os furos casados
    a_ = _e7.obter(f"meio_anel_{d_}")(_q7)["anel"][0]; b_ = a_.rotate([0, 0, 180]); ok((a_ ^ b_).volume() < .3 and a_.min_gap(b_, 5) < .1, f"meio anel {d_} não fecha")
K17 = {k: v for k, v in enc["_montagens"].items() if k.startswith(("ilizarov_", "hexapode_", "grampo_em_c", "minifixador_"))}; ok(len(K17) == 6, f"cenas do lote 17: {len(K17)}"); _c7 = {}
def _s7(p):
    if p not in _c7: _c7[p] = {a: b[0] for a, b in trauma.obter(p)(_q7).items()}
    return _c7[p]
for k_, v_ in K17.items():                                                # cada montagem: peças existem, matriz rígida e nada se cruza
    sol_ = []
    for i in v_:
        ok(i["peca"] in ids["hi"] and i["peca"] in ids["web"], f"{k_}: {i['peca']} sem modelo"); M = np.array(i["matriz_mm"])[:3]; ok(abs(np.linalg.det(M[:, :3]) - 1) < 1e-3, f"{k_}: matriz não rígida"); ds_ = i.get("deslocar_mm", {})
        sol_.append(_e7.soma(m.translate([0, 0, ds_.get(a, 0)]) for a, m in _s7(i["peca"]).items()).transform(M)); ok(i.get("dentro_mm", 9) > 5, f"{k_}: {i['peca']} com só {i.get('dentro_mm')} mm de osso")
        if "haste" in ds_: L_, lo_, hi_ = _e7.HASTES_HEX[i["peca"].split("_")[-1]]; ok(lo_ <= L_ + ds_["haste"] <= hi_, f"{k_}: haste fora do curso")
    x_ = max((sol_[a] ^ sol_[b]).volume() for a in range(len(sol_)) for b in range(a)); ok(x_ < .5, f"{k_}: peças se cruzam ({x_:.2f} mm3)"); ok(v_[0]["quadro_ao_osso_mm"] >= 15, f"{k_}: quadro a {v_[0]['quadro_ao_osso_mm']} mm do osso")
import quadril_artro as _q8, encaixar_quadril as _eq8                          # lote 18: artroplastia de quadril
_a8 = enc["_artroplastia"]; K18 = {k: v for k, v in enc["_montagens"].items() if k.startswith("quadril_artro_")}; ok(len(K18) == 19 and set(K18) <= set(_a8), f"montagens do lote 18: {len(K18)}"); _c8 = {}
def _s8(p):
    if p not in _c8: _c8[p] = {a: b[0] for a, b in _q8.obter(p)(_q7).items()}
    return _c8[p]
for p_ in _q8.PECAS:                                                       # partes da mesma peça não se cruzam
    d_ = list(_s8(p_).items())
    for i in range(len(d_)):
        for j in range(i): x_ = (d_[i][1] ^ d_[j][1]).volume(); ok(x_ < .5, f"{p_}: {d_[j][0]} e {d_[i][0]} se cruzam ({x_:.2f} mm3)")
for k_, v_ in K18.items():
    L_ = []
    for i in v_:
        ok(i["peca"] in ids["hi"] and i["peca"] in ids["web"], f"{k_}: {i['peca']} sem modelo"); M = np.array(i["matriz_mm"])[:3]; ok(abs(np.linalg.det(M[:, :3]) - 1) < 1e-3, f"{k_}: matriz não rígida"); L_.append((i["peca"], _e7.soma(_s8(i["peca"]).values()).transform(M)))
        if "saida_mm" in i: ok(i["saida_mm"] - int(i["peca"].split("x")[-1]) >= 2, f"{k_}: {i['peca']} perto da saída do osso ({i['saida_mm']})")
        if i["peca"].startswith("cabeca_"): ok(np.linalg.norm(M[:, 3] - _a8["centro_mm"]) < .05, f"{k_}: cabeça fora do centro anatômico")
    for a in range(len(L_)):
        for b in range(a): x_ = (L_[a][1] ^ L_[b][1]).volume(); ok(x_ < 2.1, f"{k_}: {L_[b][0]} e {L_[a][0]} se cruzam ({x_:.2f} mm3)")
ok(_a8["copa"]["parede_restante_mm"] >= .9 and _a8["copa"]["cobertura"] >= .7, f"copa: {_a8['copa']}")
for k_, i in _a8["hastes"].items(): ok(i["invade_cortical_mm"] < (2.2 if "revisao" in k_ else .8), f"{k_}: entra {i['invade_cortical_mm']} mm na cortical interna"); ok(10 <= i["giro_graus"] <= 32, f"{k_}: giro {i['giro_graus']}")
import joelho_artro as _j9, encaixar_joelho_artro as _ej9                      # lote 19: artroplastia de joelho
K19 = {k: v for k, v in enc["_montagens"].items() if k.startswith("joelho_artro_")}; ok(len(K19) == 23 and set(K19) <= set(_a8), f"montagens do lote 19: {len(K19)}"); _c9 = {}
def _s9(p):
    if p not in _c9: _c9[p] = {a: b[0] for a, b in _j9.obter(p)(_q7).items()}
    return _c9[p]
for p_ in _j9.PECAS:
    d_ = list(_s9(p_).items())
    for i in range(len(d_)):
        for j in range(i): x_ = (d_[i][1] ^ d_[j][1]).volume(); ok(x_ < .5, f"{p_}: {d_[j][0]} e {d_[i][0]} se cruzam ({x_:.2f} mm3)")
for k_, v_ in K19.items():
    L_ = []
    for i in v_:
        ok(i["peca"] in ids["hi"] and i["peca"] in ids["web"], f"{k_}: {i['peca']} sem modelo"); M = np.array(i["matriz_mm"])[:3]; ok(abs(np.linalg.det(M[:, :3]) - 1) < 1e-3, f"{k_}: matriz não rígida"); L_.append((i["peca"], _e7.soma(m for a, m in _s9(i["peca"]).items() if a in i.get("partes", [a])).transform(M)))
    for a in range(len(L_)):
        for b in range(a): x_ = (L_[a][1] ^ L_[b][1]).volume(); ok(x_ < .5, f"{k_}: {L_[b][0]} e {L_[a][0]} se cruzam ({x_:.2f} mm3)")
    for c_ in _a8[k_]["cortes"]: t_ = trimesh.Trimesh(c_["v"], c_["t"]); ok(t_.is_watertight and abs(t_.volume) > 100, f"{k_}: corte de {c_['osso']} aberto")
    fe_, in_ = ([x for x in L_ if x[0].startswith(p)] for p in (("componente_femoral_", "uni_componente_femoral", "prova_femoral"), ("inserto_tibial_", "uni_inserto_", "prova_inserto")))
    if fe_ and in_ and "dobradica" not in k_: g_ = fe_[0][1].min_gap(in_[0][1], 5); ok(.001 < g_ < .2, f"{k_}: fêmur a {g_:.2f} mm do inserto")
    bo_ = [x for x in L_ if x[0].startswith(("botao_", "prova_patelar"))]; tr_ = fe_ or [x for x in L_ if x[0].startswith("troclea")]
    if bo_ and tr_: g_ = tr_[0][1].min_gap(bo_[0][1], 5); ok(.001 < g_ < .2, f"{k_}: botão a {g_:.2f} mm da tróclea")
_j = _a8["joelho"]; ok(_j["haste_femoral_fresa_cortical_mm"] == 0 and _j["haste_tibial_fresa_cortical_mm"] == 0 and 7 <= _j["resseccao_lateral_medial_tibia_mm"][0] <= 10 and _j["resseccao_lateral_medial_tibia_mm"][1] >= 2, f"joelho: {_j}")
DIAM = lambda p: float(re.search(r"_(\d+(?:p\d+)?)(?:_r\w*?)?x\d+$", p)[1].replace("p", "."))
PONTA = {"placa_medial_na_escapula": 3.3}                              # a borda do atlas é mais fina que o menor parafuso (8 mm)
for nome, (fm, mg) in L4.items():
    eix = []
    for i in enc["_montagens"][nome]:
        ok(i["peca"] in ids["hi"], f"montagem usa peça inexistente {i['peca']}")
        if i.get("local") == "eixo":                                      # parafuso deslizante, lâmina, pino e antirrotação
            if "compressao" in i["peca"]: continue
            ok(5 <= i["ponta_superficie_mm"] <= 11, f"{nome}: ponta de {i['peca']} a {i['ponta_superficie_mm']} mm da superfície da cabeça"); ok(i["folga_no_colo_mm"] >= 1.5, f"{nome}: {i['peca']} a {i['folga_no_colo_mm']} mm da cortical do colo")
            M = np.array(i["matriz_mm"]); eix.append((M[:3, 3] - np.linspace(0, int(i["peca"].split("x")[-1]), 200)[:, None] * M[:3, 2], DIAM(i["peca"]), "pino_colo" in i["peca"] or "antirrotacao_colo" in i["peca"])); continue
        if "margem_lateral_mm" not in i: f = enc[i["peca"]][0]; ok(f["folga_min_mm"] >= 0, f"{i['peca']} penetra no osso"); ok(f["folga_media_mm"] <= fm, f"{i['peca']} longe do osso ({f['folga_media_mm']})"); continue
        ok(i["margem_lateral_mm"] >= mg, f"{nome}: {i['peca']} perto da cortical lateral ({i['margem_lateral_mm']})")
        ok(i["sobra_ponta_mm"] <= -1.5 if i["local"] == "subcondral" else 0 <= i["sobra_ponta_mm"] <= PONTA.get(nome, 3), f"{nome}: ponta de {i['peca']} a {i['sobra_ponta_mm']} mm")
        M = np.array(i["matriz_mm"]); eix.append((M[:3, 3] - np.linspace(0, int(i["peca"].split("x")[-1]), 200)[:, None] * M[:3, 2], DIAM(i["peca"]), False))
    for a in range(len(eix)):
        for b in range(a):
            if eix[a][2] and eix[b][2]: continue                          # o antirrotação passa por dentro do pino, por desenho
            d = np.linalg.norm(eix[a][0][:, None] - eix[b][0][None], axis=2).min(); ok(d >= (eix[a][1] + eix[b][1]) / 2, f"{nome}: parafusos {b} e {a} colidem ({d:.1f} mm)")
for k in ("placa_proximal_no_femur", "placa_gancho_no_femur"):
    for i in enc["_montagens"][k]: ok(i.get("folga_no_colo_mm", 9) >= 2, f"{k}: {i['peca']} a {i.get('folga_no_colo_mm')} mm da cortical do colo")
ok(min(enc["placa_femur_proximal_gancho_6f"][0]["ganchos_dentro_do_osso_mm"]) >= 3, "gancho solto do trocânter maior")
ok(enc["placa_dhs_135_4f"][0]["eixo_centro_cabeca_mm"] <= 3, "eixo do DHS longe do centro da cabeça"); ok(5 <= enc["placa_lamina_130_4f"][0]["ponta_lamina_superficie_mm"] <= 11 and 5 <= enc["placa_lamina_95_9f"][0]["ponta_lamina_superficie_mm"] <= 13.5, "lâmina fora do alvo")
for pid, ang in (("placa_dhs_135_2f", 135), ("placa_dhs_135_4f", 135), ("placa_dhs_130_4f", 130), ("placa_dhs_135_4f_barril_curto", 135), ("placa_dcs_95_8f", 95)):     # ângulo medido na malha: eixo do barril contra a placa
    d = np.load(f"{R}/build/hi/{pid}/placa.npz"); v = d["v"]; t = d["t"]; c = np.cross(v[t[:, 1]] - v[t[:, 0]], v[t[:, 2]] - v[t[:, 0]]); u = np.array([np.cos(np.radians(ang)), 0, -np.sin(np.radians(ang))]); k = (v[t].mean(1)[:, 2] < -12); cs = np.abs((c[k] / (np.linalg.norm(c[k], axis=1)[:, None] + 1e-12)) @ u)
    a = np.linalg.norm(c[k], axis=1); ok(a[(cs < .02) | (cs > .6)].sum() > .97 * a.sum(), f"{pid}: barril fora de {ang} graus")
COMP = {"placa_ponte_punho_171": 171, "placa_ponte_punho_188": 188, "placa_ulna_distal_gancho": 46, "placa_encurtamento_ulna_6f": 62, "placa_dcp_3p5_6f": 73, "placa_dcp_3p5_8f": 97, "placa_baixo_contato_3p5_8f": 103, "placa_terco_tubo_3p5_6f": 73, "placa_terco_tubo_bloqueada_3p5_7f": 81, "placa_bloqueada_4p5_estreita_8f": 152, "placa_bloqueada_4p5_larga_10f": 188, "placa_bloqueada_4p5_larga_14f": 260}
for pid, L in COMP.items():
    x = trimesh.load(f"{R}/modelos/hi/{pid}.glb").extents.max() * 1000; ok(abs(x - L) < .6, f"{pid}: {x:.1f} mm, manual {L}")
import re
for pid in ids["hi"]:                                                   # o comprimento do nome tem de ser o da peça
    k = re.fullmatch(r"(?:parafuso|fio|pino|haste_elastica)_.*x(\d+)", pid)
    if k:
        e = trimesh.load(f"{R}/modelos/hi/{pid}.glb").extents.max() * 1000; ok(abs(e - int(k[1])) < 1, f"{pid}: mede {e:.1f} mm")
eixos = []
for i in enc["_montagens"]["osteossintese_umero_proximal"][1:]:
    M = np.array(i["matriz_mm"]); eixos.append(M[:3, 3] - np.linspace(0, int(i["peca"].split("x")[-1]), 300)[:, None] * M[:3, 2])
for a in range(len(eixos)):
    for b in range(a):
        d = np.linalg.norm(eixos[a][:, None] - eixos[b][None], axis=2).min()
        ok(d >= 3.6, f"parafusos {b} e {a} da montagem colidem ({d:.1f} mm entre eixos)")
cat = list(csv.DictReader(open(R + "/catalogo/catalogo_mestre.csv", encoding="utf-8"), delimiter=";"))
ok(len({c["id"] for c in cat}) == len(cat), "ids repetidos no catálogo")
ok(all(None not in c and None not in c.values() for c in cat), "linha malformada no catálogo")
for f in fichas.values():
    ok(all(m["status"] in ("confirmada", "a_confirmar", "decisao_de_desenho") for m in f["medidas"]), f"{f['id']}: status de medida")
    ok(all(m.get("fonte") for m in f["medidas"] if m["status"] == "confirmada"), f"{f['id']}: medida confirmada sem fonte")
    ok(f["familia_catalogo"] in {c["id"] for c in cat}, f"{f['id']}: família fora do catálogo")
print(f"{n - len(falhas)}/{n} verificações passaram"); [print("FALHA", x) for x in falhas]; sys.exit(bool(falhas))
