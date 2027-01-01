"""Malha, medidas, orçamento web e encaixes. Uso: python testes/testar_geometria.py"""
import csv, glob, json, os, sys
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
for nome, pid, mg in (("terco_de_tubo_na_fibula", "placa_terco_tubo_3p5_6f_fibula", 3), ("placa_ponte_no_femur", "placa_bloqueada_4p5_larga_14f", 6)):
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
PONTA = {"placa_medial_na_escapula": 3.3}                              # a borda do atlas é mais fina que o menor parafuso (8 mm)
for nome, (fm, mg) in L4.items():
    eix = []
    for i in enc["_montagens"][nome]:
        ok(i["peca"] in ids["hi"], f"montagem usa peça inexistente {i['peca']}")
        if "margem_lateral_mm" not in i: f = enc[i["peca"]][0]; ok(f["folga_min_mm"] >= 0, f"{i['peca']} penetra no osso"); ok(f["folga_media_mm"] <= fm, f"{i['peca']} longe do osso ({f['folga_media_mm']})"); continue
        ok(i["margem_lateral_mm"] >= mg, f"{nome}: {i['peca']} perto da cortical lateral ({i['margem_lateral_mm']})")
        ok(i["sobra_ponta_mm"] <= -1.5 if i["local"] == "subcondral" else 0 <= i["sobra_ponta_mm"] <= PONTA.get(nome, 3), f"{nome}: ponta de {i['peca']} a {i['sobra_ponta_mm']} mm")
        M = np.array(i["matriz_mm"]); eix.append((M[:3, 3] - np.linspace(0, int(i["peca"].split("x")[-1]), 200)[:, None] * M[:3, 2], float(i["peca"].split("_")[-1].split("x")[0].replace("p", "."))))
    for a in range(len(eix)):
        for b in range(a):
            d = np.linalg.norm(eix[a][0][:, None] - eix[b][0][None], axis=2).min(); ok(d >= (eix[a][1] + eix[b][1]) / 2, f"{nome}: parafusos {b} e {a} colidem ({d:.1f} mm)")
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
