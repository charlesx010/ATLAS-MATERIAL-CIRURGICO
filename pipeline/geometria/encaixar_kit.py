"""Passos de cirurgia com o instrumental do lote 14. Rodar depois de encaixar_hastes.py e encaixar_femur.py.
Uso: python encaixar_kit.py <pasta com os ossos .npz>
Cada passo é uma montagem: as peças já no lugar, no momento em que são usadas. Fio e fresa dentro do canal gravam o trajeto e o avanço, e são curvados ao carregar."""
import json, math, os, sys
import numpy as np, trimesh
sys.path[:0] = [os.path.dirname(os.path.abspath(__file__)), os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")]
import femur, hastes, kit_hastes as kit, trauma
from encaixar_anatomicas import RAIZ, M4
from encaixar_hastes import fechado
from nucleo import QUALIDADE
I4 = np.eye(4)


def eixo(o, d, x=None, giro=0.0):
    """Matriz com a ponta em o e o corpo na direção d. x: para onde aponta o +X da peça."""
    d = np.asarray(d, float) / np.linalg.norm(d); x = np.asarray(x if x is not None else ([0, 1, 0] if abs(d[1]) < .9 else [1, 0, 0]), float); x = x - d * (x @ d); x /= np.linalg.norm(x); M = np.eye(4); M[:3, :3] = np.c_[x, np.cross(d, x), d]; M[:3, 3] = o; return M


def encostar(m, o, d, r):
    """Até onde uma camisa de raio r desce pelo eixo (o, d) antes de tocar o osso. Devolve a distância a partir de o, positiva para fora."""
    e = eixo(o, d); a = np.linspace(0, 2 * math.pi, 48, endpoint=False); P = np.vstack([e[:3, 3] + e[:3, 2] * 300 + k * (np.outer(np.cos(a), e[:3, 0]) + np.outer(np.sin(a), e[:3, 1])) for k in (r, .8 * r)]); x = m.ray.intersects_location(P, np.tile(-e[:3, 2], (len(P), 1)), multiple_hits=False)[0]; return float(((x - e[:3, 3]) @ e[:3, 2]).max())


def malha(pid, partes=None):
    p = os.path.join(RAIZ, "build/web", pid); return np.vstack([np.load(os.path.join(p, f))["v"] for f in sorted(os.listdir(p)) if f.endswith(".npz") and (not partes or f[:-4] in partes)])


def main():
    pasta = sys.argv[1]; E = os.path.join(RAIZ, "catalogo/encaixes.json"); e = json.load(open(E, encoding="utf-8")); F, TB, FB = (fechado(pasta, n) for n in ("femur", "tibia", "fibula")); mont, traj = e["_montagens"], e["_trajetos"]
    def item(pid, M, **k): return dict(peca=pid, **{"local": "instrumental", **k}, matriz_mm=np.round(M, 4).tolist())
    def longe(pid, M, *ossos, partes=None): v = malha(pid, partes) @ M[:3, :3].T + M[:3, 3]; return round(min(float((-trimesh.proximity.signed_distance(b, v[::3])).min()) for b in ossos), 1)
    HB = fechado(pasta, "hip_bone")
    def gravar(n, it, tr=None):
        mont[n] = it
        if tr is not None: traj[n] = tr
        print(f"{n}: " + ", ".join(i["peca"] + "".join(f" [{k}={i[k]}]" for k in i if k.endswith("_mm") and k != "matriz_mm") for i in it), flush=True)
    # ---------------------------------------------------------- haste cefalomedular curta
    T = np.array(e["haste_cefalomedular_curta_240"][0]["matriz_mm"]); R, t = T[:3, :3], T[:3, 3]; c = kit._curta(); p = lambda v: R @ np.asarray(v, float) + t; lat = R @ [-1.0, 0, 0]; topo, d = p([0, 0, 36]), R[:, 2]
    z = np.linspace(36, -204, 61); th = math.radians(6); Rc = 28 / th; s = np.clip((-30 - z) / 28, 0, 1); al = np.maximum(0, -58 - z); X = np.c_[Rc * (1 - np.cos(th * s)) + al * np.sin(th), 0 * z, np.where(z > -30, z, -30 - Rc * np.sin(th * s)) - al * np.cos(th)]; X = X @ R.T + t; X = np.r_[[X[0] + d * 25], X]
    tc = np.round(np.c_[X, np.r_[8.5, np.interp(-z, [34, 68], [8.5, 5.0])]], 2).tolist(); traj["haste_cefalomedular_curta_240"] = tc
    for g in ("guia_insercao_cefalomedular", "parafuso_conexao_cefalomedular"): print(g, "até o ilíaco em posição neutra:", longe(g, T, HB), "mm")
    print("eixo da entrada até o ilíaco, por altura:", [(k, round(-float(trimesh.proximity.signed_distance(HB, [topo + d * k])[0]), 0)) for k in range(0, 260, 40)])
    k20 = encostar(F, topo, d, 10); ponta = -70.0
    gravar("cefalomedular_passo_1_abrir_entrada", [item("camisa_entrada_20_17", eixo(topo + d * k20, d, lat), fora_mm=round(k20, 1)), item("fio_guia_3p2x400", eixo(topo + d * (ponta - 20), d)), item("broca_entrada_17", eixo(topo + d * ponta, d), dentro_mm=round(k20 - ponta, 1)), item("mandril_em_T", eixo(topo + d * (ponta + 245 - 32), d, lat))], tc)
    tl = traj["haste_cefalomedular_longa_no_femur"]; comp = float(np.linalg.norm(np.diff(np.array(tl)[:, :3], axis=0), axis=1).sum())
    gravar("cefalomedular_passo_2_fresar_canal", [item("fio_guia_oliva_3p0x1000", I4, trajeto="haste_cefalomedular_longa_no_femur", avanco_mm=round(comp - 2, 1)), item("fresa_flexivel_11p0", I4, trajeto="haste_cefalomedular_longa_no_femur", avanco_mm=250.0)], tl)
    guia = lambda: [item("haste_cefalomedular_curta_240", T, partes=["haste"], local="haste"), item("guia_insercao_cefalomedular", T, longe_do_osso_mm=longe("guia_insercao_cefalomedular", T, F, partes=["cabo"])), item("parafuso_conexao_cefalomedular", T), item("braco_mira_130", T, longe_do_osso_mm=longe("braco_mira_130", T, F))]
    o, w = p(c["lamina"][0]), R @ c["lamina"][1]; k16, k11 = encostar(F, o, w, 8), encostar(F, o, w, 5.45); L = 90; fl = -(L - 32.0); alem = lambda o_, d_: float(np.sort((F.ray.intersects_location([o_], [d_])[0] - o_) @ d_)[0]); fim = -alem(o, -w)          # superfície da cabeça no eixo da lâmina
    print(f"lâmina: cortical a {k16:.1f}; superfície da cabeça a {fim:.1f}; ponta da lâmina a {fl:.1f}")
    cam = [item("camisa_lamina_16_11", eixo(o + w * k16, w), fora_mm=round(k16, 1))]; fio = item("fio_guia_3p2x400", eixo(o + w * (fl - 2), w), ate_subcondral_mm=round(fl - 2 - fim, 1))
    gravar("cefalomedular_passo_3_fio_no_colo", guia() + cam + [item("camisa_lamina_11_3p2", eixo(o + w * k11, w)), fio], tc)
    gravar("cefalomedular_passo_4_abrir_cortical", guia() + cam + [fio, item("broca_lamina_11", eixo(o + w * (k16 - 14), w), dentro_mm=14.0)], tc)
    el = -w; x = np.cross(R @ [0, 1.0, 0], el); x /= np.linalg.norm(x); ML = np.eye(4); ML[:3, :3] = np.c_[-x, np.cross(el, x), -el]; ML[:3, 3] = o + w * 32; lam = item("lamina_cefalomedular_10p3x90", ML, local="haste", ate_subcondral_mm=round(fl - fim, 1))
    gravar("cefalomedular_passo_5_lamina", guia() + cam + [fio, lam, item("insersor_lamina", eixo(o + w * 32, w, ML[:3, 0]))], tc)
    o2, w2 = p(c["distal"][0]), R @ c["distal"][1]; k = encostar(F, o2, w2, 5.5); k8 = encostar(F, o2, w2, 3.95); sai = -alem(o2, -w2)
    gravar("cefalomedular_passo_6_bloqueio_distal", guia() + [lam, item("camisa_bloqueio_11_8", eixo(o2 + w2 * k, w2), fora_mm=round(k, 1)), item("camisa_bloqueio_8_4", eixo(o2 + w2 * k8, w2)), item("broca_bloqueio_4p0x300", eixo(o2 + w2 * (sai - 3.5), w2), passa_da_cortical_mm=3.5)], tc)
    # ---------------------------------------------------------- haste tibial
    h0 = mont["haste_na_tibia"][0]; T = np.array(h0["matriz_mm"]); R, t = T[:3, :3], T[:3, 3]; p = lambda v: R @ np.asarray(v, float) + t; d = R[:, 2]; ant = R @ [0, -1.0, 0]; tr = traj["haste_na_tibia"]; comp = float(np.linalg.norm(np.diff(np.array(tr)[:, :3], axis=0), axis=1).sum())
    ke = encostar(TB, t, d, 2); gravar("tibia_passo_1_iniciador", [item("iniciador_curvo_10", eixo(t + d * (ke - 32), d, ant), dentro_mm=32.0)], tr)
    gravar("tibia_passo_2_fio_e_fresa", [item("fio_guia_oliva_3p0x1000", I4, trajeto="haste_na_tibia", avanco_mm=round(comp - 1, 1)), item("fresa_flexivel_11p0", I4, trajeto="haste_na_tibia", avanco_mm=190.0)], tr)
    guia = lambda braco=True: [item("haste_tibial_10x315", T, local="haste"), item("guia_insercao_tibial", T, longe_do_osso_mm=longe("guia_insercao_tibial", T, TB, FB, partes=["cabo"])), item("parafuso_conexao_tibial", T)] + ([item("braco_mira_tibial", T, longe_do_osso_mm=longe("braco_mira_tibial", T, TB, FB))] if braco else [])
    o, w = kit.eixo_tibial("estatico"); o, w = p(o), R @ w; k, k8 = encostar(TB, o, w, 5.5), encostar(TB, o, w, 3.95); sai = float(np.sort((TB.ray.intersects_location([o], [-w])[0] - o) @ -w)[0])
    gravar("tibia_passo_3_bloqueio_proximal", guia() + [item("camisa_bloqueio_11_8", eixo(o + w * k, w), fora_mm=round(k, 1)), item("camisa_bloqueio_8_4", eixo(o + w * k8, w)), item("broca_bloqueio_4p0x300", eixo(o - w * (sai + 3), w), passa_da_cortical_mm=3.0, fibula_mm=round(-float(trimesh.proximity.signed_distance(FB, [o - w * (sai + 3)])[0]) - 2, 1))], tr)
    b = t + d * (kit.ALTO + 14); gravar("tibia_passo_4_martelo_fenestrado", guia(False) + [item("haste_impacto", eixo(b, d, ant)), item("martelo_fenestrado", eixo(b + d * 215, d, ant))], tr)
    # ---------------------------------------------------------- DHS
    dh = mont["dhs_no_femur"]; Mp, Ms = np.array(dh[0]["matriz_mm"]), np.array(dh[1]["matriz_mm"]); w = Ms[:3, 2]; o = Ms[:3, 3]; LP = int(dh[1]["peca"].split("x")[-1]); u = Mp[:3, :3] @ femur.direcao(135); q = Mp[:3, 3]; barril = float((o - q) @ w) - -38.0
    print(f"DHS: eixo da placa e do parafuso a {np.degrees(np.arccos(min(1.0, -u @ w))):.2f} graus e {np.linalg.norm(np.cross(q - o, w)):.2f} mm; ponta do parafuso ao fim do barril {LP - 38 + float((o - q) @ w) * -1:.1f} mm")
    Mf = np.array(Ms); Mf[:3, 3] = o + w * (230 - LP - 5); fio = item("fio_kirschner_2p5x230", Mf); eT = eixo(o - w * LP, w)
    gravar("dhs_passo_1_guia_angulado", [item("guia_angulado_dhs_135", Mp), fio])
    gravar("dhs_passo_2_fresa_tripla", [fio, item("fresa_tripla_dhs", eT, dentro_mm=round(LP + encostar(F, o, w, 2), 1))])
    gravar("dhs_passo_3_parafuso", [fio, {**dh[1]}, item("chave_dhs", eixo(o, w, Ms[:3, 0]))])
    e_ = 5.8 / math.sin(math.radians(45)); gravar("dhs_passo_4_impactar_placa", [{**dh[0]}, {**dh[1]}, item("impactor_placa_dhs", eixo(q - u * e_, -u))])
    json.dump(e, open(E, "w", encoding="utf-8"), indent=1, ensure_ascii=False)


if __name__ == "__main__":
    main()
