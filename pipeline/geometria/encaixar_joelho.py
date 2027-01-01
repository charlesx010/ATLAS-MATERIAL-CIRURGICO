"""Molda e monta as placas de fêmur distal, patela e tíbia proximal. Rodar depois de encaixar_femur.py.
Uso: python encaixar_joelho.py <pasta com femur, tibia, fibula, patella .npz> [inclinar]"""
import functools, json, os, sys
import numpy as np, trimesh
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import anatomicas as an, joelho
from encaixar_anatomicas import RAIZ, M4, osso, quadro, conferir
from encaixar_ombro import eixo, encaixe, secao
B50, B35, B27, C45, C35 = "bloqueado_5p0", "bloqueado_3p5", "bloqueado_2p7", "cortical_4p5", "cortical_3p5"
NOME = {"femur": "bone.femur.R", "tibia": "bone.tibia.R", "patella": "bone.patella.R"}


def main():
    pasta = sys.argv[1]; E = os.path.join(RAIZ, "catalogo/encaixes.json"); e = json.load(open(E, encoding="utf-8"))
    fem, tib, pat = (osso(pasta, n) for n in ("femur", "tibia", "patella")); malhas = dict(femur=fem, tibia=tib, patella=pat); pedidos = {}
    fib = osso(pasta, "fibula")
    F0 = functools.partial(encaixe, e, joelho.PECAS, lisa=True, raio=14, pares=range(8, 97, 2), regiao="02_membro_inferior")
    def sec(m, z): return secao(m, [0, 0, 1], [0, 0, z])
    def linha(m, zs, f):
        """f(z, mínimo, máximo) -> ponto da linha da placa."""
        r = []
        for z in zs: v = sec(m, z); r.append([*f(z, v.min(0), v.max(0)), z])
        return r
    def F(pid, nome, R, o, ei, graus, cabeca, haste, chave, **kw):
        """cabeca: {furo: (comprimento desejado, diâmetro)}; a inclinação vem de joelho.INCL."""
        inc = joelho.INCL.get(pid, {}); tipo = {5.0: B50, 3.5: B35, 2.7: B27}
        R, o, v = F0(pid, malhas[nome], NOME[nome], R, o, ei, graus, [(i, tipo[cabeca[i][1]], inc[i][2] if i in inc else "sub") for i in cabeca] + haste, chave, **kw); pedidos.setdefault(nome, []).append((pid, e[pid][0]["matriz_mm"], cabeca))
        if nome == "tibia": e[pid][0]["folga_fibula_mm"] = round(conferir(fib, v, R, o), 1); print("placa-fíbula", pid, e[pid][0]["folga_fibula_mm"])
        return R, o, v
    t = lambda z, a, b: np.clip((z - a) / (b - a), 0, 1)
    def esse(R, zs, za, zb, ya, yb, yc):
        """Linha reta na cabeça (y = ya), curva suave entre as alturas za e zb e reta na haste, de yb a yc. Assim o canto da cabeça não dobra."""
        r = []; zs = (zs[0] + 25 * np.sign(zs[0] - zs[1]), zs[1] - 25 * np.sign(zs[0] - zs[1]))
        for z in np.linspace(*zs, 160): u = t(z, za, zb); u = u * u * (3 - 2 * u); r.append(R @ [z * R[2, 0], (1 - u) * ya + u * (yb + (yc - yb) * t(z, zb, zs[1])), 0])
        return r

    def exato(R, o, pts):
        """Como `eixo`, mas passa pelos pontos sem ajustar polinômio: não ondula na ponta."""
        q = ((np.asarray(pts) - o) @ R)[:, :2]; s = np.r_[0, np.cumsum(np.linalg.norm(np.diff(q, axis=0), axis=1))]; return np.c_[s - np.interp(0, q[:, 0], s), q]

    # fêmur lateral: x proximal, y posterior, z lateral
    R = quadro([0, 0, 1], [-1, 0, 0]); z0 = -412.0
    lat = esse(R, (-418, -190), -402, -325, 19, 3, -4); o = np.array([-35.0, 15.0, z0])
    for n in (5, 9):
        F(f"placa_femur_distal_lateral_{n}f", "femur", R, o, exato(R, o, lat), (7, 2), {0: (74, 5.0), 1: (66, 5.0), 2: (66, 5.0), 3: (66, 5.0), 4: (66, 5.0), 5: (60, 5.0)} if n == 9 else {}, [(i, B50, "bi") for i in (6, 8, 11, 14)] + [(13, C45, "bi")] if n == 9 else [], "placa_lateral_no_femur_distal" if n == 9 else None, raso=6, arco=3)
    # fêmur medial: x proximal, y anterior, z medial
    R = quadro([0, 0, 1], [1, 0, 0]); med = esse(R, (-405, -260), -388, -320, -22, -1, 1); o = np.array([50.0, 20.0, -397.0])
    F("placa_femur_distal_medial_4f", "femur", R, o, exato(R, o, med), (7, 2), {0: (60, 3.5), 1: (64, 3.5), 2: (60, 3.5), 3: (56, 3.5), 4: (56, 3.5), 6: (50, 3.5)}, [(i, B35, "bi") for i in (8, 10, 12, 13)], "placa_medial_no_femur_distal", raso=6, arco=3)
    F("placa_osteotomia_femur_medial", "femur", R, o, exato(R, o, med), (6, 2), {0: (60, 5.0), 1: (60, 5.0), 2: (56, 5.0), 3: (56, 5.0)}, [(i, B50, "bi") for i in (4, 5, 6, 7)], "osteotomia_medial_do_femur", raso=6, arco=3)
    for d in (12, 16): F(f"placa_oito_{d}", "femur", R, np.array([50.0, 18.0, -378.0]), None, (2, 1), {}, [(i, "canulado_4p5_rt", 32) for i in (0, 1)], "placa_oito_no_femur_distal" if d == 16 else None)

    # tíbia lateral: x distal, y anterior, z lateral
    R = quadro([0, 0, -1], [-1, -.25, 0]); pts = esse(R, (-434, -575), -452, -500, -12, -10, -10)
    o = np.array([-34.0, 18.0, -438.5])
    F("placa_tibia_proximal_lateral_3p5_6f", "tibia", R, o, exato(R, o, pts), (7, 2), {0: (70, 3.5), 1: (70, 3.5), 2: (70, 3.5), 3: (60, 3.5), 4: (60, 3.5), 5: (56, 3.5), 6: (50, 3.5)}, [(i, B35, "bi") for i in (8, 11, 12)] + [(9, C35, "bi")], "placa_lateral_3p5_no_plato", raso=7, arco=3)
    o = np.array([-34.0, 18.0, -441.0]); pts = esse(R, (-434, -575), -452, -500, -8, -10, -10)
    F("placa_tibia_proximal_lateral_4p5_6f", "tibia", R, o, exato(R, o, pts), (7, 2), {0: (66, 5.0), 1: (70, 5.0), 2: (60, 5.0), 3: (56, 5.0)}, [(i, B50, "bi") for i in (5, 7, 8)] + [(6, C45, "bi")], "placa_lateral_4p5_no_plato", raso=7, arco=3)
    # tíbia medial: x distal, y posterior, z medial
    R = quadro([0, 0, -1], [.82, -.57, 0]); o = np.array([40.0, 15.0, -441.0]); ln = esse(R, (-436, -575), -454, -505, 24, 11, 10)
    F("placa_tibia_proximal_medial_3p5_6f", "tibia", R, o, exato(R, o, ln), (7, 2), {0: (60, 3.5), 1: (64, 3.5), 2: (60, 3.5), 3: (56, 3.5), 4: (50, 3.5)}, [(i, B35, "bi") for i in (6, 8, 10)] + [(5, C35, "bi")], "placa_medial_no_plato", raso=7, arco=3)
    for p in ("padrao", "pequena"):
        F(f"placa_osteotomia_tibia_{p}", "tibia", R, o, exato(R, o, ln), (7, 2), {0: (60, 5.0), 1: (60, 5.0), 2: (56, 5.0), 3: (56, 5.0)}, [(i, B50, "bi") for i in (4, 5, 6)] + [(7, B50, "bi")] if p == "padrao" else [], "osteotomia_de_abertura_da_tibia" if p == "padrao" else None, raso=7, arco=3)
    R = quadro([0, 0, -1], [.80, .60, 0]); o = np.array([42.0, 45.0, -444.0]); ln = linha(tib, np.linspace(-436, -575, 50), lambda z, a, b: (0, 0)); ln = [R @ [-p[2], ((sec(tib, p[2]) @ R)[:, 1].min() + (sec(tib, p[2]) @ R)[:, 1].max()) / 2, 0] for p in ln]
    F("placa_tibia_posteromedial_4f", "tibia", R, o, eixo(R, o, ln, 4, 0), (7, 2), {0: (56, 3.5), 1: (56, 3.5), 2: (50, 3.5)}, [(i, B35, "bi") for i in (4, 6, 7)] + [(3, C35, "bi")], "placa_posteromedial_no_plato", raso=6, arco=3)
    # tíbia posterior, coluna posterolateral: x distal, y lateral, z posterior
    R = quadro([0, 0, -1], [-.15, 1, 0]); o = np.array([0.0, 46.0, -441.0]); ln = [[x, 0, z] for z, x in zip(np.linspace(-436, -510, 30), np.linspace(-1, 6, 30))]
    F("placa_tibia_proximal_posterior_4f", "tibia", R, o, eixo(R, o, ln, 2, 0), (6, 2), {0: (40, 3.5), 1: (40, 3.5), 2: (36, 3.5)}, [(i, C35, "bi") for i in (3, 5, 6)], "placa_posterior_no_plato", raio=7, raso=6, arco=3)

    # patela: malha na face anterior; borda na face lateral
    c = pat.bounds.mean(0); R = quadro([0, 0, 1], [0, -1, 0])
    F("placa_patela_malha_13f", "patella", R, np.array([c[0], -24.0, c[2] + 1.0]), None, (4, 4), {i: (16 if i < 7 else 14, 2.7) for i in range(13)}, [], "placa_em_malha_na_patela", raio=7)
    R = quadro([0, 0, 1], [-1, 0, 0]); ln = []
    for z in np.linspace(-430, -397, 24): v = sec(pat, z); k = v[v[:, 0] < v[:, 0].min() + 1.5]; ln.append([0, k[:, 1].mean(), z])
    o = np.array([pat.bounds[0][0], -12.0, c[2] + 1.0])
    F("placa_patela_borda_lateral_6f", "patella", R, o, eixo(R, o, ln, 2, 0, 8), (4, 1), {i: ([20, 26, 30, 30, 26, 20][i], 2.7) for i in range(6)}, [], "placa_de_borda_na_patela", raio=9)

    json.dump(e, open(E, "w", encoding="utf-8"), indent=1, ensure_ascii=False)
    for k, i in e["_montagens"].items():
        if "plato" in k or "tibia" in k:
            d = min(float(-trimesh.proximity.signed_distance(fib, np.array(x["matriz_mm"])[:3, 3][None] - np.linspace(0, int(x["peca"].split("x")[-1]), 40)[:, None] * np.array(x["matriz_mm"])[:3, 2]).max()) for x in i if x["peca"].startswith("parafuso")); print("fíbula", k, round(d, 1))
    if "inclinar" in sys.argv:
        from inclinar import inclinar
        minimo = {"patella": 8}
        for nome, L in pedidos.items():
            for pid, M, cab in L:
                if cab: print(pid, inclinar(malhas[nome], [(pid, joelho.D[pid], M, cab)], minimo=minimo.get(nome, 20), margem=1.5 if nome == "patella" else 2.5, folga=.8), flush=True)


if __name__ == "__main__":
    main()
