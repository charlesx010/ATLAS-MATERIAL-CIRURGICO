"""Molda e monta as placas do cotovelo e posiciona a prótese de cabeça do rádio. Rodar depois de encaixar_ombro.py.
Uso: python encaixar_cotovelo.py <pasta com humerus, ulna, radius .npz>"""
import functools, json, os, sys
import numpy as np, trimesh
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import cotovelo
from encaixar_anatomicas import RAIZ, M4, osso, quadro
from encaixar_ombro import eixo, encaixe, secao
B35, B27, B24 = "bloqueado_3p5", "bloqueado_2p7", "bloqueado_2p4"


def main():
    pasta = sys.argv[1]; E = os.path.join(RAIZ, "catalogo/encaixes.json"); e = json.load(open(E, encoding="utf-8")); mont = e["_montagens"]
    ume, uln, rad = (osso(pasta, n) for n in ("humerus", "ulna", "radius")); F = functools.partial(encaixe, e, cotovelo.PECAS, lisa=True); Z = np.array([0, 0, 1.0])
    def sec(m, z): return secao(m, [0, 0, 1], [0, 0, z])
    def dist(pid, t): return [(i, t, v[2]) for i, v in cotovelo.INCL[pid].items()]

    # úmero, face medial: a linha segue a crista supracondilar
    R = quadro([0, 0, 1], [1, 0, 0]); z0 = -266.0; pts = []
    for z in np.linspace(-275, -148, 50):
        v = sec(ume, z); k = v[v[:, 0] > v[:, 0].max() - 2.5]; pts.append([0, k[:, 1].mean(), z])
    o = np.array([-25.0, 12.0, z0])
    for n in (3, 5, 7):
        F(f"placa_umero_distal_medial_{n}f", ume, "bone.humerus.R", R, o, eixo(R, o, pts, 4, 0), (8 if n == 7 else 6, 2), dist("placa_umero_distal_medial_5f", B27) + [(4, B35, 16), (5, B35, 16), (7, B35, "bi")] if n == 5 else [], "_med" if n == 5 else None, raso=5, arco=1.2)

    # úmero, face posterior da coluna lateral
    R = quadro([0, 0, 1], [0, 1, 0]); z0 = -277.0
    def col(f, zs=(-281, -170)):
        r = []
        for z in np.linspace(*zs, 40):
            v = sec(ume, z); r.append([v[:, 0].min() + f(z, np.ptp(v[:, 0])), 0, z])
        return r
    lat = col(lambda z, w: 9.5 + max(0, z + 262) * .0)
    o = np.array([-66.0, 25.0, z0])
    for n in (3, 5, 7):
        F(f"placa_umero_distal_posterolateral_{n}f", ume, "bone.humerus.R", R, o, eixo(R, o, lat, 4, 0), (6, 2), dist("placa_umero_distal_posterolateral_5f", B27) + [(i, B35, "bi") for i in (5, 7, 9)] if n == 5 else [], "_plat" if n == 5 else None)
    F("placa_umero_distal_posterolateral_apoio_5f", ume, "bone.humerus.R", R, o, eixo(R, o, lat, 4, 0), (6, 2), dist("placa_umero_distal_posterolateral_apoio_5f", B27) + [(i, B35, "bi") for i in (5, 6, 8, 9)] + [(10, B27, 26), (11, B27, 20)], "placa_posterolateral_com_apoio", faixa=(-99, 999), rigido=[11.0, -6.0, -9.5], raso=5, arco=0.8)
    meio = col(lambda z, w: 9.5 + (w / 2 - 9.5) * np.clip((z + 262) / 50, 0, 1) ** 1.3, (-281, -140))
    F("placa_umero_distal_extra_articular_7f", ume, "bone.humerus.R", R, o, eixo(R, o, meio, 5, 0), (7, 2), [(0, B27, "sub"), (1, B27, "sub"), (2, B35, "sub"), (3, B35, "sub")] + [(i, B35, "bi") for i in (4, 6, 8, 9, 10)], "placa_extra_articular_no_umero")
    a, b = mont.pop("_med"), mont.pop("_plat"); mont["placas_no_umero_distal"] = a + b

    # ulna, face posterior: x para distal
    R = quadro([0, 0, -1], [0, 1, 0]); pts = []
    for z in np.linspace(-276, -372, 40):
        v = sec(uln, z); k = v[v[:, 1] > v[:, 1].max() - 2.0]; pts.append([k[:, 0].mean(), 0, z])
    o = np.array([-46.0, 33.0, -277.0])
    for n in (3, 5):
        F(f"placa_olecrano_{n}f", uln, "bone.ulna.R", R, o, eixo(R, o, pts, 3, 0), (6, 2), dist("placa_olecrano_5f", B27) + [(i, B35, "bi") for i in (5, 6, 8, 9)] if n == 5 else [], "placa_no_olecrano" if n == 5 else None, raso=5, arco=4)
    # coronoide: face anteromedial
    R = quadro([-0.196, 0.28, -0.94], [0.539, -0.77, -0.342]); o = np.array([-44.0, 4.0, -303.0])
    F("placa_coronoide", uln, "bone.ulna.R", R, o, None, (2, 2), dist("placa_coronoide", B24), "placa_no_coronoide", arco=1.5)
    # rádio proximal: face lateral (zona segura)
    zt = rad.bounds[1][2]; ca = sec(rad, zt - 6); ca = (ca.min(0) + ca.max(0)) / 2; co = sec(rad, zt - 22); co = (co.min(0) + co.max(0)) / 2; ex = ca - co; ex /= np.linalg.norm(ex)
    R = quadro(-ex, [-1, .25, 0])
    F("placa_cabeca_radio_colo_2f", rad, "bone.radius.R", R, ca - ex * 1.5, None, (5, 2), dist("placa_cabeca_radio_colo_2f", B24) + [(3, B24, "bi"), (4, B24, "bi")], "placa_no_colo_do_radio")
    F("placa_cabeca_radio_borda_3f", rad, "bone.radius.R", R, ca + ex * 1.0, None, (5, 2), dist("placa_cabeca_radio_borda_3f", B24) + [(5, B24, "bi"), (7, B24, "bi")], "placa_na_borda_da_cabeca_do_radio")
    # prótese: eixo do colo, concavidade na altura da nativa
    L = rad.ray.intersects_location([ca + ex * 30], [-ex])[0]; topo = L[np.argmax((L - ca) @ ex)]; y = np.cross(ex, [1, 0, 0]); y /= np.linalg.norm(y); M = np.c_[np.cross(y, ex), y, ex]; w = (rad.vertices - ca) @ ex > -4; r = np.linalg.norm(np.cross(rad.vertices[w] - ca, ex), axis=1).max()
    print("cabeça do rádio do atlas: diâmetro", round(2 * r, 1), "topo", topo.round(1))
    for d in (20, 22, 24): e[f"protese_cabeca_radio_{d}"] = [dict(osso="bone.radius.R", regiao="01_membro_superior", matriz_mm=M4(M, topo), corte_z_mm=round(1.95 - (9.0 + (d - 20) * .25) - 2.0, 2))]
    json.dump(e, open(E, "w", encoding="utf-8"), indent=1, ensure_ascii=False)


if __name__ == "__main__":
    main()
