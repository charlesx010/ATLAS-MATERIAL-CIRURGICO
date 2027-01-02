"""Molda a placa de osteotomia na tíbia com a cunha medial aberta. Rodar depois de encaixar_corte.py (usa `_cortes`).
Uso: python encaixar_cunha.py <pasta npz> [graus] [inclinar]
Abre a tíbia com a mesma conta de materiais_loader.abrir_cunha: proximal gira na dobradiça, distal parada."""
import json, os, sys
import numpy as np, trimesh
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import joelho
from encaixar_anatomicas import RAIZ, osso, quadro, conferir
from encaixar_joelho import B50, esse, exato
from encaixar_ombro import encaixe
PID, CHAVE, NOME = "placa_osteotomia_tibia_cunha10", "osteotomia_da_tibia_com_cunha_aberta", "osteotomia_medial_da_tibia"


def plano(e):
    c = e["_cortes"][NOME]; H, d, a = (np.array(c[k], float) for k in ("dobradica_mm", "direcao", "eixo")); d /= np.linalg.norm(d); n = np.cross(d, a); n /= np.linalg.norm(n); n = n if n[2] > 0 else -n; return c, H, d, np.cross(n, d), n


def girar(H, a, t): K = np.array([[0, -a[2], a[1]], [a[2], 0, -a[0]], [-a[1], a[0], 0]]); R = np.eye(3) + np.sin(t) * K + (1 - np.cos(t)) * K @ K; return lambda p: H + (p - H) @ R.T


def abrir(m, e, graus):
    c, H, d, a, n = plano(e); v, f = m.vertices, m.faces
    for _ in range(4):                                                    # refina só a faixa do corte
        h = (v - H) @ n; p = np.abs(h[f]).min(1) < 2; p |= np.sign(h[f]).ptp(1) > 0 if hasattr(np.ndarray, "ptp") else np.ptp(np.sign(h[f]), 1) > 0; v, f = trimesh.remesh.subdivide(v, f, np.flatnonzero(p))
    v, f = trimesh.remesh.subdivide_to_size(v, f, 6.0); v = np.asarray(v); t = np.radians(graus); G = girar(H, a, t)
    if (G(H + d) - H) @ n < 0: t = -t
    r = v - H; x, h = r @ d, r @ n; w = np.where(x < 0, np.maximum(.6, 7 * np.minimum(1, -x / 4)), .6); k = np.clip(.5 + h / (2 * w), 0, 1); k = k * k * (3 - 2 * k); o = v.copy()
    for i in np.flatnonzero(k > 0): o[i] = girar(H, a, t * k[i])(v[i])
    q = trimesh.Trimesh(o, f); q.merge_vertices(); return q, girar(H, a, t), girar(H, a, -t)


def main():
    pasta = sys.argv[1]; graus = next((float(x) for x in sys.argv[2:] if x.replace(".", "").isdigit()), 10.0); E = os.path.join(RAIZ, "catalogo/encaixes.json"); e = json.load(open(E, encoding="utf-8"))
    T, G, Gi = abrir(osso(pasta, "tibia"), e, graus); c, H, d, a, n = plano(e); fib = osso(pasta, "fibula"); ent = H + d * c["profundidade_mm"]; print("abertura na entrada", round(float(np.linalg.norm(G(ent) - ent)), 1))
    R = quadro([0, 0, -1], [.82, -.57, 0]); o = np.array([40.0, 15.0, -431.5]); ln = esse(R, (-427, -566), -446, -500, 24, 11, 10)
    R, o, v = encaixe(e, joelho.PECAS, PID, T, "bone.tibia.R", R, o, exato(R, o, ln), (7, 2), [(i, B50, joelho.INCL[PID][i][2]) for i in range(4)] + [(i, B50, "bi") for i in (4, 5, 6, 7)], CHAVE, lisa=True, raio=14, pares=range(8, 97, 2), regiao="02_membro_inferior", raso=7, arco=3)
    e[PID][0].update(cunha_graus=graus, folga_fibula_mm=round(conferir(fib, v, R, o), 1)); I = e["_montagens"][CHAVE]
    for k, i in enumerate(I[1:]):                                         # cada parafuso fica inteiro no seu fragmento
        M = np.array(i["matriz_mm"]); L = int(i["peca"].split("x")[-1]); p = M[:3, 3] - np.linspace(6, L, 30)[:, None] * M[:3, 2]; h = (Gi(p) - H) @ n if k < 4 else -(p - H) @ n; i["ao_corte_mm"] = round(float(h.min()) - 2.5, 1); print("  ", i["peca"], "ao corte", i["ao_corte_mm"], "margem", i["margem_lateral_mm"], "ponta", i["sobra_ponta_mm"])
    json.dump(e, open(E, "w", encoding="utf-8"), indent=1, ensure_ascii=False)
    if "inclinar" in sys.argv:
        from inclinar import inclinar
        print(inclinar(T, [(PID, joelho.D[PID], e[PID][0]["matriz_mm"], {0: (60, 5.0), 1: (60, 5.0), 2: (56, 5.0), 3: (56, 5.0)})], minimo=20, margem=2.5, folga=.8))


if __name__ == "__main__": main()
