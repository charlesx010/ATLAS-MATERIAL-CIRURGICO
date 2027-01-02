"""Posições cirúrgicas, só na cena: quadril em adução e joelho fletido. Rodar depois de encaixar_kit.py.
Uso: python posicoes.py <pasta com os ossos .npz>
O osso operado fica parado e os vizinhos giram em volta dele; assim as montagens continuam valendo sem mudança."""
import json, os, sys
import numpy as np, trimesh
from scipy.optimize import least_squares, minimize
from scipy.spatial.transform import Rotation
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from encaixar_anatomicas import RAIZ, M4
from encaixar_hastes import fechado

ADUCAO, FLEXAO_QUADRIL, FLEXAO_JOELHO = 15.0, 15.0, 100.0
PERNA = ["tibia", "fibula", "patella", "talus", "calcaneus", "navicular", "cuboid", "cuneiform", "metatarsal", "phalanx", "sesamoid"]


def em_volta(c, R): return np.r_[np.c_[R, c - R @ c], [[0, 0, 0, 1]]]
def mover(m, T): k = m.copy(); k.apply_transform(T); return k
def sd(m, p): return -trimesh.proximity.signed_distance(m, p)                        # positivo fora do osso


def vao(a, b, n=1500):
    """Menor distância entre dois ossos (negativa quando se cruzam)."""
    r = np.random.default_rng(1); A = a.vertices[r.permutation(len(a.vertices))[:n]]; return float(sd(b, A).min())


def main():
    pasta = sys.argv[1]; E = os.path.join(RAIZ, "catalogo/encaixes.json"); e = json.load(open(E, encoding="utf-8")); B = {n: fechado(pasta, n) for n in ("femur", "tibia", "fibula", "patella", "hip_bone", "hip_contra", "sacrum")}; F, TB = B["femur"], B["tibia"]; mont = e["_montagens"]
    malha = lambda i, so=None: np.vstack([np.load(os.path.join(RAIZ, "build/web", i["peca"], f))["v"] for f in sorted(os.listdir(os.path.join(RAIZ, "build/web", i["peca"]))) if f.endswith(".npz")]) @ np.array(i["matriz_mm"])[:3, :3].T + np.array(i["matriz_mm"])[:3, 3]
    # ------------------------------------------------------ quadril: a bacia gira em volta da cabeça do fêmur
    v = F.vertices; cab = v[(v[:, 0] > 3) & (v[:, 2] > -18)]; c = np.linalg.lstsq(np.c_[2 * cab, np.ones(len(cab))], (cab ** 2).sum(1), rcond=None)[0][:3]; neutro = vao(B["hip_bone"], F)
    usados = {i["peca"]: i for k in mont if k.startswith("cefalomedular_passo") for i in mont[k] if "trajeto" not in i and i["peca"] not in ("haste_cefalomedular_curta_240", "lamina_cefalomedular_10p3x90")}
    for ad, fl in ((0, 0), (10, 0), (15, 0), (20, 0), (15, 15), (20, 15)):
        R = Rotation.from_euler("y", ad, degrees=True) * Rotation.from_euler("x", fl, degrees=True)              # adução do fêmur = bacia gira para o outro lado
        h = mover(B["hip_bone"], em_volta(c, R.as_matrix())); m = min((round(float(sd(h, malha(i)[::3]).min()), 1), p) for p, i in usados.items()); print(f"quadril adução {ad} flexão {fl}: instrumental ao ilíaco {m}; fêmur ao ilíaco {vao(h, F):.1f} (neutro {neutro:.1f})", flush=True)
    # ------------------------------------------------------ joelho: eixo dos côndilos posteriores
    zc = v[:, 2].min(); con = v[(v[:, 2] < zc + 45)]; lados = []
    for s in (-1, 1):
        k = con[(con[:, 0] - np.median(con[:, 0])) * s > 8]; k = k[k[:, 1] > np.percentile(k[:, 1], 70)]; f = least_squares(lambda p: np.linalg.norm(k - p[:3], axis=1) - p[3], [*(k.mean(0) - [0, 15, 0]), 20], loss="soft_l1"); lados.append(f.x); print("côndilo", s, f.x.round(1), "erro", round(float(np.abs(f.fun).mean()), 2))
    a, b = (l[:3] for l in lados); ex = (b - a) / np.linalg.norm(b - a); ex = ex if ex[0] > 0 else -ex; m0 = (a + b) / 2; n0 = vao(F, TB); print("eixo", ex.round(3), "centro", m0.round(1), "vão femorotibial em extensão", round(n0, 1))
    PT = B["patella"]; tub = max((p for p in TB.vertices if -482 < p[2] < -474), key=lambda p: -p[1]); polo = PT.vertices[PT.vertices[:, 2].argmin()]; lig = float(np.linalg.norm(polo - tub)); pf0 = vao(PT, F); print("ligamento patelar", round(lig, 1), "vão patelofemoral em extensão", round(pf0, 1))
    tib = {i["peca"]: i for k in mont if k.startswith("tibia_passo") for i in mont[k] if "trajeto" not in i and not i["peca"].startswith("haste_tibial")}; T0 = np.array(mont["haste_na_tibia"][0]["matriz_mm"])
    ferr = np.vstack([malha(tib[n])[::2] for n in ('iniciador_curvo_10', 'guia_insercao_tibial', 'parafuso_conexao_tibial')]); ferr = ferr[np.linalg.norm(ferr - tub, axis=1) < 110]; r = np.random.default_rng(0); ip = r.permutation(len(PT.vertices))[:700]
    def joelho(ang):
        G = Rotation.from_rotvec(-ex * np.radians(ang)).as_matrix(); T = em_volta(m0, G); f = mover(F, T)                             # o fêmur gira; depois desliza até o vão da extensão
        for _ in range(8):
            g = vao(f, TB, 4000)
            if abs(g - max(n0, 1.0)) < .15: break
            D = np.eye(4); D[2, 3] = max(n0, 1.0) - g; T = D @ T; f = mover(F, T)
        cF = T[:3, :3] @ m0 + T[:3, 3]; Gp = Rotation.from_rotvec(-ex * np.radians(ang * .33)).as_matrix(); cp = PT.centroid; V = PT.vertices[ip]; al = cF + T[:3, :3] @ (cp - m0)
        def pose(p): R = Rotation.from_rotvec(ex * p[0]).as_matrix() @ Gp; return R, p[1:]
        def custo(p):
            R, t = pose(p); q = R @ (polo - cp) + t; d = sd(f, (V - cp) @ R.T + t); return 4 * (np.linalg.norm(q - tub) - lig) ** 2 + 20 * (d.min() - max(pf0, 1.5)) ** 2 + 6 * np.minimum(0, d - 1).sum() ** 2 / 50 + .5 * (np.sort(d)[:60].mean() - 3.5) ** 2 + .02 * (t[0] - al[0]) ** 2 + 8 * min(0, sd(PT, (ferr[::6] - t) @ R + cp).min() - 2) ** 2 + 30 * p[0] ** 2
        d0 = Rotation.from_rotvec(-ex * np.radians(ang * .12)).as_matrix() @ np.array([0, -8.0, lig + 20]); z = min((minimize(custo, [0, *(tub + d0 + [dx, dy, 0])], method="Nelder-Mead", options=dict(maxiter=700, initial_simplex=None)) for dx, dy in ((-8, -6), (-14, -4), (-20, 4))), key=lambda k: k.fun); R, t = pose(z.x); TP = np.r_[np.c_[R, t - R @ cp], [[0, 0, 0, 1]]]; return T, TP, z.fun
    for ang in ((FLEXAO_JOELHO,) if "--gravar" in sys.argv else (80, 90, 100)):
        T, TP, cu = joelho(ang); f, p = mover(F, T), mover(PT, TP); print(f"joelho {ang}: custo patela {cu:.1f}; ligamento {np.linalg.norm(p.vertices[PT.vertices[:, 2].argmin()] - tub):.1f}; patela-fêmur {vao(p, f):.1f}; fêmur-tíbia {vao(f, TB):.1f};", {n: (round(float(sd(f, malha(i)[::3]).min()), 1), round(float(sd(p, malha(i)[::3]).min()), 1)) for n, i in tib.items()}, flush=True)
    if "--gravar" not in sys.argv: return
    R = (Rotation.from_euler("y", ADUCAO, degrees=True) * Rotation.from_euler("x", FLEXAO_QUADRIL, degrees=True)).as_matrix(); ps = e.setdefault("_poses", {})
    ps["quadril_em_aducao"] = [dict(ossos=["hip_bone", "contra", "sacrum"], matriz_mm=em_volta(c, R).round(5).tolist())]
    ps["joelho_fletido"] = [dict(ossos=["femur"], matriz_mm=T.round(5).tolist()), dict(ossos=["patella"], matriz_mm=TP.round(5).tolist())]
    desl = TP[:3, :3] @ PT.centroid + TP[:3, 3] - (T[:3, :3] @ PT.centroid + T[:3, 3]); print("patela deslocada no eixo lateral", round(float(desl[0]), 1))
    json.dump(e, open(E, "w", encoding="utf-8"), indent=1, ensure_ascii=False) if "--gravar" in sys.argv else None


if __name__ == "__main__":
    main()
