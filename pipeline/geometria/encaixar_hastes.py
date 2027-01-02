"""Põe as hastes intramedulares dentro do canal e escolhe os parafusos. Rodar depois de encaixar_pelve.py.
Uso: python encaixar_hastes.py <pasta com os ossos .npz> [montagem ...]
O atlas não tem canal medular: a haste é centrada no osso, com folga mínima até a cortical externa."""
import json, os, sys
import numpy as np, trimesh
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import hastes
from scipy.interpolate import RegularGridInterpolator
from scipy.optimize import minimize
from scipy.spatial.transform import Rotation
from encaixar_anatomicas import RAIZ, M4, osso
C5, C4, C3, CR, LAM = "parafuso_bloqueio_haste_5p0", "parafuso_bloqueio_haste_4p0", "parafuso_bloqueio_haste_3p5", "parafuso_reconstrucao_6p5", "lamina_cefalomedular_10p3"
TAM = {C5: [26, 30, 34, 36, 40, 44, 48, 50, 52, 56, 60, *range(65, 121, 5)], C4: [20, 24, 28, 30, 32, 36, 40, 44, 48, 52, 56, 60], C3: [*range(12, 41, 2), 45, 50, 55, 60, 65], CR: list(range(65, 131, 5)), LAM: [85, 90, 95]}
ALT = {C5: 3.4, C4: 3.0, C3: 0.0, CR: 4.0, LAM: 1.0}; DIAM = {C5: 5.0, C4: 4.0, C3: 3.5, CR: 6.5, LAM: 10.3}


def fechado(pasta, n):
    m = osso(pasta, n)
    if not m.is_watertight: m.merge_vertices(digits_vertex=3); m.update_faces(m.nondegenerate_faces()); trimesh.repair.fill_holes(m); m = max(m.split(only_watertight=False), key=lambda k: len(k.faces))
    if m.volume < 0: m.invert()
    return m


def grade(m, caixa, passo=3.5):
    ax = [np.arange(a, b + passo, passo) for a, b in zip(*caixa)]; g = np.stack(np.meshgrid(*ax, indexing="ij"), -1)
    return RegularGridInterpolator(ax, trimesh.proximity.signed_distance(m, g.reshape(-1, 3)).reshape(g.shape[:3]), bounds_error=False, fill_value=-15)


def alinhar(pid, m, p0, p1, entra, folga=3.5, prof=1.0, alvo=None, giro0=0.0, giro_max=12, caixa=None, ignora=(0, 0), topo=None):
    """Procura a pose (6 graus de liberdade). p0, p1: por onde passam a ponta motora e a outra ponta. entra: mm iniciais sem exigência de folga. ignora: trecho que cruza articulações. topo: (ponto, tolerância) da entrada. alvo: (ponto, [furos]) para o parafuso da cabeça."""
    h = hastes.D[pid]; s, C, R = hastes.linha(h); k = slice(None, None, 6); s, C = s[k], C[k]; r = hastes.raio(h, s); cx = caixa or [np.minimum(p0, p1) - 32, np.maximum(p0, p1) + 32]; cx = [np.maximum(cx[0], m.bounds[0] - 6), np.minimum(cx[1], m.bounds[1] + 6)]; sd = grade(m, cx)
    a, b = C[-1] - C[0], np.subtract(p1, p0); R0 = Rotation.align_vectors([b / np.linalg.norm(b), [1, 0, 0]], [a / np.linalg.norm(a), [1, 0, 0]], weights=[100, 1])[0].as_matrix() @ Rotation.from_euler("z", giro0, degrees=True).as_matrix(); t0 = np.array(p0, float)
    def pose(p): return R0 @ Rotation.from_rotvec(p[:3] / 60).as_matrix(), t0 + p[3:]
    def custo(p):
        M, t = pose(p); X = C @ M.T + t; d = sd(X); w = (s > entra) & ~((s > ignora[0]) & (s < ignora[1])); f = 40 * (np.maximum(0, r[w] + folga - d[w]) ** 2).mean() + 6 * np.maximum(0, r[w] + 1.0 - d[w]).max() ** 2 + 3 * (d[0] - prof) ** 2 + .2 * np.maximum(0, 1.0 - d[~w][1:]).sum() ** 2 + (max(0, np.linalg.norm(t - topo[0]) - topo[1]) ** 2 if topo else 0)
        x = R0.T @ M[:, 0]; g = np.degrees(np.arctan2(x[1], x[0])); f += .5 * max(0, abs(g) - giro_max) ** 2 + .003 * g * g
        if alvo:
            fs = [hastes.furo(h, h["furos"][i]) for i in alvo[1]]; c = M @ np.mean([q[0][0] for q in fs], 0) + t; d_ = M @ fs[0][1]; v = alvo[0] - c; f += alvo[2] * np.sum((v - d_ * (v @ d_)) ** 2)
        return f
    melhor = None
    for g in (0, 8, -8):
        p = np.zeros(6); p[2] = np.radians(g) * 60
        for _ in range(3): z = minimize(custo, p, method="Powell", options=dict(maxiter=30, xtol=1e-3, ftol=1e-5)); p = z.x
        if melhor is None or z.fun < melhor.fun: melhor = z
    M, t = pose(melhor.x); X = C @ M.T + t; d = trimesh.proximity.signed_distance(m, X); w = (s > entra) & ~((s > ignora[0]) & (s < ignora[1])); x = R0.T @ M[:, 0]
    print(f"{pid}: custo {melhor.fun:.1f} | folga até a cortical externa {float((d[w] - r[w]).min()):.1f} mm em s={s[w][np.argmin(d[w] - r[w])]:.0f} | topo {t.round(0)} prof {d[0]:.1f} | fim {X[-1].round(0)} | giro {np.degrees(np.arctan2(x[1], x[0])):.0f}", flush=True)
    return M, t, float((d[w] - r[w]).min())


def parafusar(pid, m, M, t, lista, viz):
    """lista: (furo, tipo, modo[, posição no oblongo 0..1]). modo "bi" passa 1 a 5 mm da segunda cortical; número = ponta a tantos mm antes dela; ("fixo", L) entra no osso vizinho."""
    h = hastes.D[pid]; out, eixos = [], []
    for it in lista:
        i, tipo, modo = it[:3]; cs, d, _ = hastes.furo(h, h["furos"][i]); c = cs[0] if len(cs) == 1 else cs[0] + (cs[1] - cs[0]) * (it[3] if len(it) > 3 else .5); c, d = M @ c + t, M @ d
        x = m.ray.intersects_location([c - d * 200], [d])[0]; u = np.sort((x - c) @ d); perto, longe = u[-1], u[0]; a = ALT[tipo]; cab = perto + a - (1.0 if tipo == C3 else 0)
        L = next((k for k in TAM[tipo] if k >= cab - longe + .8), None) if modo == "bi" else modo[1] if isinstance(modo, tuple) else max([k for k in TAM[tipo] if k <= cab - longe - modo] or [TAM[tipo][0]])
        livre = lambda L: min([(round(-float(trimesh.proximity.signed_distance(z, c + d * (cab - np.linspace(0, L, 60))[:, None]).max()) - DIAM[tipo] / 2, 1), n) for n, z in viz.items() if not (isinstance(modo, tuple) and n == modo[2])] or [(99, "-")])
        while livre(L)[0] < .8 and L > TAM[tipo][0]: L = max(k for k in TAM[tipo] if k < L)
        O = c + d * cab; ex = np.cross([0, 0, 1], d); ex = ex / np.linalg.norm(ex) if np.linalg.norm(ex) > .1 else np.array([1, 0, 0]); q = O - d * np.linspace(0, L, 120)[:, None]; cruza = min([float(np.linalg.norm(q[:, None] - e_[0][None], axis=-1).min()) - (DIAM[tipo] + e_[1]) / 2 for e_ in eixos] or [99]); eixos.append((q, DIAM[tipo]))
        out.append(dict(peca=f"{tipo}x{L}", local="bloqueio", furo=i, passa_da_cortical_mm=round(float(L - (cab - longe)), 1), osso_vizinho_mm=livre(L)[0], outro_parafuso_mm=round(cruza, 1), matriz_mm=M4(np.c_[ex, np.cross(d, ex), d], O))); print("   ", i, tipo[9:], L, "passa", out[-1]["passa_da_cortical_mm"], "vizinho", livre(L), "outro parafuso", round(cruza, 1))
    return out


def main():
    pasta = sys.argv[1]; so = sys.argv[2:]; E = os.path.join(RAIZ, "catalogo/encaixes.json"); e = json.load(open(E, encoding="utf-8")); B = {n: fechado(pasta, n) for n in ("femur", "tibia", "fibula", "talus", "calcaneus", "navicular", "patella", "hip_bone", "humerus", "scapula", "ulna", "radius") if os.path.exists(os.path.join(pasta, n + ".npz"))}
    print({n: b.is_watertight for n, b in B.items() if not b.is_watertight}); v = B["femur"].vertices; cab = v[(v[:, 0] > 3) & (v[:, 2] > -18)]; cabeca = np.linalg.lstsq(np.c_[2 * cab, np.ones(len(cab))], (cab ** 2).sum(1), rcond=None)[0][:3]
    def montar(ch, pid, ns, regiao, kw, lista, viz, tampa="tampao_haste_0"):
        if so and ch not in so: return
        m = B[ns] if isinstance(ns, str) else trimesh.boolean.union([B[n] for n in ns], engine="manifold"); ns = [ns] if isinstance(ns, str) else list(ns); M, t, f = alinhar(pid, m, **kw)
        it = parafusar(pid, m, M, t, lista, {n: B[n] for n in viz if n in B}); u = hastes.D[pid]["sobe"]; outros = min([(round(float((-trimesh.proximity.signed_distance(B[n], hastes.linha(hastes.D[pid])[1][::8] @ M.T + t) - hastes.raio(hastes.D[pid], hastes.linha(hastes.D[pid])[0][::8])).min()), 1), n) for n in viz if n in B] or [(99, "-")]); print("    haste até", outros)
        if ch != "haste_femoral_em_modo_reconstrucao": e[pid] = [dict(osso=f"bone.{ns[0]}.R", regiao=regiao, matriz_mm=M4(M, t), folga_cortical_mm=round(f, 1), osso_vizinho_mais_perto=[outros[1], outros[0]])]
        s_, C_, R_ = hastes.linha(hastes.D[pid]); r_ = hastes.raio(hastes.D[pid], s_); k_ = [*range(0, len(s_) - 1, max(1, len(s_) // 60)), len(s_) - 1]; X_ = C_[k_] @ M.T + t; v_ = X_[0] - X_[1]; X_ = np.r_[[X_[0] + v_ / np.linalg.norm(v_) * 25], X_]      # eixo da fresa: 25 mm para fora da entrada até a ponta
        e.setdefault("_trajetos", {})[ch] = np.round(np.c_[X_, np.r_[r_[0], np.maximum(np.minimum.accumulate(r_[k_]), np.median(r_))]], 2).tolist()
        e["_montagens"][ch] = [dict(peca=pid, matriz_mm=M4(M, t))] + it + ([dict(peca=tampa, local="tampao", matriz_mm=M4(M if u < 0 else M @ np.diag([1, -1, -1.0]), t))] if tampa else [])
    MI, MS = "02_membro_inferior", "01_membro_superior"; bi = lambda fs, c=C5: [(i, c, "bi") for i in fs]
    fem = dict(p1=[-5, 6, -360], entra=40); vf = ("hip_bone", "tibia", "patella")
    montar("haste_femoral_trocanterica_no_femur", "haste_femoral_trocanterica_10x380", "femur", MI, dict(p0=[-46, 12, 18], **fem), [(0, C5, "bi"), *bi((5, 8))], vf)
    montar("haste_femoral_em_modo_reconstrucao", "haste_femoral_trocanterica_10x380", "femur", MI, dict(p0=[-46, 12, 18], alvo=(cabeca, [3, 4], .6), giro_max=25, **fem), [(3, CR, 7), (4, CR, 7), *bi((5, 8))], vf)
    montar("haste_femoral_piriforme_no_femur", "haste_femoral_piriforme_10x380", "femur", MI, dict(p0=[-36, 14, 8], **fem), [(1, C5, "bi", .5), *bi((2, 5, 8))], vf)
    montar("haste_cefalomedular_longa_no_femur", "haste_cefalomedular_longa_10x380", "femur", MI, dict(p0=[-46, 12, 18], alvo=(cabeca - [0, 0, 2.5], [0], .8), giro_max=25, **fem), [(0, LAM, 7), *bi((1, 2))], vf)
    montar("haste_retrograda_no_femur", "haste_femoral_retrograda_10x340", "femur", MI, dict(p0=[4, 14, -412], p1=[-28, 2, -75], entra=25, prof=2.5), bi((1, 2, 3, 5, 7, 9)), vf)
    montar("haste_retrograda_curta_no_femur", "haste_femoral_retrograda_curta_10x200", "femur", MI, dict(p0=[4, 14, -412], p1=[-14, 0, -220], entra=25, prof=2.5), bi((1, 2, 3, 4, 5)), vf)
    montar("haste_na_tibia", "haste_tibial_10x315", "tibia", MI, dict(p0=[6, 2, -438], p1=[8, 33, -755], entra=40, topo=([6, 1, -438], 3)), [(0, C5, 1), (1, C5, 1), *bi((3, 4, 5, 6))], ("fibula", "femur", "talus", "patella"))
    montar("haste_de_artrodese_no_tornozelo", "haste_artrodese_tornozelo_10x200", ("tibia", "talus", "calcaneus"), MI, dict(p0=[4, 42, -842], p1=[5, 27, -645], entra=12, folga=3, giro_max=8, ignora=(24, 70)), [(0, C5, 4), (1, C5, "bi", .5), (2, C5, 15), (3, C5, "bi", .5), *bi((4, 5))], ("fibula", "navicular", "femur"), None)
    montar("haste_umeral_curta_no_umero", "haste_umeral_curta_8x150", "humerus", MS, dict(p0=[-9, 2, 20], p1=[-31, 7, -128], entra=12, giro_max=10), [(0, C4, 5), (1, C4, 5), (2, C4, 5), (3, C4, 5), *bi((5, 7), C4)], ("scapula", "ulna"), "tampao_haste_umeral_0")
    montar("haste_umeral_longa_no_umero", "haste_umeral_longa_8x255", "humerus", MS, dict(p0=[-9, 2, 20], p1=[-45, 17, -232], entra=12, giro_max=10), [(1, C4, 5), (2, C4, 5), (3, C4, 5), *bi((7, 10), C4)], ("scapula", "ulna"), "tampao_haste_umeral_0")
    montar("haste_na_fibula", "haste_fibula_3p0x145", "fibula", MI, dict(p0=[-15, 41, -802], p1=[-20, 44, -658], entra=6, folga=2, prof=.5, giro0=-20, giro_max=6), [(0, C3, "bi"), (1, C3, "bi"), (2, C3, ("fixo", 40, "tibia")), (3, C3, ("fixo", 40, "tibia"))], ("tibia", "talus", "calcaneus"), None)
    montar("haste_na_ulna", "haste_ulna_3p6x230", "ulna", MS, dict(p0=[-46, 32, -272], p1=[-78, -36, -500], entra=6, folga=1.5, prof=.5, giro_max=25), [(0, C3, 3), *bi((1, 2, 3, 4), C3)], ("humerus", "radius"), None)
    json.dump(e, open(E, "w", encoding="utf-8"), indent=1, ensure_ascii=False)


if __name__ == "__main__":
    main()
