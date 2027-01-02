"""Assenta placas retas no osso do atlas e escolhe os parafusos. Uso: python encaixar_placas.py <pasta com fibula.npz e femur.npz>"""
import json, os, sys
import numpy as np, trimesh
from scipy.optimize import minimize
from scipy.spatial.transform import Rotation
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import placas
RAIZ = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))


def osso(pasta, n):
    d = np.load(os.path.join(pasta, n + ".npz")); m = trimesh.Trimesh(d["v"], d["t"]); m.merge_vertices(); return m


def assentar(m, pid, centro, ez, ex, larg, comp, limite=15):
    """Giro e deslocamento lateral livres; a placa desce até o primeiro contato (folga mínima de 0,1 mm)."""
    R0 = np.c_[ex, np.cross(ez, ex), ez]
    v = np.load(f"{RAIZ}/build/web/{pid}/placa.npz")["v"]
    g = np.stack(np.meshgrid(np.linspace(-comp / 2 + 3, comp / 2 - 3, 27), np.linspace(-larg / 2 + .6, larg / 2 - .6, 5)), -1).reshape(-1, 2)
    fundo = np.array([v[np.hypot(v[:, 0] - x, v[:, 1] - y) < 2.2][:, 2].min(initial=9) for x, y in g]); ok = fundo < 5; g, fundo = g[ok], fundo[ok]
    def folgas(p, g=g, fundo=fundo):
        R = R0 @ Rotation.from_euler("xyz", p[:3], degrees=True).as_matrix(); o = centro + R0[:, 1] * p[3]
        A = o + g[:, :1] * R[:, 0] + g[:, 1:] * R[:, 1] + 40 * R[:, 2]
        L, i, _ = m.ray.intersects_location(A, np.tile(-R[:, 2], (len(A), 1)), multiple_hits=False)
        h = np.full(len(A), np.nan); h[i] = 40 - np.einsum("ij,j->i", A[i] - L, R[:, 2]); return h - fundo, R, o      # altura do osso em relação à face óssea
    zs = np.linspace(centro[2] - comp * .45, centro[2] + comp * .45, 7); eixo = []
    for z in zs:                                                        # linha central do osso: os parafusos têm de passar por ela
        s = m.section([0, 0, 1], [0, 0, z]).vertices; eixo.append((s.min(0) + s.max(0)) / 2)
    eixo = np.array(eixo)
    def custo(p):
        h, R, o = folgas(p); f = np.isfinite(h)
        if f.mean() < .75: return 50 + 50 * (1 - f.mean())
        return (np.nanmax(h) - h[f]).mean() + .004 * np.sum(np.maximum(0, np.abs(p[:3]) - limite) ** 2) + 6 * (1 - f.mean()) + .12 * ((((eixo - o) @ R[:, 1])) ** 2).mean()
    b = min((minimize(custo, [a, 0, 0, d], method="Nelder-Mead", options=dict(maxiter=130, initial_simplex=np.array([a, 0, 0, d]) + np.vstack([np.zeros(4), np.diag([8, 3, 4, 3])]))) for a in (-10, 10) for d in (0,)), key=lambda r: r.fun)
    h, R, o = folgas(b.x); t = o + R[:, 2] * (np.nanmax(h) + .1); gap = np.nanmax(h) + .1 - h
    # confere com todos os vértices da placa
    w = v @ R.T + t; s = trimesh.proximity.signed_distance(m, w[:: max(1, len(w) // 1500)]); entra = float(s.max())
    if entra > -.05: t = t + R[:, 2] * (entra + .1); gap += entra + .1
    return R, t, float(np.nanmean(gap)), float(np.nanmax(gap)), float(-trimesh.proximity.signed_distance(m, (v @ R.T + t)[:: max(1, len(w) // 1500)]).max())


def parafusos(m, pid, R, t, usar, tipo, comps, sobra=1.5, uni=()):
    """usar = índices dos furos. Bicortical com 1 a 2 mm de sobra; uni = furos unicorticais."""
    out = []
    for i in usar:
        x, y, z, _ = placas.furos(pid)[i]; o = t + R @ [x, y, z]
        L = m.ray.intersects_location([o], [-R[:, 2]])[0]; d = np.sort((o - L) @ R[:, 2]); saida = d[-1]; alvo = saida - 4 if i in uni else saida + sobra
        meio = o - R[:, 2] * d[[0, -1]].mean(); margem = float(trimesh.proximity.signed_distance(m, [meio])[0])
        c = [k for k in comps if (k <= alvo if i in uni else k >= saida + .5)]; k = max(c) if i in uni else min(c)
        M = np.eye(4); M[:3, :3] = R; M[:3, 3] = o
        out.append(dict(peca=f"parafuso_{tipo}x{k}", local="unicortical" if i in uni else "bicortical", margem_lateral_mm=round(margem, 1), sobra_ponta_mm=round(float(k - saida), 1), matriz_mm=M.round(4).tolist()))
    return out


def main():
    a = os.path.join(RAIZ, "catalogo/encaixes.json"); e = json.load(open(a)); pasta = sys.argv[1]; par = range(10, 61, 2)
    f = osso(pasta, "fibula"); z0 = f.bounds[0][2]; zc = z0 + 12 + 73 / 2
    s = f.section([0, 0, 1], [0, 0, zc]).vertices; c = (s.min(0) + s.max(0)) / 2; zs = [z0 + 20, z0 + 78]
    ce = [(lambda v: (v.min(0) + v.max(0)) / 2)(f.section([0, 0, 1], [0, 0, z]).vertices) for z in zs]
    ex = ce[1] - ce[0]; ex /= np.linalg.norm(ex); ez = np.array([-1., 0, 0]); ez -= ex * (ez @ ex); ez /= np.linalg.norm(ez)
    pid = "placa_terco_tubo_3p5_6f"; R, t, me, mx, mi = assentar(f, pid, c, ez, ex, 9, 73); print("fíbula", round(me, 2), round(mx, 2), round(mi, 2))
    M = np.eye(4); M[:3, :3], M[:3, 3] = R, t
    e[pid] = [dict(osso="bone.fibula.R", regiao="02_membro_inferior", matriz_mm=M.round(4).tolist(), folga_media_mm=round(me, 2), folga_max_mm=round(mx, 2), folga_min_mm=round(mi, 2))]
    it = parafusos(f, pid, R, t, [0, 1, 3, 4, 5], "cortical_3p5", par, uni=(0, 1)); print([(i["peca"][-5:], i["sobra_ponta_mm"], i["margem_lateral_mm"]) for i in it])
    e["_montagens"]["terco_de_tubo_na_fibula"] = [dict(peca=pid, matriz_mm=M.round(4).tolist())] + it
    f = osso(pasta, "femur"); zc = -215.; ce = [(lambda v: (v.min(0) + v.max(0)) / 2)(f.section([0, 0, 1], [0, 0, z]).vertices) for z in (zc - 120, zc, zc + 120)]
    ex = ce[2] - ce[0]; ex /= np.linalg.norm(ex); ez = np.array([-1., 0, 0]); ez -= ex * (ez @ ex); ez /= np.linalg.norm(ez)
    pid = "placa_bloqueada_4p5_larga_14f"; R, t, me, mx, mi = assentar(f, pid, ce[1], ez, ex, 17.5, 260, 20); print("fêmur", round(me, 2), round(mx, 2), round(mi, 2))
    M = np.eye(4); M[:3, :3], M[:3, 3] = R, t
    e[pid] = [dict(osso="bone.femur.R", regiao="02_membro_inferior", matriz_mm=M.round(4).tolist(), folga_media_mm=round(me, 2), folga_max_mm=round(mx, 2), folga_min_mm=round(mi, 2))]
    it = parafusos(f, pid, R, t, [0, 1, 3, 10, 12, 13], "bloqueado_5p0", par); print([(i["peca"][-5:], i["sobra_ponta_mm"], i["margem_lateral_mm"]) for i in it])
    e["_montagens"]["placa_ponte_no_femur"] = [dict(peca=pid, matriz_mm=M.round(4).tolist())] + it
    json.dump(e, open(a, "w"), indent=1, ensure_ascii=False)


if __name__ == "__main__":
    main()
