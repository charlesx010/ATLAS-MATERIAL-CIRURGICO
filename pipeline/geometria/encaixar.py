"""Mede e calcula o encaixe de peças nos ossos do atlas. Entrada: pasta com <osso>.npz (v em mm, t).
Uso: encaixar.py <pasta_ossos>  -> imprime perfis e grava catalogo/encaixes.json"""
import json, os, sys
import numpy as np, trimesh
from scipy.optimize import minimize
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from nucleo import QUALIDADE
RAIZ = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))


def osso(pasta, n):
    d = np.load(os.path.join(pasta, n + ".npz")); m = trimesh.Trimesh(d["v"], d["t"], process=False); m.merge_vertices(); return m


def raio(m, o, d):
    p, r, _ = m.ray.intersects_location(np.atleast_2d(o), np.atleast_2d(d), multiple_hits=False)
    out = np.full(len(np.atleast_2d(o)), np.nan); O = np.atleast_2d(o)
    for q, k in zip(p, r): out[k] = np.linalg.norm(q - O[k])
    return out


def quadro_umero(m, az=5.0, z0=11.6, comp=90.0):
    """Eixo X = distal ao longo da face lateral; Z = para fora do osso."""
    a = np.radians(az); fora = np.array([-np.cos(a), -np.sin(a), 0])
    zs = np.linspace(z0 - comp, z0 - comp * .6, 12)
    sup = []
    for z in zs:
        v = m.section([0, 0, 1], [0, 0, z]).vertices; ce = (v.min(0) + v.max(0)) / 2
        o = ce + fora * 80; sup.append(o - fora * raio(m, o, -fora)[0])
    sup = np.array(sup); ex = np.polyfit(zs, sup, 1)          # linha da diáfise
    ex_dir = -ex[0] / np.linalg.norm(ex[0])
    ez = fora - ex_dir * (fora @ ex_dir); ez /= np.linalg.norm(ez)
    ey = np.cross(ez, ex_dir); org = ex[0] * z0 + ex[1]
    return np.c_[ex_dir, ey, ez], org


def main():
    pasta = sys.argv[1]; enc = {}
    h = osso(pasta, "humerus")
    R, o = quadro_umero(h)
    xs = np.array([0, 4, 8, 12, 16, 20, 24, 28, 32, 37, 42, 48, 54, 62, 70, 80, 90.])
    ys = np.array([-9, -6, -3, 0, 3, 6, 9.])
    G = np.array([[x, y, 60.0] for x in xs for y in ys]); W = o + G @ R.T
    alt = (60 - raio(h, W, np.tile(-R[:, 2], (len(W), 1)))).reshape(len(xs), len(ys))
    np.set_printoptions(precision=1, suppress=True, linewidth=150)
    print("altura do osso no referencial da placa (linhas x, colunas y=-9..9)\n", np.c_[xs, alt])
    import trauma
    def folgas(dz):
        from scipy.interpolate import PchipInterpolator
        g = []
        for i, x in enumerate(xs):
            hw = np.interp(x, [0, 8, 17, 34, 54], [5, 8, 10, 7, 5.5]); r = np.interp(x, trauma.UMERO_X, trauma.UMERO_RAIO) + 1.5
            for j, y in enumerate(ys):
                if abs(y) < hw and np.isfinite(alt[i, j]): g.append(float(trauma._umero_z(x)) + np.sqrt(r * r - y * y) - r + dz - alt[i, j])
        return np.array(g)
    g = folgas(0); dz = -g.min() + .1; g = folgas(dz)
    print(f"placa: folga média {g.mean():.2f} mm, máx {g.max():.2f}, mín {g.min():.2f}")
    T = np.eye(4); T[:3, :3] = R; T[:3, 3] = o + R[:, 2] * dz
    # altura clínica: 8 mm (manual PHILOS: pelo menos 8; AO: 5 a 8) distal ao topo do tubérculo maior (crista lateral: x < -14, perto do plano da placa)
    V = h.vertices; tub = float(V[(V[:, 0] < -14) & (V[:, 2] > -60)][:, 2].max())
    P = np.load(os.path.join(RAIZ, "build/hi/placa_umero_proximal_3f/placa.npz"))["v"] @ T[:3, :3].T + T[:3, 3]
    abaixo = tub - float(P[:, 2].max()); print(f"topo da placa {abaixo:.1f} mm abaixo do topo do tubérculo maior")
    enc["placa_umero_proximal_3f"] = [dict(distancia_tuberculo_maior_mm=round(abaixo, 1), **dict(osso="bone.humerus.R", regiao="01_membro_superior", matriz_mm=T.round(4).tolist(),
                                          folga_media_mm=round(float(g.mean()), 2), folga_max_mm=round(float(g.max()), 2), folga_min_mm=round(float(g.min()), 2)))]
    # comprimento dos parafusos: até a cortical oposta (diáfise, bicortical) ou 5 mm antes do fim do osso (cabeça)
    trauma.placa_umero_proximal(QUALIDADE["web"]); itens, saidas = [], []
    for k, (p, n) in enumerate(trauma.placa_umero_proximal.eixos):
        p, n = T[:3, :3] @ np.array(p) + T[:3, 3], T[:3, :3] @ np.array(n)
        if k >= 9: p = p + T[:3, :3] @ np.array([-2.0, 0, 0])      # lado roscado do furo combinado
        q, _, _ = h.ray.intersects_location([p + n * .01], [-n], multiple_hits=True)
        ds = sorted(float((p - a) @ n) for a in q)
        ds = [d for i, d in enumerate(ds) if i == 0 or d - ds[i - 1] > .05]
        fundo = ds[1]                                              # primeira saída do osso (nunca a última)
        saidas.append(round(fundo, 1))
        L = 2 * np.ceil(fundo / 2) if k >= 9 else 2 * np.floor((fundo - 5) / 2)   # medidas pares
        L = int(min(60, max(14, L)))
        u = np.cross([0, 1., 0], n); u /= np.linalg.norm(u); M = np.eye(4); M[:3, :3] = np.c_[u, np.cross(n, u), n]; M[:3, 3] = p
        itens.append(dict(peca=f"parafuso_bloqueado_3p5x{L}", local="diafise" if k >= 9 else "cabeca", folga_ponta_mm=round(fundo - L, 1), matriz_mm=M.round(4).tolist()))
    print("parafusos:", [i["peca"].split("x")[-1] for i in itens], 'saída da cortical a', saidas)
    enc["_montagens"] = {"osteossintese_umero_proximal": [dict(peca="placa_umero_proximal_3f", matriz_mm=T.round(4).tolist())] + itens}
    # haste cefalomedular no fêmur
    f = osso(pasta, "femur")
    zs = np.arange(-120, -230, -10.); ce = []
    for z in zs:
        v = f.section([0, 0, 1], [0, 0, z]).vertices; ce.append((v.min(0) + v.max(0)) / 2)
    co = np.polyfit(zs, np.array(ce), 1); dist = -co[0] / np.linalg.norm(co[0])
    trauma.haste_cefalomedular(QUALIDADE["web"]); inf = trauma.haste_cefalomedular.info
    ed, el = np.array(inf["e_dist"]), np.array(inf["e_lam"])
    V = f.vertices; cab = V[(V[:, 0] > 3) & (V[:, 2] > -18)]
    A = np.c_[2 * cab, np.ones(len(cab))]; s = np.linalg.lstsq(A, (cab ** 2).sum(1), rcond=None)[0]; centro = s[:3]
    # ponto da haste distal (referência local) sobre a linha do canal; giro e profundidade livres
    d = np.load(os.path.join(RAIZ, "build/web/haste_cefalomedular_curta_240/haste.npz"))["v"]
    dl = d[d[:, 2] < -110]; pl = dl.mean(0)
    e1 = np.array([1., 0, 0]) - dist * dist[0]; e1 /= np.linalg.norm(e1); e2 = np.cross(dist, e1)
    l1 = np.array([1., 0, 0]) - ed * ed[0]; l1 /= np.linalg.norm(l1); l2 = np.cross(ed, l1)
    def pose(p):
        c, s_ = np.cos(p[0]), np.sin(p[0]); Rm = np.c_[e1 * c + e2 * s_, e2 * c - e1 * s_, dist] @ np.c_[l1, l2, ed].T
        alvo = co[0] * p[1] + co[1]; return Rm, alvo - Rm @ pl
    def erro(p):
        Rm, t = pose(p); w = (centro - np.array([0, 0, 2.5])) - t; e = Rm @ el; return np.linalg.norm(w - e * (w @ e))
    b = min((minimize(erro, [a, z], method="Nelder-Mead") for a in (-.3, 0, .3) for z in (-170, -150)), key=lambda r: r.fun)
    Rm, t = pose(b.x); T = np.eye(4); T[:3, :3] = Rm; T[:3, 3] = t
    # refino com 6 graus de liberdade: corpo da haste todo dentro do osso, lâmina no alvo
    from scipy.interpolate import RegularGridInterpolator
    from scipy.spatial.transform import Rotation
    dens = lambda p: trimesh.proximity.signed_distance(f, p)
    ax = [np.arange(-75, 35, 3.), np.arange(-30, 42, 3.), np.arange(-260, 30, 5.)]
    grade = np.stack(np.meshgrid(*ax, indexing="ij"), -1)
    sd = RegularGridInterpolator(ax, dens(grade.reshape(-1, 3)).reshape(grade.shape[:3]), bounds_error=False, fill_value=-10)
    am = d[np.random.default_rng(0).choice(len(d), 500, replace=False)]
    Rm0, t0, alvo = Rm, t, centro - np.array([0, 0, 2.5])
    def pose6(p): return Rotation.from_rotvec(p[:3] / 50).as_matrix() @ Rm0, t0 + p[3:]
    def custo(p):
        Rm, t = pose6(p); P = am @ Rm.T + t; x = sd(P[P[:, 2] < -22]); e = Rm @ el; w = alvo - t
        return 60 * (np.maximum(0, 5 - x) ** 2).mean() + np.sum((w - e * (w @ e)) ** 2) + .5 * (w @ e - 44) ** 2 + .05 * ((Rm @ [0, 0, 36] + t)[2] - 5) ** 2
    b = min((minimize(custo, p0, method="Powell", options=dict(maxiter=40)) for p0 in ([0, 0, 0, 0, 5, 0], [5, 0, 5, 0, 8, 0], [-5, 0, -5, 0, 8, 0])), key=lambda r: r.fun)
    Rm, t = pose6(b.x); T = np.eye(4); T[:3, :3] = Rm; T[:3, 3] = t
    P = d @ Rm.T + t; parede = float(dens(P[P[:, 2] < -22]).min())
    e = Rm @ el; w = alvo - t; erro_lam = float(np.linalg.norm(w - e * (w @ e)))
    prof = (centro - t) @ (Rm @ el)
    rcab = np.sqrt(s[3] + centro @ centro)
    print(f"haste: centro da cabeça {centro.round(1)} raio {rcab:.1f}; lâmina passa a {erro_lam:.2f} mm do alvo; haste a {parede:.1f} mm ou mais da superfície do osso; ponta ideal a {prof + rcab - 10:.0f} mm da origem; lateral do osso:")
    o_lat = t - Rm @ el * 80; dl_ = 80 - raio(f, o_lat, Rm @ el)[0]; print("  saída lateral a", round(float(dl_), 1), "mm da origem ao longo da lâmina; topo da haste em z =", (Rm @ [0, 0, 36] + t).round(1), "topo do trocanter z =", V[V[:, 0] < -35][:, 2].max().round(1))
    enc["haste_cefalomedular_curta_240"] = [dict(osso="bone.femur.R", regiao="02_membro_inferior", matriz_mm=T.round(4).tolist(), distancia_lamina_alvo_mm=round(erro_lam, 2), folga_haste_superficie_mm=round(parede, 1))]
    json.dump(enc, open(os.path.join(RAIZ, "catalogo/encaixes.json"), "w"), indent=1, ensure_ascii=False)


main()
