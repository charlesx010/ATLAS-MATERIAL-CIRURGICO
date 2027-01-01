"""Mede no osso do atlas os caminhos da banda de tensão (patela) e do botão de sindesmose (tíbia e fíbula).
Uso: python encaixar_fios.py <pasta com patella.npz, tibia.npz, fibula.npz>. Rodar depois de encaixar.py."""
import json, os, sys
import numpy as np, trimesh
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fios import densificar
RAIZ = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
D_K, D_C = 1.6, 1.25


def osso(pasta, n):
    d = np.load(os.path.join(pasta, n + ".npz")); m = trimesh.Trimesh(d["v"], d["t"]); m.merge_vertices(); return m


def patela(pasta):
    p = osso(pasta, "patella"); cen = p.bounds.mean(0); p.apply_translation(-cen)
    # o osso é exibido com subdivisão suave; a medida usa a mesma superfície
    p = trimesh.Trimesh(*trimesh.remesh.subdivide_loop(p.vertices, p.faces, 2))
    sd = lambda q: trimesh.proximity.signed_distance(p, q)                     # positivo dentro
    def corda(x, y):
        q = p.ray.intersects_location([[x, y, -99.]], [[0, 0, 1.]])[0]
        return (q[:, 2].min(), q[:, 2].max()) if len(q) else (0, 0)
    # par de fios paralelos, 14 a 18 mm entre eles, com a menor das duas cordas a maior possível
    best = max(((min(np.diff(corda(x, y))[0], np.diff(corda(x + w, y))[0]) - .6 * abs(y - yc), x, y, w)
                for w in (14, 16, 18) for x in np.arange(-16, 3, 1.) for y in np.arange(-7, 6, 1.)
                for yc in [-1.]), key=lambda t: t[0])
    _, x0, y, w = best; X = (x0, x0 + w); rk, rc = D_K / 2, D_C / 2; K = []; Z = []
    for x in X:
        zb, zt = corda(x, y); Z.append((zb, zt)); R = 2.1; topo = zt + 3.4     # gancho proximal virado para trás e impactado
        a = np.linspace(0, np.pi, 12)
        K.append([[x, y, z] for z in np.linspace(zb - 6, topo, 14)] + [[x, y + R - R * np.cos(t), topo + R * np.sin(t)] for t in a[1:]] + [[x, y + 2 * R, topo - t] for t in (1.5, 3.5, 5.5)])
    Kd = np.vstack([densificar(k, .4) for k in K])
    yp = y + rk + rc + .1; (ab, at), (bb, bt) = Z; h = 1.3
    ant = lambda x, z: p.ray.intersects_location([[x, -99., z]], [[0, 1., 0]])[0][:, 1].min() - rc
    L = []                                                                     # oito: cruza na face anterior, passa atrás dos fios nos polos
    m = (X[0] + X[1]) / 2
    def diag(xa, za, xb, zb, alto):
        for t in np.linspace(.12, .88, 9):
            x, z = xa + (xb - xa) * t, za + (zb - za) * t
            L.append([x, ant(x, z) - (1.08 * D_C * np.exp(-((t - .5) / .10) ** 2) if alto else 0), z])
    e = rk + rc + .1
    diag(X[0] - e, at, X[1] + e, bb, False); L += [[X[1] + e, y, bb - h], [X[1], yp, bb - h], [m, yp, min(corda(m, yp)[0] - rc, bb - h)], [X[0], yp, ab - h], [X[0] - e, y, ab - h]]
    diag(X[0] - e, ab, X[1] + e, bt, True); L += [[X[1] + e, y, bt + h], [X[1], yp, bt + h], [m, yp, max(corda(m, yp)[1] + rc, bt + h)], [X[0], yp, at + h], [X[0] - e, y, at + h]]
    P = densificar(L, .6, True); S0 = P.copy()
    from scipy.spatial import cKDTree
    kt = cKDTree(Kd); N = len(P)
    def empurra(P):
        q, dist, tri = trimesh.proximity.closest_point(p, P); s = sd(P); f = rc + .05 + s; n = p.face_normals[tri]
        P = P + n * np.maximum(0, f)[:, None]
        d, i = kt.query(P); v = P - Kd[i]; return P + v / np.maximum(d, 1e-6)[:, None] * np.maximum(0, rk + rc + .03 - d)[:, None]
    fixo = (P0 := P.copy())[:, 1] < y - 2.5                                    # na face anterior o trajeto em X fica travado
    for it in range(25):                                                       # estica o fio: suaviza e tira de dentro do osso
        P = .5 * P + .25 * (np.roll(P, 1, 0) + np.roll(P, -1, 0))
        i = np.arange(N); d = np.linalg.norm(P[:, None] - P[None], axis=2); sep = np.minimum(np.abs(i[:, None] - i), N - np.abs(i[:, None] - i)) * .6
        d[sep < 6] = 99; j = d.argmin(1); perto = d[i, j] < 1.04 * D_C         # no cruzamento, separa na direção anterior
        sg = np.where(P[:, 1] < P[j, 1], -1, 1); P[:, 1] += np.where(perto & (sg < 0), -(1.04 * D_C - d[i, j]), 0)
        P = empurra(P); P[fixo, 0], P[fixo, 2] = P0[fixo, 0], P0[fixo, 2]
    for _ in range(6):                                                         # acabamento: o que sobrou dentro do osso sai para a frente
        f = np.maximum(0, sd(P) + rc + .03) * fixo; f = np.maximum(f, .5 * (np.roll(f, 1) + np.roll(f, -1))); P[:, 1] -= 1.15 * f
    d = np.linalg.norm(P[:, None] - P[None], axis=2); d[sep < 6] = 99
    k = int(np.argmin(np.linalg.norm(P - [X[0] + 2.5, P[:, 1].min(), at - 7], axis=1)))
    T = P[(k + 2) % N] - P[k - 2]; T /= np.linalg.norm(T); q, _, tri = trimesh.proximity.closest_point(p, P[k:k + 1]); n = p.face_normals[tri[0]]
    eixo = np.cross(T, n); eixo /= np.linalg.norm(eixo); eixo *= np.sign(eixo @ [-1, 0, .6] or 1); eixo = eixo * .9 + n * .42; eixo /= np.linalg.norm(eixo)
    lado = T - eixo * (T @ eixo); lado /= np.linalg.norm(lado)
    r = lambda a: np.round(a, 3).tolist()
    json.dump(dict(d_fio_k=D_K, d_cerclagem=D_C, fios_k=[r(k) for k in K], oito=r(P[::2]), no=dict(origem=r(P[k] + n * .3), eixo=r(eixo), lado=r(lado))), open(RAIZ + "/catalogo/caminhos_patela.json", "w"))
    M = np.eye(4); M[:3, 3] = cen
    s = sd(P); info = dict(osso="bone.patella.R", regiao="02_membro_inferior", matriz_mm=M.round(4).tolist(), distancia_fios_k_mm=float(w), fio_osso_dentro_mm=round(float((s + rc).max()), 2),
                fio_cruzamento_mm=round(float(d.min()), 2), fio_k_dentro_mm=[round(float(b - a), 1) for a, b in Z])
    print("patela", {k: v for k, v in info.items() if k != "matriz_mm"}, "y", y, "X", X, "compr. cerclagem", round(float(np.linalg.norm(P - np.roll(P, 1, 0), axis=1).sum())))
    return info


def sindesmose(pasta):
    t, f = osso(pasta, "tibia"), osso(pasta, "fibula")
    zi = t.ray.intersects_location([[10, 35, -850.]], [[0, 0, 1.]])[0][:, 2].min(); z = zi + 15                       # teto do tornozelo + 15 mm
    sf, st = f.section([0, 0, 1], [0, 0, z]).vertices, t.section([0, 0, 1], [0, 0, z]).vertices
    cf, ct = (sf.min(0) + sf.max(0)) / 2, (st.min(0) + st.max(0)) / 2
    for ang in [None]:
        d = ct - cf; d[2] = 0; d /= np.linalg.norm(d)                          # da fíbula para a tíbia, de trás para a frente
    # assenta cada botão pelo ponto mais saliente do osso sob ele; gira o oblongo até a direção mais plana
    up = np.array([0, 0, 1.]); lado = np.cross(d, up)
    def apoio(m, sentido, pts):
        o = np.array([cf + sentido * d * 120 + lado * u + up * v for u, v in pts]); loc, ir, _ = m.ray.intersects_location(o, np.tile(-sentido * d, (len(o), 1)))
        return np.array([(loc[ir == k] @ d * sentido).max() for k in range(len(o))])
    redondo = [(0, 0)] + [(3.25 * np.cos(t), 3.25 * np.sin(t)) for t in np.linspace(0, 6.28, 16)]
    obl = lambda g: [(l * np.cos(g) - w * np.sin(g), l * np.sin(g) + w * np.cos(g)) for l in np.linspace(-6.4, 6.4, 9) for w in (-1.5, 0, 1.5)]
    giro = min(np.radians(np.arange(0, 180, 5)), key=lambda g: np.ptp(apoio(t, 1, obl(g)))); hm = apoio(t, 1, obl(giro)); hl = apoio(f, -1, redondo)
    lat = f.ray.intersects_location([cf - d * 60], [d])[0]; med = t.ray.intersects_location([cf + d * 120], [-d])[0]
    a = lat[np.argmin(lat @ d)]; b = med[np.argmax(med @ d)]; vao = float(hm.max() + hl.max()); a = cf + d * (-hl.max() - cf @ d)
    # eixo -Z da peça = d; X da peça vertical, para o botão oblongo acompanhar a tíbia
    ez = -d; ex = lado * np.cos(giro) + up * np.sin(giro); ey = np.cross(ez, ex); M = np.eye(4); M[:3, :3] = np.c_[ex, ey, ez]; M[:3, 3] = a + d * .0
    print("giro", np.degrees(giro).round(), "desnível medial", np.ptp(hm).round(2), "lateral", np.ptp(hl).round(2))
    print("sindesmose: teto z", round(float(zi), 1), "vão", round(vao, 1), "ângulo com o plano coronal", round(float(np.degrees(np.arctan2(-d[1], d[0]))), 1))
    return dict(osso="bone.fibula.R", regiao="02_membro_inferior", matriz_mm=M.round(4).tolist(), vao_mm=round(vao, 1), desnivel_medial_mm=round(float(np.ptp(hm)), 2), altura_do_teto_mm=15.0, angulo_coronal_graus=round(float(np.degrees(np.arctan2(-d[1], d[0]))), 1))


if __name__ == "__main__":
    a = os.path.join(RAIZ, "catalogo/encaixes.json"); e = json.load(open(a))
    e["banda_tensao_patela"] = [patela(sys.argv[1])]; e["botao_sindesmose"] = [sindesmose(sys.argv[1])]
    json.dump(e, open(a, "w"), indent=1, ensure_ascii=False)
