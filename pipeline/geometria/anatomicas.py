"""Placas anatômicas (lado direito). Plano local: x = proximal, y = lateral da placa, z = para fora do osso. Medidas em mm.
A placa nasce plana e é moldada por `moldar` com a superfície medida no osso do atlas (catalogo/moldes.json, feito por encaixar_anatomicas.py)."""
from __future__ import annotations
import functools, json, math, os
import numpy as np
import manifold3d as m3
from manifold3d import Manifold, CrossSection
from nucleo import *
import fios, placas, trauma
_P = functools.partial
MOLDES = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "catalogo", "moldes.json")


def molde(pid):
    return json.load(open(MOLDES)).get(pid) if os.path.exists(MOLDES) else None


def altura(c, x, y):
    """Superfície polinomial suave e suas derivadas. c: x0, ex, ey (escalas), a[i][j]."""
    u, v, a = (x - c["x0"]) / c["ex"], np.clip(y / c["ey"], -1.15, 1.15), np.array(c["a"]); lim = np.clip(u, -1.15, 1.15); u = lim
    pu = np.stack([u ** i for i in range(a.shape[0])]); pv = np.stack([v ** j for j in range(a.shape[1])])
    du = np.stack([i * u ** max(i - 1, 0) for i in range(a.shape[0])]); dv = np.stack([j * v ** max(j - 1, 0) for j in range(a.shape[1])])
    s = lambda p, r: np.einsum("i...,ij,j...->...", p, a, r)
    return s(pu, pv), s(du, pv) / c["ex"], s(pu, dv) / c["ey"]


def linha(c, s):
    """Curva no plano da placa (moldes com "eixo": linhas [s, x, y]): posição e tangente em cada comprimento de arco."""
    E = np.array(c["eixo"]); t = np.gradient(E[:, 1:], E[:, 0], axis=0); t /= np.linalg.norm(t, axis=1)[:, None]; k = np.clip(s, E[0, 0], E[-1, 0])
    f = lambda a: np.interp(k, E[:, 0], a); T = np.c_[f(t[:, 0]), f(t[:, 1])]; T /= np.linalg.norm(T, axis=1)[:, None]
    return np.c_[f(E[:, 1]), f(E[:, 2])] + T * (s - k)[:, None], T


def _pontos(c, V):
    if "eixo" in c:
        C, T = linha(c, V[:, 0]); N = np.c_[-T[:, 1], T[:, 0]]; h, hx, hy = altura(c, V[:, 0], V[:, 1]); n = np.c_[-hx[:, None] * T - hy[:, None] * N, np.ones(len(V))]; n /= np.linalg.norm(n, axis=1)[:, None]
        p = np.c_[C + N * V[:, 1:2], h] + n * V[:, 2:3]
        if "rigido" in c:                                               # [s, y1, y2, x mínimo opcional]: além de y2 a peça (gancho) é rígida, presa ao plano da placa em s
            s0, y1, y2, *xm = c["rigido"]; C0, T0 = linha(c, np.array([s0])); h0, a, _ = altura(c, np.array([s0]), np.array([0.0])); a = a[0]; l = (1 + a * a) ** -.5
            X = np.r_[T0[0], a] * l; Y = np.r_[-T0[0, 1], T0[0, 0], 0]; Z = np.cross(X, Y); r = np.r_[C0[0], h0[0]] + np.outer(V[:, 0] - s0, X) + np.outer(V[:, 1], Y) + np.outer(V[:, 2], Z)
            w = np.clip((V[:, 1] - y1) / (y2 - y1), 0, 1); u = np.clip((s0 + 9.5 - V[:, 0]) / 6, 0, 1); w = (w * w * (3 - 2 * w) * u * u * (3 - 2 * u) * (np.clip((V[:, 0] - xm[0]) / 2.5, 0, 1) if xm else 1))[:, None]; p = p * (1 - w) + r * w
        return p
    h, hx, hy = altura(c, V[:, 0], V[:, 1]); n = np.c_[-hx, -hy, np.ones(len(V))]; n /= np.linalg.norm(n, axis=1)[:, None]
    return np.c_[V[:, 0], V[:, 1], h] + n * V[:, 2:3]


def _curvar(c, V):
    """c = (s, [(x, z)]): comprimento de arco no plano -> curva no perfil."""
    s, q = c; t = np.gradient(q, s, axis=0); t /= np.linalg.norm(t, axis=1)[:, None]
    X, Z, tx, tz = (np.interp(V[:, 0], s, a) for a in (q[:, 0], q[:, 1], t[:, 0], t[:, 1]))
    return np.c_[X - tz * V[:, 2], V[:, 1], Z + tx * V[:, 2]]


def moldar(m, c, refino):
    return deformar(m, lambda V: _pontos(c, V), refino) if c else m


def moldar_furos(furos, c, f=None):
    """(x, y, z, eixo) no plano -> posição e eixo depois da moldagem."""
    out = []
    for p, e, t in furos:
        if c or f:
            A = (f or _P(_pontos, c))(np.array([p, np.add(p, [.01, 0, 0]), np.add(p, [0, .01, 0])])); ex = A[1] - A[0]; ex /= np.linalg.norm(ex); ez = np.cross(ex, A[2] - A[0]); ez /= np.linalg.norm(ez)
            e = np.c_[ex, np.cross(ez, ex), ez] @ e; p = A[0]
        out.append((np.asarray(p, float), np.asarray(e, float), t))
    return out


def perfilada(q, pid, esp, blocos, furos, material="titanio", filete=3.0, extra=None, curva=None, janelas=False):
    """janelas: abre os vãos internos do contorno (placas em malha).
    blocos: grupos de círculos (x, y, r) ligados por envoltória. furos: (x, y, tipo, k, inclinação x, inclinação y) em graus.
    tipo: B bloqueado, C combinado, O oval, K fio de Kirschner."""
    fino = q["seg"] > 64; q = placas._q(q, max(6, len(furos))); n = 72 if fino else 28; S = CrossSection()
    for g in blocos: S = S + CrossSection.batch_hull([CrossSection.circle(r, n).translate([x, y]) for x, y, r in g])
    S = S.offset(filete, m3.JoinType.Round, 2, n).offset(-filete, m3.JoinType.Round, 2, n)
    pol = suavizar_contorno(np.asarray(max(S.to_polygons(), key=len)), .5, .3 if fino else 1.3)
    m = almofada(pol, 0, esp, .32 * esp, .16 * esp, 7 if fino else 3); cort, pos = [], []
    if janelas:
        for v in sorted(S.to_polygons(), key=len)[:-1]:
            v = suavizar_contorno(np.asarray(v), .5, .3 if fino else 1.0); a = np.dot(v[:, 0], np.roll(v[:, 1], -1)) - np.dot(v[:, 1], np.roll(v[:, 0], -1)); W_ = CrossSection([v if a > 0 else v[::-1]])
            b = .16 * esp; cort += [Manifold.extrude(W_, esp * 3).translate([0, 0, -esp]), *[Manifold.extrude(W_.offset(b * (k + 1) / 3, m3.JoinType.Round, 2, n), esp).translate([0, 0, z]) for k in range(3) for z in (esp - b * (3 - k) / 3, -esp + b * (3 - k) / 3)]]
    for x, y, t, k, ax, ay in furos:
        R = Manifold.rotate; top = esp - .06 * k
        if t == "B":
            c = trauma._furo_bloqueado(q, esp / k).scale([k] * 3).rotate([ay, ax, 0]).translate([x, y, top])
            a, b = math.radians(ax), math.radians(ay); e = [math.sin(a) * math.cos(b), -math.sin(b), math.cos(a) * math.cos(b)]; pos.append(([x, y, top], e, "B"))
        elif t == "C":
            c = trauma._furo_combinado(q, esp / k, 1 if ax >= 0 else -1).scale([k] * 3).translate([x, y, top]); pos.append(([x - 2.0 * k * (1 if ax >= 0 else -1), y, top], [0, 0, 1], "C"))
        elif t == "O":
            c = placas.furo_dcp(q, esp, 3.05 * k, 1.85 * k, ax * k, 2).translate([x, y, 0]); pos.append(([x, y, esp + .45 * k], [0, 0, 1], "O"))
        else: c = Manifold.cylinder(esp * 4, k, k, 24, True).translate([x, y, 0])
        cort.append(c)
    if cort: m -= Manifold.batch_boolean(cort, m3.OpType.Add)
    if extra:
        x = extra(q, esp); x, mais = x if isinstance(x, tuple) else (x, []); m += x; pos += mais
    ref = .9 if fino else 2.6
    if curva is not None: m = deformar(m, _P(_curvar, curva), ref)
    c = molde(pid); m = moldar(m, c, ref); perfilada.furos = moldar_furos(pos, c, _P(_curvar, curva) if curva is not None else None)
    return {"placa": (m, material)}


# ---------------------------------------------------------------- desenhos
K24 = .70                                                               # sistema 2,4/2,7: cabeça roscada de 3,5 mm
def volar(cabeca, hastes, incl=0.0):
    n = cabeca; ys = (np.arange(n) - (n - 1) / 2) * 4.75; w = ys[-1]; x0 = 3.3
    arco = lambda y: x0 + .016 * y * y
    f = [(arco(y), y, "B", K24, incl, -.5 * y) for y in ys]
    xh = [24.0 + 8.6 * i for i in range(hastes)]
    f += [(xh[0], 0, "O", K24, 2.2, 0)] + [(x, 0, "C", K24, 1, 0) for x in xh[1:]]
    f += [(10.0, s * .55 * w, "K", .62, 0, 0) for s in (-1, 1)] + [(15.2, 0, "K", .62, 0, 0), (xh[-1] + 5.3, 0, "K", .62, 0, 0)]
    b = [[(arco(y) , y, 3.15) for y in ys] + [(9.5, s * .62 * w, 3.0) for s in (-1, 1)], [(9.5, s * .62 * w, 3.0) for s in (-1, 1)] + [(20, 0, 4.1)], [(20, 0, 4.1), (xh[-1] + 3.6, 0, 4.1)]]
    return dict(esp=2.0, blocos=b, furos=f, filete=6.0)


def dorsal(tipo):
    xs = lambda n, a: [(a + 8.0 * i, 0, "C", K24, 1, 0) for i in range(n)]
    if tipo == "reta":
        return dict(esp=1.5, blocos=[[(0, 0, 2.9), (40.5, 0, 2.9)]], furos=[(0.3, 0, "B", K24, 0, 0), (5.6, 0, "B", K24, 0, 0)] + xs(4, 14.5), filete=1)
    if tipo == "L":                                                     # obliqua, três furos na cabeça
        h = [(0, 0), (-1.2, 4.9), (1.2, -4.9)]
        return dict(esp=1.5, blocos=[[(x, y, 2.9) for x, y in h], [(0, 0, 2.9), (4.0, 0, 2.9), (34.6, 0, 2.9)]], furos=[(x, y, "B", K24, 0, 0) for x, y in h] + xs(4, 9.5), filete=3)
    h = [(0, 0), (0, 5.0), (0, -5.0)]
    return dict(esp=1.5, blocos=[[(x, y, 2.9) for x, y in h], [(0, 0, 2.9), (26.6, 0, 2.9)]], furos=[(x, y, "B", K24, 0, 0) for x, y in h] + xs(3, 9.5), filete=3)


def ulna_gancho():
    """46 x 5 mm com dois ganchos que abraçam o estiloide."""
    k = .55; f = [(5.2, 0, "B", k, 0, 8), (9.3, 0, "B", k, 0, -8), (13.4, 0, "B", k, 0, 8)] + [(19.6 + 6.5 * i, 0, "C", k, 1, 0) for i in range(4)]
    def ganchos(q, esp):
        fino = q["seg"] > 64; g = []
        for s in (-1, 1):
            t = np.linspace(0, math.radians(112), 16); R = 2.5
            P = np.vstack([[[4.0, s * 1.45, .62], [2.6, s * 1.5, .62]], np.c_[1.6 - R * np.sin(t), np.full(16, s * 1.6), .62 - R + R * np.cos(t)]]); P = fios.densificar(P, .2 if fino else .7)
            r = np.interp(np.linspace(0, 1, len(P)), [0, .6, 1], [.62, .60, .10]); g.append(fios.tubo(P, r, 24 if fino else 10))
        return g[0] + g[1]
    return dict(esp=1.3, blocos=[[(3.4, 0, 2.5), (42.5, 0, 2.5)]], furos=f, filete=.6, extra=ganchos)


def ponte(comp=188.0):
    """Da diáfise do rádio (100 mm) ao metacarpo; seis graus de dobra dorsal na borda do rádio."""
    d = comp - 100; f = [(-d + 6 + 8.4 * i, 0, "C" if i != 1 else "O", K24, 1 if i != 1 else 1.9, 0) for i in range(4)]
    f += [(8, 2.3, "B", K24, 0, 0), (8, -2.3, "B", K24, 0, 0), (13.6, 0, "B", K24, 0, 0)] + [(52 + 13.5 * i, 0, "C" if i != 1 else "O", 1.0, 1 if i != 1 else 1.7, 0) for i in range(4)]
    b = [[(-d + 3.6, 0, 3.6), (-d + 35, 0, 3.8)], [(-d + 35, 0, 3.8), (1, 0, 4.2)], [(1, 0, 4.2), (10.5, 0, 5.4), (20, 0, 4.4)], [(20, 0, 4.4), (46, 0, 5.2), (94.8, 0, 5.2)]]
    x = np.linspace(-d, 100, 900); a = math.radians(6); inc = a * (1 - suave(x, -12, 12)); z = np.r_[0, np.cumsum(-np.sin(inc[:-1]) * np.diff(x))]; z -= z[-1]; X = np.r_[0, np.cumsum(np.cos(inc[:-1]) * np.diff(x))]
    X += -d; return dict(esp=3.2, blocos=b, furos=f, filete=4, curva=(x, np.c_[X, z]))


def artrodese(comp):
    """Quatro furos 3,5 no rádio, um no capitato e quatro 2,7 no metacarpo. As curvas vêm do molde feito no punho em extensão."""
    f = [(comp / 2 - 7 - 12.5 * i, 0, "C", 1.0, 1, 0) for i in range(4 if comp > 100 else 3)]
    f += [(-comp / 2 + 5.5 + 8.6 * i, 0, "C", K24, -1, 0) for i in range(4 if comp > 100 else 3)] + [(-comp / 2 + (45.5 if comp > 100 else 34.5), 0, "B", K24, 0, 0)]
    b = [[(-comp / 2 + 3.7, 0, 3.7), (-comp / 2 + 36, 0, 3.9)], [(-comp / 2 + 36, 0, 3.9), (comp / 2 - 50, 0, 5.3)], [(comp / 2 - 50, 0, 5.3), (comp / 2 - 5.3, 0, 5.3)]]
    return dict(esp=3.5, blocos=b, furos=f, filete=4, material="aco")


def _an(pid, d):
    c = d.pop("curva", None)
    if c is not None: d["curva"] = c
    return _P(perfilada, pid=pid, **d)


INCL = 0.0
D = {
    "placa_volar_radio_5x3": volar(5, 3, INCL), "placa_volar_radio_4x3": volar(4, 3, INCL), "placa_volar_radio_longa_4x8": volar(4, 8, INCL),
    "placa_dorsal_radio_reta_6f": dorsal("reta"), "placa_dorsal_radio_L_3x4": dorsal("L"), "placa_dorsal_radio_T_3x3": dorsal("T"),
    "placa_ulna_distal_gancho": ulna_gancho(), "placa_ponte_punho_188": ponte(188.0), "placa_ponte_punho_171": ponte(171.0),
    "placa_artrodese_punho_padrao": artrodese(117.5), "placa_artrodese_punho_curta": artrodese(94.0), "placa_artrodese_punho_reta": artrodese(117.5),
}
PECAS = {**{i: _an(i, d) for i, d in D.items()},
         "placa_encurtamento_ulna_6f": _P(placas.reta, furos=6, larg=9, esp=3.0, passo=9.6, comp=62, tipo="combinado", k=K24, alivio=False, afila=.2, material="titanio")}


def obter(pid): return PECAS.get(pid)
EXTRAS = ["parafuso_bloqueado_2p0x10"]


def parafusos_das_montagens():
    """Comprimentos de parafuso pedidos por catalogo/encaixes.json."""
    return sorted({i["peca"] for m in json.load(open(MOLDES.replace("moldes", "encaixes"), encoding="utf-8"))["_montagens"].values() for i in m if i["peca"].startswith("parafuso")} | set(EXTRAS))


def ids_lote(): return list(PECAS) + parafusos_das_montagens()
def furos(pid, q="web"):
    PECAS[pid](QUALIDADE[q]); return perfilada.furos
