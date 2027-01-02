"""Lote 11: anel pélvico e acetábulo (lado direito). Placas de aço para cortical 3,5, sem bloqueio.
As placas da pelve dobram muito; por isso o furo é aberto depois da moldagem e continua redondo, e a distância entre furos é medida sobre a placa já dobrada."""
from __future__ import annotations
import functools, math
import numpy as np
import manifold3d as m3
from manifold3d import CrossSection, Manifold
import anatomicas as an, fios, placas
from nucleo import almofada, suavizar_contorno
_P = functools.partial
K27 = .70
P35 = lambda pts: [(x, y, "P", 1.0, 0, 0) for x, y in pts]


def _arco(c, x):
    """Posição x da placa (mm medidos sobre a placa dobrada, linha média) -> coordenada do molde."""
    if c is None or "eixo" not in c: return np.asarray(x, float)
    s = np.linspace(-150, 200, 3501); _, hx, _ = an.altura(c, s, np.zeros(len(s))); L = np.r_[0, np.cumsum(np.sqrt(1 + ((hx[1:] + hx[:-1]) / 2) ** 2) * np.diff(s))]; L -= np.interp(0, s, L)
    return np.interp(x, L, s)


def _disco(c, x, y, r, n):
    """Círculo que fica redondo depois de moldado: encolhe na direção em que o molde estica."""
    t = np.linspace(0, 2 * math.pi, n, endpoint=False); D = np.c_[np.cos(t), np.sin(t)] * r
    if c is not None: _, a, b = an.altura(c, np.array([x]), np.array([y])); g = np.array([a[0], b[0]]); w, U = np.linalg.eigh(np.eye(2) + np.outer(g, g)); D = D @ (U / np.sqrt(w)) @ U.T
    return D + [x, y]


def _furo(q, esp, t, k, curso):
    f = placas.furo_dcp(q, esp, 3.05 * k, 1.9 * k, max(curso * k, .01), 2)
    return f + Manifold.cylinder(.6 * esp + .01, 3.0 * k, 1.9 * k, q["seg"] // 2).translate([0, 0, -.01])       # saída larga: o parafuso inclina sem tocar a placa


def placa(q, pid, esp, blocos, furos, filete=3.0, extra=None, janelas=False):
    """blocos: grupos de círculos (x, y, r) ligados por envoltória. furos: (x, y, tipo, k, inclinação x, inclinação y); P redondo, O oval, K fio."""
    fino = q["seg"] > 64; q = placas._q(q, max(6, len(furos))); n = 72 if fino else 28; c = an.molde(pid); S = CrossSection(); X = lambda x: float(_arco(c, x))
    for g in blocos: S = S + CrossSection.hull_points(np.concatenate([_disco(c, X(x), y, r, n) for x, y, r in g]))
    S = S.offset(filete, m3.JoinType.Round, 2, n).offset(-filete, m3.JoinType.Round, 2, n); pol = sorted(S.to_polygons(), key=lambda p: -abs(CrossSection([p]).area())); ref = .9 if fino else 2.6
    m = almofada(suavizar_contorno(np.asarray(pol[0]), .5, .3 if fino else 1.3), 0, esp, .32 * esp, .16 * esp, 7 if fino else 3)
    for v in pol[1:] if janelas else []:
        v = suavizar_contorno(np.asarray(v), .5, .3 if fino else 1.0); a = np.dot(v[:, 0], np.roll(v[:, 1], -1)) - np.dot(v[:, 1], np.roll(v[:, 0], -1)); W = CrossSection([v if a > 0 else v[::-1]]); b = .16 * esp
        m -= Manifold.batch_boolean([Manifold.extrude(W, esp * 3).translate([0, 0, -esp]), *[Manifold.extrude(W.offset(b * (k + 1) / 3, m3.JoinType.Round, 2, n), esp).translate([0, 0, z]) for k in range(3) for z in (esp - b * (3 - k) / 3, -esp + b * (3 - k) / 3)]], m3.OpType.Add)
    if extra: m += extra(q, esp, X)
    m = an.moldar(m, c, ref); cort, pos = [], []
    for x, y, t, k, ax, ay in furos:
        x = X(x); f = Manifold.cylinder(esp * 4, k, k, 24, True) if t == "K" else _furo(q, esp, t, k, ax if t == "O" else 0)
        p0, ex, ez = np.array([x, y, 0.0]), np.array([1.0, 0, 0]), np.array([0, 0, 1.0])
        if c is not None: A = an._pontos(c, np.array([[x, y, 0], [x + .01, y, 0], [x, y + .01, 0]])); p0 = A[0]; ex = (A[1] - A[0]) / np.linalg.norm(A[1] - A[0]); ez = np.cross(ex, A[2] - A[0]); ez /= np.linalg.norm(ez)
        cort.append(f.transform(np.c_[ex, np.cross(ez, ex), ez, p0]))
        if t != "K":
            a, b = (math.radians(ax), math.radians(ay)) if t == "P" else (0, 0); pos.append(([x, y, esp + .45 * k], [math.sin(a) * math.cos(b), -math.sin(b), math.cos(a) * math.cos(b)], t))
    if cort: m -= Manifold.batch_boolean(cort, m3.OpType.Add)
    placa.furos = an.moldar_furos(pos, c); return {"placa": (m, "aco")}


def reta(s, l, r=5.25, colo=4.1):
    """Placa de reconstrução: um círculo por furo e cintura entre os furos."""
    return [[(x, 0, r)] for x in s] + [[(a, 0, colo), (b, 0, colo)] for a, b in zip(s, s[1:])]


def _fila(n, passo, x0=5.25): return [x0 + passo * i for i in range(n)]


def sinfise(n):
    """16 mm entre furos e 18 entre os dois do meio; meio reforçado."""
    s = [9 + 16 * i for i in range(n // 2)]; s = [-x for x in s[::-1]] + s; r = 5.25 if n == 4 else 6.0
    return dict(esp=3.2, blocos=reta(s, 0, 5.25, 4.3) + [[(-9, 0, r), (9, 0, r)]], furos=P35([(x, 0) for x in s]), filete=4)


def rebordo(n, k=1):
    """Placa de reconstrução moldada ao longo do rebordo pélvico, 12 mm entre furos, com furos para fio nas pontas."""
    s = _fila(n, 12.0)
    return dict(esp=2.5, blocos=reta(s, 0), furos=P35([(x, 0) for x in s]) + [(s[0] + 6, 0, "K", .85, 0, 0), (s[-1] - 6, 0, "K", .85, 0, 0)], filete=2.5)


def _rede(nos, lig, r=5.25, l=3.7): return [[(*n, r)] for n in nos] + [[(*nos[i], l), (*nos[j], l)] for i, j in lig]


def suprapectinea_flex():
    """Nove furos no rebordo e três na lâmina quadrilátera, com uma só ponte entre as duas partes."""
    p = BORDA_S + [(-9, 3), (3.5, 4), (15.5, 2.5)]; n = len(BORDA_S); m = int(np.argmin([math.hypot(x - 4, y + 18) for x, y in BORDA_S]))
    return dict(esp=2.5, blocos=_rede(p, [(i, i + 1) for i in range(n - 1)] + [(n, n + 1), (n + 1, n + 2)], 5.0) + [[(*p[m], 4.2), (*p[n + 1], 4.2)]], furos=P35(p), filete=3)


def suprapectinea():
    """Dez furos no rebordo e seis na lâmina quadrilátera, com duas pontes e janela."""
    b = BORDA_S + [BORDA_S_FIM]; p = b + [(-9, -5), (-7, 6), (4.5, 9.5), (16, 7.5), (25, .5), (6, -2.5)]; n = len(b)
    perto = lambda q: int(np.argmin([math.hypot(x - q[0], y - q[1]) for x, y in b]))
    return dict(esp=2.5, blocos=_rede(p, [(i, i + 1) for i in range(n - 1)] + [(n + i, n + i + 1) for i in range(4)] + [(n, perto((-8, -24))), (n + 4, perto((30, -5))), (n + 5, n + 2), (n + 5, n)], 5.0), furos=P35(p), filete=2.5, janelas=True)


def infrapectinea():
    """Nove furos logo abaixo do rebordo e cinco em arco na lâmina quadrilátera."""
    p = [(48, -6), (37.5, -11), (27, -17), (16, -22), (4.5, -26), (-7, -29), (-18.5, -31.5), (-21.5, -19.5), (-18, -7.5), (-8.5, 0), (3.5, -.5), (13.5, -7.5), (-3.5, -14), (58, -1)]
    return dict(esp=2.5, blocos=_rede(p, [(13, 0)] + [(i, i + 1) for i in range(11)] + [(11, 3), (12, 9), (12, 5)], 5.0), furos=P35(p), filete=2.5, janelas=True)


def sacroiliaca():
    """Cinco furos: dois craniais e três caudais, com a articulação entre eles."""
    p = [(-42, 97), (-20, 98), (-42.5, 82), (-32, 70), (-14, 82.5)]
    return dict(esp=2.5, blocos=_rede(p, [(0, 1), (0, 2), (2, 3), (3, 4), (4, 1), (2, 4)], 5.25, 4.2), furos=P35(p), filete=4, janelas=True)


def _dentes(ys, x0, raio=2.6, volta=100, fundo=0.0, r=.75):
    """Dentes na ponta da placa: curvam para o osso."""
    def f(q, esp, X):
        fino = q["seg"] > 64; M = Manifold()
        for y in ys:
            t = np.linspace(0, math.radians(volta), 16); Q = np.vstack([[[x0 + 5, y, esp / 2], [x0 + 2, y, esp / 2]], np.c_[x0 - raio * np.sin(t), np.full(16, y), esp / 2 - raio + raio * np.cos(t)], [[x0 - raio * math.sin(t[-1]) + .2, y, esp / 2 - raio - fundo - .6]]])
            Q = fios.densificar(Q, .25 if fino else .8); M += fios.tubo(Q, np.interp(np.linspace(0, 1, len(Q)), [0, .7, 1], [r, r * .95, .12]), 24 if fino else 10)
        return M
    return f


def mola(n):
    """Placa mola: 9 mm de largura, furos ovais a 10 mm e dois dentes."""
    s = [L - 4.8 - 10 * i for L in ({2: 25.0, 3: 35.0}[n],) for i in range(n)][::-1]
    return dict(esp=1.5, blocos=[[(3.0, -2.6, 1.8), (3.0, 2.6, 1.8), (s[0], 0, 4.5)], [(s[0], 0, 4.5), (s[-1], 0, 4.5)]], furos=[(x, 0, "O", .95, 1.0, 0) for x in s], filete=2, extra=_dentes((-2.6, 2.6), 2.2))


def rebordo_posterior(larga):
    """Aba curva junto ao rebordo do acetábulo, com furos 2,7 e dentes; haste de dois furos 3,5 a 11 mm."""
    ys = (-10.5, -3.5, 3.5, 10.5) if larga else (-4.6, 4.6); w = 29 / 2 if larga else 17 / 2; cv = lambda y: 5.2 + y * y / 52 * (1 if larga else .6); h = [(cv(y), y) for y in ys]; a = [(19.0, 0), (30.0, 0)]
    return dict(esp=2.5, blocos=[[(x, y, w - abs(ys[0])) for x, y in q] for q in zip(h, h[1:])] + [[(h[len(h) // 2 - 1][0], h[len(h) // 2 - 1][1], 3.6), (h[len(h) // 2][0], h[len(h) // 2][1], 3.6), (19, 0, 5.0)], [(19, 0, 5.25), (30, 0, 5.25)]],
                furos=[(x, y, "P", K27, 0, 0) for x, y in h] + P35(a), filete=4, extra=_dentes([(ys[i] + ys[i + 1]) / 2 for i in range(len(ys) - 1)] if larga else (-2.2, 2.2), 2.4 if larga else 2.2, 2.9))


BORDA_S = [(66, 5), (55, 1.5), (43.5, -1.5), (32.5, -6), (22.5, -11.5), (13, -17), (3.5, -21.5), (-6.5, -24.5), (-16.5, -26)]; BORDA_S_FIM = (-26.5, -27)
D = {"placa_sinfise_pubica_4f": sinfise(4), "placa_sinfise_pubica_6f": sinfise(6), "placa_borda_pelvica_12f": rebordo(12), "placa_coluna_anterior_14f": rebordo(14), "placa_suprapectinea_flexivel_12f": suprapectinea_flex(), "placa_suprapectinea_16f": suprapectinea(),
     "placa_infrapectinea_14f": infrapectinea(), "placa_sacroiliaca_anterior_5f": sacroiliaca(), "placa_pelvica_curva_r88_7f": dict(esp=2.5, blocos=reta(_fila(7, 16.0), 0), furos=P35([(x, 0) for x in _fila(7, 16.0)]), filete=3),
     "placa_mola_2f": mola(2), "placa_mola_3f": mola(3), "placa_rebordo_posterior_estreita_2f": rebordo_posterior(False), "placa_rebordo_posterior_larga_2f": rebordo_posterior(True)}
INCL = {                                                                # furo: (graus x, graus y, comprimento), calculados por inclinar.py
    "placa_sinfise_pubica_4f": {0: (0, 0, 16), 1: (12, 18, 26), 2: (-12, 18, 26), 3: (0, 0, 16)},
    "placa_sinfise_pubica_6f": {0: (-6, 0, 20), 1: (-12, 24, 50), 2: (6, 12, 22), 3: (-12, 18, 26), 4: (12, 24, 50), 5: (0, 6, 20)},
    "placa_borda_pelvica_12f": {0: (6, -12, 30), 1: (0, -18, 30), 2: (-6, -6, 20), 3: (-12, 0, 30), 8: (24, -12, 70), 9: (24, 0, 54), 10: (-12, -24, 48), 11: (-6, -24, 52)},
    "placa_coluna_anterior_14f": {0: (0, -12, 30), 1: (0, -18, 30), 2: (0, 0, 18), 3: (-12, 0, 30), 9: (24, 0, 58), 10: (-6, -24, 34), 12: (-24, -24, 54), 13: (0, -12, 16)},
    "placa_suprapectinea_flexivel_12f": {0: (0, 6, 14), 1: (6, 6, 18), 2: (12, 0, 28), 3: (-6, 0, 30), 7: (-6, 24, 60), 8: (-18, 18, 54)},
    "placa_suprapectinea_16f": {0: (0, 6, 14), 1: (0, 12, 18), 2: (18, 0, 30), 3: (0, -6, 30), 8: (-24, 18, 64), 9: (-6, 6, 16)},
    "placa_infrapectinea_14f": {13: (0, 0, 20), 0: (0, 6, 16), 1: (0, 0, 18), 2: (0, 0, 20), 5: (6, -6, 40), 6: (-6, 6, 40), 7: (-12, 0, 38)},
    "placa_sacroiliaca_anterior_5f": {0: (-24, 12, 40), 2: (-12, 0, 12), 3: (-18, 6, 40), 1: (-24, -6, 40), 4: (-12, 6, 40)},
    "placa_pelvica_curva_r88_7f": {0: (6, -24, 50), 1: (18, -12, 50), 2: (-6, 0, 42), 4: (-6, 6, 50), 5: (0, 0, 50), 6: (6, -12, 50)},
    "placa_mola_3f": {},
    "placa_mola_2f": {},
    "placa_rebordo_posterior_estreita_2f": {2: (6, -6, 40), 3: (12, -12, 40)},
    "placa_rebordo_posterior_larga_2f": {4: (0, -12, 40), 5: (12, -6, 40)},
}
SM = "placa_pelvica_curva_r88_7f_sobre_mola"                             # a mesma placa, dobrada por cima da placa mola
D[SM] = D["placa_pelvica_curva_r88_7f"]; INCL.setdefault(SM, INCL.get("placa_pelvica_curva_r88_7f", {}))
for _p, _i in INCL.items():
    D[_p] = {**D[_p], "furos": [(*h[:4], *_i[n][:2]) if n in _i and h[2] == "P" else h for n, h in enumerate(D[_p]["furos"])]}
PECAS = {i: _P(placa, pid=i, **d) for i, d in D.items()}
def plano(pid):
    """Desenho com as posições já na coordenada do molde, para o cálculo das inclinações."""
    c = an.molde(pid); return {**D[pid], "furos": [(float(_arco(c, h[0])), *h[1:]) for h in D[pid]["furos"]]}
def obter(pid): return PECAS.get(pid)
def ids_lote(): return list(PECAS)
