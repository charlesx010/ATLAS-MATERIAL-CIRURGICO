"""Lote 06: úmero distal, olécrano, coronoide e cabeça do rádio (lado direito). Mesmas regras de anatomicas.py.
x nasce na articulação e cresce para a diáfise."""
from __future__ import annotations
import functools, math
import numpy as np
from anatomicas import perfilada, K24
from nucleo import *
from ombro import _entalhada
_P = functools.partial
A35 = .95


def _haste(x0, n, passo, r=5.2, colo=4.4):
    xs = [x0 + passo * i for i in range(n)]
    return xs, _entalhada(xs, r, colo) + [[(xs[-1], 0, r), (xs[-1] + 5.0, 0, r - 1.2)]], [(x, 0, "C", A35, 1, 0) for x in xs]


def medial(n):
    """Coluna medial: três 2,7 no epicôndilo, haste 3,5."""
    xs, b, f = _haste(25.0, n, 13.0); h = [(0, 0), (7.0, -3.4), (7.0, 3.4)]
    return dict(esp=2.8, blocos=[[(0, 0, 4.0), (7, -2.8, 3.8), (7, 2.8, 3.8)], [(7, -1.6, 4.2), (7, 1.6, 4.2), (xs[0], 0, 4.6)]] + b, furos=[(0, 0, "B", K24, 0, 0), (7.0, -2.8, "B", K24, -13, -22), (7.0, 2.8, "B", K24, -6, 22)] + f + [(15.5, 0, "K", .85, 0, 0)], filete=5)


def posterolateral(n, apoio=False):
    """Coluna lateral, face posterior. Com apoio: aba lateral com dois furos para medial."""
    xs, b, f = _haste(30.0, n, 13.0); h = [(0, -4.0), (0, 4.0), (8.0, -4.6), (8.0, 3.4), (15.5, -1.0)]
    d = dict(esp=2.6, blocos=[[(x, y, 4.2) for x, y in h[:4]], [(8, -4.0, 4.4), (8, 3.0, 4.4), (17, 0, 5.0)], [(17, 0, 5.0), (xs[0], 0, 4.8)]] + b, furos=[(x, y, "B", K24, -6 + x * .5, -y * .8) for x, y in h] + f + [(22.5, 0, "K", .85, 0, 0)], filete=5)
    if apoio:
        Y = -11.0; d["blocos"] += [[(6.0, -4, 3.0), (5.6, Y + 1.5, 2.0), (12.4, Y + 1.5, 2.0), (12.0, -4, 3.0)]]
        def aba(q, esp):
            fino = q["seg"] > 64; n_ = 72 if fino else 28; r = esp / 2; S = CrossSection.batch_hull([CrossSection.circle(a, n_).translate([x, y]) for x, y, a in [(1.5, 0, r), (10.5, 0, r), (2.6, -9.0, 4.0), (9.4, -9.0, 4.0)]])
            m = almofada(suavizar_contorno(np.asarray(S.to_polygons()[0]), .5, .3 if fino else 1.3), 0, esp, .32 * esp, .16 * esp, 7 if fino else 3)
            from trauma import _furo_bloqueado
            import placas
            top = esp - .06 * K24; pts = [(2.0, -7.6), (10.0, -7.6)]; qq = placas._q(q, 6)
            m -= Manifold.batch_boolean([_furo_bloqueado(qq, esp / K24).scale([K24] * 3).translate([x, y, top]) for x, y in pts], m3.OpType.Add)
            T = lambda o: o.rotate([90, 0, 0]).translate([3.0, Y + r, r])
            viga = Manifold.batch_hull([Manifold.sphere(r, n_).translate([x, 0, 0]) for x in (1.2, 10.8)]).translate([3.0, Y, r])
            return T(m) + viga, [([x + 3.0, Y + r - top, r + y], [0, -1, 0], "B") for x, y in pts]
        d["extra"] = aba
    return d


def extra_articular(n):
    """Uma placa 3,5 que desce pela coluna lateral e sobe ao centro da face posterior."""
    xs, b, f = _haste(30.0, n, 13.0, 5.6, 4.9); h = [(0, -3.0), (0, 3.4), (8.5, 0), (18.5, 0)]
    return dict(esp=3.6, blocos=[[(0, -2.6, 5.0), (0, 2.9, 5.0), (8.5, 0, 5.4)], [(8.5, 0, 5.4), (xs[0], 0, 5.4)]] + b, furos=[(x, y, "B", K24 if x == 0 else A35, -4, y * 2) for x, y in h] + f, filete=4)


def olecrano(n):
    """65 mm com 3 furos e 90 mm com 5 (12,5 mm por furo)."""
    xs, b, f = _haste(29.0, n, 12.5, 5.1, 4.4); h = [(1.5, -4.0), (1.5, 4.0), (9.5, 0), (17.0, -3.8), (17.0, 3.8)]
    return dict(esp=2.6, blocos=[[(1.5, -4, 3.9), (1.5, 4, 3.9), (17, -3.8, 4.3), (17, 3.8, 4.3)], [(17, 0, 6.4), (xs[0], 0, 4.7)]] + b, furos=[(x, y, "B", K24, [0, 0, -8, 0, 0][i], [0, 0, 0, 0, 0][i]) for i, (x, y) in enumerate(h)] + f + [(5.3, 0, "K", .85, 0, 0)], filete=5)


def coronoide():
    """Apoio anteromedial: três furos na borda, um desviado para o tubérculo sublime e dois na haste."""
    h = [(0, -5.6), (0, 0.6), (4.5, 7.0), (11.5, 0), (19.5, 0)]
    return dict(esp=1.6, blocos=[[(0, -5.6, 3.3), (0, .6, 3.3)], [(0, .6, 3.3), (4.5, 7.0, 3.3)], [(0, -3, 4.0), (4.5, 3.0, 4.0), (11.5, 0, 3.6)], [(11.5, 0, 3.5), (19.5, 0, 3.5)]], furos=[(x, y, "B", .62, 0, 0) for x, y in h], filete=4)


def colo_radio(n, borda=False):
    """2,4 mm: cabeça em arco com três furos (colo) ou cinco em duas fileiras (borda) e haste combinada."""
    h = [(0, -5.4), (0, 0), (0, 5.4)] + ([(5.6, -2.9), (5.6, 2.9)] if borda else []); x0 = 15.5 if borda else 11.5; xs = [x0 + 8.0 * i for i in range(n)]
    return dict(esp=1.6, blocos=[[(0, -5.4, 2.9), (0, 5.4, 2.9)], [(0, -4.4, 2.9), (0, 4.4, 2.9), (x0 - 6, 0, 3.2)], [(x0 - 6, 0, 3.0), (xs[-1] + 2.0, 0, 3.0)]], furos=[(x, y, "B", .62, -4 if x == 0 else -7, 0) for x, y in h] + [(x, 0, "C", .58, 1, 0) for x in xs], filete=3)


def protese_cabeca(q, D, haste=6.5, colar=2.0):
    """Monopolar modular: cabeça côncava polida, colar e haste lisa. z = 0 no centro da concavidade; cresce para proximal."""
    R = D / 2; alt = 9.0 + (D - 20) * .25; c = 1.7; fundo = R * .80; Rc = (fundo ** 2 + c ** 2) / (2 * c); n = 40; rb = 1.5
    perfil = [(0, 0)] + [(fundo * i / n, Rc - math.sqrt(Rc ** 2 - (fundo * i / n) ** 2)) for i in range(1, n + 1)]
    perfil += [(R - rb + rb * math.sin(t), c + .25 - rb * (1 - math.cos(t))) for t in np.linspace(0, math.pi / 2, 14)]
    rc = 2.2; zb = c + .25 - alt; perfil += [(R - rc + rc * math.cos(t) - .6 * math.sin(t) * 0, zb + rc - rc * math.sin(t)) for t in np.linspace(0, math.pi / 2, 16)]
    rn = haste / 2 + 1.0; perfil += [(rn, zb), (0, zb)]
    cab = revolver(perfil[::-1], q["seg"] * 2)
    z0 = zb; L = 20.0 + (haste - 5.5) * 2; r = haste / 2
    h = [(0, z0 + .01), (rn, z0 + .01), (rn, z0 - colar + .4), (rn - .4, z0 - colar), (r, z0 - colar), (r, z0 - colar - L * .6)] + [(r * (1 - .28 * s), z0 - colar - L * (.6 + .33 * s)) for s in (.25, .5, .75, 1)]
    zt = h[-1][1]; rt = h[-1][0]; h += [(rt * math.cos(t), zt - rt * .8 * math.sin(t)) for t in np.linspace(0, math.pi / 2, 12)[1:-1]] + [(0, zt - rt * .8)]
    return {"cabeca": (cab, "cromo_cobalto"), "haste": (revolver(h[::-1], q["seg"] * 2), "titanio")}


D = {
    **{f"placa_umero_distal_medial_{n}f": medial(n) for n in (3, 5, 7)}, **{f"placa_umero_distal_posterolateral_{n}f": posterolateral(n) for n in (3, 5, 7)},
    "placa_umero_distal_posterolateral_apoio_5f": posterolateral(5, True), "placa_umero_distal_extra_articular_7f": extra_articular(7),
    "placa_olecrano_3f": olecrano(3), "placa_olecrano_5f": olecrano(5), "placa_coronoide": coronoide(),
    "placa_cabeca_radio_colo_2f": colo_radio(2), "placa_cabeca_radio_borda_3f": colo_radio(3, True),
}
INCL = {                                                                # furo: (graus x, graus y, comprimento), calculados por inclinar.py
    "placa_umero_distal_medial_5f": {0: (-12, -6, 40), 1: (12, 0, 38), 2: (0, 0, 40)},
    "placa_umero_distal_posterolateral_5f": {0: (0, -6, 20), 1: (6, 0, 20), 2: (0, 6, 18), 3: (0, 6, 20), 4: (0, 12, 20)},
    "placa_olecrano_5f": {0: (12, 0, 14), 1: (-6, -6, 18), 2: (-6, 6, 18), 3: (-12, -12, 20), 4: (0, 0, 18)},
    "placa_coronoide": {0: (-6, -6, 20), 1: (-6, -12, 18), 2: (0, 0, 20), 3: (0, 0, 20), 4: (0, 0, 18)},
    "placa_cabeca_radio_colo_2f": {0: (6, -6, 12), 1: (-12, 0, 18), 2: (0, 12, 18)},
    "placa_cabeca_radio_borda_3f": {0: (0, -24, 18), 1: (-12, 24, 18), 2: (6, 24, 18), 3: (0, -12, 18), 4: (-18, 0, 18)},
    "placa_umero_distal_posterolateral_apoio_5f": {0: (12, 0, 18), 4: (-6, 6, 18)},
}
for _p, _i in INCL.items():
    for _q in [q for q in D if q == _p or ("apoio" not in _p and "apoio" not in q and q.rsplit("_", 1)[0] == _p.rsplit("_", 1)[0] and "cabeca" not in _p)]:
        D[_q] = {**D[_q], "furos": [(*h[:4], *_i[n][:2]) if n in _i else h for n, h in enumerate(D[_q]["furos"])]}
PECAS = {**{i: _P(perfilada, pid=i, **d) for i, d in D.items()}, **{f"protese_cabeca_radio_{d}": _P(protese_cabeca, D=float(d)) for d in (20, 22, 24)}}
def obter(pid): return PECAS.get(pid)
def ids_lote(): return list(PECAS)
