"""Lote 10: tíbia distal, fíbula distal, tarso e antepé (lado direito). Mesmas regras de anatomicas.py.
Na perna, x nasce no tornozelo e sobe. No pé, x aponta para os dedos."""
from __future__ import annotations
import functools, math
import numpy as np
import fios
from anatomicas import perfilada, K24
from joelho import K35, _haste
_P = functools.partial
B = lambda pts, k: [(x, y, "B", k, 0, 0) for x, y in pts]


def _rede(nos, r, lig, l):
    """Placa em rede: um círculo por furo e barras entre os furos ligados."""
    return [[(*n, r)] for n in nos] + [[(*nos[i], l), (*nos[j], l)] for i, j in lig]


def tibia_anterolateral(n):
    """80 mm com 5 furos e 13 a mais por furo: quatro na cabeça, três para fio."""
    xs, b, f = _haste(15.0, n, 13.0, K35, 5.5, 4.8); h = [(.9, -12.6), (0, -4.2), (0, 4.2), (.9, 12.6)]
    return dict(esp=3.0, blocos=[[(x, y, 4.9) for x, y in h], [(1, -8, 5), (1, 8, 5), (11, 0, 6.2)], [(11, 0, 6.2), (15, 0, 5.6)]] + b, furos=B(h, K35) + f + [(-2.4, y, "K", 1.05, 0, 0) for y in (-8.4, 0, 8.4)], filete=8, material="aco")


def tibia_medial(n):
    """116 mm com 4 furos e 13 a mais por furo: redondos na cabeça e dois combinados antes da haste."""
    xs, b, f = _haste(38.0, n + 2, 13.0, K35, 5.5, 4.8); h = [(0, -4.6), (0, 4.6), (9.0, -6.0), (9.0, 5.0), (18.0, -2.5), (27.0, 1.0)]
    return dict(esp=3.0, blocos=[[(x, y, 4.9) for x, y in h[:4]], [(9, -5.5, 5.2), (9, 4.5, 5.2), (22, 0, 6.6)], [(22, 0, 6.6), (38, 0, 5.6)]] + b, furos=B(h, K35) + f, filete=9, material="aco")


def tibia_posterior_T():
    """T curto de 64 mm: quatro em fila, um de apoio e haste de três furos, o primeiro alongado."""
    xs, b, f = _haste(25.0, 3, 13.0, K35, 5.3, 4.6); h = [(0, -12.9), (0, -4.3), (0, 4.3), (0, 12.9), (10.0, 0)]; f[0] = (25.0, 0, "O", K35, 2.2, 0)
    return dict(esp=1.5, blocos=[[(x, y, 4.9) for x, y in h[:4]], [(1, -7, 4.8), (1, 7, 4.8), (10, 0, 5.6)], [(10, 0, 5.6), (25, 0, 5.3)]] + b, furos=B(h, K35) + f, filete=7, material="aco")


def fibula_lateral(n):
    """73 mm com 3 furos e 13 a mais por furo: cinco furos 2,7 no maléolo e haste 3,5."""
    xs, b, f = _haste(35.0, n, 13.0, K35, 5.3, 4.6); h = [(0, -3.9), (0, 3.9), (6.8, 0), (13.6, -3.9), (13.6, 3.9)]
    return dict(esp=2.3, blocos=[[(x, y, 3.9) for x, y in h], [(13.6, -3.6, 4), (13.6, 3.6, 4), (23, 0, 5.0)], [(23, 0, 5.0), (35, 0, 5.3)]] + b, furos=B(h, K24) + B([(23.5, 0)], K24) + f + [(3.4, y, "K", .9, 0, 0) for y in (-4.9, 4.9)], filete=7, material="aco")


def fibula_posterior(n):
    """Apoio posterolateral 2,7: seis furos no maléolo e haste estreita."""
    xs, b, f = _haste(31.0, n, 9.6, K24, 4.0, 3.4); h = [(0, -2.9), (0, 4.1), (7, -3.4), (7, 3.6), (14.5, 0), (22, 0)]
    return dict(esp=2.15, blocos=[[(x, y, 3.8) for x, y in h[:4]], [(7, -3, 3.8), (7, 3, 3.8), (16, 0, 4.4)], [(16, 0, 4.4), (31, 0, 4.0)]] + b, furos=B(h, K24) + f, filete=5, material="aco")


def maleolo_gancho(n, raio=5.0, volta=110):
    """Dois ganchos que abraçam a ponta do maléolo e haste de furos combinados 3,5."""
    def ganchos(q, esp):
        fino = q["seg"] > 64; g = []
        for s in (-1, 1):
            t = np.linspace(0, math.radians(volta), 18); R = raio
            Q = np.vstack([[[6.5, s * 2.5, .8], [4.0, s * 2.7, .8]], np.c_[2.2 - R * np.sin(t), np.full(18, s * 2.8), .8 - R + R * np.cos(t)]]); Q = fios.densificar(Q, .25 if fino else .9)
            g.append(fios.tubo(Q, np.interp(np.linspace(0, 1, len(Q)), [0, .6, 1], [.82, .8, .12]), 28 if fino else 10))
        return g[0] + g[1]
    xs, b, f = _haste(11.0, n, 12.0, K35, 5.2, 4.5)
    return dict(esp=1.6, blocos=[[(5.2, -1.6, 3.2), (5.2, 1.6, 3.2), (11, 0, 5.2)]] + b, furos=f, filete=5, extra=ganchos, material="aco")


def calcaneo_perimetral():
    """Anel de treze furos 3,5: tuberosidade, borda plantar, processo anterior e apoio da faceta posterior."""
    p = [(-34, 6), (-35.5, -5), (-29.5, -13.5), (-17, -10.5), (-3, -9), (11, -7), (24, -4), (25.5, 7), (13.5, 8.5), (3.5, 12.4), (-7, 12.6), (-20, 10.5)]; n = len(p); p.append((1.0, 2.2))
    return dict(esp=1.35, blocos=_rede(p, 4.7, [(i, (i + 1) % n) for i in range(n)] + [(12, 9), (12, 4)], 2.3), furos=B(p, K35), filete=2.2, janelas=True)


def calcaneo_seio_tarso():
    """Placa estreita para o acesso do seio do tarso: dois furos na tuberosidade, quatro sob a faceta posterior e dois no processo anterior."""
    p = [(-29, -3), (-19, 1.5), (-8.5, 6), (1, 11.5), (2.5, 2), (12, 7), (22, 5.5), (24, -4)]
    return dict(esp=1.35, blocos=_rede(p, 4.7, [(0, 1), (1, 2), (2, 3), (2, 4), (3, 5), (4, 5), (5, 6), (6, 7)], 2.9), furos=B(p, K35), filete=3.0)


def talus_colo():
    p = [(-24.6, -2), (-24.6, 5.4), (-17.9, 2.2), (-10.6, 2.5)]
    return dict(esp=1.3, blocos=_rede(p, 3.5, [(0, 1), (0, 2), (1, 2), (2, 3)], 2.2), furos=B(p, K24), filete=2.5)


def navicular():
    p = [(-15.5, .5), (-7.8, 3.3), (-7.8, -3.3), (0, 3.3), (0, -3.3), (7.8, 3.3), (7.8, -3.3), (15, -.5)]
    return dict(esp=1.3, blocos=_rede(p, 3.2, [(0, 1), (0, 2), (1, 3), (2, 4), (3, 5), (4, 6), (5, 7), (6, 7), (1, 2), (5, 6)], 1.6), furos=B(p, K24), filete=1.6, janelas=True)


def cuboide():
    p = [(-9, -4), (-8.5, 4.5), (0, -4.6), (0, 4.6), (9, -4), (8.5, 4)]
    return dict(esp=1.3, blocos=_rede(p, 3.5, [(0, 1), (0, 2), (1, 3), (2, 4), (3, 5), (4, 5)], 1.8), furos=B(p, K24), filete=1.8, janelas=True)


def tmt1():
    """Primeira tarsometatarsal: três furos no cuneiforme medial e três no metatarso, o primeiro de compressão."""
    h = [(-15, 0), (-7.5, -4.6), (-7.5, 4.6), (10, 0), (19, 0), (27, 0)]
    return dict(esp=1.5, blocos=[[(x, y, 3.8) for x, y in h[:3]], [(-7.5, -3, 3.8), (-7.5, 3, 3.8), (2, 0, 4.2)], [(2, 0, 4.2), (27, 0, 3.9)]], furos=B(h[:3], K24) + [(10, 0, "C", K24, 1, 0)] + B(h[4:], K24), filete=4)


def tmt2():
    """Ponte dorsal da segunda tarsometatarsal: dois furos no cuneiforme intermédio e quatro no metatarso."""
    h = [(-7.0, -3.7), (-7.0, 3.7), (10, 0), (17.5, 0), (25, 0), (32.5, 0)]
    return dict(esp=1.4, blocos=[[(-7, -3.7, 3.5), (-7, 3.7, 3.5)], [(-7, -2, 3.5), (-7, 2, 3.5), (1, 0, 3.6)], [(1, 0, 3.6), (10, 0, 3.6)], [(10, 0, 3.6), (32.5, 0, 3.5)]], furos=B(h, K24), filete=4)


def mtf1():
    """Artrodese metatarsofalângica: quatro furos no metatarso, o oval de compressão, e três na falange."""
    h = [(-10.5, -4.5), (-10.5, 4.5), (-28.5, 0), (-37, 0), (9.5, -4.5), (9.5, 4.5), (18, 0)]
    return dict(esp=1.5, blocos=[[(-10.5, -4.5, 3.8), (-10.5, 4.5, 3.8)], [(-10.5, -3.4, 3.8), (-10.5, 3.4, 3.8), (-19.5, 0, 4.2)], [(-19.5, 0, 4.2), (-37, 0, 3.8)], [(-10.5, -3, 3.8), (-10.5, 3, 3.8), (0, 0, 4.9)], [(0, 0, 4.9), (9.5, -4.5, 3.8), (9.5, 4.5, 3.8)], [(9.5, -3.4, 3.8), (9.5, 3.4, 3.8), (18, 0, 3.8)]],
                furos=B(h, K24) + [(-19.5, 0, "O", K24, 2.2, 0)], filete=4)


def mt1_osteotomia():
    """Osteotomia proximal do primeiro metatarso: quatro furos, dois de cada lado do corte."""
    h = [(-7.5, -4.4), (-7.5, 4.4), (7.5, -4.0), (7.5, 4.0)]
    return dict(esp=1.5, blocos=[[(x, y, 3.7) for x, y in h[:2]], [(x, y, 3.7) for x, y in h[2:]], [(-7.5, 0, 4.2), (7.5, 0, 4.2)]], furos=B(h, K24), filete=3.5)


D = {"placa_tibia_distal_anterolateral_7f": tibia_anterolateral(7), "placa_tibia_distal_medial_6f": tibia_medial(6), "placa_tibia_distal_posterior_T_3f": tibia_posterior_T(),
     "placa_fibula_distal_lateral_5f": fibula_lateral(5), "placa_fibula_distal_posterolateral_6f": fibula_posterior(6), "placa_gancho_maleolo_lateral_4f": maleolo_gancho(4), "placa_gancho_maleolo_medial_3f": maleolo_gancho(3),
     "placa_calcaneo_perimetral_13f": calcaneo_perimetral(), "placa_calcaneo_seio_tarso_8f": calcaneo_seio_tarso(), "placa_talus_colo_4f": talus_colo(), "placa_navicular_8f": navicular(), "placa_cuboide_6f": cuboide(),
     "placa_lisfranc_tmt1_6f": tmt1(), "placa_lisfranc_tmt2_6f": tmt2(), "placa_artrodese_mtf1_8f": mtf1(), "placa_hallux_osteotomia_4f": mt1_osteotomia()}
INCL = {                                                                # furo: (graus x, graus y, comprimento), calculados por inclinar.py
    "placa_tibia_distal_anterolateral_7f": {0: (0, 0, 40), 1: (0, 0, 40), 2: (-12, 0, 40), 3: (-6, 0, 40)},
    "placa_tibia_distal_medial_6f": {0: (-6, 6, 16), 1: (-18, -6, 16), 2: (-12, -6, 40), 3: (-18, 6, 40), 4: (0, 0, 36), 5: (0, 0, 32)},
    "placa_tibia_distal_posterior_T_3f": {0: (-6, 0, 34), 1: (-12, -6, 34), 2: (0, 0, 34), 3: (0, 0, 34), 4: (-6, 0, 34)},
    "placa_fibula_distal_lateral_5f": {0: (-6, -6, 16), 1: (6, -6, 14), 2: (0, 0, 16), 3: (0, 0, 16), 4: (6, 6, 16), 5: (0, 0, 16)},
    "placa_fibula_distal_posterolateral_6f": {0: (0, 0, 16), 1: (-6, 6, 16), 2: (6, -6, 16), 3: (0, 0, 16), 4: (0, 0, 16), 5: (0, 0, 16)},
    "placa_calcaneo_perimetral_13f": {0: (0, -6, 30), 1: (0, 0, 30), 2: (-6, 0, 32), 3: (6, -6, 30), 4: (6, 6, 28), 5: (0, 6, 32), 6: (6, 0, 32), 7: (0, 0, 26), 8: (0, 0, 28), 9: (0, -6, 28), 10: (-6, 0, 28), 11: (0, -6, 30)},
    "placa_calcaneo_seio_tarso_8f": {0: (0, 0, 30), 1: (0, 0, 28), 2: (0, 6, 28), 3: (12, 0, 28), 4: (0, 6, 32), 5: (6, 6, 30), 6: (6, 6, 32), 7: (-6, 0, 32)},
    "placa_talus_colo_4f": {0: (-12, 0, 14), 1: (6, 0, 14), 2: (0, 0, 14), 3: (0, 0, 12)},
    "placa_navicular_8f": {0: (12, 0, 16), 1: (12, -12, 16), 2: (6, -12, 16), 3: (0, 0, 16), 4: (-6, 0, 16), 5: (0, 0, 16), 6: (-6, 0, 16), 7: (0, 0, 16)},
    "placa_cuboide_6f": {0: (0, 0, 16), 1: (0, 0, 16), 2: (0, 0, 16), 3: (0, 0, 16), 4: (0, 0, 16), 5: (0, 0, 16)},
    "placa_lisfranc_tmt1_6f": {0: (-6, 0, 12), 1: (12, 0, 18), 2: (0, 12, 18), 4: (0, 0, 16), 5: (0, 0, 16)},
    "placa_lisfranc_tmt2_6f": {0: (0, 0, 16), 1: (6, 6, 16), 2: (0, 0, 12), 3: (0, 0, 12), 4: (6, 0, 10), 5: (6, 0, 8)},
    "placa_artrodese_mtf1_8f": {0: (-6, 0, 14), 1: (12, 0, 14), 2: (0, 0, 12), 3: (0, 0, 12), 4: (-6, 0, 12), 5: (12, 0, 12), 6: (0, 0, 10)},
    "placa_hallux_osteotomia_4f": {0: (0, 0, 16), 1: (-12, 6, 16), 2: (6, 0, 16), 3: (-12, -6, 16)},
}
for _p, _i in INCL.items():
    D[_p] = {**D[_p], "furos": [(*h[:4], *_i[n][:2]) if n in _i else h for n, h in enumerate(D[_p]["furos"])]}
PECAS = {i: _P(perfilada, pid=i, **d) for i, d in D.items()}
def obter(pid): return PECAS.get(pid)
def ids_lote(): return list(PECAS)
