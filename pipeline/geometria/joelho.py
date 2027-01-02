"""Lote 09: fêmur distal, patela e tíbia proximal (lado direito). Mesmas regras de anatomicas.py.
x nasce na articulação e cresce para a diáfise."""
from __future__ import annotations
import functools, math
import numpy as np
import parafusos
from anatomicas import perfilada, K24
from ombro import _entalhada
_P = functools.partial
K50, K35 = 6.6 / 5, .95                                                  # escala da cabeça roscada: 5,0 e 3,5 mm


def _haste(x0, n, passo, k, r, colo, desvio=0.0, tipo="C"):
    """Haste com n furos; desvio alterna os furos para os lados da linha média."""
    xs = [x0 + passo * i for i in range(n)]
    return xs, _entalhada(xs, r, colo) + [[(xs[-1], 0, r), (xs[-1] + .75 * r, 0, .72 * r)]], [(x, desvio * (-1) ** i, tipo, k, 1, 0) for i, x in enumerate(xs)]


def _desviar(d, lado, x0=6.0, x1=34.0):
    """Cabeça deslocada para trás em relação à haste: desenho em L suave."""
    y = lambda x: lado * (1 - float(np.clip((x - x0) / (x1 - x0), 0, 1)) ** 2 * (3 - 2 * float(np.clip((x - x0) / (x1 - x0), 0, 1))))
    return {**d, "blocos": [[(a, b + y(a), r) for a, b, r in g] for g in d["blocos"]], "furos": [(f[0], f[1] + y(f[0]), *f[2:]) for f in d["furos"]]}


def femur_lateral(n):
    """Condilar lateral 4,5/5,0: um furo fixo no centro, cinco em volta e haste combinada."""
    c = (12.0, 0.0); h = [(c[0] + 12 * math.cos(math.radians(a)), 12 * math.sin(math.radians(a))) for a in (144, -144, 72, -72)] + [(24.5, 0)]
    xs, b, f = _haste(44.0, n, 18.0, K50, 8.75, 7.9, 1.6)
    return dict(esp=5.0, blocos=[[(x, y, 6.9) for x, y in h], [(24.5, -5, 9), (24.5, 5, 9), (44, 0, 8.9)]] + b, furos=[(x, y, "B", K50, 0, 0) for x, y in [c] + h] + f+ [(-1.6, 0, "K", 1.05, 0, 0)], filete=12, material="aco")


def femur_medial(n):
    """Medial 3,5: dez furos na metáfise, haste de 14 em 14 mm."""
    h = [(0, -8.5), (0, 0), (0, 8.5), (9.5, -5.5), (9.5, 4.5), (19, -4), (19, 5), (30, 0), (41, 0), (52, 0)]; xs, b, f = _haste(68.0, n, 14.0, K35, 5.8, 5.0)
    return dict(esp=4.0, blocos=[[(x, y, 5.3) for x, y in h[:5]], [(9.5, -5.5, 5.3), (9.5, 4.5, 5.3), (19, -4, 5.3), (19, 5, 5.3)], [(19, -4, 5.3), (19, 5, 5.3), (34, 0, 6.2)], [(34, 0, 6.2), (68, 0, 5.8)]] + b, furos=[(x, y, "B", K35, 0, 0) for x, y in h] + f, filete=9, material="aco")


def osteotomia_femur():
    """Osteotomia medial: quatro 5,0 isolados no côndilo e quatro combinados alternados na haste."""
    h = [(0, -6.5), (0, 6.5), (12.5, -7.0), (12.5, 5.0)]; xs, b, f = _haste(38.0, 4, 16.0, K50, 8.0, 7.6, 2.0)
    return dict(esp=4.0, blocos=[[(x, y, 6.6) for x, y in h], [(12.5, -5, 7.5), (12.5, 4, 7.5), (38, 0, 8.0)]] + b, furos=[(x, y, "B", K50, 0, 0) for x, y in h] + f, filete=10)


def patela_malha():
    """Malha anterior de 13 furos 2,7: centro, anel de seis e seis pontas."""
    P = lambda r, a: (r * math.cos(math.radians(a)), r * math.sin(math.radians(a)))
    anel = [P(8.6, 60 * i) for i in range(6)]; fora = [P(14.6, 60 * i) for i in range(6)]; r, l = 2.9, 1.1
    b = [[(x, y, r)] for x, y in [(0, 0)] + anel + fora] + [[(*anel[i], l), (*anel[(i + 1) % 6], l)] for i in range(6)] + [[(0, 0, l), (*anel[i], l)] for i in (0, 2, 4)] + [[(*anel[i], l), (*fora[i], l)] for i in range(6)]
    return dict(esp=2.0, blocos=b, furos=[(x, y, "B", K24, 0, 0) for x, y in [(0, 0)] + anel + fora], filete=.9, janelas=True)


def patela_borda():
    """Borda lateral 2,4/2,7: seis furos em arco."""
    xs = [-13.5 + 5.4 * i for i in range(6)]
    return dict(esp=1.8, blocos=_entalhada(xs, 2.9, 2.0), furos=[(x, 0, "B", K24, 0, 0) for x in xs], filete=.8)


def tibia_lateral_35(n):
    """81 mm com 4 furos e 107 com 6: quatro na cabeça em fila, três oblíquos e haste combinada."""
    xs, b, f = _haste(29.5, n, 13.0, K35, 5.5, 4.8); ys = [-14.4, -4.8, 4.8, 14.4]; arco = lambda y: .010 * y * y
    h = [(arco(y), y) for y in ys] + [(9.5, -2.5), (15.8, 2.5), (22.0, -1.0)]
    return dict(esp=3.3, blocos=[[(arco(y), y, 5.0) for y in ys], [(3, -9, 5), (3, 9, 5), (12, 0, 7.5)], [(12, 0, 7.5), (29.5, 0, 5.6)]] + b, furos=[(x, y, "B", K35, 0, 0) for x, y in h] + f + [(-2.6, y, "K", 1.05, 0, 0) for y in (-9.6, 0, 9.6)], filete=8, material="aco")


def tibia_lateral_45(n):
    """82 mm com 4 furos e 18 a mais por furo; o primeiro da haste é oblíquo."""
    xs, b, f = _haste(28.0, n - 1, 18.0, K50, 8.0, 7.2); h = [(1.6, -12.5), (0, 0), (1.6, 12.5), (14.0, 0)]
    return dict(esp=4.5, blocos=[[(x, y, 6.6) for x, y in h[:3]], [(3, -8, 6.5), (3, 8, 6.5), (14, 0, 9.0)], [(14, 0, 9.0), (28, 0, 8.1)]] + b, furos=[(x, y, "B", K50, 0, 0) for x, y in h] + f + [(-4.0, y, "K", 1.05, 0, 0) for y in (-6.3, 6.3)], filete=10, material="aco")


def tibia_medial_35(n):
    """Três convergentes na cabeça, dois oblíquos e haste combinada."""
    xs, b, f = _haste(30.0, n, 13.0, K35, 5.5, 4.8); h = [(1.0, -10.0), (0, 0), (1.0, 10.0), (11.0, 2.0), (20.0, -1.0)]
    return dict(esp=3.3, blocos=[[(x, y, 5.2) for x, y in h[:3]], [(2, -6, 5), (2, 6, 5), (11, 0, 7.0)], [(11, 0, 7.0), (30, 0, 5.6)]] + b, furos=[(x, y, "B", K35, 0, 0) for x, y in h] + f + [(-2.2, y, "K", 1.05, 0, 0) for y in (-5, 5)], filete=8, material="aco")


def tibia_posteromedial(n):
    """Quatro redondos (o quarto fica vazio na montagem) e um oval longo na metáfise; 72 mm com 1 furo e 12,7 a mais por furo."""
    xs, b, f = _haste(60.0, n, 12.7, K35, 5.2, 4.5); h = [(0, -5.0), (0, 5.0), (11.5, 0)]
    return dict(esp=3.0, blocos=[[(0, -5, 4.9), (0, 5, 4.9), (11.5, 0, 6.2)], [(11.5, 0, 6.2), (30, 0, 5.2)], [(30, 0, 5.2), (60, 0, 5.2)]] + b, furos=[(x, y, "B", K35, 0, 0) for x, y in h] + [(32.0, 0, "O", K35, 5.0, 0)] + f + [(21.0, 0, "B", K35, 0, 0)], filete=7, material="aco")


def tibia_posterior(n):
    """Apoio posterior em T: três furos na cabeça."""
    xs, b, f = _haste(15.0, n, 12.0, K35, 5.0, 4.3, tipo="O"); h = [(0, -9.0), (0, 0), (0, 9.0)]; f = [(x, y, t, k, 1.4, 0) for x, y, t, k, _, _ in f]
    return dict(esp=2.5, blocos=[[(x, y, 4.8) for x, y in h], [(0, -4, 4.8), (0, 4, 4.8), (11, 0, 5.0)], [(11, 0, 5.0), (15, 0, 5.0)]] + b, furos=[(x, y, "B", K35, 0, 0) for x, y in h] + f, filete=6, material="aco")


def osteotomia_tibia(comp, meia):
    """Osteotomia de abertura: quatro 5,0 acima do corte; abaixo, dois combinados e dois isolados. Trecho liso sobre a abertura."""
    h = [(1.8, -meia), (0, 0), (1.8, meia), (14.5, 0)]; fim = comp - 6.6; xs = [fim - 9.5 - 15.0 * i for i in (3, 2, 1, 0)]
    return dict(esp=3.0, blocos=[[(x, y, 6.6) for x, y in h[:3]], [(4, -meia + 3, 6.6), (4, meia - 3, 6.6), (15, 0, 8.6)], [(15, 0, 8.6), (30, 0, 8.0)], [(30, 0, 8.0), (fim - 9, 0, 8.0)], [(fim - 9, 0, 8.0), (fim - 5, 0, 5.0)]],
                furos=[(x, y, "B", K50, 0, 0) for x, y in h] + [(x, 0, "C" if i < 2 else "B", K50, 1 if i < 2 else 0, 0) for i, x in enumerate(xs)], filete=9)


def oito(d):
    """Crescimento guiado: dois furos lisos, a d mm entre centros, e furo central para o fio."""
    return dict(esp=2.0, blocos=[[(-d / 2, 0, 5.2)], [(d / 2, 0, 5.2)], [(-d / 2, 0, 3.1), (d / 2, 0, 3.1)]], furos=[(s * d / 2, 0, "O", 1.28, 0, 0) for s in (-1, 1)] + [(0, 0, "K", .9, 0, 0)], filete=2.5)


D = {**{f"placa_femur_distal_lateral_{n}f": _desviar(femur_lateral(n), 5, 12, 44) for n in (5, 9)}, "placa_femur_distal_medial_4f": _desviar(femur_medial(4), -5, 10, 60), "placa_osteotomia_femur_medial": _desviar(osteotomia_femur(), -5, 12, 38),
     "placa_patela_malha_13f": patela_malha(), "placa_patela_borda_lateral_6f": patela_borda(),
     "placa_tibia_proximal_lateral_3p5_6f": _desviar(tibia_lateral_35(6), -7), "placa_tibia_proximal_lateral_4p5_6f": _desviar(tibia_lateral_45(6), -7), "placa_tibia_proximal_medial_3p5_6f": _desviar(tibia_medial_35(6), 6),
     "placa_tibia_posteromedial_4f": tibia_posteromedial(4), "placa_tibia_proximal_posterior_4f": tibia_posterior(4),
     "placa_osteotomia_tibia_padrao": _desviar(osteotomia_tibia(115.0, 11.0), 6, 8, 40), "placa_osteotomia_tibia_pequena": _desviar(osteotomia_tibia(112.0, 9.6), 6, 8, 40),
     "placa_osteotomia_tibia_cunha10": _desviar(osteotomia_tibia(115.0, 11.0), 6, 8, 40),                  # a mesma placa padrão, dobrada sobre a cunha aberta
     "placa_oito_12": oito(12.0), "placa_oito_16": oito(16.0)}
INCL = {                                                                # furo: (graus x, graus y, comprimento), calculados por inclinar.py
    "placa_femur_distal_lateral_9f": {0: (-18, -12, 74), 1: (-18, -18, 66), 2: (-6, -18, 66), 3: (-6, -12, 66), 4: (-6, -12, 66), 5: (0, 0, 60)},
    "placa_femur_distal_medial_4f": {0: (24, 18, 60), 1: (12, 18, 64), 2: (0, 18, 60), 3: (-12, 12, 56), 4: (0, 12, 56), 6: (0, 12, 50)},
    "placa_osteotomia_femur_medial": {0: (0, 12, 60), 1: (0, 6, 60), 2: (0, 12, 56), 3: (-18, 6, 56)},
    "placa_tibia_proximal_lateral_3p5_6f": {0: (-12, 0, 70), 1: (0, 12, 70), 2: (6, 12, 70), 3: (0, 6, 60), 4: (-6, 0, 58), 5: (-6, -6, 56), 6: (0, 0, 50)},
    "placa_tibia_proximal_lateral_4p5_6f": {0: (-18, 0, 56), 1: (-24, 0, 70), 2: (-12, 6, 60), 3: (0, 0, 56)},
    "placa_tibia_proximal_medial_3p5_6f": {0: (-12, -6, 60), 1: (-18, -12, 64), 2: (-12, -12, 60), 3: (-6, -6, 56), 4: (0, -6, 50)},
    "placa_osteotomia_tibia_padrao": {0: (-12, -12, 60), 1: (-18, -6, 60), 2: (-12, -6, 52), 3: (0, -6, 56)},
    "placa_osteotomia_tibia_cunha10": {0: (-12, 0, 58), 1: (-12, 0, 54), 2: (-18, -6, 56), 3: (-6, -6, 56)},
    "placa_osteotomia_tibia_pequena": {0: (-12, -12, 60), 1: (-12, -6, 60), 2: (-6, -6, 52), 3: (0, -6, 56)},
    "placa_tibia_posteromedial_4f": {0: (-12, 0, 56), 1: (-6, 18, 50), 2: (-6, 0, 50)},
    "placa_tibia_proximal_posterior_4f": {0: (0, 0, 40), 1: (0, 0, 40), 2: (-6, 0, 36)},
    "placa_patela_malha_13f": {0: (6, -6, 16), 1: (0, 0, 14), 2: (-6, -6, 14), 3: (-6, -6, 12), 4: (0, -6, 16), 5: (0, 0, 16), 6: (0, 0, 16), 7: (-12, -6, 14), 8: (0, 0, 10), 9: (0, 0, 8), 10: (0, 0, 14), 11: (0, 0, 14), 12: (0, -6, 14)},
    "placa_patela_borda_lateral_6f": {0: (0, 6, 20), 1: (24, -18, 26), 2: (12, -18, 30), 3: (0, -6, 30), 4: (-12, -6, 26), 5: (-6, -12, 18)},
}
for _p, _i in INCL.items():
    for _q in [q for q in D if q == _p or q.rsplit("_", 1)[0] == _p.rsplit("_", 1)[0] and q[-1] == "f"]:
        D[_q] = {**D[_q], "furos": [(*h[:4], *_i[n][:2]) if n in _i else h for n, h in enumerate(D[_q]["furos"])]}
PECAS = {i: _P(perfilada, pid=i, **d) for i, d in D.items()}
parafusos.TIPOS["canulado_4p5_rt"] = _P(parafusos.convencional, d=4.5, nucleo=3.1, passo=1.6, cabeca=6.5, chave=3.5, alt=3.2, canula=1.7, material="titanio", **parafusos.CAN)
EXTRAS = [f"parafuso_canulado_4p5_rtx{c}" for c in (16, 24, 32)]
def obter(pid): return PECAS.get(pid)
def ids_lote(): return list(PECAS) + EXTRAS
