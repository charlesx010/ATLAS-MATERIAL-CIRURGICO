"""Lote 05: placas de clavícula, escápula e tubérculo maior (lado direito). Mesmas regras de anatomicas.py.
x cresce para medial na clavícula e no acrômio, e para cima nas placas de escápula e úmero."""
from __future__ import annotations
import functools, math
import numpy as np
import fios
from anatomicas import perfilada, K24
from nucleo import *
_P = functools.partial


def _entalhada(xs, r, colo):
    """Contorno com cintura entre furos: facilita dobrar no plano."""
    b = [[(xs[0], 0, colo), (xs[-1], 0, colo)]]
    return b + [[(x - 1.6, 0, r), (x + 1.6, 0, r)] for x in xs]


def clav_superior(n):
    xs = [(i - (n - 1) / 2) * 13.0 for i in range(n)]; f = [(x, 0, "C", .95, 1 if x >= 0 else -1, 0) for x in xs]
    f += [(xs[0] - 7.6, 0, "K", .85, 0, 0), (xs[-1] + 7.6, 0, "K", .85, 0, 0)]
    b = _entalhada(xs, 5.4, 4.5) + [[(xs[0], 0, 5.2), (xs[0] - 7.4, 0, 2.7)], [(xs[-1], 0, 5.2), (xs[-1] + 7.4, 0, 2.7)]]
    return dict(esp=3.3, blocos=b, furos=f, filete=3)


def clav_lateral(n):
    """Extensão lateral com seis furos 2,7 divergentes; haste com n furos 3,5."""
    h = [(0, -4.4), (0, 4.4), (6.4, -5.2), (6.4, 5.2), (11.2, 0), (4.0, 0)]; xs = [22.0 + 13.0 * i for i in range(n)]
    f = [(x, y, "B", K24, -(x - 3) * 1.2, y * 3) for x, y in h] + [(x, 0, "C", .95, 1, 0) for x in xs] + [(xs[-1] + 7.6, 0, "K", .85, 0, 0)]
    b = [[(x, y, 3.0) for x, y in h], [(6.4, -5.2, 3.0), (6.4, 5.2, 3.0), (17, 0, 4.9)], [(17, 0, 4.9), (xs[0], 0, 4.7)]] + _entalhada(xs, 5.4, 4.5) + [[(xs[-1], 0, 5.2), (xs[-1] + 7.4, 0, 2.7)]]
    return dict(esp=3.0, blocos=b, furos=f, filete=3.5)


def gancho(prof):
    """5 furos, 69 x 11,2 x 3,4 mm. prof: da face inferior da placa ao topo do gancho, que desce atrás da clavícula e corre para lateral sob o acrômio."""
    f = [(7.5, -1.5, "B", .95, 0, 0), (18.0, -1.0, "B", .95, 0, 0)] + [(30.5 + 13.0 * i, 0, "C", .95, 1, 0) for i in range(3)]
    b = [[(7.5, -1.5, 5.8), (18.0, -1.0, 5.5)], [(9.0, 8.6, 3.0), (7.5, 0, 5.2), (14, 0, 5.0)], [(18.0, -1.0, 5.5), (27, 0, 5.5)], [(27, 0, 5.5), (63.2, 0, 5.6)]]
    def g(q, esp):
        fino = q["seg"] > 64; r = 1.9; zt = -prof - r; z0 = esp / 2; c = 3.6; a = np.linspace(0, math.pi / 2, 14)[1:]; X, Y = 7.0, 15.0
        p = [(X, 6.0, z0), (X, Y - c, z0)] + [(X, Y - c + c * math.sin(t), z0 - c * (1 - math.cos(t))) for t in a]
        p += [(X, Y, zt + c)] + [(X - c * (1 - math.cos(t)), Y, zt + c - c * math.sin(t)) for t in a] + [(X - 18.0, Y - 1.5, zt - .6)]
        P = fios.densificar(np.array(p), .25 if fino else 1.0); s = np.r_[0, np.cumsum(np.linalg.norm(np.diff(P, axis=0), axis=1))]
        return fios.tubo(P, np.interp(s, [0, 5, 12, s[-1] - 2.2, s[-1] - .8, s[-1]], [1.5, 1.62, r, r, .8 * r, .25 * r]), 36 if fino else 12)
    return dict(esp=3.4, blocos=b, furos=f, filete=4, extra=g)

def escapula(n, passo, material="titanio", esp=2.4):
    """Placa estreita e entalhada das bordas: bloqueados 2,7/3,5."""
    xs = [(i - (n - 1) / 2) * passo for i in range(n)]
    return dict(esp=esp, blocos=_entalhada(xs, 4.4, 3.2), furos=[(x, 0, "B" if i % 3 else "O", .80, 0 if i % 3 else 1.2, 0) for i, x in enumerate(xs)], filete=2)


def acromio():
    """Seis furos: três na cabeça larga sobre o acrômio, três na espinha."""
    h = [(0, 5.0), (0, -5.0), (9.0, 0)]; xs = [20.5 + 10.5 * i for i in range(3)]
    return dict(esp=2.4, blocos=[[(0, 5, 4.2), (0, -5, 4.2), (9, 0, 4.6)]] + _entalhada([9.0] + xs, 4.4, 3.3), furos=[(x, y, "B", .80, 0, 0) for x, y in h] + [(x, 0, "O" if i == 1 else "B", .80, 1.2 if i == 1 else 0, 0) for i, x in enumerate(xs)], filete=3)


def glenoide():
    """Quatro furos na margem posterior da glenoide e colo."""
    p = [(14.0, 1.5), (5.0, -1.0), (-5.0, -1.0), (-15.0, 1.5)]
    return dict(esp=2.4, blocos=[[(a[0], a[1], 3.5), (b[0], b[1], 3.5)] for a, b in zip(p[:-1], p[1:])] + [[(x, y, 4.5)] for x, y in p], furos=[(x, y, "B", .80, -x * .8, 0) for x, y in p], filete=3)


def tuberculo():
    """Placa curta do tubérculo maior: cinco furos bloqueados na cabeça, dois na haste e furos de sutura na borda."""
    h = [(0, -6.5), (0, 6.5), (-7.5, 0), (-13.5, -6.0), (-13.5, 6.0)]; s = [(6.2, y) for y in (-7.5, -2.5, 2.5, 7.5)] + [(-6.6, 11.6), (-6.6, -11.6)]
    f = [(x, y, "B", .95, -x * .8 - 5, y * (2.4 if x > -10 else 4.2)) for x, y in h] + [(-25.5, 0, "O", .95, 2.0, 0), (-38.0, 0, "C", .95, -1, 0)] + [(x, y, "K", .95, 0, 0) for x, y in s]
    b = [[(2.0, -6.5, 6.4), (2.0, 6.5, 6.4), (-13.5, -6.2, 6.6), (-13.5, 6.2, 6.6)], [(-6.6, 9.0, 4.8), (-6.6, -9.0, 4.8)], [(-13.5, 0, 9.5), (-24, 0, 5.4)], [(-24, 0, 5.4), (-40, 0, 5.3)]]
    return dict(esp=2.4, blocos=b, furos=f, filete=6)


D = {
    "placa_clavicula_superior_6f": clav_superior(6), "placa_clavicula_superior_7f": clav_superior(7), "placa_clavicula_superior_8f": clav_superior(8),
    "placa_clavicula_lateral_5f": clav_lateral(5), "placa_clavicula_lateral_3f": clav_lateral(3),
    "placa_gancho_clavicula_12": gancho(12), "placa_gancho_clavicula_15": gancho(15), "placa_gancho_clavicula_18": gancho(18),
    "placa_escapula_borda_lateral_10f": escapula(10, 9.0), "placa_escapula_borda_medial_9f": escapula(9, 9.5),
    "placa_escapula_acromio_6f": acromio(), "placa_escapula_glenoide_4f": glenoide(), "placa_tuberculo_maior": tuberculo(),
}
PECAS = {i: _P(perfilada, pid=i, **d) for i, d in D.items()}
def obter(pid): return PECAS.get(pid)
def ids_lote(): return list(PECAS)
