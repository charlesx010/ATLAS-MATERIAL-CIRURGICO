"""Fios, pinos, cerclagem, hastes elásticas, grampos e botão (fase 2, lote 02). Ponta em -Z, medidas em mm."""
from __future__ import annotations
import functools, math, re
import numpy as np
from manifold3d import Manifold
from nucleo import *
import parafusos as pf
import trauma


# ---------------------------------------------------------------- base
def densificar(P, passo, fechado=False):
    """Curva suave que passa pelos pontos, reamostrada a passo igual."""
    from scipy.interpolate import CubicSpline
    P = np.asarray(P, float)
    if fechado: P = np.vstack([P, P[:1]])
    s = np.r_[0, np.cumsum(np.linalg.norm(np.diff(P, axis=0), axis=1))]
    c = CubicSpline(s, P, bc_type="periodic" if fechado else "natural")
    f = c(np.linspace(0, s[-1], 4000)); u = np.r_[0, np.cumsum(np.linalg.norm(np.diff(f, axis=0), axis=1))]
    n = max(8, int(u[-1] / passo)); g = np.linspace(0, u[-1], n + 1)
    Q = np.c_[[np.interp(g, u, f[:, k]) for k in range(3)]].T
    return Q[:-1] if fechado else Q


def tubo(P, r, seg=24, fechado=False, perfil=None, ref=None) -> Manifold:
    """Varredura ao longo de P. r: raio ou vetor de raios. perfil(ang, s) -> fator do raio (seções não circulares)."""
    P = np.asarray(P, float); N = len(P)
    T = (np.roll(P, -1, 0) - np.roll(P, 1, 0)) if fechado else np.gradient(P, axis=0)
    T /= np.linalg.norm(T, axis=1)[:, None]
    u = np.asarray(ref if ref is not None else ([1, 0, 0] if abs(T[0, 0]) < .8 else [0, 1, 0]), float)
    U = []
    for t in T:                                                 # transporte paralelo: sem torção artificial
        u = u - t * (u @ t); u /= np.linalg.norm(u); U.append(u)
    U = np.array(U); W = np.cross(T, U); giro = np.zeros(N)
    if fechado:
        v = U[-1] - T[0] * (U[-1] @ T[0]); erro = math.atan2(v @ W[0], v @ U[0]); giro = -erro * np.arange(N) / (N - 1)
    s = np.r_[0, np.cumsum(np.linalg.norm(np.diff(P, axis=0), axis=1))]
    R = np.broadcast_to(np.asarray(r, float), (N,)); a = np.linspace(0, 2 * math.pi, seg, endpoint=False); V = []
    for k in range(N):
        m = R[k] * (perfil(a, s[k]) if perfil else np.ones(seg)); b = a + giro[k]
        V.append(P[k] + (m * np.cos(b))[:, None] * U[k] + (m * np.sin(b))[:, None] * W[k])
    V = np.vstack(V); i = np.arange(seg); j = (i + 1) % seg; F = []
    for k in range(N if fechado else N - 1):
        A, B = k * seg, ((k + 1) % N) * seg
        F += [np.c_[A + i, A + j, B + j], np.c_[A + i, B + j, B + i]]
    if not fechado:
        c = len(V); V = np.vstack([V, P[0], P[-1]])
        F += [np.c_[j, i, np.full(seg, c)], np.c_[(N - 1) * seg + i, (N - 1) * seg + j, np.full(seg, c + 1)]]
    return de_malha(V, np.vstack(F))


def _trocarte(r, z):
    """Pirâmide de três faces com ápice em z, para aparar a ponta do fio."""
    h = 2 * r * 1.6
    return Manifold.cylinder(h, .01, 2 * r * 1.01, 3).translate([0, 0, z]) + Manifold.cylinder(2000, 2.02 * r, 2.02 * r, 3).translate([0, 0, z + h - .01])


def _sg(q): return 48 if q["seg"] > 64 else 28


# ---------------------------------------------------------------- fios e pinos retos
def fio(q, d, comp, rosca_ponta=0.0, passo=.6, oliva=None, material="aco"):
    """Fio ou pino de ponta trocarte. oliva = (diâmetro, distância da ponta)."""
    r = d / 2; p = Manifold.cylinder(comp, r, r, _sg(q)).translate([0, 0, -comp]) ^ _trocarte(r, -comp)
    if rosca_ponta:
        z1 = -comp + rosca_ponta
        env = Manifold.cylinder(rosca_ponta, r, r, _sg(q)).translate([0, 0, -comp]) ^ _trocarte(r, -comp)
        p = (p - Manifold.cylinder(rosca_ponta + 1, 2 * r, 2 * r, 24).translate([0, 0, -comp - 1])) + \
            (rosca(r, .80 * r, passo, -comp, z1 + .02, BLOQUEADA, 48 if q["seg"] > 64 else 16) ^ env)
    if oliva:
        D, z = oliva; t = np.linspace(-math.pi / 2, math.pi / 2, 24 if q["seg"] > 64 else 10)
        p += revolver([(0, -.75 * D)] + [(max(1e-3, D / 2 * math.cos(a)), .75 * D * math.sin(a)) for a in t[1:-1]] + [(0, .75 * D)], _sg(q)).translate([0, 0, -comp + z])
    return {"fio": (p, material)}


def haste_elastica(q, d, comp=440.0, material="titanio"):
    """Haste elástica: corpo reto, ponta curva e achatada."""
    r, fino = d / 2, q["seg"] > 64; L = 4.2 * d + 3; ang = math.radians(32)
    zs = np.r_[np.linspace(0, -(comp - L), 24 if fino else 6)[:-1]]; R = L / ang; t = np.linspace(0, ang, 26 if fino else 9)
    P = np.vstack([np.c_[zs * 0, zs * 0, zs], np.c_[R * (1 - np.cos(t)), 0 * t, -(comp - L) - R * np.sin(t)]])
    s0 = np.r_[0, np.cumsum(np.linalg.norm(np.diff(P, axis=0), axis=1))]; tot = s0[-1]
    def perfil(a, s):
        k = float(suave(np.array(s), tot - L, tot - .25 * L)); f = max(0., (s - (tot - .22 * L)) / (.22 * L)); f = math.sqrt(max(.10, 1 - f * f))
        ex, ey = (1 - .38 * k) * f, (1 + .12 * k) * f                   # achata no plano da curva
        return 1 / np.sqrt((np.cos(a) / ex) ** 2 + (np.sin(a) / ey) ** 2)
    return {"haste": (tubo(P, r, _sg(q), perfil=perfil, ref=[1, 0, 0]), material)}


# ---------------------------------------------------------------- cerclagem
def _torcao(r, voltas, n, folga=1.03):
    """Duas hélices opostas em torno de +X local; devolve a primeira, a segunda é o giro de 180 graus."""
    t = np.linspace(0, 1, n); a = 2 * math.pi * voltas * t; L = voltas * 5.2 * r
    return np.c_[L * t, folga * r * np.cos(a), folga * r * np.sin(a)]


def cerclagem(q, d=1.25, diam=32.0, voltas=5, material="aco"):
    """Fio em laço com as pontas torcidas, já fechado. Plano XY, centro na origem."""
    r, Ra, fino = d / 2, diam / 2 + d / 2, q["seg"] > 64; n = 90 if fino else 36
    h = _torcao(r, voltas, n); ini = Ra + 2.6 * d
    a = h + [ini, 0, 0]; b = h * [1, -1, -1] + [ini, 0, 0]
    t = np.linspace(.20, 2 * math.pi - .20, 48); arco = np.c_[Ra * np.cos(t), Ra * np.sin(t), 0 * t]
    P = densificar(np.vstack([a[::-1][:: 3], arco, b[::3]]), .35 if fino else 1.1)
    return {"cerclagem": (tubo(P, r, 20 if fino else 8), material)}


def _corda(d, n=8, avanco=9.0):
    return lambda a, s: 1 - .13 * (1 - np.abs(np.cos(n / 2 * (a - 2 * math.pi * s / (avanco * d)))) ** .6)


def cabo(q, d=1.7, diam=34.0):
    """Cabo trançado com trava: uma volta, extremidades paralelas dentro da trava."""
    r, fino = d / 2, q["seg"] > 64; Ra = diam / 2 + r; dz = 1.3 * d; c = [5.6 * d, 3.1 * d, 2.1 * d]
    t = np.linspace(.0, 2 * math.pi, 90); z = dz * (.5 - suave(t, .8, 2 * math.pi - .8))
    y0 = np.linspace(-c[0] / 2 - 2.2 * d, 0, 8)[:-1]
    P = np.vstack([np.c_[np.full(7, Ra), y0, np.full(7, dz / 2)], np.c_[Ra * np.cos(t), Ra * np.sin(t), z], np.c_[np.full(7, Ra), -y0[::-1], np.full(7, -dz / 2)]])
    corpo = tubo(densificar(P, .30 if fino else 1.2), r, 64 if fino else 14, perfil=_corda(d) if fino else None)
    k = almofada(suavizar_contorno(np.array([(-c[0] / 2, -c[1] / 2), (c[0] / 2, -c[1] / 2), (c[0] / 2, c[1] / 2), (-c[0] / 2, c[1] / 2)], float), .5 * d, .3 if fino else .9), -c[2] / 2, c[2] / 2, .3 * d, .3 * d, 7 if fino else 3)
    k = orientar(k, [Ra, 0, 0], [1, 0, 0], 0)
    for s in (-1, 1): k -= Manifold.cylinder(c[0] + 4, r * 1.04, r * 1.04, 32, True).rotate([90, 0, 0]).translate([Ra, 0, s * dz / 2])
    return {"cabo": (corpo, "cromo_cobalto"), "trava": (k, "titanio")}


# ---------------------------------------------------------------- grampo
def grampo(q, ponte, perna, larg=2.0, esp=1.6, conv=0.0, material="aco"):
    """Ponte em X, pernas para -Z. conv = convergência de cada perna (graus), forma livre do nitinol."""
    perna += .5 * esp - .1                                              # perna medida abaixo da ponte
    fino = q["seg"] > 64; rc = 1.4; c = math.radians(conv); x0 = ponte / 2
    meia = [(0, 0), (x0 * .5, 0), (x0 - rc * 1.6, 0), (x0 - rc, 0)] + [(x0 - rc + rc * math.sin(a), -rc + rc * math.cos(a)) for a in np.linspace(.2, math.pi / 2, 7)]
    meia += [(x0 - math.tan(c) * t, -rc - t) for t in np.linspace(.8, perna - rc, 9)]
    P = np.array([(-x, 0, z) for x, z in meia[::-1]] + [(x, 0, z) for x, z in meia[1:]])
    P = densificar(P, .25 if fino else .9); P[:, 2] -= esp / 2
    ex = 2 / 5
    def perfil(a, s): return 1 / ((np.abs(np.cos(a) / (esp / larg)) ** 5 + np.abs(np.sin(a)) ** 5) ** (1 / 5))
    g = tubo(P, larg / 2, 48 if fino else 12, perfil=perfil, ref=[1, 0, 0])
    for s in (-1, 1):                                                   # pontas em bisel
        p = P[0] if s < 0 else P[-1]
        g -= Manifold.cube([6, 6, 6], True).rotate([0, s * 38, 0]).translate([p[0] - s * (.15 + 3.9 * math.sin(math.radians(38)) * .62), 0, p[2] - 1.95])
    return {"grampo": (g, material)}


# ---------------------------------------------------------------- botão de sindesmose
def botao_sindesmose(q, vao=56.0, d_red=6.5, oblongo=(13.0, 3.4), esp=1.5):
    """Botão redondo lateral (z=0, para +Z) e oblongo medial (z=-vao), unidos por quatro cordões."""
    fino = q["seg"] > 64; sg = q["seg"]; fr = .62; px = 1.05
    R = revolver([(0, 0), (d_red / 2 - .35, 0), (d_red / 2, .35), (d_red / 2, esp * .55), (d_red / 2 - .6, esp), (0, esp)], sg)
    a, b = oblongo; r = b / 2; x = np.linspace(-math.pi / 2, math.pi / 2, 24 if fino else 8)
    ct = np.vstack([np.c_[a / 2 - r + r * np.cos(x), r * np.sin(x)], np.c_[-(a / 2 - r) - r * np.cos(x), -r * np.sin(x)]])
    O = almofada(ct, -vao - esp, -vao, .3, .3, 6 if fino else 3); cord = []
    for i, (sx, sy) in enumerate(((-1, -1), (1, -1), (1, 1), (-1, 1))):
        R -= Manifold.cylinder(esp * 3, fr, fr, 32, True).translate([sx * px, sy * px, esp / 2])
    for s in (-1, 1): O -= Manifold.cylinder(esp * 3, .95, .95, 32, True).translate([s * 1.9, 0, -vao - esp / 2])
    cr, sgc, pas = .42, 20 if fino else 7, .35 if fino else 2.5
    for sy in (-1, 1):                                                  # laço: desce, vira no oblongo, sobe, vira no redondo
        zt, zb = esp + cr, -vao - esp - cr; lo = []
        lo += [(px, sy * px, zz) for zz in np.linspace(esp - .2, -4, 5)] + [(1.5, sy * .5, zz) for zz in np.linspace(-9, -vao + 7, 7)] + [(1.9, sy * .45, -vao + 1), (1.9, sy * .45, zb + .5)]
        lo += [(1.1, sy * .45, zb), (0, sy * .45, zb - .05), (-1.1, sy * .45, zb)]
        lo += [(-1.9, sy * .45, zb + .5), (-1.9, sy * .45, -vao + 1)] + [(-1.5, sy * .5, zz) for zz in np.linspace(-vao + 7, -9, 7)] + [(-px, sy * px, zz) for zz in np.linspace(-4, esp - .2, 5)]
        lo += [(-.6, sy * px, zt), (0, sy * px, zt + .05), (.6, sy * px, zt)]
        cord.append(tubo(densificar(lo, pas, True), cr, sgc, True, perfil=(lambda a_, s: 1 + .07 * np.sin(3 * a_ + 4 * s)) if fino else None))
    f = cord[0] + cord[1]
    return {"botao_lateral": (R, "titanio"), "botao_medial": (O, "titanio"), "cordoes": (f, "sutura")}


# ---------------------------------------------------------------- banda de tensão na patela
def banda_tensao_patela(q):
    """Dois fios K e cerclagem em oito. Caminhos medidos na patela do atlas (catalogo/caminhos_patela.json)."""
    import json, os
    c = json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "catalogo", "caminhos_patela.json")))
    fino = q["seg"] > 64; out = {}
    for i, k in enumerate(c["fios_k"]):
        out[f"fio_k_{i + 1}"] = (tubo(densificar(k, .4 if fino else 1.6), c["d_fio_k"] / 2, _sg(q)), "aco")
    r = c["d_cerclagem"] / 2
    out["cerclagem"] = (tubo(densificar(c["oito"], .4 if fino else 1.3, True), r, 20 if fino else 8, True), "aco")
    n = np.array(c["no"]["eixo"]); o = np.array(c["no"]["origem"]); h = _torcao(r, 3.5, 60 if fino else 24, .96)
    M = np.c_[n, np.array(c["no"]["lado"]), np.cross(n, c["no"]["lado"])]
    a, b = [tubo((h * s) @ M.T + o, r, 20 if fino else 8) for s in ([1, 1, 1], [1, -1, -1])]
    out["no"] = (a + b, "aco")
    return out


# ---------------------------------------------------------------- parafuso bloqueado de ângulo variável
def angulo_variavel(q, comp, d=3.5, nucleo=2.9, passo=.8, cabeca=5.0, h=2.5, material="titanio_magenta"):
    """Cabeça esférica roscada: permite inclinar o parafuso na placa."""
    q = pf._q(q); R = cabeca / 2
    esf = lambda z: np.sqrt(np.clip(R ** 2 - (z + .85) ** 2 * 1.15, (.55 * R) ** 2, None))
    cab = rosca(esf, lambda z: esf(z) - .24, .4, -h - .5, 0, BLOQUEADA, q["seg_rosca"], entradas=2)
    cab ^= revolver([(0, 0), (R - .45, 0), (R + .1, -.45), (R + .1, -h + .3), (.66 * R, -h), (nucleo / 2, -h - .3), (0, -h - .3)], q["seg"])
    p = cab + trauma._corpo_rosqueado(d, nucleo, passo, comp, BLOQUEADA, q, z_topo=-h + .05, saida=.8)
    p -= cortador_encaixe(estrela6(3.35, 2.40, 96 if q["seg"] > 64 else 36), 0, 1.7)
    p -= revolver([(0, -.2), (1.62, -.2), (1.92, .1), (0, .1)], q["seg"])
    return {"parafuso": (p, material)}


_P = functools.partial
FIXAS = {
    **{f"fio_kirschner_{str(d).replace('.', 'p')}x{L}": _P(fio, d=d, comp=L) for d, L in ((1.0, 150), (1.6, 150), (2.0, 150), (2.5, 230))},
    **{f"fio_guia_rosqueado_{str(d).replace('.', 'p')}x{L}": _P(fio, d=d, comp=L, rosca_ponta=rp, passo=ps) for d, L, rp, ps in ((1.25, 150, 8, .5), (1.6, 150, 10, .6), (2.8, 300, 16, .9))},
    "fio_oliva_1p8x400": _P(fio, d=1.8, comp=400, oliva=(4.5, 170)),
    "pino_steinmann_3p0x230": _P(fio, d=3.0, comp=230), "pino_steinmann_4p0x210": _P(fio, d=4.0, comp=210), "pino_steinmann_5p0x200": _P(fio, d=5.0, comp=200),
    "haste_elastica_2p0x440": _P(haste_elastica, d=2.0), "haste_elastica_3p0x440": _P(haste_elastica, d=3.0), "haste_elastica_4p0x440": _P(haste_elastica, d=4.0),
    "cerclagem_1p25_laco32": cerclagem, "cabo_cerclagem_1p7_laco34": cabo,
    "grampo_nitinol_15x12": _P(grampo, ponte=15, perna=12, larg=1.9, esp=1.5, conv=7, material="nitinol"), "grampo_nitinol_20x20": _P(grampo, ponte=20, perna=20, larg=2.2, esp=1.8, conv=7, material="nitinol"),
    "grampo_aco_18x15": _P(grampo, ponte=18, perna=15, larg=2.0, esp=1.6),
    "botao_sindesmose": botao_sindesmose, "banda_tensao_patela": banda_tensao_patela,
}
PINO = dict(d=6.5, nucleo=4.4, passo=2.5, cabeca=8.0, chave=5.0, alt=5.0, haste=4.5, canula=2.95, material="titanio", **pf.CAN)
TIPOS = {"angulo_variavel_3p5": angulo_variavel, "epifisiolise_6p5_r16": _P(pf.convencional, rosca_comp=16, **PINO), "epifisiolise_6p5_r32": _P(pf.convencional, rosca_comp=32, **PINO)}
LOTE_02 = {"angulo_variavel_3p5": (16, 28, 44), "epifisiolise_6p5_r16": (60, 75, 90), "epifisiolise_6p5_r32": (80,)}


def obter(pid):
    if pid in FIXAS: return FIXAS[pid]
    m = re.fullmatch(r"parafuso_(.+)x(\d+)", pid)
    if m and m[1] in TIPOS: return functools.partial(TIPOS[m[1]], comp=int(m[2]))


def ids_lote(): return [f"parafuso_{t}x{c}" for t, cs in LOTE_02.items() for c in cs] + list(FIXAS)
