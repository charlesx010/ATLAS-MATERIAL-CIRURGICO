"""Lote 08: fêmur proximal (lado direito). Plano local: x = distal, z = lateral (para fora do osso), y = z × x.
Origem: cruzamento do eixo do barril (ou da lâmina) com a face óssea da placa. O eixo entra no colo na direção `direcao(ang)`."""
from __future__ import annotations
import functools, math
import numpy as np
import manifold3d as m3
from manifold3d import Manifold, CrossSection
from nucleo import *
import parafusos, placas, trauma
from anatomicas import molde, perfilada
_P = functools.partial
K50, K73 = 6.6 / 5, 2.0                                                  # escala da cabeça roscada: 5,0 e 7,3 mm


def direcao(ang):
    a = math.radians(ang); return np.array([math.cos(a), 0, -math.sin(a)])


def _faces(m, larg, esp, x1, refino):
    """Face óssea côncava e face externa abaulada, como nas placas retas."""
    arc = .05 * larg
    def f(V):
        y2 = (V[:, 1] / (larg / 2)) ** 2; z = V[:, 2] / esp; t = suave(V[:, 0], x1 - .9 * larg, x1 + .5)
        V[:, 2] = ((1 - z) * arc * (1 - y2) + z * (esp - arc * y2)) * (1 - .25 * t); return V
    return deformar(m, f, refino)


def _furos(q, esp, lista):
    """lista: (x, tipo). O = oval de compressão 4,5; B = bloqueado 5,0; R = redondo para esponjoso 6,5."""
    cort, pos = [], []
    for x, t in lista:
        if t == "O": c, z = placas.furo_dcp(q, esp, 4.06, 2.47, 1.73, 2), esp + .6
        elif t == "R": c, z = placas.furo_redondo(q, esp, 4.1, 3.4), esp + .6
        else: c, z = trauma._furo_bloqueado(q, esp / K50).scale([K50] * 3).translate([0, 0, esp - .08]), esp - .08
        cort.append(c.translate([x, 0, 0])); pos.append((np.array([x, 0, z]), np.array([0, 0, 1.0]), t))
    return Manifold.batch_boolean(cort, m3.OpType.Add), pos


def placa_barril(q, pid, ang, barril, x1, furos, larg=19.0, esp=5.8, r_ext=6.3, r_int=4.1, chanfro=.55, x0=None, material="aco", so_placa=False, r_boca=None):
    """Placa com barril: DHS, DCS e base do sistema de colo. so_placa: sem o barril, para medir o assentamento."""
    fino = q["seg"] > 64; qq = placas._q(q, max(5, len(furos))); r = larg / 2 - .01; u = direcao(ang); s = math.sin(math.radians(ang)); n = q["seg"]
    x0 = -(r_ext / s + 1.2) if x0 is None else x0
    p = almofada(contorno_suave([(x0 + r * .92, r), (x1 - r * .92, r)], .45 if fino else 2.2), 0, esp, .24 * esp, .12 * esp, 7 if fino else 3)
    p = _faces(p, larg, esp, x1, .9 if fino else 2.8); cort, pos = _furos(qq, esp, furos); p -= cort; placa_barril.furos = pos
    if so_placa: return {"placa": (p, material)}
    sobe = 3.2 * esp / s                                                  # o cilindro passa da face externa e é aparado nela
    b = revolver([(0, -sobe), (r_ext + 1.9, -sobe), (r_ext + 1.9, .6), (r_ext + .5, 3.2), (r_ext, 5.5), (r_ext, barril - .8), (r_ext - .8, barril), (0, barril)], n)
    b = orientar(b, [0, 0, 0], u) ^ Manifold.cube([200, 200, 200]).translate([-100, -100, esp - 200 - .05])
    lim = almofada(contorno_suave([(x0 + r * .92, r), (x1 - r * .92, r)], .6 if fino else 2.4), -300, esp - .05, .24 * esp, .1, 5 if fino else 3)
    def abaular(V): V[:, 2] -= .05 * larg * (V[:, 1] / (larg / 2)) ** 2 * suave(V[:, 2], 0, esp); return V
    lim = deformar(lim ^ Manifold.cube([300, 300, 60], True).translate([0, 0, -20]), abaular, .9 if fino else 2.8)           # a boca do barril acompanha a face externa da placa
    m = p + (b ^ (lim + orientar(Manifold.cylinder(barril + 5, 30, 30, 48), u * 4.0, u)))
    boca = r_boca or r_int + 1.1
    oco = revolver([(0, -60), (boca, -60), (boca, -esp / s + 4.6), (r_int, -esp / s + 5.8), (r_int, barril + 2), (0, barril + 2)], n)
    if chanfro:                                                          # dois planos no barril: a haste desliza sem girar
        oco -= Manifold.cube([60, 4, barril + 20], True).translate([0, r_int - chanfro + 2, barril / 2 + 6]) + Manifold.cube([60, 4, barril + 20], True).translate([0, -r_int + chanfro - 2, barril / 2 + 6])
        oco += Manifold.cylinder(60 - esp / s + 4.6, boca, boca, n).translate([0, 0, -60])
    return {"placa": (m - orientar(oco, [0, 0, 0], u), material)}


def placa_lamina(q, pid, ang, lamina, x1, furos, larg=16.0, esp=5.6, h=6.5, material="aco", so_placa=False):
    """Placa-lâmina: peça única, lâmina em U de 16 mm de largura. Origem no meio da espessura da lâmina, na face óssea."""
    fino = q["seg"] > 64; qq = placas._q(q, max(5, len(furos))); u = direcao(ang)[[0, 2]]; w = np.array([u[1], -u[0]]); w *= np.sign(w[0]); a = 1.0; J = m3.JoinType.Round; n = 48 if fino else 16
    sh = CrossSection([np.array([[-h * .45, a], [x1 - a, a], [x1 - a, esp - a], [-h * .45, esp - a]])[::1]])
    if sh.area() < 0: sh = CrossSection([np.array([[-h * .45, a], [x1 - a, a], [x1 - a, esp - a], [-h * .45, esp - a]])[::-1]])
    t0 = -(esp - a) / math.sin(math.radians(ang)); e = h / 2 - a
    P = np.array([u * t0 - w * e, u * (lamina - 4) - w * e, u * (lamina - a) - w * (e * .1), u * (lamina - a) + w * e * .1, u * (lamina - 4) + w * e, u * t0 + w * e])
    lam = CrossSection([P]) if CrossSection([P]).area() > 1 else CrossSection([P[::-1]])
    lam ^= CrossSection.square([400, 200 + esp - a]).translate([-200, -200])
    if so_placa: c = sh
    else: c = (sh + lam).offset(3.5, J, 2, n).offset(-3.5, J, 2, n).offset(-1.2, J, 2, n).offset(1.2, J, 2, n)
    m = c.extrude(larg - 2 * a).rotate([90, 0, 0]).translate([0, larg / 2 - a, 0])
    r = larg / 2 - a; m ^= CrossSection(Manifold.batch_hull([Manifold.cylinder(1, r, r, 3 * n).translate([x1 - a - r, 0, 0]), Manifold.cube([1, 2 * r, 1]).translate([-90, -r, 0])]).slice(.5).to_polygons()).extrude(400).translate([0, 0, -300])
    m = m.minkowski_sum(Manifold.sphere(a, 20 if fino else 8))
    if not so_placa:                                                     # perfil em U: canal na face proximal da lâmina, e cantos da ponta cortados
        U, WW = np.array([u[0], 0, u[1]]), np.array([w[0], 0, w[1]]); s = -1 if WW[0] > 0 else 1; B = np.eye(3, 4)
        B[:, 0], B[:, 1], B[:, 2] = np.cross(WW * s, U) * 1.0, WW * s, U
        if np.linalg.det(B[:, :3]) < 0: B[:, 0] *= -1
        canal = Manifold.batch_hull([Manifold.cylinder(lamina + 30, 1.9, 1.9, n).translate([k, h / 2 + .2 + d, 9]) for k in (-3.6, 3.6) for d in (0, 5)])
        m -= canal.transform(B)
        for k in (-1, 1): m -= Manifold.cube([8, 30, 8], True).rotate([0, 45, 0]).translate([k * (larg / 2 + 2.6), 0, lamina + 2.6]).transform(B)
    cort, pos = _furos(qq, esp, furos); placa_lamina.furos = pos
    return {"placa": (m - cort, material)}


# ---------------------------------------------------------------- parafusos do quadril
def deslizante(q, comp, d=12.7, haste=8.0, rosca_comp=22, material="aco"):
    """Parafuso deslizante: haste de 8 mm com dois planos, rosca larga na ponta e rosca interna na cauda."""
    q = parafusos._q(q); p = parafusos._corpo(q, d, 7.4, 3.5, comp, parafusos.ESPONJOSA, 0, rosca_comp, haste, 2.6, canais=3, ponta=5.5, prof=.22, romba=.5)
    p -= revolver([(haste / 2 - .5, .1), (haste / 2 + 1, .1), (haste / 2 + 1, -.5), (haste / 2, -.5)], q["seg"])
    for s in (-1, 1): p -= Manifold.cube([20, 2, comp - rosca_comp - 5], True).translate([0, s * (haste / 2 - .6 + 1), -(comp - rosca_comp - 5) / 2 - .01])
    p -= Manifold.cylinder(comp + 4, 1.3, 1.3, q["seg"] // 2).translate([0, 0, -comp - 2])
    p -= rosca(2.06, 1.68, .8, -29, .5, trauma.CORTICAL, q["seg_rosca"]) ^ Manifold.cylinder(28.5, 5, 5, 24).translate([0, 0, -28])
    return {"parafuso": (p - Manifold.cube([2.4, 20, 5], True), material)}


def compressao(q, comp=36, material="aco"):
    """Parafuso de compressão: entra na cauda do parafuso deslizante e puxa a cabeça do fêmur contra a placa."""
    return parafusos.convencional(q, comp, 4.0, 3.25, .8, 10.0, 4.0, 4.4, material, canais=0, romba=.8, ponta=1.0, perfil=trauma.CORTICAL)


def lamina_helicoidal(q, comp, haste=8.0, d=12.4, alas=34.0, material="aco"):
    """Lâmina helicoidal para a placa com barril: haste de 8 mm e quatro alas torcidas."""
    fino = q["seg"] > 64; R, c, n = d / 2, 3.1, 160 if fino else 56; a = np.linspace(0, 2 * math.pi, n, endpoint=False); k = np.abs(np.cos(2 * a))
    r = c + (R - c) * np.clip((k - .82) / .15, 0, 1) ** .7
    al = prisma(np.c_[r * np.cos(a), r * np.sin(a)], comp - alas, comp, 90, 60 if fino else 12)
    al ^= revolver([(0, comp - alas - 1), (haste / 2, comp - alas - 1), (haste / 2, comp - alas), (R + .1, comp - alas + 5), (R + .1, comp - 4.5), (R - 1.2, comp - 1.5), (c, comp), (0, comp)], q["seg"])
    h = revolver([(0, 0), (haste / 2 - .5, 0), (haste / 2, .5), (haste / 2, comp - alas), (c, comp - alas + 4), (c, comp - 3), (0, comp - 3)], q["seg"])
    for s in (-1, 1): h -= Manifold.cube([20, 2, comp - alas - 3], True).translate([0, s * (haste / 2 - .6 + 1), (comp - alas - 3) / 2 - .01])
    m = h + al - Manifold.cylinder(comp + 4, 1.3, 1.3, q["seg"] // 2).translate([0, 0, -2]) - Manifold.cylinder(28, 2.06, 2.06, q["seg"] // 2).translate([0, 0, -.1]) - Manifold.cube([2.4, 20, 5], True)
    return {"lamina": (m.rotate([180, 0, 0]), material)}


COLO = dict(graus=7.5, desvio=-1.1)                                       # o parafuso antirrotação nasce dentro do pino e sai dele por cima


def pino_colo(q, comp, d=10.0, material="titanio"):
    """Pino do sistema de colo: cilindro de ponta romba com túnel oblíquo para o parafuso antirrotação. +X = proximal."""
    R = d / 2; m = revolver([(0, 0), (R - .4, 0), (R, .4), (R, comp - 2.4), (R - .7, comp - .8), (R - 2.2, comp), (0, comp)], q["seg"])
    a = math.radians(COLO["graus"]); e = [math.sin(a), 0, math.cos(a)]
    m -= orientar(Manifold.cylinder(comp + 20, 3.3, 3.3, q["seg"]).translate([0, 0, -6]), [COLO["desvio"], 0, 0], e) + orientar(Manifold.cylinder(8, 3.9, 3.9, q["seg"]).translate([0, 0, -6]), [COLO["desvio"], 0, 0], e)
    for s in (-1, 1): m -= Manifold.cube([3.0, 2, 200], True).translate([0, s * (R + .55), 0])            # dois sulcos-guia
    m -= Manifold.cylinder(comp + 4, 1.25, 1.25, q["seg"] // 2).translate([-3.0, 0, -2]) ^ Manifold.cylinder(6, 9, 9, 16)
    return {"pino": (m.rotate([180, 0, 0]).rotate([0, 0, 0]), material)}


def antirrotacao(q, comp, d=6.4, material="titanio_azul"):
    """Parafuso antirrotação: cabeça roscada que trava no pino, haste lisa, rosca na ponta romba."""
    q = parafusos._q(q); p = parafusos._corpo(q, d, 4.6, 2.2, comp, parafusos.ESPONJOSA, -8, 26, 5.4, 0, canais=0, ponta=2.5, romba=.7)
    c = rosca(3.75, 3.3, .9, -8.5, .5, trauma.CORTICAL, q["seg_rosca"]) ^ revolver([(0, 0), (3.5, 0), (3.8, -.4), (3.8, -7.4), (3.2, -8.2), (0, -8.2)], q["seg"])
    return {"parafuso": (p + c - cortador_encaixe(estrela6(4.5, 3.22, 96 if q["seg"] > 64 else 36), 0, 3.6), material)}


def bloqueado_canulado(q, comp, d, nucleo, passo, cabeca, canula, material, **kw):
    p, mt = parafusos.bloqueado(q, comp + .07 * cabeca, d, nucleo, passo, cabeca, material, **kw)["parafuso"]
    return {"parafuso": (p - Manifold.cylinder(comp + 4, canula / 2, canula / 2, 40 if q["seg"] > 64 else 14).translate([0, 0, -comp - 2]), mt)}


# ---------------------------------------------------------------- placas moldadas
# As inclinações dos furos de 7,3 e 5,0 levam cada parafuso ao seu alvo na cabeça: na placa-gancho, 96 e 107 graus com a diáfise; na placa sem gancho, 101, 106 e 122. Nenhum chega a menos de 2,5 mm da cortical do colo.
GANCHO = [5.0, 12.0]                                                     # raio da curva e comprimento reto da ponta
def _ganchos(q, esp):
    """Dois ganchos que abraçam a ponta do trocânter maior."""
    fino = q["seg"] > 64; t = np.linspace(0, math.radians(118), 14 if fino else 7); R = GANCHO[0]; x0 = -16.0; m = Manifold()
    for y in (-6.3, 6.3):
        A = [(x0 + 8, esp / 2, 1.0)] + [(x0 - R * math.sin(a), esp / 2 - R + R * math.cos(a), 1.0 - .18 * a) for a in t]; d = np.array(A[-1][:2]) - A[-2][:2]; d /= np.linalg.norm(d)
        A += [(A[-1][0] + d[0] * .55 * GANCHO[1], A[-1][1] + d[1] * .55 * GANCHO[1], .6), (A[-1][0] + d[0] * GANCHO[1], A[-1][1] + d[1] * GANCHO[1], .12)]
        S = [Manifold.sphere(1.0, 24 if fino else 10).scale([2.0 * k, 3.0 * (.45 + .55 * k), 2.0 * k]).translate([x, y, z]) for x, z, k in A]
        for a, b in zip(S, S[1:]): m += Manifold.batch_hull([a, b])
    return m


def _haste(x0, n, p=18.0): return [(x0 + p * i, 0, "C", K50, 1, 0) for i in range(n)]


def trocanterica(q, pid, **kw):
    """Placa estabilizadora: encaixa por cima da placa com barril e sobe em colher sobre o trocânter maior."""
    from nucleo import deformar
    fino = q["seg"] > 64; n = 4; esp = 2.0; xs = [21.5 + 16 * i for i in range(n)]
    f = [(x, 0, "O", 1.33, 1.3, 0) for x in xs] + [(8.4 + d, 0, "K", 6.6, 0, 0) for d in (-3, 0, 3)] + [(-15.5 + d, 0, "K", 4.1, 0, 0) for d in (-2.6, 0, 2.6)]
    f += [(-29, y, "K", 1.45, 0, 0) for y in (-9, 0, 9)] + [(-38, y, "K", 1.45, 0, 0) for y in (-11, -4, 4, 11)] + [(-46.5, y, "K", 1.45, 0, 0) for y in (-7, 0, 7)]
    b = [[(0, 0, 10.5), (12, 0, 10.5)], [(12, 0, 10.5), (26, 0, 8.6)], [(26, 0, 8.6), (69, 0, 8.6)], [(0, 0, 10.5), (-20, 0, 10.0)], [(-20, 0, 10), (-32, -5, 9), (-32, 5, 9)], [(-32, -5, 9), (-32, 5, 9), (-42, -5, 8.6), (-42, 5, 8.6)]]
    m, mat = perfilada(q, "", esp, b, f, material="aco", filete=5.0)["placa"]; c = molde(pid); trocanterica.furos = perfilada.furos
    if c:
        s, x, z, k = (np.array(c[i]) for i in ("s", "x", "z", "k")); tx, tz = np.gradient(x, s), np.gradient(z, s); l = np.hypot(tx, tz); tx, tz = tx / l, tz / l
        def g(V):
            X, Z, TX, TZ, kk = (np.interp(V[:, 0], s, a) for a in (x, z, tx, tz, k)); h = V[:, 2] - kk * V[:, 1] ** 2; return np.c_[X - TZ * h, V[:, 1], Z + TX * h]
        m = deformar(m, g, .9 if fino else 2.6); trocanterica.furos = [(g(np.array([p]))[0], np.asarray(e, float), t) for p, e, t in perfilada.furos]
    return {"placa": (m, mat)}


O16 = lambda n, a=21.5: [(a + 16 * i, "O") for i in range(n)]
_dhs = lambda pid, ang, n, barril: _P(placa_barril, pid=pid, ang=ang, barril=barril, x1=14.0 + 16 * n, furos=O16(n))
PECAS = {
    "placa_dhs_135_2f": _dhs("placa_dhs_135_2f", 135, 2, 38.0), "placa_dhs_135_4f": _dhs("placa_dhs_135_4f", 135, 4, 38.0),
    "placa_dhs_130_4f": _dhs("placa_dhs_130_4f", 130, 4, 38.0), "placa_dhs_135_4f_barril_curto": _dhs("placa_dhs_135_4f_barril_curto", 135, 4, 25.0),
    "placa_dcs_95_8f": _P(placa_barril, pid="placa_dcs_95_8f", ang=95, barril=25.0, x1=142.0, furos=[(19.5, "R"), (34.5, "R")] + [(50.5 + 16 * i, "O") for i in range(6)], larg=16.0, esp=5.4),
    "placa_lamina_95_9f": _P(placa_lamina, pid="placa_lamina_95_9f", ang=95, lamina=80.0, x1=153.0, furos=[(15, "R"), (30, "R")] + [(48 + 16 * i, "O") for i in range(7)][:7]),
    "placa_lamina_130_4f": _P(placa_lamina, pid="placa_lamina_130_4f", ang=130, lamina=95.0, x1=77.0, furos=O16(4, 20.0)),
    "placa_colo_femoral_1f": _P(placa_barril, pid="placa_colo_femoral_1f", ang=130, barril=20.0, x1=27.0, furos=[(18.5, "B")], larg=15.5, esp=5.6, r_ext=6.6, r_int=5.1, chanfro=0, r_boca=6.0, material="titanio"),
    "placa_colo_femoral_2f": _P(placa_barril, pid="placa_colo_femoral_2f", ang=130, barril=20.0, x1=40.0, furos=[(18.5, "B"), (31.5, "B")], larg=15.5, esp=5.6, r_ext=6.6, r_int=5.1, chanfro=0, r_boca=6.0, material="titanio"),
    "placa_femur_proximal_6f": _P(perfilada, pid="placa_femur_proximal_6f", esp=6.0, material="aco", filete=14.0, blocos=[[(0, 6.0, 8.6), (13, -6.0, 8.6), (2, -3, 9), (12, 3, 9)], [(12, 0, 12), (34, 0, 9.5)], [(34, 0, 9.5), (146, 0, 8.75)]],
                                 furos=[(0, 6.0, "B", K73, -16.5, -2), (13, -6.0, "B", K73, 1, -13), (33, 0, "B", K50, 19.5, 8.5)] + _haste(51, 6)),
    "placa_femur_proximal_gancho_6f": _P(perfilada, pid="placa_femur_proximal_gancho_6f", esp=6.0, material="aco", filete=14.0, blocos=[[(-9, -4.0, 7), (-9, 4.0, 7), (0, 0, 11.0)], [(0, 0, 11.0), (20, 0, 9.5)], [(20, 0, 9.5), (133, 0, 8.75)]],
                                 furos=[(0, 0, "B", K73, 4.5, -7), (20, 0, "B", K50, 3.5, 1)] + _haste(38, 6), extra=_ganchos),
    "placa_estabilizadora_trocanterica": _P(trocanterica, pid="placa_estabilizadora_trocanterica"),
}
_Q = dict(passo=1.75, material="titanio_magenta", canula=2.9)
parafusos.TIPOS.update({
    "deslizante_dhs_12p7": deslizante, "compressao_dhs_4p0": compressao, "antirrotacao_colo_6p4": antirrotacao,
    "bloqueado_canulado_7p3": _P(bloqueado_canulado, d=7.3, nucleo=5.6, cabeca=10.0, **_Q), "bloqueado_canulado_5p0": _P(bloqueado_canulado, d=5.0, nucleo=4.3, passo=1.2, cabeca=6.6, canula=1.8, material="titanio_verde"),
})
LOTE = ["parafuso_deslizante_dhs_12p7x85", "parafuso_deslizante_dhs_12p7x100", "parafuso_deslizante_dhs_12p7x115", "parafuso_compressao_dhs_4p0x36", "lamina_dhs_12p4x100", "pino_colo_femoral_10x90", "pino_colo_femoral_10x105", "parafuso_antirrotacao_colo_6p4x85", "parafuso_antirrotacao_colo_6p4x100", "parafuso_bloqueado_canulado_7p3x90", "parafuso_bloqueado_canulado_5p0x80"]


def obter(pid):
    if pid in PECAS: return PECAS[pid]
    for pre, f in (("lamina_dhs_12p4x", lamina_helicoidal), ("pino_colo_femoral_10x", pino_colo)):
        if pid.startswith(pre): return _P(f, comp=int(pid[len(pre):]))
def ids_lote(): return list(PECAS) + LOTE
