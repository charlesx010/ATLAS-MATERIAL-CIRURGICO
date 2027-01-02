"""Lote 17: fixadores especiais. Medidas em mm; fontes em catalogo/gerar_fichas.py.
Anéis: plano XY, centro na origem, espessura de -e/2 a +e/2; furos no círculo de raio `raio_furos`. Meio anel: de 0 a 180 graus, com encaixe em degrau; o par é a mesma peça girada 180 graus em Z.
Parafusos de anel: face do anel em z=0, cabeça em +Z, corpo em -Z. O fio passa paralelo a Y, em x=FIO[tipo][0] e z=FIO[tipo][1].
Hastes: eixo Z, centro na origem. Junta do hexápode: centro da articulação na origem, anel em +Z, pino da articulação em X. Haste do hexápode: articulação de baixo em z=0 e a de cima em z=comprimento; a parte `haste` corre.
Grampo em C: origem no meio das pontas dos pregos, trilhos em X a +ALT mm em Z; lado_a é +X. Prego: ponta em z=0, corpo em +Z.
Minifixador: parafuso do conector em Z; barra paralela a X em (y=MINI["yb"], z=-MINI["h"]); fios paralelos a Y em x=±MINI["xf"], z=+MINI["h"]."""
from __future__ import annotations
import functools, math
import numpy as np
from manifold3d import CrossSection, Manifold
import externo, fios
from kit_hastes import cabo_T, cil, fino, suavizar, varrer
from nucleo import *
_P = functools.partial
AE, AP, AL, AN = "aco_escovado", "aco", "aluminio", "aluminio_escuro"
ANEL = dict(larg=14.0, esp=5.0, furo=8.0, passo=12.0)
HEX = dict(larg=16.0, esp=8.0, sep=9.0, orelha=13.0, junta=17.0)             # orelha: do contorno externo ao furo; junta: do centro da articulação à face do anel
MINI = dict(h=3.0, yb=4.0, xf=3.1)
ALT = 330.0
soma = lambda ms: Manifold.batch_boolean(list(ms), __import__("manifold3d").OpType.Add)


def raio_furos(diam): return diam / 2 + ANEL["larg"] / 2
def n_furos(diam): return int(round(math.pi * raio_furos(diam) / ANEL["passo"]))      # passos em 180 graus


def _setor(r0, r1, a0, a1, e0, e1, n):
    a = np.radians(np.linspace(a0, a1, max(3, int(n * (a1 - a0) / 360) + 1))); p = np.r_[np.c_[r1 * np.cos(a), r1 * np.sin(a)], np.c_[r0 * np.cos(a[::-1]), r0 * np.sin(a[::-1])]]; return prisma(p, e0, e1)


def _anel_perfil(r0, r1, e, c, n):
    """Coroa completa com arestas quebradas."""
    return revolver([(r0 + c, -e / 2), (r1 - c, -e / 2), (r1, -e / 2 + c), (r1, e / 2 - c), (r1 - c, e / 2), (r0 + c, e / 2), (r0, e / 2 - c), (r0, -e / 2 + c)], n)


def _furos(R, angs, r, e, n):
    b = .35; f = revolver([(0, -e / 2 - 1), (r + b + 1, -e / 2 - 1), (r, -e / 2 + b), (r, e / 2 - b), (r + b + 1, e / 2 + 1), (0, e / 2 + 1)], n); return soma(f.translate([R * math.cos(math.radians(a)), R * math.sin(math.radians(a)), 0]) for a in angs)


def anel(q, diam, arco=180.0):
    """Meio anel (180, com degrau), anel de 5/8 (225) ou arco femoral (120)."""
    f = fino(q); n = 360 if f else 90; W, e = ANEL["larg"], ANEL["esp"]; r0, r1, R = diam / 2, diam / 2 + W, raio_furos(diam); p = 180 / n_furos(diam); m = _anel_perfil(r0, r1, e, .5, n); c = 64 if f else 20
    if arco == 180:
        g = math.degrees((W / 2 + .2) / R); cu = _setor(r0 - 5, r1 + 5, -g, 180 + g, -e, e, 720); d = lambda s, a: _setor(r0 - 5, r1 + 5, a - g, a + g, 0 if s > 0 else -e, e if s > 0 else 0, 2880).translate([0, 0, -.02 * s]); m = (m ^ cu) - d(-1, 0).translate([0, 0, 0]) - d(1, 180); k = n_furos(diam); angs = [p * i for i in range(k + 1)]
        for a in (0, 180): m = m - (_setor(r0 - 5, r1 + 5, a - 2 * g, a + 2 * g, -e, e, 2880) - soma([_setor(r0 - 5, r1 + 5, *((a, a + 2.1 * g) if a == 0 else (a - 2.1 * g, a)), -e, e, 2880), Manifold.cylinder(2 * e, W / 2, W / 2, c, True).translate([R * math.cos(math.radians(a)), 0, 0])]))
    else:
        k = int(arco / p); a1 = k * p; a0 = (180 - a1) / 2 if arco < 180 else 0; fim = lambda a: Manifold.cylinder(e, W / 2, W / 2, c, True).translate([R * math.cos(math.radians(a)), R * math.sin(math.radians(a)), 0]); m = (m ^ _setor(r0 - 5, r1 + 5, a0, a0 + a1, -e, e, 720)) + fim(a0) + fim(a0 + a1); angs = [a0 + p * i for i in range(k + 1)]
    return {"anel": (m - _furos(R, angs, ANEL["furo"] / 2, e, c), AE)}


def rosca6(q, z0, z1, r=3.0):
    """Rosca M6 x 1 com pontas chanfradas."""
    b = rosca(r, r - .55, 1.0, z0, z1, BLOQUEADA, 40 if fino(q) else 10); return b ^ revolver([(0, z0), (r - .7, z0), (r + .05, z0 + .75), (r + .05, z1 - .75), (r - .7, z1), (0, z1)], 48 if fino(q) else 20)


def haste_roscada(q, L): return {"haste": (rosca6(q, -L / 2, L / 2), AP)}


def _hex(q, af, z0, z1, chanf=(True, True)):
    R = af / math.sqrt(3); h = z1 - z0; c = .9; e = .28 * af / 5; return prisma(sextavado(af), z0, z1) ^ revolver([(0, z0), (R - (c if chanf[0] else 0), z0), (R + .02, z0 + (e if chanf[0] else 0)), (R + .02, z1 - (e if chanf[1] else 0)), (R - (c if chanf[1] else 0), z1), (0, z1)], q["seg"])


def porca(q, h=5.0): return {"porca": (_hex(q, 10, 0, h) - cil(q, 3.02, -1, h + 1, .01) - revolver([(0, -.01), (3.7, -.01), (3.0, .7), (0, .7)], q["seg"]) - revolver([(0, h + .01), (3.7, h + .01), (3.0, h - .7), (0, h - .7)], q["seg"]), AP)}


FIO = {"canulado": (0.0, 1.4), "ranhurado": (3.9, .95)}
def parafuso_fio(q, tipo, L=16.0):
    """Prende o fio ao anel: canulado (fio pelo centro) ou ranhurado (fio ao lado do corpo)."""
    x, z = FIO[tipo]; h = 6.0; c = _hex(q, 10, 0, h, (False, True)) + cil(q, 5.0, 0, .6, .15) + rosca6(q, -L, -.8) + cil(q, 2.95, -1.5, .3, .01); f = Manifold.cylinder(40, .98, .98, 32 if fino(q) else 12, True).rotate([90, 0, 0]).translate([x, 0, z])
    if tipo == "ranhurado": c += Manifold.extrude(CrossSection.circle(6.6, q["seg"]), 2.4); f += Manifold.cube([1.96, 40, 3], True).translate([x, 0, z - 1.5])
    return {"parafuso": (c - f, AP)}


def parafuso_conexao(q, L=16.0): return {"parafuso": (_hex(q, 10, 0, 4.5, (False, True)) + rosca6(q, -L, -.8) + cil(q, 2.95, -1.5, .3, .01), AP)}


def arruela(q, h, ranhura=False):
    m = revolver([(3.25, 0), (6.1, 0), (6.5, .3), (6.5, h - .3), (6.1, h), (3.25, h)], q["seg"]); return {"arruela": (m - Manifold.cylinder(40, .98, .98, 32 if fino(q) else 12, True).rotate([90, 0, 0]).translate([FIO["ranhurado"][0], 0, h]) if ranhura else m, AP)}


def poste(q, furos, macho, dobradica=False):
    """Poste com furos em Y e base em z=0: fêmea (rosca interna) ou macho (pino roscado). Dobradiça: um furo e meia espessura."""
    L = 12.0 * furos + 9; n = 48 if fino(q) else 20; W = 12.0; E = 6.0; cs = CrossSection.batch_hull([CrossSection.square([W, 1], True).translate([0, 6.5]), CrossSection.circle(W / 2, q["seg"]).translate([0, L - W / 2])]); m = cs.extrude(E).rotate([90, 0, 0]).translate([0, E / 2, 0]); m += _hex(q, 10, 0, 7, (True, False)) + Manifold.batch_hull([_hex(q, 10, 6, 7, (False, False)), Manifold.cube([W, E, 1], True).translate([0, 0, 9.5])])
    zs = [L - W / 2 - 12.0 * i for i in range(furos)]; m -= soma(Manifold.cylinder(30, 3.5, 3.5, n, True).rotate([90, 0, 0]).translate([0, 0, z]) for z in zs)
    if dobradica: m -= Manifold.cube([40, 20, L]).translate([-20, 0, L - W - .6])
    m = m + rosca6(q, -10, .5) if macho else m - cil(q, 2.9, -1, 8, .2); return {"poste": (m, AE)}


def placa_conexao(q, n):
    d = 14.0; m = CrossSection.batch_hull([CrossSection.circle(7, q["seg"]).translate([x, 0]) for x in (-(n - 1) * d / 2, (n - 1) * d / 2)]); P_ = suavizar_contorno(np.asarray(max(m.to_polygons(), key=len)), .01, .8 if fino(q) else 2.5); return {"placa": (almofada(P_, -2.5, 2.5, .5, .5, 3) - soma(Manifold.cylinder(20, 4, 4, 48 if fino(q) else 20, True).translate([(i - (n - 1) / 2) * d, 0, 0]) for i in range(n)), AE)}


def soquete(q, L): return {"soquete": (_hex(q, 10, 0, L) - cil(q, 2.9, -1, 11, .1) - cil(q, 2.9, L - 11, L + 1, .1), AE)}


def haste_telescopica(q, L):
    """Tubo com janela e escala, haste M6 que corre e dois parafusos de trava. Centro na origem."""
    n = q["seg"]; a = -L / 2; t = revolver([(3.15, a), (5.6, a), (6, a + .4), (6, L / 2 - .4), (5.6, L / 2), (3.15, L / 2)], n); t -= Manifold.batch_hull([Manifold.cylinder(12, 1.4, 1.4, 24).rotate([0, 90, 0]).translate([0, 0, z]) for z in (a + 22, L / 2 - 22)]); t -= soma(Manifold.cube([.7, 2.6 if i % 5 else 4.4, .35], True).translate([0, 0, 0]).rotate([0, 0, 90]).translate([0, 5.95, a + 22 + 2 * i]) for i in range(int((L - 44) / 2) + 1))
    tr = [Manifold.cylinder(5, 2.2, 2.2, 24).rotate([-90, 0, 0]).translate([0, -9.2, z]) - Manifold.cylinder(2, 1.25, 1.25, 6).rotate([-90, 0, 0]).translate([0, -9.3, z]) for z in (a + 8, L / 2 - 8)]; base = rosca6(q, a - 14, a + 16)
    return {"tubo": (t - soma(Manifold.cylinder(5, 2.25, 2.25, 24).rotate([-90, 0, 0]).translate([0, -9.2, z]) for z in (a + 8, L / 2 - 8)), AE), "trava_base": (tr[0], AP), "trava_haste": (tr[1], AP), "base": (base, AP), "haste": (rosca6(q, L / 2 - 40, L / 2 + 40), AP)}


CUBO = dict(h=12.0, y=9.0)
def cubo_pino(q, n, d=5.0):
    """Cubo que prende n pinos de Schanz ao anel. Base em z=0 no eixo do parafuso; pinos paralelos a Y em x=CUBO["y"], z=CUBO["h"]/2 + 12 i."""
    H = CUBO["h"] * n; x = CUBO["y"]; cs = CrossSection.square([24, 14], True).offset(0); P_ = suavizar_contorno(np.asarray([(-7, -7), (15.5, -7), (15.5, 7), (-7, 7)], float), 2.0, .7 if fino(q) else 2.5); m = almofada(P_, 0, H, .6, .6, 3); k = 48 if fino(q) else 20; zs = [CUBO["h"] * (i + .5) for i in range(n)]
    m -= soma(Manifold.cylinder(40, d / 2 + .03, d / 2 + .03, k, True).rotate([90, 0, 0]).translate([x, 0, z]) for z in zs) + cil(q, 3.05, -1, H + 1, .01); tv = [Manifold.cylinder(9, 2.5, 2.5, k).rotate([0, 90, 0]).translate([x + d / 2 + .05, 0, z]) + _hex(q, 7, 0, 3.4, (True, False)).rotate([0, 90, 0]).translate([15.6, 0, z]) for z in zs]; m -= soma(Manifold.cylinder(30, 2.53, 2.53, k).rotate([0, 90, 0]).translate([x, 0, z]) for z in zs); return {"cubo": (m, AE), **{f"trava_{i + 1}": (t, AP) for i, t in enumerate(tv)}}


def tensionador(q):
    """Tensionador de fio: nariz apoiado no anel em z=0, corpo com escala e manopla em T na outra ponta. O fio passa pelo eixo Z."""
    n = q["seg"]; c = revolver([(1.1, 0), (4.5, 0), (5.2, .7), (5.2, 15), (8, 19), (11, 21), (11.6, 22), (11.6, 84), (11, 85), (1.1, 85)], n); c -= soma(revolver([(11.25, z), (13, z), (13, z + .5), (11.25, z + .5)], n) for z in np.arange(34, 75, 5)); c -= Manifold.batch_hull([Manifold.cylinder(20, 2.0, 2.0, 24).rotate([90, 0, 0]).translate([0, -4, z]) for z in (33, 76)]) + cil(q, 7.0, 30, 79, .4)
    hs = revolver([(1.1, 85.1), (6, 85.1), (6, 101), (9.6, 103), (9.6, 116), (8.6, 117), (1.1, 117)], n); hs -= soma(Manifold.cylinder(40, .7, .7, 4, True).translate([9.9 * math.cos(a), 9.9 * math.sin(a), 109]) for a in np.linspace(0, 2 * math.pi, 28, endpoint=False)); t = cil(q, 3.2, -44, 44, .8).rotate([0, 90, 0]).translate([0, 0, 110]) + soma(Manifold.sphere(5.4, 48 if fino(q) else 16).translate([x, 0, 110]) for x in (-44, 44)); eixo_ = Manifold.cylinder(60, 1.1, 1.1, 32, True).translate([0, 0, 110])
    return {"corpo": (c, AE), "manopla": (hs + (t - eixo_), AP), "indicador": (cil(q, 6.8, 46, 50, .3) - cil(q, 1.1, 40, 60, .01), AP)}


def chave(q, af=10.0, L=140.0):
    """Chave combinada: boca aberta inclinada 15 graus em z=0 e estrela na outra ponta. Plano XZ."""
    f = fino(q); n = 64 if f else 24; d = lambda r, z: CrossSection.circle(r, n).translate([0, z]); boca = CrossSection.square([af + .3, 30], True).translate([0, -9.0]).rotate(15); corpo = CrossSection.batch_hull([d(3.7, 8.5), d(4.4, L - 9)]); m = almofada(suavizar_contorno(np.asarray(max((d(11, 0) + corpo + d(8.6, L)).to_polygons(), key=len)), .7, .6 if f else 2), -2.6, 2.6, .7, .7, 3) - Manifold.extrude(boca, 20).translate([0, 0, -10]); m -= Manifold.batch_hull([Manifold.cylinder(2, 1.6, 1.6, 24).translate([0, z, 2.0]) for z in (22, L - 26)]) + Manifold.batch_hull([Manifold.cylinder(2, 1.6, 1.6, 24).translate([0, z, -4.0]) for z in (22, L - 26)]); m += cil(q, 8.4, -4, 4, .6).translate([0, L, 0]); m -= soma(prisma(sextavado(af + .1), -9, 9).rotate([0, 0, a]).translate([0, L, 0]) for a in (0, 30)); return {"chave": (m.rotate([90, 0, 0]), AP)}


def fio_liso(q, oliva=False):
    """Fio de Ilizarov 1,8 x 400 com ponta em baioneta (chata, de dois cortes)."""
    r = .9; n = 48 if fino(q) else 12; c = Manifold.cylinder(400, r, r, n).translate([0, 0, -400]); c -= Manifold.cube([4, 4, 9]).translate([-2, .55, -400.5]) + Manifold.cube([4, 4, 9]).translate([-2, -4.55, -400.5]); pt = Manifold.batch_hull([Manifold.cylinder(.02, .03, .03, 8).translate([0, 0, -400]), Manifold.cylinder(1, 2, 2, n).translate([0, 0, -398.2])]) + Manifold.cylinder(500, 3, 3, n).translate([0, 0, -398]); return {"fio": (c ^ pt, AP)}


def fio_cortado(q, d, comp, oliva=None, ponta=False):
    """Fio já cortado depois da montagem, para as cenas. Extremidade externa em z=0. oliva = (diâmetro, distância da ponta de baixo). ponta: mantém a rosca e o trocarte."""
    if ponta: return fios.fio(q, d, comp, 12 if d < 1.5 else 15, .5 if d < 1.5 else .6)
    r = d / 2; n = 48 if fino(q) else 12; c = revolver([(0, -comp), (r - .15, -comp), (r, -comp + .15), (r, -.15), (r - .15, 0), (0, 0)], n)
    if oliva: D, z = oliva; t = np.linspace(-math.pi / 2, math.pi / 2, 24 if fino(q) else 10); c += revolver([(0, -.75 * D)] + [(D / 2 * math.cos(a), .75 * D * math.sin(a)) for a in t[1:-1]] + [(0, .75 * D)], n).translate([0, 0, -comp + z])
    return {"fio": (c, AP)}


# ------------------------------------------------------------------ hexápode
def raio_haste(diam): return diam / 2 + HEX["larg"] + HEX["orelha"] - 7.0
def angulos_haste(diam):
    d = math.degrees(math.asin(HEX["sep"] / raio_haste(diam))); return [c + s * d for c in (0, 120, 240) for s in (-1, 1)]


def anel_hexapode(q, diam):
    """Anel inteiro com três orelhas a 0, 120 e 240 graus, cada uma com dois furos para as hastes. No outro anel a peça gira 60 graus."""
    f = fino(q); n = 360 if f else 90; W, e = HEX["larg"], HEX["esp"]; r0, r1, R = diam / 2, diam / 2 + W, diam / 2 + W / 2; c = 64 if f else 20; Rh = raio_haste(diam); ah = angulos_haste(diam); P = lambda R_, a: (R_ * math.cos(math.radians(a)), R_ * math.sin(math.radians(a)))
    cs = CrossSection.circle(r1, n)
    for k in range(3): cs += CrossSection.batch_hull([CrossSection.circle(7.5, c).translate(P(Rh, a)) for a in ah[2 * k:2 * k + 2]] + [CrossSection.circle(3, c).translate(P(r1 - 6, 120 * k + s * 17 * 80 / (diam / 2))) for s in (-1, 1)])
    P_ = suavizar_contorno(np.asarray(max(cs.to_polygons(), key=len)), 1.0, 1.2 if f else 4); m = almofada(P_, -e / 2, e / 2, .8, .8, 4 if f else 2) - revolver([(0, -e), (r0 + 1.2, -e), (r0, -e / 2 + .8), (r0, e / 2 - .8), (r0 + 1.2, e), (0, e)], n)
    k = int(round(2 * math.pi * R / 13.0 / 6)) * 6; an = [360 * i / k + 180 / k for i in range(k)]; m -= _furos(R, an, 4.0, e, c) + _furos(Rh, ah, 4.0, e, c); return {"anel": (m, AL)}


def junta(q):
    """Garfo com parafuso de ombro: gira no anel e deixa a haste inclinar em torno do pino X."""
    n = q["seg"]; J = HEX["junta"]; e = HEX["esp"]; b = cil(q, 7.0, J - 6.5, J, .6) + cil(q, 3.85, J - .1, J + e + .1, .01) + _hex(q, 10, J + e, J + e + 4.5, (False, True)) + cil(q, 6.3, J + e, J + e + .9, .2)
    ab = lambda s: (Manifold.batch_hull([Manifold.cylinder(2.6, 5.2, 5.2, 64 if fino(q) else 20).rotate([0, 90, 0]), Manifold.cube([2.6, 10.4, 1]).translate([0, -5.2, J - 7])])).translate([5.0 if s > 0 else -7.6, 0, 0]); corpo = (b + ab(1) + ab(-1)) ^ (Manifold.cylinder(80, 7.9, 7.9, n, True)); p = cil(q, 2.0, -7.5, 7.5, .3).rotate([0, 90, 0]); return {"garfo": (corpo - Manifold.cylinder(30, 2.02, 2.02, 32, True).rotate([0, 90, 0]), AE), "pino": (p, AP)}


HASTES_HEX = {"curta": (108.0, 91, 125), "media": (145.0, 118, 175), "longa": (200.0, 165, 265)}
def haste_hexapode(q, tipo):
    """Haste telescópica: tubo com escala e anel de ajuste embaixo, fuso em cima. `haste` e `olhal_b` correm juntos."""
    L, lo, hi = HASTES_HEX[tipo]; n = q["seg"]; k = 48 if fino(q) else 18; T = lo - 24; ol = lambda: (Manifold.sphere(4.85, k) + Manifold()) - Manifold.cylinder(20, 2.05, 2.05, k, True).rotate([0, 90, 0])
    t = revolver([(4.3, 12), (6.6, 12), (7.2, 12.6), (7.2, T - 12), (6.8, T - 11.5), (4.3, T - 11.5)], n); base = revolver([(0, 3.4), (2.9, 3.4), (2.9, 9), (6.2, 11.2), (7.2, 11.4), (7.2, 12), (4.3, 12), (4.3, 16), (0, 16)], n); t -= Manifold.batch_hull([Manifold.cylinder(12, 1.5, 1.5, 24).rotate([0, 90, 0]).translate([0, 0, z]) for z in (20, T - 20)]); t -= soma(Manifold.cube([1.0, 2.4 if i % 5 else 4.2, .35], True).translate([7.15, 2.9 if i % 5 else 3.8, 20 + 2 * i]) for i in range(int((T - 40) / 2) + 1))
    an = revolver([(3.15, T - 11.3), (8.0, T - 11.3), (8.6, T - 10.7), (8.6, T - .6), (8.0, T), (3.15, T)], n) - soma(Manifold.cylinder(40, .7, .7, 4).translate([8.9 * math.cos(a), 8.9 * math.sin(a), T - 20]) for a in np.linspace(0, 2 * math.pi, 24, endpoint=False)); z0 = L - (lo - 18); h = rosca6(q, z0, L - 9) + revolver([(0, L - 10), (3.0, L - 10), (4.2, L - 8.8), (4.2, L - 6.6), (2.9, L - 5.2), (2.9, L - 3.4), (0, L - 3.4)], n); ind = Manifold.cylinder(3, 4.2, 4.2, k).translate([0, 0, z0])
    return {"olhal_a": (ol() + (base - Manifold.cylinder(20, 2.05, 2.05, k, True).rotate([0, 90, 0])), AE), "tubo": (t, AN), "anel_ajuste": (an, AE), "haste": (ol().translate([0, 0, L]) + h + ind, AP)}


# ------------------------------------------------------------------ grampo em C
def _braco_c(q, pts, larg, esp, rasgos):
    """Chapa forjada no plano XZ (espessura em Y) com rasgos de alívio."""
    c = np.asarray(CrossSection.batch_hull([CrossSection.circle(r, 48).translate([x, z]) for x, z, r in pts[:2]]).to_polygons()[0]); cs = CrossSection([c])
    for (x0, z0, r0), (x1, z1, r1) in zip(pts[1:-1], pts[2:]): cs += CrossSection.batch_hull([CrossSection.circle(r0, 48).translate([x0, z0]), CrossSection.circle(r1, 48).translate([x1, z1])])
    P_ = suavizar_contorno(np.asarray(max(cs.to_polygons(), key=len)), 2.5, 1.5 if fino(q) else 7); m = almofada(P_, -esp / 2, esp / 2, 1.6, 1.6, 5 if fino(q) else 2)
    for (x0, z0), (x1, z1), r in rasgos: m -= Manifold.batch_hull([revolver([(0, -esp), (r + 2.0, -esp), (r, -esp / 2 + 1.6), (r, esp / 2 - 1.6), (r + 2.0, esp), (0, esp)], 40 if fino(q) else 16).translate([x, z, 0]) for x, z in ((x0, z0), (x1, z1))])
    return m.rotate([90, 0, 0])


def grampo_c(q, vao=140.0):
    """Grampo pélvico em C. vao: distância entre as pontas dos pregos de 190 mm. lado_a (+X) e lado_b correm nos trilhos; tubo_* roscam no braço e empurram o prego."""
    f = fino(q); n = q["seg"]; X = vao / 2 + 178.0; cx = lambda a, b, h, l, z, c: almofada(suavizar_contorno(np.asarray([(a, -l / 2), (b, -l / 2), (b, l / 2), (a, l / 2)], float), 2.0, .9 if f else 5), z - h / 2, z + h / 2, c, c, 3)
    tr = cx(-X * .62, X * .62, 15, 15, ALT, .8); ex = lambda: cx(X * .30, X + 4, 23, 23, ALT, 1.0) - cx(X * .2, X + 20, 15.4, 15.4, ALT, .1); ob = lambda r, z0, z1, x0, x1: Manifold.batch_hull([Manifold.cylinder(z1 - z0, r, r, 32).translate([x, 0, z0]) for x in (x0, x1)]); bt = ob(4.0, ALT + 9.5, ALT + 14.5, X * .36, X * .36 + 9)
    cabeca = cx(X - 34, X + 20, 34, 32, ALT, 2.5) - ob(3.9, ALT - 40, ALT + 40, X - 20, X - 4); trava = ob(3.6, ALT + 11.8, ALT + 19.0, X - 18, X - 6)
    zm = ALT * .47; sup = _braco_c(q, [(X + 6, ALT - 16, 14), (X + 17, ALT - 50, 15), (X + 22, zm + 40, 15), (X + 20, zm, 17)], 30, 20, [((X + 17, ALT - 58), (X + 20, ALT - 92), 8.0), ((X + 21.5, ALT - 118), (X + 22, zm + 34), 8.0)]) + cabeca
    inf = _braco_c(q, [(X + 20, zm, 16), (X + 18, zm - 45, 13), (X + 8, 40, 12), (X + 6, 0, 15)], 28, 13, [((X + 17.4, zm - 32), (X + 13, zm - 78), 7.0)]); vao_y = Manifold.cube([80, 13.5, 75], True).translate([X + 20, 0, zm - 20]); sup = sup - vao_y - cx(X - 60, X + 5, 23.3, 23.3, ALT, .1); ei = cil(q, 5.0, -13, 13, .8).rotate([90, 0, 0]).translate([X + 20, 0, zm]) + cil(q, 8.5, 10.05, 12.2, .6).rotate([90, 0, 0]).translate([X + 20, 0, zm]) + cil(q, 8.5, -12.2, -10.05, .6).rotate([90, 0, 0]).translate([X + 20, 0, zm]); fu = Manifold.cylinder(60, 5.03, 5.03, n, True).rotate([90, 0, 0]).translate([X + 20, 0, zm]); sup, inf = sup - fu, inf - fu
    barril = cil(q, 11.5, X - 12, X + 24, 1.5).rotate([0, 90, 0]); furo = Manifold.cylinder(400, 7.03, 7.03, n, True).rotate([0, 90, 0]).translate([X, 0, 0]); inf = inf + barril - furo
    L0, L1 = vao / 2 + 120, vao / 2 + 226; tb = rosca(7.0, 6.1, 2.5, L0, L1, CORTICAL, 72 if f else 10) ^ revolver([(0, L0), (6.2, L0), (7.05, L0 + 1), (7.05, L1 - 1), (6.2, L1), (0, L1)], n); tb += _hex(q, 11, L1 - 1, L1 + 11, (False, True)); tb -= Manifold.cylinder(400, 4.03, 4.03, n).translate([0, 0, L0 - 5]); tb = tb.rotate([0, 90, 0])
    o = {"trilho_interno": (tr, "titanio_ouro")}
    for s, l in ((1, "a"), (-1, "b")):
        for k, m, c in (("trilho", ex() - bt, "titanio_ouro"), ("botao", bt, AP), ("trava", trava, AP), ("braco_superior", sup, AN), ("braco_inferior", inf, AN), ("eixo", ei, AP), ("tubo", tb, AE)): o[f"{k}_{l}"] = (m if s > 0 else m.rotate([0, 0, 180]), c)
    return o


def prego_c(q, L):
    """Prego canulado do grampo em C: coroa de dentes em z=0, ombro e haste."""
    n = q["seg"]; m = revolver([(1.35, 0), (2.9, 0), (3.0, .3), (3.0, 16), (5.4, 21), (5.5, 22), (5.5, 52), (5.1, 53), (3.95, 54), (3.95, L - .8), (3.2, L), (1.35, L)], n); m -= soma(Manifold.cube([10, 1.1, 1.1], True).rotate([45, 0, 0]).rotate([0, 0, 30 + 60 * i]) for i in range(3)); return {"prego": (m, AE)}


# ------------------------------------------------------------------ minifixador
def conector_mini(q, fio=None):
    """Conector do minifixador: barra de 3 mm embaixo; em cima, dois fios ou outra barra de 3 mm (fio=None)."""
    n = 64 if fino(q) else 24; h = MINI["h"]; bar = Manifold.cylinder(60, 1.52, 1.52, n, True).rotate([0, 90, 0]).translate([0, MINI["yb"], -h]); fu = Manifold.cylinder(40, 1.78, 1.78, n, True); disc = lambda z0, z1, c: almofada(suavizar_contorno(np.asarray(CrossSection.batch_hull([CrossSection.circle(5.4, n), CrossSection.circle(3.2, n).translate([0, 4.2])]).to_polygons()[0]), .01, .5 if fino(q) else 1.6), z0, z1, c, c, 3)
    b = disc(-h - 3.6, -.05, .5) - bar - fu - Manifold.cube([40, 12, .5]).translate([-20, MINI["yb"], -h - .25])
    if fio: cma = revolver([(0, .05), (5.4, .05), (5.9, .5), (5.9, h + 2.2), (5.2, h + 2.7), (0, h + 2.7)], n) - fu - soma(Manifold.cylinder(40, fio / 2 + .02, fio / 2 + .02, 24, True).rotate([90, 0, 0]).translate([s * MINI["xf"], 0, h]) for s in (-1, 1)) - Manifold.cube([40, 40, .5], True).translate([0, 0, h]); top = h + 2.7
    else: cma = disc(-h - 3.6, -.05, .5).rotate([180, 0, 90]) ; cma = cma - fu - Manifold.cylinder(60, 1.52, 1.52, n, True).rotate([90, 0, 0]).translate([MINI["yb"], 0, h]); top = h + 3.6; cma = cma if cma.volume() else cma
    k = lambda z0, z1: _hex(q, 5.5, z0, z1); p = Manifold.cylinder(top + h + 3.6 + 5.4, 1.75, 1.75, n).translate([0, 0, -h - 3.6 - .2]) ^ Manifold.cylinder(60, 1.75, 1.75, n, True); p += k(top, top + 2.9) + _hex(q, 5.5, -h - 3.6 - 2.6, -h - 3.6)
    o = {"garra_barra": (b, AN), "garra_cima": (cma, AL), "parafuso": (p, AP)}
    if fio: x, y = sorted(cma.decompose(), key=lambda m: m.bounding_box()[2]); o["garra_cima"], o["tampa"] = (x, AL), (y, AL)
    return o


def barra_angulada(q):
    """Barra de 3 mm dobrada a 90 graus, braços de 18 e 26 mm medidos por fora."""
    P_ = suavizar([[26, 0, 0], [14, 0, 0], [3.2, 0, 0], [.9, 0, .9], [0, 0, 3.2], [0, 0, 10], [0, 0, 18]], .35 if fino(q) else 1.5) + np.array([-0.0, 0, 0]); P_ = P_ * [(26 - 1.5) / 26, 1, (18 - 1.5) / 18]; return {"barra": (fios.tubo(P_, 1.5, 48 if fino(q) else 16), AP)}


PECAS = {**{f"meio_anel_{d}": _P(anel, diam=float(d)) for d in (140, 160, 180, 200)}, "anel_cinco_oitavos_160": _P(anel, diam=160.0, arco=225.0), "arco_femoral_200": _P(anel, diam=200.0, arco=120.0),
    **{f"haste_roscada_6x{c}": _P(haste_roscada, L=float(c)) for c in (100, 150, 200)}, "haste_telescopica_100": _P(haste_telescopica, L=100.0), "haste_telescopica_150": _P(haste_telescopica, L=150.0),
    "parafuso_fio_canulado": _P(parafuso_fio, tipo="canulado"), "parafuso_fio_ranhurado": _P(parafuso_fio, tipo="ranhurado"), **{f"parafuso_conexao_{c}": _P(parafuso_conexao, L=float(c)) for c in (16, 30, 42)}, "porca_10": porca, "arruela_ranhurada": _P(arruela, h=3.0, ranhura=True), "arruela_espacadora_4": _P(arruela, h=4.0),
    "poste_femea_3f": _P(poste, furos=3, macho=False), "poste_macho_3f": _P(poste, furos=3, macho=True), "dobradica_femea": _P(poste, furos=1, macho=False, dobradica=True), "dobradica_macho": _P(poste, furos=1, macho=True, dobradica=True),
    "placa_conexao_3f": _P(placa_conexao, n=3), "placa_conexao_5f": _P(placa_conexao, n=5), "soquete_20": _P(soquete, L=20.0), "soquete_40": _P(soquete, L=40.0), "cubo_pino_1f": _P(cubo_pino, n=1), "cubo_pino_2f": _P(cubo_pino, n=2),
    "fio_ilizarov_1p8x400": fio_liso, "fio_ilizarov_cortado_200": _P(fio_cortado, d=1.8, comp=200.0), "fio_ilizarov_oliva_cortado_200": _P(fio_cortado, d=1.8, comp=200.0, oliva=(4.5, 110.0)), "tensionador_de_fio": tensionador, "chave_combinada_10": chave,
    "anel_hexapode_155": _P(anel_hexapode, diam=155.0), "anel_hexapode_180": _P(anel_hexapode, diam=180.0), "junta_hexapode": junta, **{f"haste_hexapode_{t}": _P(haste_hexapode, tipo=t) for t in HASTES_HEX},
    "grampo_pelvico_em_c": grampo_c, "prego_grampo_c_190": _P(prego_c, L=190.0), "prego_grampo_c_210": _P(prego_c, L=210.0),
    "fio_mini_1p25x100": lambda q: fios.fio(q, 1.25, 100, 12, .5), "fio_mini_1p6x100": lambda q: fios.fio(q, 1.6, 100, 15, .6), **{f"barra_mini_3x{c}": _P(externo.barra, d=3.0, comp=float(c)) for c in (25, 45, 60, 75)}, "barra_angulada_3": barra_angulada,
    "fio_mini_cortado_1p25x50": _P(fio_cortado, d=1.25, comp=50.0, ponta=True), "fio_mini_cortado_1p6x55": _P(fio_cortado, d=1.6, comp=55.0, ponta=True), "conector_mini_fio_1p25": _P(conector_mini, fio=1.25), "conector_mini_fio_1p6": _P(conector_mini, fio=1.6), "conector_mini_barra_barra": conector_mini}
ARTICULADAS = []
def obter(pid): return PECAS.get(pid)
def ids_lote(): return list(PECAS)
