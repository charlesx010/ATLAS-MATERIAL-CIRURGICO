"""Lote 14: instrumental de haste intramedular e de quadril. Medidas em mm; fontes em catalogo/gerar_fichas.py.
Instrumento que trabalha na ponta (fio, fresa, broca, camisa, iniciador): ponta em z=0 e corpo em +Z, para ser posto pela ponta.
Chave e impactor: face de apoio em z=0, nariz em -Z. Guia de inserção e parafuso de conexão: no mesmo quadro da haste que prendem. Guia e impactor de placa de DHS: no quadro da placa.
Desenho próprio e genérico; nenhuma forma foi copiada de fabricante."""
from __future__ import annotations
import functools, math
import numpy as np
from manifold3d import CrossSection, Manifold
import hastes, trauma
from nucleo import *
_P = functools.partial
u_ = lambda v: np.asarray(v, float) / np.linalg.norm(v)
fino = lambda q: q["seg"] > 64


def suavizar(P, passo):
    """Curva suave que passa pelos pontos dados."""
    from scipy.interpolate import CubicSpline
    P = np.asarray(P, float); s = np.r_[0, np.cumsum(np.linalg.norm(np.diff(P, axis=0), axis=1) ** .5)]; c = CubicSpline(s, P); a = c(np.linspace(0, s[-1], 2000)); l = np.r_[0, np.cumsum(np.linalg.norm(np.diff(a, axis=0), axis=1))]
    k = np.linspace(0, l[-1], max(3, int(l[-1] / passo) + 1)); return np.stack([np.interp(k, l, a[:, i]) for i in range(3)], 1)


def varrer(q, P, a, b, n=2.0, normal=(0, 1, 0), borda=2.0):
    """Barra de seção superelíptica ao longo de P. b: meia-medida na direção `normal`; a: na outra. Pontas arredondadas. a e b aceitam um valor por ponto."""
    P = np.asarray(P, float); N = len(P); a, b = np.broadcast_to(a, N).astype(float), np.broadcast_to(b, N).astype(float); t = np.gradient(P, axis=0); t /= np.linalg.norm(t, axis=1)[:, None]; w = np.asarray(normal, float) - t * (t @ np.asarray(normal, float))[:, None]; w /= np.linalg.norm(w, axis=1)[:, None]; u = np.cross(w, t)
    k = 64 if fino(q) else 20; th = 2 * math.pi * (np.arange(k) + .5) / k; c, s = np.cos(th), np.sin(th); X, Y = np.sign(c) * np.abs(c) ** (2 / n), np.sign(s) * np.abs(s) ** (2 / n); fi = np.linspace(0, math.pi / 2, 8 if fino(q) else 4); an = []
    for f in fi[::-1]: an.append((P[0] - t[0] * borda * (math.sin(f) - 1), u[0], w[0], a[0] - borda * (1 - math.cos(f)), b[0] - borda * (1 - math.cos(f))))
    dentro = [i for i in range(N) if np.dot(P[i] - P[0], t[0]) > borda + .05 and np.dot(P[-1] - P[i], t[-1]) > borda + .05 or 2 < i < N - 3 and np.linalg.norm(P[i] - P[0]) > borda + .5 and np.linalg.norm(P[i] - P[-1]) > borda + .5]
    an += [(P[i], u[i], w[i], a[i], b[i]) for i in dentro]
    for f in fi: an.append((P[-1] + t[-1] * borda * (math.sin(f) - 1), u[-1], w[-1], a[-1] - borda * (1 - math.cos(f)), b[-1] - borda * (1 - math.cos(f))))
    V = np.vstack([p + np.outer(X * ai, ui) + np.outer(Y * bi, wi) for p, ui, wi, ai, bi in an]); m = len(an); V = np.vstack([V, an[0][0], an[-1][0]]); i = np.arange(k); j = (i + 1) % k; T = []
    for r in range(m - 1): T += [np.c_[i + k * r, j + k * r, j + k * (r + 1)], np.c_[i + k * r, j + k * (r + 1), i + k * (r + 1)]]
    T += [np.c_[j, i, np.full(k, k * m)], np.c_[i + k * (m - 1), j + k * (m - 1), np.full(k, k * m + 1)]]; T = np.vstack(T); vol = np.einsum("ij,ij->i", V[T[:, 0]], np.cross(V[T[:, 1]], V[T[:, 2]])).sum(); return de_malha(V, T if vol > 0 else T[:, ::-1])


def cil(q, r, z0, z1, c=.5, furo=0.0):
    """Cilindro com as duas bordas quebradas, com ou sem furo."""
    p = [(0, z0), (r - c, z0), (r - .3 * c, z0 + .3 * c), (r, z0 + c), (r, z1 - c), (r - .3 * c, z1 - .3 * c), (r - c, z1), (0, z1)]; m = revolver(p, q["seg"]); return m - Manifold.cylinder(z1 - z0 + 2, furo, furo, q["seg"] // 2).translate([0, 0, z0 - 1]) if furo else m


def punho(q, r, z0, z1, aneis=6):
    """Cabo de silicone com sulcos para os dedos."""
    L = z1 - z0; z = np.linspace(0, 1, 120 if fino(q) else 40); f = 1 - .10 * np.sin(math.pi * 2 * aneis * (z - .12) / .76) ** 2 * ((z > .12) & (z < .88)); e = np.minimum(1, np.sqrt(np.clip(1 - (1 - np.minimum(z, 1 - z) * L / 5).clip(0) ** 2, 0, 1)) * .45 + .55)
    return revolver([(0, z0), *zip(r * f * e, z0 + z * L), (0, z1)], q["seg"])


def helice(q, secao, z0, z1, passo):
    """Seção extrudada com torção à direita."""
    L = z1 - z0; return secao.extrude(L, max(2, int(L / (1.2 if fino(q) else 5))), 360 * L / passo).translate([0, 0, z0])


def secao_corte(q, r, nucleo, n, larg=.58):
    """Seção de broca ou fresa: círculo com n canais redondos."""
    k = 72 if fino(q) else 28; rc = (r - nucleo) * .5 / (1 - larg * .5) if n > 2 else .62 * r; c = CrossSection.circle(r, k)
    for i in range(n): a = 2 * math.pi * i / n; c -= CrossSection.circle(rc, k // 2).translate([(nucleo + rc) * math.cos(a), (nucleo + rc) * math.sin(a)])
    return c


def triflat(q, r, z0, z1):
    """Cauda de encaixe rápido: três faces e um sulco."""
    m = cil(q, r, z0, z1, .6)
    for a in (0, 120, 240): m -= Manifold.cube([r, 3 * r, 12]).translate([.80 * r, -1.5 * r, z1 - 12.01]).rotate([0, 0, a])
    return m - revolver([(r - .7, z1 - 17), (r + 1, z1 - 17.6), (r + 1, z1 - 14.4), (r - .7, z1 - 15)], q["seg"])


# ------------------------------------------------------------------ fios, fresas e brocas
def fio(q, d, comp, oliva=0.0, ponta="trocarte"):
    r = d / 2; n = 48 if fino(q) else 20
    if ponta == "trocarte":
        m = revolver([(0, 0), (r, 1.9 * d), (r, comp - .4), (r - .4, comp), (0, comp)], n)
        for a in (0, 120, 240): m -= Manifold.cube([4 * d, 4 * d, 8 * d]).translate([0, -2 * d, -4 * d]).rotate([0, 14, 0]).translate([.06 * d, 0, 0]).rotate([0, 0, a])
    else: m = revolver([(0, 0), (.6 * r, .12 * r), (r, .7 * r), *[(r, z) for z in np.arange(4, comp - 2, 3.0 if fino(q) else 9.0)], (r, comp - .4), (r - .4, comp), (0, comp)], n)
    if oliva: R = oliva / 2; m += revolver([(R * math.sin(a), 1.25 * R * (1 - math.cos(a))) for a in np.linspace(0, math.pi, 24 if fino(q) else 10)], n)
    for z in range(60, int(comp) - 20, 100) if fino(q) and comp > 300 and not oliva else (): m -= revolver([(r - .06, z), (r + 1, z), (r + 1, z + .5), (r - .06, z + .5)], n)
    return {"fio": (m, "aco")}


def fresa_flexivel(q, d, comp=480.0):
    """Cabeça de cinco lâminas que corta de frente e de lado; haste de mola dupla, canulada."""
    r, rh = d / 2, 3.0 if d <= 11 else 4.0; n = q["seg"]; nu = max(rh - .1, .60 * r); h = 21.0
    c = helice(q, secao_corte(q, r, nu, 5, .7), 0, h, 95) ^ revolver([(0, 0), (1.9, 0), (r * .62, .9), (r * .9, 3.0), (r, 6.5), (r, 14), (r * .86, 18), (rh + .1, h), (0, h)], n)
    c += revolver([(0, h - 6), (rh, h - 6), (rh, h + 8), (rh - .4, h + 9), (0, h + 9)], n); z1 = comp - 42
    if fino(q): mola = rosca(rh, rh - .42, 2.4, h + 8, z1 + 1, [(0, 0), (.14, .62), (.32, .95), (.5, 1), (.68, .95), (.86, .62)], 36, 2) ^ Manifold.cylinder(z1 - h - 7, 9, 9, 24).translate([0, 0, h + 8])
    else: mola = Manifold.cylinder(z1 - h - 7, rh - .1, rh - .1, 18).translate([0, 0, h + 8]).refine_to_length(14)
    m = c + mola + cil(q, 5.0, z1, z1 + 20, .8) + triflat(q, 4.0, z1 + 18, comp); return {"fresa": (m - Manifold.cylinder(comp + 4, 1.7, 1.7, 16 if fino(q) else 10).translate([0, 0, -2]), "aco")}


def broca(q, d, comp, canal, nucleo=None, n=2, canula=0.0, haste=None, cauda=4.0, marcas=(), ang=118, aco="aco"):
    r = d / 2; rh = (haste or d) / 2; nu = nucleo or .32 * r; hp = (r - canula / 2) / math.tan(math.radians(ang / 2)); z1 = comp - 40
    m = helice(q, secao_corte(q, r, nu, n), 0, canal, 5.2 * d if n == 2 else 8 * d) ^ revolver([(0, 0), (canula / 2, 0), (r, hp), (r, canal - 1.2 * d), (nu + .3, canal), (0, canal)], q["seg"])
    m += revolver([(0, canal - 1.6 * d), (nu, canal - 1.6 * d), (r, canal - .3 * d), (rh, canal + .2), (rh, z1 - 1), (rh - .5 if rh > cauda else cauda - .5, z1), (0, z1)], q["seg"]) + triflat(q, cauda if cauda < 1.6 * rh else rh, z1 - .6, comp)
    for z in marcas: m -= revolver([(rh - .07, z), (rh + 1, z), (rh + 1, z + .7), (rh - .07, z + .7)], q["seg"])
    if canula: m -= Manifold.cylinder(comp + 4, canula / 2, canula / 2, 24).translate([0, 0, -2])
    return {"broca": (m, aco)}


def fresa_tripla(q, d=8.0, barril=12.7, rebaixo=16.6, ate_barril=62.0, comp_barril=41.0, comp=250.0):
    """Fura, alarga para o barril e chanfra a entrada em um só passo. Anel de ajuste com trava."""
    zb, zr = ate_barril, ate_barril + comp_barril; n = q["seg"]
    m = helice(q, secao_corte(q, d / 2, 2.1, 2), 0, zb + 6, 48) ^ revolver([(0, 0), (1.3, 0), (d / 2, 1.7), (d / 2, zb + 6), (0, zb + 6)], n)
    m += helice(q, secao_corte(q, barril / 2, 4.1, 3, .7), zb, zr + 4, 90) ^ revolver([(0, zb), (d / 2, zb), (barril / 2, zb + 2.4), (barril / 2, zr + 4), (0, zr + 4)], n)
    m += helice(q, secao_corte(q, rebaixo / 2, 5.0, 4, .7), zr, zr + 20, 160) ^ revolver([(0, zr), (barril / 2 - .3, zr), (rebaixo / 2, zr + 3.2), (rebaixo / 2, zr + 16), (6.0, zr + 20), (0, zr + 20)], n)
    m += cil(q, 5.0, zr + 15, comp - 40, .6) + triflat(q, 4.0, comp - 41, comp); m -= Manifold.cylinder(comp + 4, 1.3, 1.3, 20).translate([0, 0, -2])
    a = cil(q, 11.5, zr + 24, zr + 40, 1.0, 5.05); a -= Manifold.batch_boolean([Manifold.cylinder(20, 1.0, 1.0, 12).translate([12.0 * math.cos(t), 12.0 * math.sin(t), zr + 22]) for t in np.linspace(0, 2 * math.pi, 24, endpoint=False)], __import__("manifold3d").OpType.Add); return {"fresa": (m, "aco"), "anel": (a, "aco_escovado")}


# ------------------------------------------------------------------ camisas
def camisa(q, ext, int_, comp, material, cabeca=None, dentes=6, serrilha=True, alt=12.0):
    """Tubo com ponta dentada e cabeça serrilhada."""
    R, r, n = ext / 2, int_ / 2 + .06, q["seg"]; C = (cabeca or ext + 6) / 2
    m = revolver([(0, 0), (R - .5, 0), (R, 1.2), (R, comp - alt), (C - .8, comp - alt), (C, comp - alt + .8), (C, comp - .8), (C - .8, comp), (0, comp)], n) - Manifold.cylinder(comp + 2, r, r, n).translate([0, 0, -1]) - revolver([(0, comp - 1.2), (r, comp - 1.2), (r + 1.0, comp + .1), (0, comp + .1)], n)
    for i in range(dentes): m -= Manifold.cube([2.2, 4 * R, 2.2], True).rotate([45, 0, 0]).rotate([0, 0, 0]).translate([0, 0, 0]).scale([1, 1, 1]) if False else Manifold.cylinder(3 * R, .95, .95, 4).rotate([0, 90, 0]).translate([0, 0, -.1]).rotate([0, 0, 360 * i / dentes])
    if serrilha: m -= Manifold.batch_boolean([Manifold.cylinder(alt - 3, .7, .7, 10).translate([(C + .25) * math.cos(t), (C + .25) * math.sin(t), comp - alt + 1.5]) for t in np.linspace(0, 2 * math.pi, int(2.2 * C), endpoint=False)], __import__("manifold3d").OpType.Add)
    return {"camisa": (m, material)}


def trocarte(q, d, comp, material, cabeca):
    r = d / 2 - .1; n = q["seg"]; C = cabeca / 2
    m = revolver([(0, 0), (r, 2.1 * r), (r, comp - 10), (C - .8, comp - 10), (C, comp - 9.2), (C, comp - .8), (C - .8, comp), (0, comp)], n)
    for a in (0, 120, 240): m -= Manifold.cube([8 * r, 8 * r, 16 * r]).translate([0, -4 * r, -8 * r]).rotate([0, 16, 0]).translate([.05 * r, 0, 0]).rotate([0, 0, a])
    return {"trocarte": (m, material)}


def camisa_entrada(q, ext=20.0, int_=17.0, comp=115.0):
    """Camisa larga de proteção da entrada, com cabo lateral vazado."""
    R = ext / 2; n = q["seg"]; m = revolver([(0, 0), (R - .6, 0), (R, .8), (R, comp - 20), (R + 3, comp - 17), (R + 3, comp - 1), (R + 2, comp), (0, comp)], n); c = np.array([R + 1, 0, comp - 10]); d = u_([1, 0, -.18]); L = 118
    P = np.array([c + d * k for k in np.linspace(0, L, 40)]); w = np.interp(np.linspace(0, L, 40), [0, 16, 34, L], [6.5, 6.5, 10.0, 10.0]); cabo = varrer(q, P, 3.0, w, 4.0, (0, 1, 0), 1.6)
    B = np.c_[d, [0, 1.0, 0], np.cross(d, [0, 1.0, 0])]; fe = CrossSection(Manifold.batch_hull([Manifold.cylinder(1, 5.6, 5.6, n // 2).translate([k, 0, 0]) for k in (44, L - 15)]).slice(.5).to_polygons()).extrude(30).translate([0, 0, -15]).transform(np.c_[B, c]); m = m + cabo - fe - Manifold.cylinder(comp + 2, int_ / 2 + .08, int_ / 2 + .08, n).translate([0, 0, -1])
    for i in range(8): m -= Manifold.cylinder(30, 1.3, 1.3, 4).rotate([0, 90, 0]).translate([0, 0, -.2]).rotate([0, 0, 45 * i])
    return {"camisa": (m, "aco_escovado")}


# ------------------------------------------------------------------ cabos, chaves e impacto
def cabo_T(q, z=0.0, L=70.0, r=5.0, larg=120.0, furo=1.75, rp=11.0):
    """Haste com travessa de silicone. Devolve (haste de aço, punho)."""
    zt = z + L; a = cil(q, r, z, zt + 6, .6) + Manifold.cylinder(larg - 24, 4.5, 4.5, q["seg"] // 2, True).rotate([0, 90, 0]).translate([0, 0, zt]) + cil(q, r + 5, zt - 12, zt - 2, 1.5)
    g = punho(q, rp, -larg / 2, larg / 2, 7).rotate([0, 90, 0]).translate([0, 0, zt]) - a; f = Manifold.cylinder(400, furo, furo, 24, True) if furo else Manifold(); return a, g, f


def mandril_T(q):
    """Mandril universal com cabo em T, canulado. z=0 na boca; o instrumento entra 32 mm."""
    a, g, f = cabo_T(q, 44, 62); m = revolver([(0, 0), (6.0, 0), (7.0, 1), (11.0, 16), (12.5, 18), (12.5, 40), (11, 44), (5, 48), (0, 48)], q["seg"]) - Manifold.batch_boolean([Manifold.cylinder(20, .9, .9, 10).translate([12.9 * math.cos(t), 12.9 * math.sin(t), 19]) for t in np.linspace(0, 2 * math.pi, 26, endpoint=False)], __import__("manifold3d").OpType.Add)
    m -= Manifold.cylinder(33, 4.1, 4.1, 32).translate([0, 0, -1])
    for i in range(3): m -= Manifold.cube([20, 1.2, 15]).translate([2, -.6, -1]).rotate([0, 0, 120 * i])
    return {"mandril": (m + a - f, "aco_escovado"), "punho": (g - f, "silicone_preto")}


def chave_T_hex(q, hexa=11.0, comp=250.0):
    """Chave sextavada com cabo em T, para o parafuso de conexão. Nariz de 9 mm abaixo de z=0."""
    a, g, _ = cabo_T(q, comp - 80, 72, 5.0, furo=0); m = prisma(sextavado(hexa - .1), -9, 22) ^ revolver([(0, -9), (5.2, -9), (6.6, -7.6), (6.6, 22), (0, 22)], q["seg"])
    return {"chave": (m + revolver([(0, 18), (6.0, 18), (6.6, 20), (6.6, 30), (5, 34), (5, comp - 79), (0, comp - 79)], q["seg"]) + a, "aco_escovado"), "punho": (g, "silicone_preto")}


def insersor_lamina(q, comp=330.0):
    """Insersor da lâmina helicoidal: nariz sextavado, haste canulada e cabeça para martelar."""
    zp = comp - 120; n = q["seg"]; h = prisma(sextavado(5.4), -8.5, 1) + revolver([(0, 0), (4.6, 0), (5.2, .6), (5.2, 14), (5.4, 15), (5.4, 60), (5.0, 62), (5.0, zp - 14), (9, zp - 12), (9, zp - 1), (7.5, zp), (6, zp), (6, comp - 14), (13, comp - 13), (14, comp - 12), (14, comp - 2), (12.5, comp), (0, comp)], n)
    c = Manifold.cylinder(comp + 30, 1.75, 1.75, 24).translate([0, 0, -12]); g = punho(q, 14.5, zp + .2, comp - 14.2, 5) - h; return {"haste": (h - c, "aco_escovado"), "punho": (g, "silicone_preto")}


def chave_dhs(q, comp=230.0):
    """Chave do parafuso deslizante: luva de 12,5 mm que abraça a cauda, com a travessa no plano da fenda, e cabo em T."""
    a, g, f = cabo_T(q, comp - 80, 70, 5.5, furo=1.4); m = revolver([(0, -24), (5.5, -24), (6.2, -23.2), (6.2, 26), (5.5, 30), (5.5, comp - 79), (0, comp - 79)], q["seg"]) - Manifold.cylinder(24.02, 4.1, 4.1, q["seg"] // 2).translate([0, 0, -24.02])
    m += Manifold.cube([2.2, 9, 2.4], True).translate([0, 0, -1.2]); return {"chave": (m + a - f, "aco_escovado"), "punho": (g - f, "silicone_preto")}


def impactor_placa(q, comp=190.0):
    """Impactor da placa de DHS: nariz de polímero que entra na boca do barril, cabo serrilhado."""
    n = q["seg"]; p = revolver([(0, -5), (4.4, -5), (5.0, -4.4), (5.0, 11), (9.0, 11.5), (9.6, 12.1), (9.6, 32), (7.5, 38), (0, 38)], n); h = revolver([(0, 30), (5.5, 30), (5.5, 39), (7.5, 40), (7.5, 92), (9, 96), (9, comp - 20), (8, comp - 16), (13, comp - 12), (14, comp - 10), (14, comp - 1.5), (12.5, comp), (0, comp)], n)
    h -= Manifold.batch_boolean([revolver([(8.5, z), (10, z - .9), (10, z + .9)], n) for z in np.arange(100, comp - 22, 3.0)], __import__("manifold3d").OpType.Add); return {"cabo": (h, "aco_escovado"), "nariz": (p - h, "peek")}


def iniciador(q):
    """Iniciador curvo canulado de 10 mm, ponta piramidal e cabo transversal. Curva para +X."""
    R, g0, g1 = 58.0, 20.0, 78.0; a = np.linspace(0, math.radians(g1), 60 if fino(q) else 16); P = [[0, 0, z] for z in np.linspace(14, g0 + 14, 8)]; P += [[R * (1 - math.cos(t)), 0, g0 + 14 + R * math.sin(t)] for t in a[1:]]; d = np.array([math.sin(a[-1]), 0, math.cos(a[-1])]); P += [list(np.array(P[-1]) + d * k) for k in np.linspace(4, 78, 20)]; P = np.array(P)
    m = varrer(q, P, 5.0, 5.0, 2.0, (0, 1, 0), .6) + revolver([(0, 0), (1.9, 0), (5.0, 11), (5.0, 24), (0, 24)], q["seg"])
    for k in range(4): m -= Manifold.cube([20, 20, 30]).translate([0, -10, -15]).rotate([0, 21, 0]).translate([1.55, 0, 0]).rotate([0, 0, 90 * k + 45]) ^ Manifold.cylinder(13, 20, 20, 24).translate([0, 0, -1])
    c = P[-1]; eixo = Manifold.cylinder(104, 5.5, 5.5, q["seg"] // 2, True).rotate([90, 0, 0]).translate(list(c)); m += eixo; g = punho(q, 14.0, -62, 62, 6).rotate([90, 0, 0]).translate(list(c + d * 2)) - m - Manifold.cube([24, 14, 24], True).translate(list(c - d * 10))
    return {"iniciador": (m - Manifold.cylinder(200, 1.75, 1.75, 24).translate([0, 0, -1]), "aco_escovado"), "punho": (max(g.decompose(), key=lambda k: k.volume()), "silicone_preto")}


def haste_reducao(q, d=8.5, comp=400.0):
    """Haste de redução: ponta curva que conduz o fio guia pelo foco da fratura."""
    a = np.radians(12); P = np.array([[0, 0, 0], [0, 0, 6]], float); R = 90.0; t = np.linspace(0, a, 12); X = np.c_[R * (np.cos(a - t) - math.cos(a)) * -1, np.zeros(12), R * (math.sin(a) - np.sin(a - t))]; X = np.vstack([X, X[-1] + np.outer(np.linspace(6, comp - X[-1, 2], 50 if fino(q) else 12), [0, 0, 1])]); X[:, 0] -= X[-1, 0]
    m = varrer(q, X, d / 2, d / 2, 2.0, (0, 1, 0), 2.6); c, g, _ = cabo_T(q, comp - 20, 78, 6.0, furo=0); return {"haste": (m + c, "aco_escovado"), "punho": (g, "silicone_preto")}


def haste_impacto(q, comp=300.0):
    """Haste universal: nariz sextavado de 11 no parafuso de conexão, batentes nas pontas para o martelo fenestrado."""
    m = (prisma(sextavado(10.9), -9, 2) ^ revolver([(0, -9), (5.2, -9), (6.6, -7.6), (6.6, 2), (0, 2)], q["seg"])) + cil(q, 12, 0, 12, 1.2) + cil(q, 5.5, 8, comp - 8, .5) + cil(q, 15, comp - 14, comp, 1.8); return {"haste": (m, "aco_escovado")}


def martelo(q):
    """Martelo fenestrado: cabeça com fenda que corre na haste universal. Origem no centro da cabeça, haste universal em Z, cabo em +X."""
    c = cil(q, 20, -32, 32, 2.4); k = cil(q, 5.5, 0, 150, .5).rotate([0, 90, 0]).translate([12, 0, 0]) + cil(q, 8.5, 0, 12, 1).rotate([0, 90, 0]).translate([15, 0, 0]); m = c + k; f = Manifold.batch_hull([Manifold.cylinder(80, 6.3, 6.3, q["seg"] // 2, True).translate([x, 0, 0]) for x in (0, -30)]); m -= f
    m += cil(q, 5.5, 0, 100, .5).rotate([0, 90, 0]).translate([155, 0, 0]); return {"martelo": (m, "aco_escovado"), "punho": (punho(q, 14, 0, 118, 6).rotate([0, 90, 0]).translate([150, 0, 0]) - m, "silicone_preto")}


# ------------------------------------------------------------------ guias de inserção
def _curta():
    """Eixos da haste cefalomedular curta: lâmina e bloqueio distal (ponto, direção para lateral)."""
    trauma.haste_cefalomedular(QUALIDADE["web"]) if not hasattr(trauma.haste_cefalomedular, "info") else None; i = trauma.haste_cefalomedular.info; d = np.array(i["e_dist"]); th = math.radians(6.0); Rc = 28 / th; z = 36 - 240 + 26; x = Rc * (1 - math.cos(th)) + (-58 - z) * math.sin(th); zz = -30 - Rc * math.sin(th) - (-58 - z) * math.cos(th)
    return dict(lamina=(np.zeros(3), -np.array(i["e_lam"])), distal=(np.array([x, 0, zz]), np.array([d[2], 0, -d[0]])), topo=36.0)


def _encaixe(q, r, topo, alto, larg_rasgo, furo=5.2):
    """Ponteira de aço que assenta na haste, com duas garras nos rasgos."""
    m = revolver([(0, topo), (r - .6, topo), (r, topo + .6), (r, topo + alto * .55), (max(r, 9.5), topo + alto * .8), (max(r, 9.5), topo + alto), (0, topo + alto)], q["seg"]); m += Manifold.cube([2 * r - .6, larg_rasgo, 4.0], True).translate([0, 0, topo]) ^ Manifold.cylinder(6, r - .2, r - .2, q["seg"]).translate([0, 0, topo - 3]); return m - Manifold.cylinder(300, furo, furo, q["seg"] // 2, True).translate([0, 0, topo])


def parafuso_conexao(q, topo, alto, rr=(4.72, 4.08)):
    """Parafuso oco que prende a haste ao guia. Mesmo quadro da haste."""
    z = topo + alto; m = revolver([(0, topo - 11), (rr[1] - .6, topo - 11), (rr[1], topo - 10.2), (rr[1], topo - 1), (4.9, topo + 1), (4.9, z), (9.2, z), (10, z + .8), (10, z + 13), (9, z + 14), (0, z + 14)], q["seg"]); m += rosca(rr[0] - .06, rr[1] - .04, 1.25, topo - 10.5, topo - 1, BLOQUEADA, q["seg_rosca"]) ^ Manifold.cylinder(9.5, 7, 7, 24).translate([0, 0, topo - 10.5])
    m -= prisma(sextavado(11), z + 4, z + 20) + Manifold.cylinder(300, 2.1, 2.1, 24, True).translate([0, 0, topo]); return {"parafuso": (m - Manifold.batch_boolean([Manifold.cylinder(9, .7, .7, 10).translate([10.3 * math.cos(t), 10.3 * math.sin(t), z + 2]) for t in np.linspace(0, 2 * math.pi, 22, endpoint=False)], __import__("manifold3d").OpType.Add), "aco_escovado")}


ALTO = 62.0; XB = -102.0                                                 # altura da ponteira; distância do braço de mira ao eixo da haste


def guia_cefalo(q):
    """Cabo de inserção em arco, de fibra de carbono, no plano da lâmina."""
    t = 36.0; z = t + ALTO - 12; P = suavizar([[13, 0, z], [-4, 0, z + .5], [-34, 0, z + 3], [-70, 0, z - 9], [-95, 0, z - 40], [XB, 0, z - 74], [XB, 0, 4]], 1.2 if fino(q) else 6); s = np.linspace(0, 1, len(P)); a = np.interp(s, [0, .12, .3, 1], [11, 11, 12.5, 11]); m = varrer(q, P, a, 14.0, 3.2, (0, 1, 0), 3.5)
    e = _encaixe(q, 8.5, t, ALTO, 3.2); m = m - Manifold.cylinder(200, 9.5, 9.5, q["seg"]).translate([0, 0, 0]) - Manifold.cylinder(60, 4.1, 4.1, 32, True).rotate([90, 0, 0]).translate([XB, 0, 14]); return {"cabo": (m, "composito_preto"), "ponteira": (e, "aco_escovado")}


def _bucha(q, o, d, t, ri, re, h): return orientar(cil(q, re, -h / 2, h / 2, .5, ri), o + d * t, d)


def braco_cefalo(q):
    """Braço de mira de 130 graus: furo da lâmina e furo do bloqueio distal."""
    c = _curta(); P = np.array([[XB - 24, 0, z] for z in np.linspace(34, -232, 200 if fino(q) else 30)]); m = varrer(q, P, 11.0, 17.0, 4.0, (0, 1, 0), 4.0); ps = {}
    for nome, r, re, h, cor in (("lamina", 8.08, 10.6, 50, "titanio_ouro"), ("distal", 5.58, 7.8, 34, "titanio_verde")):
        o, d = c[nome]; t = (XB - 24 - o[0]) / d[0]; B = cil(q, re + 6, -h / 2 + 2, h / 2 - 2, 2.0); m += orientar(B, o + d * t, d); m -= orientar(Manifold.cylinder(h + 60, re, re, q["seg"], True), o + d * t, d); ps["bucha_" + nome] = (_bucha(q, o, d, t, r, re, h), cor)
    k = cil(q, 4.0, -60, 13, .5) + cil(q, 15, -28, -14, 1.5); k -= Manifold.batch_boolean([Manifold.cylinder(20, 2.2, 2.2, 16, True).translate([16.2 * math.cos(t), 16.2 * math.sin(t), -21]) for t in np.linspace(0, 2 * math.pi, 9, endpoint=False)], __import__("manifold3d").OpType.Add); k = k ^ Manifold.cylinder(50, 30, 30, 24).translate([0, 0, -28])
    k = k.rotate([90, 0, 0]).translate([XB, 0, 14]); abra = almofada(contorno_suave([(-15, 15), (15, 15)], .8 if fino(q) else 3), 0, 8, 1.5, 1.5, 5 if fino(q) else 3); abra = Manifold.batch_hull([abra.rotate([90, 0, 0]).translate([x, 22.4, 14]) for x in (XB, XB - 20)]); m += abra; m -= Manifold.cylinder(90, 4.05, 4.05, 32, True).rotate([90, 0, 0]).translate([XB, 0, 14])
    return {"braco": (m, "composito_preto"), "botao": (k, "aco_escovado"), **ps}


FUROS_T = {"prox_1": 0, "prox_2": 1, "dinamico": 2, "estatico": 3}; R_T = 84.0


def eixo_tibial(nome):
    h = hastes.D["haste_tibial_10x315"]; cs, d, _ = hastes.furo(h, h["furos"][FUROS_T[nome]]); return np.array(cs[0]), np.array(d)


def guia_tibial(q):
    """Cabo de inserção tibial: sai para a frente e desce até o braço curvo."""
    z = ALTO - 12; P = suavizar([[0, 13, z], [0, -4, z + .5], [0, -32, z + 2], [0, -64, z - 10], [0, -R_T, z - 38], [0, -R_T - 2, -24], [0, -R_T - 2, -62]], 1.2 if fino(q) else 6); m = varrer(q, P, 11.0, 13.0, 3.2, (1, 0, 0), 3.5)
    return {"cabo": (m - Manifold.cylinder(200, 9.5, 9.5, q["seg"]), "composito_preto"), "ponteira": (_encaixe(q, 5.75, 0, ALTO, 3.2), "aco_escovado")}


def braco_tibial(q):
    """Arco de mira em volta da tíbia: dois furos oblíquos, um dinâmico e um estático."""
    a = np.radians(np.linspace(-152, 20, 160 if fino(q) else 30)); R = R_T + 20; P = np.c_[R * np.cos(a), R * np.sin(a), np.full(len(a), -31.0)]; m = varrer(q, P, 8.0, 31.0, 7.0, (0, 0, 1), 3.0); ps = {}
    for nome in FUROS_T:
        o, d = eixo_tibial(nome); t = float(np.roots([d[:2] @ d[:2], 2 * o[:2] @ d[:2], o[:2] @ o[:2] - R * R]).max()); re = 6.45 if nome in ("dinamico", "estatico") else 7.8; m -= orientar(Manifold.cylinder(60, re, re, q["seg"], True), o + d * t, d); ps["bucha_" + nome] = (_bucha(q, o, d, t, 5.58, re, 22), "titanio_verde")
    liga = Manifold.cube([24, 20, 40], True).translate([0, -R_T - 11, -31]); cabo = varrer(q, np.array([[0, -R_T - 2, z] for z in np.linspace(10, -75, 30)]), 11.05, 13.05, 3.2, (1, 0, 0), 3.5); m = m + liga - cabo; m = max(m.decompose(), key=lambda k: k.volume())
    b = (cil(q, 4, 0, 20, .5) + cil(q, 12, 18, 30, 1.5)).rotate([90, 0, 0]).translate([0, -R_T - 20, -31]); return {"braco": (m - Manifold.cylinder(40, 4, 4, 32).rotate([90, 0, 0]).translate([0, -R_T - 4, -31]), "composito_preto"), "botao": (b, "aco_escovado"), **ps}


def guia_dhs(q, ang=135):
    """Guia angulado do fio de DHS, no quadro da placa: pé na cortical lateral, tubo do fio e cabo."""
    import femur
    u = femur.direcao(ang); n = q["seg"]; pe = almofada(contorno_suave([(-13, 8), (46, 8)], .6 if fino(q) else 3), .3, 6.5, 1.4, .8, 6 if fino(q) else 3); tubo = orientar(cil(q, 5.0, 0, 46, .6), [0, 0, 0], -u) ^ Manifold.cube([300, 300, 300]).translate([-150, -150, .3]); pes = [Manifold.cylinder(2.2, .05, 1.3, 12).translate([x, y, -1.5]) for x in (-15, 47) for y in (-4, 4)]
    w = Manifold.batch_hull([orientar(Manifold.cylinder(30, 2.2, 2.2, 24).translate([0, 0, 6]), [0, 0, 0], -u), Manifold.cylinder(1, 2.2, 2.2, 24).translate([42, 0, 4])]); m = pe + tubo + w + Manifold.batch_boolean(pes, __import__("manifold3d").OpType.Add)
    h = cil(q, 4.5, 0, 150, .5).translate([0, 0, 3]).rotate([0, -12, 0]).translate([-12, 0, 0]); m += h; m -= orientar(Manifold.cylinder(200, 1.3, 1.3, 24, True), [0, 0, 0], u); g = punho(q, 12.5, 60, 158, 5).rotate([0, -12, 0]).translate([-12, 0, 0]) - m; return {"guia": (m, "aco_escovado"), "punho": (g, "silicone_preto")}


M10 = tuple(range(200, 250, 10))
PECAS = {
    "iniciador_curvo_10": iniciador, "fio_guia_3p2x400": _P(fio, d=3.2, comp=400), "fio_guia_oliva_3p0x1000": _P(fio, d=3.0, comp=1000, oliva=4.0, ponta="lisa"), "haste_reducao_8p5": haste_reducao,
    **{f"fresa_flexivel_{str(float(d)).replace('.', 'p')}": _P(fresa_flexivel, d=d) for d in (9.0, 10.0, 11.0, 12.0)},
    "broca_entrada_17": _P(broca, d=17.0, comp=245, canal=62, nucleo=5.0, n=4, canula=3.4, haste=11.0), "camisa_entrada_20_17": camisa_entrada, "camisa_centradora_17_3p2": _P(camisa, ext=16.9, int_=3.3, comp=128, material="aco", cabeca=25, dentes=0),
    "mandril_em_T": mandril_T, "chave_T_sextavada_11": chave_T_hex,
    "guia_insercao_cefalomedular": guia_cefalo, "parafuso_conexao_cefalomedular": _P(parafuso_conexao, topo=36.0, alto=ALTO), "braco_mira_130": braco_cefalo,
    "camisa_lamina_16_11": _P(camisa, ext=16.0, int_=11.0, comp=178, material="titanio_ouro", cabeca=26, alt=16), "camisa_lamina_11_3p2": _P(camisa, ext=10.9, int_=3.3, comp=194, material="titanio_ouro", cabeca=20, dentes=0), "trocarte_lamina_3p2": _P(trocarte, d=3.2, comp=208, material="titanio_ouro", cabeca=14),
    "broca_lamina_11": _P(broca, d=10.9, comp=290, canal=60, nucleo=3.0, n=3, canula=3.4, haste=9.0), "insersor_lamina": insersor_lamina,
    "camisa_bloqueio_11_8": _P(camisa, ext=11.0, int_=8.0, comp=160, material="titanio_verde", cabeca=19), "camisa_bloqueio_8_4": _P(camisa, ext=7.9, int_=4.0, comp=174, material="titanio_verde", cabeca=15, dentes=0), "trocarte_bloqueio_4p0": _P(trocarte, d=4.0, comp=188, material="titanio_verde", cabeca=12),
    "broca_bloqueio_4p0x300": _P(broca, d=4.0, comp=300, canal=70, cauda=2.9, marcas=M10),
    "guia_insercao_tibial": guia_tibial, "parafuso_conexao_tibial": _P(parafuso_conexao, topo=0.0, alto=ALTO, rr=(4.5, 3.93)), "braco_mira_tibial": braco_tibial,
    "haste_impacto": haste_impacto, "martelo_fenestrado": martelo,
    "guia_angulado_dhs_135": guia_dhs, "fresa_tripla_dhs": fresa_tripla, "chave_dhs": chave_dhs, "impactor_placa_dhs": impactor_placa}
def obter(pid): return PECAS.get(pid)
def ids_lote(): return list(PECAS)
FLEXIVEIS = {i for i in PECAS if i.startswith(("fresa_flexivel", "fio_guia_oliva"))}
