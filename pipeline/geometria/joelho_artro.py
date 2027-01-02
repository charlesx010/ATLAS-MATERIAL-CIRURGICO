"""Lote 19: artroplastia de joelho. Medidas em mm; fontes em catalogo/gerar_fichas.py.
Quadros (lado direito): +X medial, +Y posterior, +Z proximal.
Quadro FÊMUR: x=0 no centro do componente, z=0 no ponto mais distal dos côndilos, y=32,5 no ponto de contato do tamanho 5. Guias de corte do fêmur usam o mesmo quadro.
Quadro TÍBIA: z=0 no corte do osso (face de baixo da bandeja), x=y=0 no centro da bandeja. Bandejas, insertos, cunhas, cones e guias tibiais usam o mesmo quadro. Com o inserto de N mm, o fêmur fica em z=N, deslocado de (0, -CONTATO_Y).
Botão patelar: z=0 no corte da patela, face articular em +Z. Todas as peças sem rosca têm lado: entram em LATERALIZADAS."""
from __future__ import annotations
import functools, math
import numpy as np
from manifold3d import CrossSection, JoinType, Manifold
from kit_hastes import cabo_T, cil, fino, punho
from nucleo import *
from quadril_artro import AE, CC, CE, PE_, PM, S, TI, TP, loft, maior, soma
_P = functools.partial; CJ = "cromo_cobalto_jateado"
AZUL, VERDE = "polimero_azul", "polimero_verde"
K = {3: .93, 5: 1.0, 7: 1.07}; ML = {3: 65.0, 5: 70.0, 7: 75.0}; ESP = 9.0              # tamanho: escala e largura; espessura distal e posterior
AP_POST, YC, CONTATO_Y = 53.5, 32.5, 29.0
rad = math.radians


def xprisma(pts, x0, x1):
    """Prisma ao longo de X; pts em (y, z)."""
    c = CrossSection([np.asarray(pts, float).tolist()]); c = c if c.area() > 0 else CrossSection([np.asarray(pts, float)[::-1].tolist()]); return Manifold.extrude(c, x1 - x0).rotate([90, 0, 90]).translate([x0, 0, 0])


def caixa(x, y, z): return Manifold.cube([x[1] - x[0], y[1] - y[0], z[1] - z[0]]).translate([x[0], y[0], z[0]])
def rcaixa(x, y, z, r, k=10):
    """Caixa de cantos arredondados, vista de cima."""
    return prisma([[cx + r * math.cos(t), cy + r * math.sin(t)] for cx, cy, a in ((x[1] - r, y[1] - r, 0), (x[0] + r, y[1] - r, 90), (x[0] + r, y[0] + r, 180), (x[1] - r, y[0] + r, 270)) for t in np.radians(np.linspace(a, a + 90, k))], z[0], z[1])
def ycil(q, r, x, z, y0, y1): return Manifold.cylinder(y1 - y0, r, r, 32 if fino(q) else 14).rotate([-90, 0, 0]).translate([x, y0, z])
def xcil(q, r, y, z, x0, x1): return Manifold.cylinder(x1 - x0, r, r, 48 if fino(q) else 18).rotate([0, 90, 0]).translate([x0, y, z])


# ------------------------------------------------------------------ componente femoral
def perfil(k, n=90, a_fim=35.0):
    """Curva sagital (y, z), normal para fora e ângulo, do topo da aba anterior ao topo do côndilo posterior."""
    R1, R2, R3 = 21 * k, 50 * k, 24 * k; yp = YC; c1 = np.array([yp, R1]); c2 = np.array([yp, R2]); u = lambda a: np.array([math.cos(rad(a)), math.sin(rad(a))]); c3 = c2 + (R2 - R3) * u(-130); L = [(np.array([c3[0] - R3, z]), np.array([-1.0, 0]), -180 - (z - c3[1]) * .5) for z in np.linspace(52 * k, c3[1] + .5, max(6, n // 5))]
    L += [(c3 + R3 * u(a), u(a), a) for a in np.linspace(-180, -130, n // 4, endpoint=False)] + [(c2 + R2 * u(a), u(a), a) for a in np.linspace(-130, -90, n // 4, endpoint=False)] + [(c1 + R1 * u(a), u(a), a) for a in np.linspace(-90, a_fim, n // 3)]
    return np.array([p for p, _, _ in L]), np.array([v for _, v, _ in L]), np.array([a for _, _, a in L])


def grade_solida(P0, P1):
    """Sólido entre duas grades (I x J x 3) de mesma topologia."""
    I, J = P0.shape[:2]; V = np.r_[P0.reshape(-1, 3), P1.reshape(-1, 3)]; n = I * J; d = np.arange(n).reshape(I, J); a, b, c, e = d[:-1, :-1].ravel(), d[1:, :-1].ravel(), d[1:, 1:].ravel(), d[:-1, 1:].ravel(); T = [np.c_[a, b, c], np.c_[a, c, e]]; T += [t[:, ::-1] + n for t in T]
    bo = np.r_[d[0, :], d[1:, -1], d[-1, :-1][::-1], d[1:-1, 0][::-1]]; bn = np.roll(bo, -1); T += [np.c_[bo, bn, bn + n], np.c_[bo, bn + n, bo + n]]; T = np.vstack(T); vol = np.einsum("ij,ij->i", V[T[:, 0]], np.cross(V[T[:, 1]], V[T[:, 2]])).sum(); return de_malha(V, T if vol > 0 else T[:, ::-1])


def relevo(x, a, k, xg):
    """Altura sobre a curva: sulco da tróclea na frente, dois côndilos embaixo e atrás. Na parte distal as cristas ficam na própria curva, para não tocar a frente do inserto."""
    g = lambda u: u * u * (3 - 2 * u); w = g(np.clip((-a - 104) / 26, 0, 1)); q = 1 - .62 * g(np.clip((-a - 142) / 38, 0, 1)); u = (x - xg) / (19 * k); t = 3.9 * ((1 - np.cos(np.pi * np.minimum(np.abs(u), 1.12))) / 2 * np.where(u < 0, 1.12, .95) - 1.1 * q); c = -np.minimum((np.abs(x) - 22 * k) ** 2 / (2 * 28 * k), 9.0); return w * t + (1 - w) * c


def casca_femoral(q, tam, x=(-1.0, 1.0), ate=None, aba=None, condilo=False):
    """Sólido da face articular até perto do centro; o corte do osso é retirado depois."""
    k = K[tam]; C, N, A = perfil(k, 130 if fino(q) else 44); m = ML[tam] / 2
    if ate is not None: i = A <= ate; C, N, A = C[i], N[i], A[i]
    if aba is not None: i = A >= aba; C, N, A = C[i], N[i], A[i]
    nt = 90 if fino(q) else 34; t = np.sin(np.linspace(-1, 1, nt) * np.pi / 2) * .35 + np.linspace(-1, 1, nt) * .65; t = (x[0] + x[1]) / 2 + t * (x[1] - x[0]) / 2
    f = np.interp(-A, [-35, 20, 90, 130, 175, 191, 192], [.90, .95, 1.0, .97, .80, .70, .70]); topo = np.sqrt(np.clip(1 - np.clip((C[:, 1] - 42 * k) / (11 * k), 0, 1) ** 2, .12, 1)) if aba is None else 1.0; f = f * np.where(C[:, 1] > 42 * k, np.where(C[:, 0] < 10, topo, 1), 1); dx = np.interp(-A, [110, 190], [0, -2.5 * k])
    X = dx[:, None] + f[:, None] * m * t[None]; half = f[:, None] * m; xg = np.interp(-A, [110, 190], [0, -3.0 * k])[:, None]; D = relevo(X, A[:, None] * (0 if condilo else 1), k, xg); ab = np.minimum(t - x[0], x[1] - t)[None] * half; e = np.clip(3 - ab, 0, 3); D = D - (3 - np.sqrt(9 - e ** 2)); Y = C[:, 0][:, None] + N[:, 0][:, None] * D; Z = C[:, 1][:, None] + N[:, 1][:, None] * D; P = np.stack([X, Y, Z], -1); Q = P.copy(); al = .88; Q[..., 1] += (25 * k - Y) * al; Q[..., 2] += (34 * k - Z) * al; return P, N, grade_solida(P, Q)


def cortes(tam, e=ESP, fora=0.0):
    """Perfil dos cinco cortes do fêmur em (y, z): anterior, chanfro, distal, chanfro, posterior."""
    k = K[tam]; yp = YC + 21 * k; ya = YC - 40.71 * k + 3.8; return [(ya, 120), (ya, 26 * k), (YC - 14.5 * k, e), (30 * k, e), (yp - e, e + yp - e - 30 * k), (yp - e, 120)]


def pinos_femorais(q, k, r=3.2, h=11.0, z=ESP): return soma(revolver([(0, z - 1.5), (r + .4, z - 1.5), (r, z + 2), (r - .5, z + h - 1), (r - 1.5, z + h), (0, z + h)], 32 if fino(q) else 14).translate([s * 22 * k, 24 * k, 0]) for s in (-1, 1))


def incisura(q, k, r=9.5, y=22.0): return Manifold.batch_hull([Manifold.cylinder(200, r * k, r * k, 48 if fino(q) else 20).translate([0, y * k, -50]), caixa((-r * k, r * k), (80, 90), (-50, 150))])


def forrar(m, c, material, e=1.45):
    """Separa a face interna (jateada, para o cimento) da face polida."""
    g = CrossSection([np.asarray(c, float).tolist()]); g = g if g.area() > 0 else CrossSection([np.asarray(c, float)[::-1].tolist()]); d = Manifold.extrude(g.offset(float(e), JoinType.Miter, 4.0, 48), 200).rotate([90, 0, 90]).translate([-100, 0, 0]); return {"femur": (maior(m - d), material), "face_interna": (maior(m ^ d), CJ)}


def boca_femoral(tipo):
    """Quadro da boca do alojamento da haste, no quadro do fêmur: 7 graus de valgo e 4 de flexão a mais."""
    h = 33.0 if tipo == "cck" else 35.0; d = np.array([-math.tan(rad(7)), -math.tan(rad(4)), 1]); d /= np.linalg.norm(d); M = np.eye(4); M[:3, 2] = d; M[:3, 0] = np.cross([0, 1, 0], d) / np.linalg.norm(np.cross([0, 1, 0], d)); M[:3, 1] = np.cross(d, M[:3, 0]); M[:3, 3] = np.array([0, 15.5, h]) + d * 25; return M


def femoral(q, tam=5, tipo="cr", material=CC, prova=False):
    k = K[tam]; m2 = ML[tam] / 2; _, _, s = casca_femoral(q, tam); c = xprisma(cortes(tam), -80, 80); m = s - c; yp = YC + 21 * k
    if tipo == "dobradica": m -= Manifold.batch_hull([Manifold.cylinder(200, 14, 14, 48 if fino(q) else 20).translate([0, 22.5, -50]), caixa((-14, 14), (80, 90), (-50, 150))])
    else: m -= incisura(q, k)
    if not prova:                                                                    # rebaixo de 1 mm para o cimento nos côndilos
        b = [(YC - 14.5 * k + 1.5, ESP - 1), (30 * k - .5, ESP - 1), (yp - ESP + 1, ESP + yp - ESP - 30 * k + .5), (yp - ESP + 1, 34 * k), (yp - ESP - 2, 34 * k), (30 * k - 2, ESP + 3), (YC - 14.5 * k + 1.5, ESP + 3)]; m -= soma([xprisma(b, x0, x1) for x0, x1 in ((-m2 * .9 + 3.5, -(18 if tipo == "dobradica" else 13.5) * k), ((18 if tipo == "dobradica" else 13.5) * k, m2 * .9 - 3.5))])
    partes = [] if tipo == "dobradica" else [pinos_femorais(q, k)]; f = []
    if tipo in ("ps", "cck"):                                                         # caixa fechada, came atrás e, na revisão, alojamento da haste
        h = 25.0 if tipo == "ps" else 33.0; L = 9.5 * k; y0 = (13 if tipo == "ps" else 7.5) * k; partes += [xprisma([(y0, 15 if tipo == "ps" else 18), (24 * k, 5.5), (39 * k, 4.5), (39 * k, h), (y0, h)], -L - 2, L + 2) - caixa((-L + .5, L - .5), (15 * k, 60), (-5, h - 2.2))]; partes += [xcil(q, 4.2, 40.0 * k, 16.5, -L - 1.5, L + 1.5)]
        if tipo == "cck": B = boca_femoral(tipo)[:3]; partes += [revolver([(0, -27), (11, -27), (10.5, -20), (9.5, -1), (8.5, 0), (0, 0)], S(q)).transform(B) ^ caixa((-60, 60), (-60, 90), (h - 1.5, 200))]; f = [cil(q, 6.05, -17.3, 15, .1).transform(B)]
    if tipo == "dobradica":                                                           # caixa aberta com dois mancais e alojamento da haste
        partes += [xprisma([(7.5, 18), (24, 6), (41, 6), (41, 38), (7.5, 38)], -17, 17) - caixa((-14, 14), (9.5, 60), (-5, 35))]; partes += [xcil(q, 11, 27, 21, a, b) for a, b in ((-18.5, -14), (14, 18.5))]; B = boca_femoral(tipo)[:3]; partes += [revolver([(0, -27), (11, -27), (10.5, -20), (9.5, -1), (8.5, 0), (0, 0)], S(q)).transform(B) ^ caixa((-60, 60), (-60, 90), (36, 200))]; f = [cil(q, 6.05, -17.3, 15, .1).transform(B), xcil(q, 7.05, 27, 21, -60, 60)]
    m = m + soma(partes) if partes else m
    if tipo in ("ps", "cck"): m -= caixa((-9.5 * k + .5, 9.5 * k - .5), (15 * k, 33 * k), (-5, (22.8 if tipo == "ps" else 30.8)))
    if f: m -= soma(f)
    return {"femur": (maior(m), material)} if prova else forrar(maior(m), cortes(tam), material)


def haste_ext(q, d, comp, desvio=0.0):
    """Extensão de haste estriada; z=0 na boca do alojamento, ponta em +Z, pino de encaixe em -Z."""
    n = S(q); r = d / 2; m = revolver([(0, -17), (5, -17), (6, -16), (6, 0), (r, 0), (r, comp - r), *[(r * math.cos(t), comp - r + r * math.sin(t)) for t in np.linspace(.15, 1.45, 8)], (0, comp)], n); N = 8; g = soma(Manifold.cylinder(comp, 1.1, 1.1, 12).translate([r + .3, 0, 14]).rotate([0, 0, 360 * i / N]) for i in range(N)); m -= g
    if desvio: m = (m ^ caixa((-20, 20), (-20, 20), (0, 400))).translate([-desvio, 0, 0]) + cil(q, 6.0, -17, 3, .8) + Manifold.batch_hull([Manifold.cylinder(3, r, r, 64), Manifold.cylinder(9, r, r, 64).translate([-desvio, 0, 0])])
    if comp > 100: m -= caixa((-1.0, 1.0), (-20, 20), (comp - 45, comp + 1))
    return {"haste": (maior(m), TI)}


# ------------------------------------------------------------------ tíbia
AP_T = {67: 44.0, 71: 46.5, 75: 49.0}
def contorno_tibial(w, folga=0.0):
    a = AP_T[w]; n = 90; t = np.linspace(0, 2 * np.pi, n, endpoint=False); e = lambda cx, cy, rx, ry: CrossSection([np.c_[cx + rx * np.cos(t), cy + ry * np.sin(t)].tolist()]); c = e(w * .235, .5, w * .265, a * .5) + e(-w * .235, -.5, w * .265, a * .47) + CrossSection([[[-w * .24, -a * .44], [w * .24, -a * .46], [w * .24, a * .3], [-w * .24, a * .3]]])
    c = c.offset(float(5), JoinType.Round, 2.0, 48).offset(float(-5), JoinType.Round, 2.0, 48) - e(0, a * .52, 9, 9.5); c = c.offset(float(-2), JoinType.Round, 2.0, 48).offset(float(2), JoinType.Round, 2.0, 48); return c.offset(float(-folga), JoinType.Round, 2.0, 48) if folga else c


DOB_Y = 3.0                                                                          # eixo da dobradiça no quadro da tíbia
Y_REV = -8.0                                                                          # quilha de revisão: à frente do centro, na linha do canal
def quilha(q, comp=38.0, r=7.5, aleta=21.0, y=-3.0):
    k = revolver([(0, 1), (r + .6, 1), (r, -8), (r - 1.2, -comp + 4), (r - 3, -comp), (0, -comp)], S(q)).translate([0, y, 0])
    if not aleta: return k
    al = [(4, .8), (aleta + 2, .8), (aleta, -6), (5, -comp * .72), (0, -comp * .72), (0, .8)]
    for s in (-1, 1): k += Manifold.extrude(CrossSection([al[::-1]]), 3.2).translate([0, 0, -1.6]).rotate([90, 0, 0]).rotate([0, 0, 24]).scale([float(s), 1, 1]).translate([0, y, 0])
    return k


PISO = 3.5                                                                            # altura do piso da bandeja
def bandeja(q, w=71, tipo="fixa"):
    c = contorno_tibial(w); m = Manifold.extrude(c, PISO)
    if tipo == "rotatoria": m = m + quilha(q, 42, 9.0) - revolver([(0, 9), (7.6, 9), (7.6, 3.5), (6.1, -30), (0, -30)], S(q)); return {"bandeja": (maior(m), CC)}
    m = Manifold.extrude(c, PISO + 2.0) - Manifold.extrude(contorno_tibial(w, 1.5), 9).translate([0, 0, PISO])
    if tipo == "revisao": m = m + quilha(q, 34, 9.2, 15, Y_REV) - cil(q, 6.05, -60, -16.7, .1).translate([0, Y_REV, 0]) - revolver([(0, 9), (3.2, 9), (3.2, -17), (0, -17)], 32).translate([0, Y_REV, 0])
    elif tipo == "dobradica": m = m + quilha(q, 52, 9.9, 0, Y_REV) - revolver([(0, 9), (7.6, 9), (7.6, 3.5), (6.1, -30), (0, -30)], S(q)).translate([0, Y_REV, 0]) - cil(q, 6.05, -80, -34.7, .1).translate([0, Y_REV, 0])
    else: m += quilha(q)
    return {"bandeja": (maior(m), TI)}


def face_inserto(x, y, esp, tipo):
    """Altura da face do inserto: dois pratos com ponto mais baixo em y=3,5 e x=±22. O ultracongruente tem rebordo anterior e posterior mais alto."""
    Ra, Rp, cap = (50.6, 50.4, 11.0) if tipo == "uc" else (58.0, 52.0, 7.0); d = y - (YC - CONTATO_Y); return esp + np.minimum(np.where(d < 0, d ** 2 / (2 * Ra), d ** 2 / (2 * Rp)) + np.minimum((np.abs(x) - 22) ** 2 / (2 * 31.0), 7.0), cap) - (.6 if tipo == "dobradica" else 0)


def inserto(q, w=71, esp=10, tipo="cr", material=PE_):
    """Inserto tibial; esp é a soma de bandeja e inserto no ponto mais fino, como nos catálogos."""
    c = contorno_tibial(w, 1.7 if tipo not in ("rotatorio",) else .4); corpo = Manifold.extrude(c, 40).translate([0, 0, PISO + .05]); nx, ny = (150, 110) if fino(q) else (50, 38); xs, ys = np.linspace(-w * .55, w * .55, nx), np.linspace(-34, 34, ny); Y, X = np.meshgrid(ys, xs, indexing="ij"); H = face_inserto(X, Y, esp, tipo); m = corpo ^ grade_solida(np.stack([X, Y, H], -1), np.stack([X, Y, H * 0 - 5], -1))
    if tipo == "cr": m -= Manifold.cylinder(60, 9.5, 9.5, 40).translate([0, 27, 0])
    if tipo in ("ps", "cck"):
        l, y0, y1, h = (7.0, -5.5, 4.0, 19.0) if tipo == "ps" else (8.4, -5.5, 4.5, 26.5); t = esp + h; n = 32 if fino(q) else 12; bola = lambda x, y, z, k: Manifold.sphere(k, n).translate([x, y, z]); p = Manifold.batch_hull([rcaixa((-l, l), (y0, y1), (PISO + 1, t - 11), 3.0), *(bola(a * (l - 2.6), y, z, 2.6) for a in (-1, 1) for y, z in ((y1 - 4.0, t - 2.6), (y0 + 4.6, t - 2.6), (y0 + 2.8, t - 7)))]); m += p
    if tipo == "dobradica": m -= Manifold.batch_hull([Manifold.cylinder(80, 10.4, 10.4, 64 if fino(q) else 24).translate([0, y, -5]) for y in (DOB_Y, Y_REV)])
    if tipo == "rotatorio": m += revolver([(0, PISO + 2), (7.3, PISO + 2), (7.3, 3.5), (5.9, -28), (0, -28)], S(q))
    if tipo in ("cck",): m -= cil(q, 2.6, -5, esp + 12, .1).translate([0, -.5, 0]); return {"inserto": (maior(m), material), "pino_de_reforco": (cil(q, 2.5, PISO + .2, esp + 11.9, .3).translate([0, -.5, 0]), CC)}
    return {"inserto": (maior(m), material)}


def botao(q, d, esp, prova=False):
    """Botão patelar em cúpula com três pinos."""
    r = d / 2; b = 2.2; h = esp - b; R = (r * r + h * h) / (2 * h); p = [(0, 0), (r - .3, 0), (r, .3), (r, b)] + [(R * math.sin(t), esp - R + R * math.cos(t)) for t in np.linspace(math.asin(r / R), 0, 40 if fino(q) else 12)][1:]; m = revolver(p, S(q)); n = 24 if fino(q) else 12
    m += soma(revolver([(0, .5), (3.0, .5), (3.0, -2), (2.4, -2.5), (2.4, -3.2), (3.0, -3.7), (3.0, -4.6), (2.6, -5), (0, -5)], n).translate([d * .25 * math.cos(t), d * .25 * math.sin(t), 0]) for t in np.radians([90, 210, 330])); return {"botao": (m, AZUL if prova else PE_)}


# ------------------------------------------------------------------ unicompartimental medial e patelofemoral
XU = 22.0
def femoral_uni(q):
    """Componente femoral unicompartimental medial: um côndilo, corte distal e posterior de 6,5 mm, dois pinos."""
    P, N, s = casca_femoral(q, 5, x=(.35, .93), aba=-128.0, condilo=True); e = 6.5; yp = YC + 21; c = xprisma([(-40, 24), (6.5, 9.5), (15, e), (31, e), (yp - e, e + yp - e - 31), (yp - e, 120), (-40, 120)], -80, 80); m = s - c; n = 32 if fino(q) else 14
    p = soma(Manifold.cylinder(h, r, r * .85, n).translate([XU, y, e - 1]) for y, r, h in ((30, 3.2, 13), (17, 2.4, 9))); return forrar(maior(m + p), [(-40, 24), (6.5, 9.5), (15, e), (31, e), (yp - e, e + yp - e - 31), (yp - e, 120), (-40, 120)], CC, .6)


def contorno_uni(f=0.0):
    t = np.linspace(-np.pi / 2, np.pi / 2, 60); c = CrossSection([np.r_[np.c_[13.0 + 18.5 * np.cos(t), 23 * np.sin(t)], [[9.5, 23], [9.5, -23]]].tolist()]); c = c.offset(float(-2.5), JoinType.Round, 2.0, 48).offset(float(2.5), JoinType.Round, 2.0, 48); return c.offset(float(-f), JoinType.Round, 2.0, 48) if f else c


def bandeja_uni(q):
    c = contorno_uni(); m = Manifold.extrude(c, 4.0) - Manifold.extrude(contorno_uni(1.3), 9).translate([0, 0, 2.5]); m += soma([Manifold.batch_hull([caixa((16, 18.6), (-14, 13), (-1, .5)), caixa((16.4, 18.2), (-10, 9), (-8, -7))]), *(cil(q, 2.6, -7, .5, .6).translate([22, y, 0]) for y in (-9, 9))]); return {"bandeja": (maior(m), TI)}


def inserto_uni(q, esp=8):
    corpo = Manifold.extrude(contorno_uni(1.5), 20).translate([0, 0, 2.55]); nx, ny = (60, 90) if fino(q) else (22, 34); Y, X = np.meshgrid(np.linspace(-26, 26, ny), np.linspace(5, 34, nx), indexing="ij"); H = esp + np.minimum((Y - 3.5) ** 2 / 150 + (X - XU) ** 2 / 90, 5); return {"inserto": (corpo ^ grade_solida(np.stack([X, Y, H], -1), np.stack([X, Y, H * 0 - 5], -1)), PE_)}


def troclea(q):
    """Componente troclear da prótese patelofemoral: só a frente do fêmur, 7 mm de espessura nas cristas, 2,7 no sulco, e três pinos."""
    k = 1.0; C, N, A = perfil(k, 130 if fino(q) else 44); i = A <= -103; C, N, A = C[i], N[i], A[i]; i = C[:, 1] < 46; C, N, A = C[i], N[i], A[i]; s = np.r_[0, np.cumsum(np.linalg.norm(np.diff(C, axis=0), axis=1))]; s /= s[-1]; nt = 70 if fino(q) else 26; t = np.linspace(-1, 1, nt); h = 20.5 * np.interp(s, [0, .1, .3, .6, .85, 1], [.90, .97, 1.0, .88, .62, .46]) * np.sqrt(1 - .80 * np.clip(1 - s / .22, 0, 1) ** 2) * np.sqrt(1 - .7 * np.clip((s - .86) / .14, 0, 1) ** 2); X = -2.0 * (1 - s)[:, None] + h[:, None] * t[None]; D = relevo(X, np.minimum(A, -136)[:, None], k, -2.5 * (1 - s)[:, None])
    ab = np.minimum((1 - np.abs(t))[None] * h[:, None], 99); e = np.clip(2 - ab, 0, 2); es = 7.0; f = lambda D_: np.stack([X, C[:, 0][:, None] + N[:, 0][:, None] * D_, C[:, 1][:, None] + N[:, 1][:, None] * D_], -1); m = grade_solida(f(D - (2 - np.sqrt(4 - e ** 2))), f(np.zeros_like(D) - es)); r = []
    for z, x in ((38, 0), (18, -9), (18, 9)): j = int(np.argmin(np.abs(C[:, 1] - z))); d = -N[j]; r.append(orientar(cil(q, 2.5, es - .8, es + 9, .8), [x, C[j, 0], C[j, 1]], [0, d[0], d[1]]))
    t = maior(m + soma(r)); d = grade_solida(f(np.zeros_like(D) - es + .7), f(np.zeros_like(D) - es - 14)); return {"troclea": (maior(t - d), CC), "face_interna": (maior(t ^ d), CJ)}


# ------------------------------------------------------------------ revisão
def cunha_tibial(q, e, w=71):
    """Cunha medial em bloco sob a bandeja de revisão."""
    m = Manifold.extrude(contorno_tibial(w, .3), e).translate([0, 0, -e]) ^ caixa((16.3, 60), (-40, 40), (-50, 5)); return {"cunha": (maior(m - cil(q, 2.6, -40, 5, .1).translate([24, -6, 0])), TP)}


def cunha_femoral(q, e, tam=5):
    k = K[tam]; m = Manifold.batch_hull([rcaixa((13.5, ML[tam] / 2 - 2.5), (YC - 14.5 * k + .6, 30 * k - .5), (ESP + .02, ESP + e), 2.0)]); return {"cunha": (m - cil(q, 3.5, 0, 60, .1).translate([22 * k, 24 * k, 0]), TP)}


def cone(q, a, b, alt, fem=False):
    """Cone metafisário poroso, oval, mais largo em cima (tíbia) ou embaixo (fêmur)."""
    z = np.linspace(0, alt, 20 if fino(q) else 8); g = lambda A, B: np.interp(z, [0, alt], [A, B]); n = 128 if fino(q) else 48; f = (lambda m: m.rotate([180, 0, 0])) if not fem else (lambda m: m); e = loft(z, 0, 0, g(a, a * .58), g(b, b * .70), 2.3, n); i = loft(np.linspace(-.5, alt + .5, 12), 0, 0, np.linspace(a - 3.2, a * .58 - 3.2, 12), np.linspace(b - 3.2, b * .70 - 3.2, 12), 2.3, n); return {"cone": (f(e - i), TP)}


def manga(q, a, b, alt):
    """Manga metafisária em degraus, furada para a haste."""
    N = 7; z = []; f = []
    for i in range(N): s0, s1 = 1 - .52 * i / N, 1 - .52 * (i + .55) / N; z += [alt * i / N, alt * (i + .93) / N]; f += [s0, s0 * .97]
    f = np.array(f); m = loft(np.array(z), 0, 0, a * f, np.maximum(b * f, 11.5), 2.5, 128 if fino(q) else 48); return {"manga": ((m - cil(q, 10.6, -1, alt + 1, .1)).rotate([180, 0, 0]), TP)}


# ------------------------------------------------------------------ dobradiça rotatória
def eixo_dobradica(q): return {"eixo": (xcil(q, 7.0, 27, 21, -18.4, 18.4) - xcil(q, 2.2, 27, 21, 10, 40), CC), "parafuso": (xcil(q, 2.1, 27, 21, 10.2, 18.6), AE)}


def forquilha(q, esp=12):
    """Peça móvel da dobradiça no quadro da tíbia: olhal no eixo do fêmur e pino que gira no cone da bandeja."""
    y, z = DOB_Y, 21.0 + esp; m = xcil(q, 11.5, y, z, -12.5, 12.5) + Manifold.batch_hull([xcil(q, 9.5, y, z, -10.5, 10.5), Manifold.cylinder(2, 9.8, 9.8, 48).translate([0, y, esp + 1]), Manifold.cylinder(2, 7.5, 7.5, 48).translate([0, Y_REV, esp - 7])]) + Manifold.batch_hull([cil(q, 9.8, PISO + .2, esp - 4.5, .6).translate([0, k, 0]) for k in (y, Y_REV)]); m += revolver([(0, PISO + 2), (7.3, PISO + 2), (7.3, 3.5), (5.9, -28), (0, -28)], S(q)).translate([0, Y_REV, 0]); return {"forquilha": (maior(m - xcil(q, 7.9, y, z, -40, 40)), CC), "bucha": (xcil(q, 7.8, y, z, -12.5, 12.5) - xcil(q, 7.05, y, z, -40, 40), PE_)}


# ------------------------------------------------------------------ guias, provas e instrumentos
FENDA = 1.4
VALGO = 6.0; ENTRADA_X, ENTRADA_Y = 2.0, 10.0                                                          # entrada do canal no quadro do fêmur
def guia_im(q):
    """Guia intramedular femoral com placa distal em 6 graus de valgo, no quadro do fêmur. A haste vai para o canal."""
    n = np.array([-math.sin(rad(VALGO)), 0, math.cos(rad(VALGO))]); o = [ENTRADA_X, ENTRADA_Y, 0]; h = orientar(revolver([(0, -62), (4, -62), (4, 211), (2, 215), (0, 215)], S(q) // 2), o, n); pl = rcaixa((-31, 31), (6, 44), (-9, -.3), 6) - orientar(Manifold.cylinder(60, 4.15, 4.15, 40, True), o, n)
    t = rcaixa((-7, 7), (-14, 7.5), (-9, -2.5), 2) + rcaixa((-7, 7), (-19, -11), (-9, 30), 2); pl = maior(pl + t - orientar(Manifold.cylinder(60, 4.15, 4.15, 40, True), o, n)); c = orientar(cil(q, 7.5, -72, -50, 1.5) + Manifold.cylinder(90, 7, 7, 40, True).rotate([0, 90, 0]).translate([0, 0, -72]), o, n); return {"haste": (h, AE), "placa": (pl, AE), "cabo": (maior(c - orientar(Manifold.cylinder(200, 4.05, 4.05, 48, True), o, n)), "silicone_preto")}


def guia_distal(q):
    """Guia de corte distal do fêmur: bloco anterior com fenda em z=9 (e outra 2 mm acima)."""
    m = rcaixa((-29, 29), (-27, -10.5), (2, 24), 3); m -= soma(caixa((-24, 24), (-50, 0), (z - FENDA / 2, z + FENDA / 2)) for z in (ESP, ESP + 2.0 + FENDA + .6)); m -= soma(ycil(q, 1.7, x, z, -60, 0) for x in (-22, -13, 13, 22) for z in (17.5, 21.5)) + caixa((-7.1, 7.1), (-19.2, 0), (-5, 30.2)); return {"guia": (maior(m), AE)}


def medidor(q):
    """Medidor femoral de referência anterior: placa no corte distal, pés sob os côndilos posteriores e apalpador."""
    z1 = ESP - .05; z0 = z1 - 8; yp = YC + 21; m = rcaixa((-24, 24), (4, 40), (z0, z1), 4) - rcaixa((-9, 9), (16, 32), (z0 - 1, z1 + 1), 3); m += soma(rcaixa((s * 20 - 7, s * 20 + 7), (36, yp + 4.2), (z0, z1), 2) + rcaixa((s * 20 - 7, s * 20 + 7), (yp + .2, yp + 4.2), (z0, 32), 1.5) for s in (-1, 1)); m += rcaixa((-6, 6), (-26, 8), (z0, z1), 2); m -= soma(cil(q, 1.7, -40, 60, .1).translate([s * 15, 35.5, 0]) for s in (-1, 1)); m -= cil(q, 3.05, -40, 60, .1).translate([0, -19, 0])
    a = cil(q, 3.0, z0 - 14, 46, .6).translate([0, -19, 0]) + Manifold.batch_hull([cil(q, 3, 43, 49, .5).translate([0, -19, 0]), cil(q, 1.6, 44, 48, .5).translate([0, -4.4, 0])]) + cil(q, 6, z0 - 16, z0 - 10, .8).translate([0, -19, 0]); m -= soma(caixa((-30, -19), (10 + 4 * i, 10.6 + 4 * i), (z0 - 1, z0 + .5)) for i in range(7)); return {"corpo": (maior(m), AE), "apalpador": (maior(a), AE)}


def quatro_em_um(q, tam=5):
    """Guia 4 em 1: fendas anterior, posterior e dos dois chanfros, apoiada no corte distal."""
    k = K[tam]; z1 = ESP - .05; z0 = z1 - 17; c = cortes(tam); yp = YC + 21 * k; m = rcaixa((-31 * k, 31 * k), (-13, yp + 1), (z0, z1), 5); F = []
    for p, r in ((c[0], c[1]), (c[2], c[1]), (c[3], c[4]), (c[5], c[4])):
        p, r = np.array(p, float), np.array(r, float); d = (r - p) / np.linalg.norm(r - p); nn = np.array([-d[1], d[0]]) * FENDA / 2; A, B = p - d * 90, p + d * 90; F.append(xprisma([A - nn, B - nn, B + nn, A + nn], -26 * k, 26 * k))
    m -= soma(F); m -= soma(cil(q, 1.7, -60, 60, .1).translate([s * 28.5 * k, y, 0]) for s in (-1, 1) for y in (4, 40)) + caixa((-8, 8), (17 * k, 27 * k), (z0 - 1, z1 + 1)); pn = soma(cil(q, 1.55, z1 - 3, z1 + 12, .5).translate([s * 15, 22.0, 0]) for s in (-1, 1)); al = soma(Manifold.batch_hull([cil(q, 3.5, 0, 2, .5).rotate([0, s * 90, 0]).translate([s * 30 * k, 22, z0 + 8]), cil(q, 3.5, 0, 2, .5).rotate([0, s * 90, 0]).translate([s * 55 * k, 22, z0 + 2])]) for s in (-1, 1)); return {"guia": (maior(m + pn + al), AE)}


def guia_caixa(q, tam=5):
    """Guia para o corte da caixa (estabilizado posterior)."""
    k = K[tam]; c = cortes(tam); L = 9.5 * k + 2.1; z1 = ESP - .05; m = rcaixa((-31 * k, 31 * k), (-1, 42), (z1 - 9, z1), 5) + rcaixa((-24 * k, 24 * k), (-13, 3), (z1 - 9, z1 + 24), 3) ; m -= xprisma([(c[0][0] - .05, 120), (c[1][0] - .05, 26 * k), (c[2][0], ESP), (60, ESP), (60, 120)], -60, 60); m -= caixa((-L, L), (13 * k, 60), (-30, 60)); m -= soma(cil(q, 1.7, -60, 60, .1).translate([s * 26, y, 0]) for s in (-1, 1) for y in (12, 35)); return {"guia": (maior(m), AE)}


GY = -4.0                                                                             # centro do arco da guia tibial
def guia_tibial(q):
    """Guia de corte tibial em arco, com fenda em z=0, no quadro da tíbia, e apalpador de 2 e 10 mm."""
    R = 33.0; n = 60; t = np.radians(np.linspace(198, 322, n)); P = np.r_[np.c_[(R + 11) * np.cos(t), (R + 11) * np.sin(t)], np.c_[R * np.cos(t[::-1]), R * np.sin(t[::-1])]] + [0, GY]; m = prisma(P, -20, 6.5); f = prisma(np.r_[np.c_[70 * np.cos(t[4:-4]), 70 * np.sin(t[4:-4])], [[0, 0]]] + [0, GY], -FENDA / 2, FENDA / 2); m -= f
    for a in (222, 246, 284, 298): u = [math.cos(rad(a)), math.sin(rad(a)), 0]; m -= soma(orientar(Manifold.cylinder(60, 1.7, 1.7, 20), [u[0] * 20, u[1] * 20 + GY, z], u) for z in (-9, -14))
    m -= cil(q, 5.0, -60, -6, .1).translate([0, GY - R - 5.5, 0]); b = cil(q, 2.2, 6.55, 26, .4).translate([15, -37.5, 0]) + Manifold.batch_hull([cil(q, 2.2, 22, 26, .4).translate([15, -37.5, 0]), cil(q, 1.6, 22.4, 25.6, .4).translate([20, 2, 0])]) + revolver([(0, 11), (.5, 11), (1.6, 15), (1.6, 24), (0, 24)], 20).translate([20, 2, 0]); return {"guia": (maior(m), AE), "apalpador": (maior(b), AE)}


def guia_em_tibial(q, comp=330.0):
    """Haste extramedular da tíbia com garra de tornozelo. z=0 no corte; desce paralela ao eixo."""
    y = GY - 38.5; r = cil(q, 4.0, -comp, -6.6, .6).translate([0, y, 0]); tb = cil(q, 7.5, -comp * .68, -85, 1.0, 4.05).translate([0, y, 0]); k = cil(q, 9.5, -98, -88, 1.2, 7.0).translate([0, y, 0]); cg = rcaixa((-9, 9), (y - 8, y + 9), (-comp - 1, -comp + 15), 3); n = 40; R = 38.0; ga = []
    for s in (-1, 1): t = np.radians(np.linspace(0, 128, n)); p = np.c_[s * R * np.sin(t), -R * np.cos(t)]; u = np.c_[s * np.sin(t), -np.cos(t)]; w = np.r_[p + u * 2.0, (p - u * 2.0)[::-1]] + [0, y + 9 + R]; ga.append(prisma(w if s > 0 else w[::-1], -comp + 1, -comp + 13))
    return {"haste": (r - cg, AE), "tubo": (maior(tb + k - cil(q, 4.05, -400, 0, .1).translate([0, y, 0])), AE), "garra": (maior(cg + soma(ga)), AE)}


def placa_prova_tibial(q, w=71):
    m = Manifold.extrude(contorno_tibial(w), 2.6) - cil(q, 9.2, -5, 9, .1).translate([0, -3, 0]); t = soma(caixa((0, 27), (-2.3, 2.3), (-5, 9)).rotate([0, 0, 24]).scale([float(s), 1, 1]).translate([0, -3, 0]) for s in (-1, 1)); m = m - t - soma(cil(q, 1.7, -5, 9, .1).translate([x, y, 0]) for x, y in ((-26, -8), (26, -8), (-27, 9), (27, 9))); b = Manifold.batch_hull([caixa((-6, 6), (-26, -20), (0, 2.6)), caixa((-6, 6), (-30, -28), (0, 2.6))]); h = Manifold.batch_hull([caixa((-6, 6), (-36, -30.05), (0, 9.5))]) + Manifold.cylinder(128, 5, 5, 40).rotate([90, 0, 0]).translate([0, -30.05, 5]); c = punho(q, 9.5, 0, 90, 5).rotate([90, 0, 0]).translate([0, -66, 5]); return {"placa": (maior(m + b), AE), "haste": (maior(h), AE), "cabo": (c - Manifold.cylinder(400, 5.05, 5.05, 40, True).rotate([90, 0, 0]).translate([0, 0, 5]), "silicone_preto")}


def torre_broca(q):
    """Torre-guia e broca da quilha, sobre a placa de prova."""
    t = cil(q, 15, 2.7, 46, .8, 8.1).translate([0, -3, 0]) + rcaixa((-17, 17), (-19, 13), (2.7, 7), 4) - cil(q, 8.1, -5, 60, .1).translate([0, -3, 0]); b = revolver([(0, -37), (5, -34), (7.85, -30), (7.85, 60), (4, 62), (4, 110), (0, 110)], S(q) // 2); b -= soma(Manifold.cylinder(70, 2.6, 2.6, 20).translate([7.85, 0, -38]).rotate([0, 0, a]) for a in (0, 120, 240)); return {"torre": (maior(t), AE), "broca": (maior(b).translate([0, -3, 0]), AE)}


def raspa_quilha(q):
    """Punção da quilha, com cabo de impacto."""
    m = quilha(q, 36, 7.2, 20.5); m -= soma(quilha(q, 36, 7.9, 21.3) ^ caixa((-60, 60), (-60, 60), (z, z + .9)) for z in np.arange(-26, -3, 3.2)) - quilha(q, 36, 6.5, 19.6); m += (cil(q, 11, 2.65, 11, 1) + cil(q, 8.5, 0, 5, .5) + cil(q, 6.5, 8, 190, 1) + cil(q, 17, 186, 196, 2)).translate([0, -3, 0]); c = (punho(q, 14, 70, 176, 6) - cil(q, 6.55, 0, 200, .1)).translate([0, -3, 0]); return {"raspa": (maior(m), AE), "cabo": (c, "silicone_preto")}


def espacador(q, e):
    """Bloco espaçador do vão em extensão: a espessura soma fêmur (9) e tíbia (e). No quadro da tíbia."""
    m = Manifold.extrude(contorno_tibial(67, 1.0), e + ESP) + Manifold.cylinder(120, 5, 5, 40).rotate([90, 0, 0]).translate([0, -15, (e + ESP) / 2]); c = punho(q, 10, 0, 86, 5).rotate([90, 0, 0]).translate([0, -44, (e + ESP) / 2]); return {"bloco": (maior(m), AE), "cabo": (c - Manifold.cylinder(400, 5.05, 5.05, 40, True).rotate([90, 0, 0]).translate([0, 0, (e + ESP) / 2]), "silicone_preto")}


def pinca_patela(q):
    """Pinça de corte da patela: duas bocas curvas com fenda em z=0, no quadro do botão."""
    n = 40; P = []
    for s in (-1, 1):
        t = np.radians(np.linspace(-52, 74, n)); c = np.r_[np.c_[27.5 * np.cos(t), 27.5 * np.sin(t)], np.c_[21.5 * np.cos(t[::-1]), 21.5 * np.sin(t[::-1])]] * [s, 1]; m = (prisma(c if s > 0 else c[::-1], -7, 7) - caixa((-60, 60), (-60, 20.5), (-FENDA / 2, FENDA / 2))) ^ caixa((.8, 60) if s > 0 else (-60, -.8), (-60, 60), (-50, 50)); m += caixa((18, 27.5) if s > 0 else (-27.5, -18), (20.5, 29), (-7, 7)); h = Manifold.batch_hull([cil(q, 5, -6 if s > 0 else .1, -.1 if s > 0 else 6, .5).translate([x, y, 0]) for x, y in ((s * 22, 25), (0, 62))]) + Manifold.batch_hull([cil(q, 5, -6 if s > 0 else .1, -.1 if s > 0 else 6, .5).translate([x, y, 0]) for x, y in ((0, 62), (-s * 24, 92))]) + Manifold.batch_hull([cil(q, 5, -6 if s > 0 else .1, -.1 if s > 0 else 6, .5).translate([x, y, 0]) for x, y in ((-s * 24, 92), (-s * 22, 175))]); P.append(m + h)
    pv = cil(q, 3.2, -9, 9, .8).translate([0, 62, 0]); f = cil(q, 3.25, -20, 20, .1).translate([0, 62, 0]); a = maior(P[0] - f); b = maior(P[1] - f); return {"braco_a": (a, AE), "braco_b": (b - a, AE), "pino": (pv, AE)}


def impactor_femoral(q):
    """Impactor do fêmur: peça de polímero que copia os côndilos e cabo de impacto. Quadro do fêmur, cabo em -Z."""
    b = rcaixa((-28, 28), (14, 48), (-16, 6), 6) - casca_femoral(q, 5)[2]; b = maior(b); h = cil(q, 6.5, -190, -14, 1).translate([0, 30, 0]) + cil(q, 17, -198, -188, 2).translate([0, 30, 0]); c = (punho(q, 14, -176, -60, 6) - cil(q, 6.55, -300, 0, .1)).translate([0, 30, 0]); return {"ponteira": (b - h, PE_), "haste": (h, AE), "cabo": (c, "silicone_preto")}


def impactor_tibial(q, w=71):
    """Impactor da bandeja: disco de polímero apoiado no piso. Quadro da tíbia, cabo em +Z."""
    d = Manifold.extrude(contorno_tibial(w, 6), 14).translate([0, 0, PISO + .05]); h = cil(q, 6.5, PISO + 8, 190, 1).translate([0, -3, 0]) + cil(q, 17, 188, 198, 2).translate([0, -3, 0]); c = (punho(q, 14, 60, 176, 6) - cil(q, 6.55, 0, 300, .1)).translate([0, -3, 0]); return {"ponteira": (d - h, PE_), "haste": (h, AE), "cabo": (c, "silicone_preto")}


PECAS = {
    **{f"componente_femoral_cr_{t}": _P(femoral, tam=t) for t in K}, **{f"componente_femoral_ps_{t}": _P(femoral, tam=t, tipo="ps") for t in K}, "componente_femoral_constrito_5": _P(femoral, tam=5, tipo="cck"), "componente_femoral_dobradica_5": _P(femoral, tam=5, tipo="dobradica"),
    **{f"bandeja_tibial_fixa_{w}": _P(bandeja, w=w) for w in AP_T}, "bandeja_tibial_rotatoria_71": _P(bandeja, w=71, tipo="rotatoria"), "bandeja_tibial_revisao_71": _P(bandeja, w=71, tipo="revisao"), "bandeja_tibial_dobradica_71": _P(bandeja, w=71, tipo="dobradica"),
    **{f"inserto_tibial_cr_71x{e}": _P(inserto, esp=e) for e in (10, 12, 14)}, **{f"inserto_tibial_ps_71x{e}": _P(inserto, esp=e, tipo="ps") for e in (10, 12)}, "inserto_tibial_ultracongruente_71x10": _P(inserto, esp=10, tipo="uc"), "inserto_tibial_rotatorio_71x10": _P(inserto, esp=10, tipo="rotatorio"), "inserto_tibial_constrito_71x12": _P(inserto, esp=12, tipo="cck"), "inserto_tibial_dobradica_71x12": _P(inserto, esp=12, tipo="dobradica"),
    **{f"botao_patelar_{d}": _P(botao, d=d, esp=e) for d, e in ((29, 8.0), (32, 8.5), (35, 9.0), (38, 9.5))},
    "uni_componente_femoral": femoral_uni, "uni_bandeja_tibial": bandeja_uni, **{f"uni_inserto_{e}": _P(inserto_uni, esp=e) for e in (8, 9, 10)}, "troclea_patelofemoral_2": troclea,
    **{f"extensao_joelho_14x{c}": _P(haste_ext, d=14.0, comp=float(c)) for c in (75, 135)}, "extensao_joelho_12x75": _P(haste_ext, d=12.0, comp=75.0), "extensao_joelho_12x75_offset_6": _P(haste_ext, d=12.0, comp=75.0, desvio=6.0), **{f"cunha_tibial_{e}": _P(cunha_tibial, e=float(e)) for e in (5, 10)}, **{f"cunha_femoral_distal_{e}": _P(cunha_femoral, e=float(e)) for e in (5, 10)},
    **{f"cone_tibial_{n}": _P(cone, a=a, b=b, alt=h) for n, a, b, h in (("p", 21.0, 16.0, 28.0), ("m", 24.0, 17.5, 32.0), ("g", 27.0, 19.0, 36.0))}, **{f"cone_femoral_{n}": _P(cone, a=a, b=b, alt=h, fem=True) for n, a, b, h in (("p", 22.0, 16.0, 30.0), ("m", 25.0, 17.5, 34.0))}, **{f"manga_tibial_{n}": _P(manga, a=a, b=b, alt=h) for n, a, b, h in (("p", 20.0, 15.0, 32.0), ("m", 24.0, 17.0, 36.0))},
    "eixo_dobradica": eixo_dobradica, "forquilha_dobradica_12": forquilha,
    "guia_intramedular_femoral": guia_im, "guia_corte_distal_femoral": guia_distal, "medidor_femoral": medidor, **{f"guia_4_em_1_{t}": _P(quatro_em_um, tam=t) for t in K}, "guia_caixa_ps_5": guia_caixa, "guia_corte_tibial": guia_tibial, "guia_extramedular_tibial": guia_em_tibial, "placa_prova_tibial_71": placa_prova_tibial, "torre_e_broca_tibial": torre_broca, "raspa_quilha_tibial": raspa_quilha,
    "espacador_joelho_10": _P(espacador, e=10), "espacador_joelho_12": _P(espacador, e=12), "pinca_de_corte_patelar": pinca_patela, "impactor_femoral_joelho": impactor_femoral, "impactor_tibial_joelho": impactor_tibial,
    "prova_femoral_5": _P(femoral, tam=5, material=AE, prova=True), "prova_inserto_tibial_71x10": _P(inserto, esp=10, material=AZUL), "prova_inserto_tibial_71x12": _P(inserto, esp=12, material=VERDE), "prova_patelar_32": _P(botao, d=32, esp=8.5, prova=True),
}
ARTICULADAS = []
def obter(pid): return PECAS.get(pid)
def ids_lote(): return list(PECAS)
