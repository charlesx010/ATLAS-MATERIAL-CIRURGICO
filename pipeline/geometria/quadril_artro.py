"""Lote 18: artroplastia de quadril. Medidas em mm; fontes em catalogo/gerar_fichas.py.
Cabeças, insertos, copas, anéis e gaiola: origem no centro da esfera, polo (fundo) em +Z, boca em -Z. Nas copas, +X é o lado dos furos (posterossuperior na montagem); no inserto com rebordo, +X é o lado alto.
Hastes: origem no centro da cabeça de colo 0; eixo da haste paralelo a Z em x=-offset, ponta em -Z; +X medial, +Y posterior no lado direito. O eixo do colo sai da origem e desce para lateral.
Cabeça com colo k: mesma orientação do colo, deslocada k mm ao longo dele (ver `no_colo`).
Fresa: polo em +Z, encaixe em z=0. Raspa: mesmo quadro da haste. Instrumentos longos: ponta de trabalho em z=0, cabo em +Z; impactor de acetábulo: rosca no furo do polo, cabo em -Z visto da copa."""
from __future__ import annotations
import functools, json, math, os
import numpy as np
from manifold3d import CrossSection, Manifold, OpType
import parafusos
from kit_hastes import cabo_T, cil, fino, punho, varrer
from nucleo import *
_P = functools.partial
AE, AP, CC, TI, TP, PE_, PM, CE = "aco_escovado", "aco", "cromo_cobalto", "titanio", "revestimento_poroso", "polietileno", "cimento_pmma", "ceramica"
RAIZ = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
MOLDES = os.path.join(RAIZ, "catalogo/moldes.json")
soma = lambda ms: Manifold.batch_boolean(list(ms), OpType.Add)
S = lambda q: 160 if fino(q) else 40
rad = math.radians


def molde(pid): return json.load(open(MOLDES, encoding="utf-8")).get(pid) if os.path.exists(MOLDES) else None


def arco(r, a0, a1, n, z=0.0):
    """Pontos (r, z) em ângulos a partir do polo, em graus."""
    return [(max(0.0, r * math.sin(rad(a))), z + r * math.cos(rad(a))) for a in np.linspace(a0, a1, n)]


def maior(m): return max(m.decompose(), key=lambda p: p.volume())


def radial(theta, phi):
    """Direção a partir do polo: theta do eixo Z, phi em torno dele (0 = +X)."""
    t, p = rad(theta), rad(phi); return np.array([math.sin(t) * math.cos(p), math.sin(t) * math.sin(p), math.cos(t)])


def loft(zs, cx, cy, a, b, n=4.0, k=64):
    """Seções horizontais superelípticas de baixo para cima. Cada medida: número ou um valor por z."""
    N = len(zs); cx, cy, a, b, n = (np.broadcast_to(np.asarray(v, float), N) for v in (cx, cy, a, b, n)); th = 2 * math.pi * (np.arange(k) + .5) / k; c, s = np.cos(th), np.sin(th)
    V = np.vstack([np.c_[cx[i] + a[i] * np.sign(c) * np.abs(c) ** (2 / n[i]), cy[i] + b[i] * np.sign(s) * np.abs(s) ** (2 / n[i]), np.full(k, zs[i])] for i in range(N)]); V = np.vstack([V, [cx[0], cy[0], zs[0]], [cx[-1], cy[-1], zs[-1]]])
    i = np.arange(k); j = (i + 1) % k; T = []
    for r in range(N - 1): T += [np.c_[i + k * r, j + k * r, j + k * (r + 1)], np.c_[i + k * r, j + k * (r + 1), i + k * (r + 1)]]
    return de_malha(V, np.vstack(T + [np.c_[j, i, np.full(k, k * N)], np.c_[i + k * (N - 1), j + k * (N - 1), np.full(k, k * N + 1)]]))


# ------------------------------------------------------------------ cone, cabeças
CONE = dict(r=6.0, topo=2.0, base=-11.0, meio=math.radians(5.725) / 2)                # 12/14 genérico: 12 mm no topo, ângulo total de 5,725 graus
def r_cone(s): return CONE["r"] + (CONE["topo"] - s) * math.tan(CONE["meio"])


def no_colo(angulo, k=0.0):
    """Matriz da cabeça no quadro da haste: +Z da cabeça aponta para a ponta do cone; k = comprimento de colo."""
    t = rad(180 - angulo); z = np.array([math.sin(t), 0, math.cos(t)]); y = np.array([0, 1.0, 0]); M = np.eye(4); M[:3, :3] = np.c_[np.cross(y, z), y, z]; M[:3, 3] = z * k; return M


def cabeca(q, d, colo=0.0, material=CC, prova=False):
    r = d / 2; n = S(q); zf = -.72 * r; rb = math.sqrt(r * r - zf * zf); p = arco(r, 0, 180 - math.degrees(math.acos(-zf / r)), 64 if fino(q) else 20); c = .6
    saia = []
    if colo >= 9: zs = zf - (colo - 4); saia = [(rb, zf), (10.2, zf - 1.0), (9.6, zs + .5), (9.1, zs)]; zf = zs; rb = 9.1
    m = revolver([*p[:-1], *(saia or [(rb + .1, zf + c), (rb - c, zf)]), (0, zf)], n)
    top = CONE["topo"] - colo; f = .02; b = [(0, top + 1.2), (CONE["r"] - 1.2, top + 1.2), (CONE["r"] + f - .1, top + .35), (r_cone(CONE["topo"]) + f, top), (r_cone(zf + colo) + f, zf + .8), (r_cone(zf + colo) + .9, zf - .05), (r_cone(zf + colo) + .9, zf - 1), (0, zf - 1)]
    m -= revolver(b, n)
    if prova: m -= Manifold.cylinder(2.2 * r, 1.6, 1.6, 24, True).rotate([0, 90, 0]).translate([0, 0, .55 * r])
    return {"cabeca": (m, material)}


# ------------------------------------------------------------------ hastes
NC = {11: (34.0, 9.0), 14: (35.5, 10.5), 17: (37.0, 12.0)}                          # tamanho: (offset padrão, espessura AP a 100 mm)
VERT = 32.9                                                                         # do centro da cabeça ao nível do corte do colo


def corpo_cunha(q, d, off, ap, comp=130.0, mais=0.0, topo=14.0, flare=13.0):
    """Cunha de 3 graus nos dois planos; d é a largura a 100 mm do corte. Alarga só para medial, no calcar."""
    k3 = math.tan(rad(1.5)); t = np.r_[np.linspace(comp, comp - 7, 14 if fino(q) else 6), np.linspace(comp - 9, 40, 46 if fino(q) else 12), np.linspace(38, -topo, 48 if fino(q) else 14)]; e = np.sqrt(np.clip(1 - (np.clip(t - (comp - 7), 0, 7) / 7.02) ** 2, .0004, 1))
    w = d / 2 + (100 - t) * k3; h = ap / 2 + (100 - t) * k3; m = w + flare * np.exp(-np.clip(t, -topo, None) / 17); fim = np.clip((t - 92) / 25, 0, 1); w, m, h = (w - 1.2 * fim) * e, (m - 1.2 * fim) * e, (h - .6 * fim) * e
    return loft(-VERT - t, -off + (m - w) / 2, 0, (m + w) / 2 + mais, h + mais, 3.4, 96 if fino(q) else 32)


def perfil_topo(d, off, flare=13.0, corte=0.0, ombro=11.0, mais=0.0):
    """Contorno XZ que dá forma ao topo da haste: medial no nível do corte, sobe perpendicular ao colo e termina no ombro lateral."""
    k3 = math.tan(rad(1.5)); xm = -off + d / 2 + 100 * k3 + flare; xl = -off - d / 2 - 100 * k3; z = -VERT + corte; t = rad(47); sub = ombro / math.tan(t)
    p = CrossSection([np.array([(xm + 60, -400), (xm + 60, z), (xm, z), (xm - sub, z + ombro), (xl + 5, z + ombro), (xl - 3, z + ombro - 9), (xl - 20, z + ombro - 30), (xl - 20, -400)])]); return p


def colo(q, ang, comp, r0=6.1, r1=8.5, achatar=.0):
    """Colo e cone 12/14, ao longo do eixo do colo; comp: até onde desce dentro do corpo."""
    n = S(q); s = CONE["topo"]; c = revolver([(0, s), (4.6, s), (CONE["r"] - .7, s - .15), (CONE["r"] - .05, s - .9), (r_cone(CONE["base"]), CONE["base"]), (r_cone(CONE["base"]) - .5, CONE["base"] - .8), (r0, CONE["base"] - 2), (r0, CONE["base"] - 7), (.5 * (r0 + r1) - .3, -comp * .68), (r1, -comp), (0, -comp)], n)
    c -= revolver([(0, s + 1), (2.6, s + 1), (2.6, s - 1.6), (0, s - 3.2)], 24); return c.transform(no_colo(ang)[:3])


def haste_cunha(q, d, alto=0.0, colar=False, ha=False):
    """Haste não cimentada em cunha, com revestimento poroso proximal. ha=True: hidroxiapatita em todo o corpo e colar."""
    off, ap = NC[d]; off += alto; A = 133.0; f = corpo_cunha(q, d, off, ap); pt = perfil_topo(d, off); pr = pt.extrude(80).rotate([90, 0, 0]).translate([0, 40, 0]); c = f ^ pr; L = 46.0
    n = colo(q, A, 44.0 + .8 * alto)
    furo = revolver([(0, -VERT + 14), (3.6, -VERT + 14), (3.6, -VERT + 10.2), (2.9, -VERT + 9.5), (2.9, -VERT - 6), (0, -VERT - 8)], 48 if fino(q) else 20).translate([-off - d * .12, 0, 0]); corpo = c + n - furo
    if ha:
        t = rad(47); pl = no_colo(A)[:3]; xm = -off + d / 2 + 2.6 + 13
        gola = loft(np.array([-2.4, -2.0, -.4, 0.0]), 0, 0, np.array([12.5, 13, 13, 12.5]), np.array([8.0, 8.5, 8.5, 8.0]) + ap * .12, 2.6, 96 if fino(q) else 32)
        g = gola.rotate([0, 47, 0]).translate([xm - 8.0, 0, -VERT + 8.0]); corpo += g; corte = prisma([(-120, -400), (60, -400), (60, -VERT - 1.5), (xm + 5, -VERT - 1.5), (xm - 17, -VERT + 16), (-120, -VERT + 16)][::1], -40, 40).rotate([90, 0, 0])
        rasgos = []
        for k in range(5):                                                                    # sulcos horizontais do terço proximal
            z = -VERT - 8 - 7 * k; s_ = (corpo_cunha(q, d, off, ap, mais=.3, comp=130.3) - corpo_cunha(q, d, off, ap, mais=-.45, comp=129.8)) ^ Manifold.cube([200, 200, 1.5], True).translate([0, 0, z]); corpo -= s_; rasgos.append((corpo_cunha(q, d, off, ap, mais=.3, comp=130.3) - corpo_cunha(q, d, off, ap, mais=-.27, comp=129.8)) ^ Manifold.cube([200, 200, 1.1], True).translate([0, 0, z]))
        rev = (corpo_cunha(q, d, off, ap, mais=.18, comp=130.3) ^ pr) - corpo - furo - soma(rasgos)
        return {"haste": (maior(corpo), TI), "revestimento": (maior(rev ^ corte), "hidroxiapatita")}
    faixa = prisma([(-off - 40, -VERT - L), (-off + 60, -VERT - L + 8), (-off + 60, -VERT + 40), (-off - 40, -VERT + 40)], -40, 40).rotate([90, 0, 0]); rev = (corpo_cunha(q, d, off, ap, mais=.6) ^ pr ^ faixa) - c - n - furo
    return {"haste": (maior(corpo), TI), "revestimento": (maior(rev), TP)}


CIM = {30: (30.0, 20.0, 9.0), 37: (37.5, 25.0, 11.0), 44: (44.0, 28.0, 12.0)}                # nome: (offset, largura no corte, espessura no corte)


def corpo_polido(q, n, comp=150.0, mais=0.0, fundo=0.0):
    off, w0, h0 = CIM[n]; L = comp + fundo; t = np.r_[np.linspace(L, L - 4, 10 if fino(q) else 5), np.linspace(L - 6, -14, 60 if fino(q) else 20)]; e = np.sqrt(np.clip(1 - (np.clip(t - (L - 4), 0, 4) / 4.02) ** 2, .0004, 1)); f = 1 - np.clip(t, -14, None) / comp
    w, h = (7.0 + (w0 - 7.0) * f) / 2, (6.0 + (h0 - 6.0) * np.minimum(f, 1)) / 2; med = np.clip(1 - t / 40, 0, 1.4) ** 2 * 3.0; return loft(-VERT - t, -off + w0 * .0 + med / 2, 0, (w + med / 2) * e + mais, h * e + mais, 3.4, 96 if fino(q) else 32)


def haste_cimentada(q, n):
    """Cunha dupla polida, sem colar, para cimento, com centralizador de ponta."""
    off, w0, h0 = CIM[n]; c = corpo_polido(q, n); xm = -off + w0 / 2 + 3; xl = -off - w0 / 2; z = -VERT; pt = prisma([(xl - 20, -400), (60, -400), (60, z), (xm, z), (xm - 11, z + 11), (xl + 6, z + 11), (xl - 2, z + 3), (xl - 20, z - 20)], -40, 40).rotate([90, 0, 0])
    m = (c ^ pt) + colo(q, 126.0, 42.0 + (n - 37) * .5, 5.6, 7.5); m -= Manifold.cylinder(12, 2.6, 2.6, 24).translate([-off - 2, 0, z + 1]); zt = z - 150.0; k = 48 if fino(q) else 20
    a = revolver([(0, zt - 9), (3.2, zt - 9), (5.2, zt - 6.5), (5.4, zt + 9), (4.9, zt + 10), (0, zt + 10)], k).translate([-off, 0, 0]); a += soma(loft(np.array([zt - 5, zt - 2, zt + 4, zt + 8]), 0, 0, np.array([5.0, 6.6, 6.6, 5.0]), .9, 4, 16).rotate([0, 0, g]).translate([-off, 0, 0]) for g in (0, 90)); a -= corpo_polido(q, n, mais=.03) + corpo_polido(q, n, mais=-.6, fundo=6.0)
    return {"haste": (maior(m), CC), "centralizador": (maior(a), PM)}


def haste_revisao(q, d, comp):
    """Revisão modular: corpo proximal poroso e haste cônica de 3 graus com oito aletas. d: diâmetro na ponta das aletas junto ao corpo."""
    off = 36.0; n = S(q); z0 = -VERT; zj = z0 - 62; zt = z0 - comp; k = math.tan(rad(1.5)); r = lambda z: d / 2 - (zj - z) * k; nu = lambda z: r(z) - 1.5
    zs = np.r_[np.linspace(zt, zt + 5, 8), np.linspace(zt + 8, zj - 10, 30 if fino(q) else 8)]; nucleo_ = revolver([(0, zt), *[(nu(z) * math.sqrt(max(.02, 1 - (max(0, zt + 5 - z) / 5.02) ** 2)), z) for z in zs], (nu(zj - 6), zj - 6), (d / 2 - .4, zj - 2), (d / 2 - .4, zj + .0), (0, zj)], n)
    al = []
    for i in range(8):
        P = np.array([(0, zt + 3), (nu(zt + 3) + .2, zt + 3), (r(zt + 9), zt + 9), (r(zj - 9), zj - 9), (nu(zj - 4) - .2, zj - 4), (0, zj - 4)]); al.append(CrossSection([P]).extrude(1.5).rotate([90, 0, 0]).translate([0, .75, 0]).rotate([0, 0, 45 * i]))
    dist = (nucleo_ + soma(al)).translate([-off, 0, 0]); pino = Manifold.cylinder(30, 5.5, 4.8, n // 2).translate([-off, 0, zj - .01]); dist += pino
    c = revolver([(0, zj), (d / 2, zj), (d / 2 + .4, zj + .5), (12.5, z0 - 8), (12.5, z0 + 3), (10.5, z0 + 7), (0, z0 + 7)], n); flan = loft(np.linspace(z0 - 30, z0 + 1, 16), np.linspace(0, 8, 16), 0, np.linspace(6, 11, 16), np.linspace(5, 8.5, 16), 3, 48); cp = (c + flan).translate([-off, 0, 0]); co = colo(q, 133.0, 42.0); paraf = revolver([(0, z0 + 8), (5.6, z0 + 8), (5.6, z0 - 1), (0, z0 - 1)], n).translate([-off, 0, 0])
    cp = cp ^ prisma([(-off - 40, -400), (60, -400), (60, z0 - 8), (-off + 17, z0 - 8), (-off + 6, z0 + 7.1), (-off - 40, z0 + 7.1)], -40, 40).rotate([90, 0, 0]); corpo = cp - dist - paraf; co = co - cp - dist - paraf; tr = revolver([(0, z0 + 6.2), (4.9, z0 + 6.2), (5.45, z0 + 5.6), (5.45, z0 - .9), (0, z0 - .9)], n).translate([-off, 0, 0]) - prisma(sextavado(5.0), z0 + 2, z0 + 9).translate([-off, 0, 0])
    return {"corpo": (maior(corpo), TP), "colo": (maior(co), TI), "haste": (maior(dist), TI), "parafuso_trava": (tr, TI)}


UNI = 33.0
def unipolar(q, d, tipo):
    """Thompson (cimentada, colar inclinado, haste curva maciça) e Moore (sem cimento, duas janelas, ombro com furo)."""
    r = d / 2; n = S(q); off = UNI; A = 130.0 if tipo == "thompson" else 133.0; M = no_colo(A)[:3]; s0 = -r * .80
    ca = revolver([*arco(r, 0, 180 - math.degrees(math.acos(-s0 / r)), 90 if fino(q) else 26), (math.sqrt(r * r - s0 * s0) - 1.2, s0 - .8), (11, s0 - 1.0), (8.5, s0 - 3.0), (8.0, s0 - 8), (0, s0 - 8)], n).transform(M); sc = -36.0 if tipo == "thompson" else -33.0
    gola = loft(np.array([sc - 3.2, sc - 2.6, sc - .6, sc]), 2.5, 0, np.array([14.3, 15, 15, 14.3]), np.array([10.3, 11, 11, 10.3]), 2.5, 96 if fino(q) else 32).transform(M); ne = revolver([(0, s0 - 4), (8.0, s0 - 4), (8.0, sc + 3), (9.5, sc), (0, sc)], n).transform(M)
    L = 125.0 if tipo == "thompson" else 144.0; z0 = -VERT + 1; N = 60 if fino(q) else 20; t = np.r_[np.linspace(L, L - 5, 10 if fino(q) else 5), np.linspace(L - 7, -6, N)]; e = np.sqrt(np.clip(1 - (np.clip(t - (L - 5), 0, 5) / 5.02) ** 2, .0004, 1)); f = np.clip(1 - t / L, 0, 1.1)
    if tipo == "thompson": w = 4.2 + 9.0 * f ** 1.6; h = 3.6 + 2.6 * f; cx = -off + 4.5 * np.clip(1 - t / 60, 0, 1.1) ** 2
    else: w = 4.6 + 7.6 * f ** 1.1; h = 4.0 + 2.2 * f; cx = -off + 7 * np.clip(1 - t / 45, 0, 1.1) ** 2
    st = loft(z0 - t, cx, 0, w * e, h * e, 3.2, 96 if fino(q) else 32); cima = Manifold.cube([300, 300, 300], True).translate([0, 0, sc - 1 + 150]).transform(M)
    if tipo == "moore":
        omb = loft(np.array([z0 - 42.0, z0 - 20, z0 - 2, z0 + 10, z0 + 12]), -off - np.array([-1.0, 3.0, 5.5, 6.5, 6.5]), 0, np.array([4, 6, 6.5, 5.5, 4.0]), np.array([3.0, 4.3, 4.5, 4, 3.0]), 3.0, 64 if fino(q) else 24); m = (st - cima) + gola + ne + ca + omb - Manifold.cylinder(40, 2.6, 2.6, 24, True).rotate([90, 0, 0]).translate([-off - 7, 0, z0 + 4])
        for zc, hh, ll in ((z0 - 24, 22, 9.0), (z0 - 56, 24, 8.0)): x = float(np.interp(-(zc - z0), t[::-1], cx[::-1])); m -= Manifold.batch_hull([Manifold.cylinder(60, 1.8, 1.8, 24, True).translate([sx * (ll / 2 - 1.8), sz * (hh / 2 - 1.8), 0]) for sx in (-1, 1) for sz in (-1, 1)]).rotate([90, 0, 0]).translate([x, 0, zc])
    else: m = (st - cima) + gola + ne + ca
    return {"protese": (maior(m), AP if tipo == "moore" else CC)}


# ------------------------------------------------------------------ acetábulo
INS = {42: 18.7, 46: 20.7, 48: 21.7, 50: 22.7, 52: 23.7, 54: 24.7, 56: 24.7, 58: 25.7, 62: 27.7}     # raio externo do inserto por copa (raio da cabeça + espessura no polo)
FUROS = {"limitado": [(30, -28), (30, 28), (55, -42), (55, 0), (55, 42)], "multi": [(28, 0), (28, 120), (28, 240)] + [(52, 45 * i) for i in range(8)] + [(74, 22.5 * (1 + 2 * i)) for i in range(8)]}


def _casca(q, r0, r1, z0=0.0, chanf=.5):
    """Calota entre os raios r0 e r1, com borda em z0."""
    n = 90 if fino(q) else 24; a = lambda r: math.degrees(math.acos(max(-1, min(1, z0 / r)))); e = arco(r1, 0, a(r1) - math.degrees(chanf / r1), n); i = arco(r0, 0, a(r0) - math.degrees(chanf / r0), n); R1, R0 = math.sqrt(r1 ** 2 - z0 ** 2), math.sqrt(r0 ** 2 - z0 ** 2); return revolver([*e, (R1 - chanf, z0), (R0 + chanf, z0), *i[::-1]], S(q))


def _furo_rad(q, r0, r1, th, ph, d=7.2, D=9.2):
    """Furo de parafuso com rebaixo para a cabeça, do lado de dentro."""
    k = 48 if fino(q) else 16; h = revolver([(0, r0 - 3), (D / 2, r0 - 3), (D / 2, r0 + .7), (d / 2, r0 + 1.9), (d / 2, r1 + 3), (0, r1 + 3)], k); return orientar(h, [0, 0, 0], radial(th, ph))


def copa(q, d, furos="limitado"):
    """Copa não cimentada: casca de titânio, camada porosa por fora, furo no polo e furos de parafuso."""
    r0, r1 = INS[d] + .1, d / 2; rp = r1 - .8; F = [_furo_rad(q, r0, r1, *f) for f in FUROS[furos]] + [revolver([(0, 0), (4.6, 0), (4.6, r1 + 3), (0, r1 + 3)], 40 if fino(q) else 16)]; F = soma(F)
    c = _casca(q, r0, rp); R = r1 - .2; anel = revolver([(rp - .6, .0), (r1 - .35, 0), (r1, .35), (math.sqrt(r1 ** 2 - 9), 3.0), (math.sqrt(rp ** 2 - 9) - .5, 3.0)], S(q)); dentes = soma(Manifold.cylinder(4, 1.3, 1.3, 16, True).translate([(r0 + .25) * math.cos(t), (r0 + .25) * math.sin(t), 0]) for t in np.linspace(0, 2 * math.pi, 12, endpoint=False))
    c = c + anel - F - dentes; p = (_casca(q, rp, r1, 3.0, .05) - F) - anel - soma(orientar(Manifold.cylinder(40, 4.6, 4.6, 40 if fino(q) else 16).translate([0, 0, r0]), [0, 0, 0], radial(*f)) for f in FUROS[furos]); c = maior(c); return {"casca": (c, TI), "revestimento": (maior(p - c), TP)}


def inserto(q, copa_, d, rebordo=0.0, material=PE_, prova=False):
    """Inserto encaixado na copa. rebordo: altura extra do lado +X."""
    r1, r0 = INS[copa_], d / 2 + .1; n = 90 if fino(q) else 24; zb = -1.6; R1 = copa_ / 2 - .9; e = arco(r1, 0, 90 - 2.0, n); i = arco(r0, 0, 90, n)
    m = revolver([*e, (r1 - .02, -.03), (R1 - .3, -.03), (R1, -.35), (R1, zb + .7), (R1 - .7, zb), (r0 + 1.3, zb), (r0, zb + 1.2), *i[::-1]], S(q))
    if material == CE: m = revolver([*e, (r1 - .02, .0), (r1 - .4, -.5), (r0 + 1.0, -.5), (r0, .4), *arco(r0, 0, 89, n)[::-1]], S(q)); return {"inserto": (m, material)}
    m += soma(Manifold.cylinder(.6, 1.1, 1.1, 16).translate([(r1 + .15) * math.cos(t), (r1 + .25) * math.sin(t), .0]) for t in np.linspace(0, 2 * math.pi, 12, endpoint=False))
    if rebordo:
        def f(v):
            a = np.abs(np.degrees(np.arctan2(v[:, 1], v[:, 0]))); k = 1 - np.clip((a - 50) / 30, 0, 1); k = k * k * (3 - 2 * k); w = np.clip((.0 - v[:, 2]) / 1.2, 0, 1); o = v.copy(); o[:, 2] -= rebordo * k * w; return o
        m = deformar(m, f, 2.0 if fino(q) else 5.0)
    if prova: m -= Manifold.cylinder(60, 3.2, 3.2, 24)
    return {"inserto": (m, material)}


def copa_cimentada(q, d, cab):
    """Acetábulo de polietileno para cimento: sulcos, espaçadores de PMMA, aba e fio marcador."""
    r1, r0 = d / 2, cab / 2 + .1; n = 90 if fino(q) else 24; R = r1 + 2.2; m = revolver([*arco(r1, 0, 86, n), (R, 1.4), (R, .6), (R - .5, 0), (r1 - 2.5, -.0), (r0 + 2.6, -1.2), (r0 + .8, -1.2), (r0, -.4), *arco(r0, 0, 90, n)[::-1]], S(q)); k = 16 if not fino(q) else 32
    sul = [orientar(Manifold.revolve(CrossSection.circle(1.0, k // 2).translate([math.sin(rad(a)) * r1, 0]), S(q)), [0, 0, math.cos(rad(a)) * r1], [0, 0, 1]) for a in (28, 50, 70)]; mer = [(Manifold.revolve(CrossSection.circle(1.0, k // 2).translate([r1, 0]), S(q)).rotate([90, 0, 60 * i]) ^ Manifold.cube([200, 200, 60], True).translate([0, 0, 35.0])) for i in range(3)]; fio_ = Manifold.revolve(CrossSection.circle(.5, 12).translate([math.sin(rad(80)) * r1 - .1, 0]), S(q)).translate([0, 0, math.cos(rad(80)) * r1])
    m = m - soma(sul) - soma(mer) - fio_; pinos = [orientar(revolver([(0, r1 - 1.5), (1.9, r1 - 1.5), (1.9, r1 + 2.2), (1.3, r1 + 2.9), (0, r1 + 3.0)], k), [0, 0, 0], radial(38, 30 + 120 * i)) for i in range(3)]; m -= soma(pinos); base = maior(m)
    return {"copa": (base, PE_), "fio_marcador": (fio_, AP), **{f"espacador_{'abc'[i]}": (p, PM) for i, p in enumerate(pinos)}}


def manto_acetabulo(q, d, ext, cab=28):
    """Cimento entre o acetábulo cimentado e o osso fresado."""
    ri, re = d / 2, ext / 2; m = _casca(q, ri - 1.1, re, .8, .3); c = copa_cimentada(q, d, cab); return {"cimento": (maior(m - soma(x[0] for x in c.values()) - Manifold.sphere(ri - .8, S(q))), PM)}


def bipolar(q, d, cab=28):
    """Cabeça bipolar: casca polida, polietileno e anel de trava. Gira na cabeça de 28."""
    r = d / 2; rc = cab / 2 + .1; ri = r - 3.0; n = 90 if fino(q) else 26; zb = -.24 * r; a = lambda R, z: math.degrees(math.acos(z / R)); R1 = math.sqrt(r * r - zb * zb); Ri = math.sqrt(ri * ri - zb * zb)
    c = revolver([*arco(r, 0, a(r, zb) - 2, n), (R1 - .8, zb), (Ri + .1, zb), (Ri + .1, zb + 1), *arco(ri, 0, a(ri, zb + 1.2), n)[::-1]], S(q)); rp = ri - .08; Rp = math.sqrt(rp * rp - (zb + 1.2) ** 2)
    p = revolver([*arco(rp, 0, a(rp, zb + 1.2), n), (Rp - .1, zb + .1), (Rp - .6, zb - .4), (rc + 2.0, zb - .4), (rc + .3, zb + 1.2), (rc + .3, -1.0), (rc, -.6), *arco(rc, 0, 90, n)[::-1]], S(q)); g = revolver([(rc - .25, -2.6), (rc + 1.6, -2.6), (rc + 1.6, -1.2), (rc + .05, -1.2)], S(q)); return {"casca": (c, CC), "inserto": (maior(p - c - revolver([(0, -2.65), (rc + 1.65, -2.65), (rc + 1.65, -1.15), (0, -1.15)], S(q))), PE_), "anel": (g, TI)}


DM = {49: (21.0, 42), 53: (23.0, 46), 57: (24.9, 49.8)}                            # copa: (raio interno, diâmetro externo do inserto móvel) = 28/2 + espessura da tabela


def copa_dm(q, d):
    """Copa de dupla mobilidade: metal polido por dentro, poroso por fora, com extensão cilíndrica de 3 mm e recorte anterior (lado -X)."""
    r1, r0 = d / 2, DM[d][0] + .1; n = 90 if fino(q) else 26; h = -3.0; rp = r1 - .7; c = revolver([*arco(rp, 0, 90, n), (rp, h), (r0 + .6, h), (r0, h + .8), *arco(r0, 0, 90, n)[::-1]], S(q)); lab = revolver([(rp - .3, h), (r1 - .2, h), (r1, h + .3), (r1, h + 2.2), (rp - .3, h + 2.2)], S(q)); p = revolver([*arco(r1, 0, 90, n), (r1, h + 2.2), (rp, h + 2.2), *arco(rp, 0, 90, n)[::-1]], S(q))
    k = Manifold.cylinder(200, 26, 26, S(q), True).rotate([90, 0, 0]).rotate([0, 0, 90]).translate([0, 0, h - 26 + 2.6]) ^ Manifold.cube([60, 60, 60]).translate([-60, -30, -50]); return {"casca": (maior(c + lab - k), CC), "revestimento": (maior(p - lab - k), TP)}


def inserto_movel(q, d, cab=28):
    """Inserto móvel de polietileno: retém a cabeça e gira solto na copa."""
    r1, r0 = DM[d][0], cab / 2 + .1; n = 110 if fino(q) else 30; zb = -.42 * r1; zr = -4.6; a1 = math.degrees(math.acos(zb / r1)); a0 = math.degrees(math.acos(zr / r0)); rr = math.sqrt(r0 * r0 - zr * zr); R1 = math.sqrt(r1 * r1 - zb * zb); return {"inserto": (revolver([*arco(r1, 0, a1 - 2, n), (R1 - 1.0, zb), (rr + 3.2, zb), (rr, zr), *arco(r0, 0, a0, n)[::-1]], S(q)), PE_)}


ABA = (-44, -22, 0, 22, 44)
def anel_muller(q, d=54):
    """Anel de reforço: calota aberta no fundo, aba superior (+X) com cinco furos para parafuso 6,5."""
    r1, r0 = d / 2, d / 2 - 2.0; n = 90 if fino(q) else 26; k = 48 if fino(q) else 18; c = revolver([*arco(r1, 24, 89, n), (r1 + 2.5, 0), (r1 + 2.5, -1.6), (r0 + .6, -1.6), (r0, -1.0), *arco(r0, 24, 90, n)[::-1]], S(q)); f = lambda a: np.clip(1 - (np.abs(a) / 62) ** 4, 0, 1); a = np.linspace(-62, 62, 90 if fino(q) else 30); R = r0 + 1 + 13.0 * f(a); P = np.r_[np.c_[R * np.cos(np.radians(a)), R * np.sin(np.radians(a))], np.c_[(r0 + 1) * np.cos(np.radians(a[::-1])), (r0 + 1) * np.sin(np.radians(a[::-1]))]]
    aba = prisma(P, -1.6, .8); incl = lambda v: np.c_[v[:, :2], v[:, 2] + .7 * np.clip(np.hypot(v[:, 0], v[:, 1]) - r1, 0, None)]; aba = deformar(aba, incl, 2.0 if fino(q) else 5.0); c += aba; F = [revolver([(0, -8), (4.8, -8), (4.8, -.5), (3.6, .8), (3.6, 8), (0, 8)], k).rotate([0, -35, 0]).translate([r1 + 6.2, 0, 4.3]).rotate([0, 0, g]) for g in ABA] + [orientar(Manifold.cylinder(20, 2.6, 2.6, k).translate([0, 0, r0 - 8]), [0, 0, 0], radial(t, g)) for t, gs in ((42, range(0, 360, 60)), (66, range(20, 380, 40))) for g in gs]; return {"anel": (maior(c - soma(F)), TI)}


def gaiola(q, pid="gaiola_antiprotrusao_50"):
    """Gaiola antiprotrusão (tipo Burch-Schneider): calota e duas abas, moldadas no ilíaco e no ísquio do atlas (catalogo/moldes.json, feito por encaixar_quadril.py)."""
    d = molde(pid) or dict(r=25.0, abas=[dict(grade=[[[24 + 8 * i, -12 + 6 * j, -2.0] for j in range(5)] for i in range(6)], furos=[]), dict(grade=[[[-24 - 6 * i, -8 + 4 * j, -2.0] for j in range(5)] for i in range(5)], furos=[])]); r1 = d["r"]; r0 = r1 - 2.2; n = 90 if fino(q) else 26; k = 40 if fino(q) else 16
    m = revolver([*arco(r1, 0, 89, n), (r1 + .6, 0), (r1 + .6, -1.4), (r0 + .6, -1.6), (r0, -1.0), *arco(r0, 0, 90, n)[::-1]], S(q)); F = [orientar(Manifold.cylinder(20, 3.5, 3.5, k).translate([0, 0, r0 - 8]), [0, 0, 0], radial(t, g)) for t, g in ((0, 0), (36, 0), (36, 72), (36, 144), (36, 216), (36, 288), (64, 0), (64, 40), (64, 90), (64, 140), (64, 220), (64, 270), (64, 320))]
    oco = Manifold.sphere(r0, S(q)) + Manifold.cylinder(60, r0, r0, S(q)).translate([0, 0, -60])
    for a in d["abas"]:
        from scipy.ndimage import zoom
        G = np.array(a["grade"], float); z = 4 if fino(q) else 2; G = np.stack([zoom(G[..., i], z, order=3, mode="nearest") for i in range(3)], -1); I, J = G.shape[:2]; nr = np.cross(np.gradient(G, axis=0), np.gradient(G, axis=1)); nr /= np.linalg.norm(nr, axis=-1)[..., None]; nr *= np.sign(nr @ np.array(a.get("fora", [0, 0, -1.0])))[..., None]; e = a.get("esp", 2.4)
        V = np.r_[G.reshape(-1, 3), (G + nr * e).reshape(-1, 3)]; id_ = np.arange(I * J).reshape(I, J); T = []
        A, B, C, D_ = id_[:-1, :-1], id_[1:, :-1], id_[1:, 1:], id_[:-1, 1:]; T += [np.c_[A.ravel(), B.ravel(), C.ravel()], np.c_[A.ravel(), C.ravel(), D_.ravel()]]
        T += [t[:, ::-1] + I * J for t in T[:2]]; bo = np.r_[id_[0, :], id_[1:, -1], id_[-1, :-1][::-1], id_[1:-1, 0][::-1]]; bn = np.roll(bo, -1); T += [np.c_[bo, bn, bn + I * J], np.c_[bo, bn + I * J, bo + I * J]]; T = np.vstack(T); vol = np.einsum("ij,ij->i", V[T[:, 0]], np.cross(V[T[:, 1]], V[T[:, 2]])).sum(); s = de_malha(V, T if vol > 0 else T[:, ::-1])
        m += s
        for p, d_ in a["furos"]: F.append(orientar(revolver([(0, -12), (3.6, -12), (3.6, 1.1), (4.7, 2.4), (4.7, 14), (0, 14)], k), p, d_))
    return {"gaiola": (maior(m - oco - soma(F)), TI)}


def cunha(q, d=54, esp=15.0):
    """Cunha porosa: meia-lua que apoia na copa de diâmetro d, com dois furos de parafuso. Maior espessura no lado +X."""
    r0, r1 = d / 2 + .3, d / 2 + .3; n = S(q); m = Manifold.sphere(r1 + .0, n).translate([esp, 0, 0]); m = (m ^ Manifold.cube([200, 200, 24.0]).translate([-100, -100, 1.0])) - Manifold.sphere(r0, n); m = m ^ Manifold.cube([200, 46, 60]).translate([6, -23, 0]); k = 40 if fino(q) else 16
    F = [orientar(revolver([(0, 0), (4.8, 0), (4.8, r0 + 2.4), (3.6, r0 + 3.6), (3.6, 90), (0, 90)], k), [0, 0, 0], radial(t, g)) for t, g in ((62, -20), (62, 20))]; return {"cunha": (maior(m - soma(F)), TP)}


def restritor(q, d):
    """Tampão de canal: corpo e quatro abas flexíveis. Topo em z=0, entra com a ponta em -Z."""
    r = d / 2; p = [(0, 0), (r * .55, 0)]
    for i in range(4): z = -1.5 - 3.6 * i; p += [(r * .55, z), (r * (1 - .03 * i), z - .2), (r * (1 - .03 * i), z - 1.0), (r * .55, z - 1.9)]
    return {"restritor": (revolver([*p, (r * .5, -17), (r * .25, -18.5), (0, -18.5)], S(q)) - Manifold.cylinder(8, 2.0, 2.0, 24).translate([0, 0, -7]), PE_)}


def manto_haste(q, n=37, pid="manto_cimento_haste"):
    """Cimento em volta da haste polida, no molde do canal do atlas (catalogo/moldes.json) ou com 3 mm em toda a volta."""
    d = molde(f"{pid}_{n}"); off = CIM[n][0]
    if d: s = np.array(d["secoes"]); ext = loft(s[:, 0], s[:, 1], s[:, 2], s[:, 3], s[:, 4], 2.3, 96 if fino(q) else 36)
    else: ext = corpo_polido(q, n, mais=3.0, fundo=12.0)
    tp = d["topo"] if d else None; c = haste_cimentada(q, n); m = ext - c["haste"][0] - c["centralizador"][0] - corpo_polido(q, n, mais=-.05, fundo=6)
    w = CIM[n][1]; xm = -off + w / 2 + 3; z = -VERT; m = m ^ prisma([(-140, -500), (80, -500), (80, z - 1.0), (xm, z - 1.0), (xm - 9, z + 7.5), (-140, z + 7.5)], -60, 60).rotate([90, 0, 0]); return {"cimento": (maior(m), PM)}


# ------------------------------------------------------------------ instrumentos
def fresa(q, d):
    """Fresa acetabular tipo ralador: calota fina com dentes abertos e travessa em cruz para o cabo."""
    r = d / 2; r0 = r - 1.3; m = _casca(q, r0, r - .35, .0, .3); F, D_ = [], []; k = 20 if fino(q) else 7; N = 64 if fino(q) else 40; ga = math.pi * (3 - math.sqrt(5))
    for i in range(N):
        c = 1 - (i + .6) / N * .93; th = math.degrees(math.acos(c)); ph = math.degrees(i * ga); u = radial(th, ph); t = np.array([-math.sin(rad(ph)), math.cos(rad(ph)), 0]); F.append(orientar(Manifold.cylinder(6, 1.5, 1.5, k).translate([0, 0, r - 4]), [0, 0, 0], u))
        g = Manifold.batch_hull([orientar(Manifold.cylinder(.9, 1.9, 1.5, k).translate([0, 0, r - 1.2]), [0, 0, 0], u), orientar(Manifold.cylinder(.35, .9, .5, k).translate([0, 0, r - .36]), t * 1.1, u)]); D_.append(g)
    m = m + soma(D_) - soma(F); x = [Manifold.cube([2 * r0 + .8, 6, 3.2], True).translate([0, 0, 2.2]).rotate([0, 0, a]) for a in (0, 90)]; m += soma(x) ^ Manifold.sphere(r - .6, S(q)); m += cil(q, 9, .6, 3.8, .4); m -= Manifold.cylinder(10, 5, 5, 32, True); return {"fresa": (maior(m), AP)}


def cabo_fresa(q):
    """Cabo reto da fresa: garra de baioneta em z=0 (+Z para o motor), luva giratória e engate."""
    n = S(q); g = revolver([(0, 0), (11.5, 0), (12.5, 1), (12.5, 9), (9, 14), (9, 24), (6.5, 28), (6.5, 250), (6.5, 262), (4.5, 264), (4.5, 272), (3.2, 273), (3.2, 276), (4.5, 277), (4.5, 290), (3.8, 291), (0, 291)], n) - soma(Manifold.cube([40, 6.6, 7.4], True).rotate([0, 0, a]) for a in (0, 90)) - (Manifold.cylinder(4.8, 9.3, 9.3, n // 2) - Manifold.cylinder(6, 4.7, 4.7, n // 2, True)).translate([0, 0, -1]); g += Manifold.cylinder(4, 4.7, 4.7, n // 2).translate([0, 0, -3.5]) + Manifold.cylinder(6, 4.7, 4.7, n // 2).translate([0, 0, .2]); l = punho(q, 15, 110, 225, 6) - Manifold.cylinder(300, 6.6, 6.6, n // 2); return {"haste": (maior(g), AE), "luva": (l, "silicone_preto")}


def raspa(q, d):
    """Raspa femoral do mesmo tamanho da haste, com dentes cruzados e pino para o cabo e o colo de prova."""
    off, ap = NC[d]; pr = perfil_topo(d, off, corte=-.5, ombro=7.0).extrude(80).rotate([90, 0, 0]).translate([0, 40, 0]); c = corpo_cunha(q, d, off, ap, mais=.25) ^ pr; f = corpo_cunha(q, d, off, ap, mais=-.75); passo = 3.0 if fino(q) else 6.0; G = []
    for i in range(int(122 / passo)): z = -VERT - 3 - i * passo; G.append(Manifold.cube([240, 240, passo * .5], True).rotate([0, 24, 0]).translate([-off, 0, z]))
    m = c - (soma(G) - f); t = rad(47); pino = Manifold.cylinder(16, 4.5, 4.5, S(q) // 2).translate([0, 0, -2]).rotate([0, 0, 0]).translate([-off + 2, 0, -VERT + 5.5]); return {"raspa": (maior(m + pino), AE)}


def prova_colo(q, d):
    """Colo de prova: encaixa no pino da raspa e recebe a cabeça de prova."""
    off = NC[d][0]; n = S(q); M = no_colo(133.0)[:3]; x = -off + 2; z = -VERT + 7.2; m = colo(q, 133.0, 27.0, 6.0, 6.5) + Manifold.batch_hull([cil(q, 7.5, z, z + 11, .6).translate([x, 0, 0]), revolver([(0, -24), (6.3, -24), (6.3, -18), (0, -18)], n).transform(M)]); return {"colo": (maior(m - Manifold.cylinder(40, 4.6, 4.6, n // 2).translate([x, 0, z - 20])), AE)}


def cabo_raspa(q):
    """Cabo da raspa: boca em z=0 sobre o pino, desvio anterior duplo e bigorna."""
    P = np.array([[0, 0, z] for z in np.linspace(2, 40, 10)] + [[0, -34 * (.5 - .5 * math.cos(math.pi * u)), 40 + 80 * u] for u in np.linspace(.05, 1, 22)] + [[0, -34, z] for z in np.linspace(126, 250, 20)], float); m = varrer(q, P, 7.5, 7.5, 2.6, (0, 1, 0), 1.5); b = cil(q, 11, 0, 24, 1.0) - Manifold.cylinder(40, 4.65, 4.65, 48, True).translate([0, 0, 0 - 8 + 2]); m = m - Manifold.cylinder(40, 4.65, 4.65, 48, True).translate([0, 0, -6]) + b; m += cil(q, 20, 248, 258, 1.5).translate([0, -34, 0]); g = punho(q, 14.5, 135, 245, 6).translate([0, -34, 0]) - m; al = Manifold.cube([8, 30, 6], True).translate([0, 14, 16]); return {"cabo": (maior(m + al), AE), "punho": (maior(g), "silicone_preto")}


def impactor_acetabulo(q, d=54):
    """Impactor da copa: rosca no furo do polo, ombro na face interna, cabo reto para fora da boca. Quadro da copa."""
    r0 = INS[d] + .1; n = S(q); z = lambda v: r0 - v; m = revolver([(0, r0 + 2), (3.9, r0 + 2), (4.5, r0 + 1.5), (4.5, r0 - .6), (11.5, r0 - 3.2), (12, r0 - 4), (12, r0 - 14), (7, r0 - 20), (7, r0 - 255), (7, r0 - 292), (16, r0 - 294), (17, r0 - 295), (17, r0 - 308), (15.5, r0 - 310), (0, r0 - 310)], n); g = punho(q, 15.5, r0 - 285, r0 - 155, 6) - m; return {"cabo": (m, AE), "punho": (g, "silicone_preto")}


def impactor_cabeca(q):
    """Impactor de cabeça: ponteira côncava de polímero em z=0."""
    n = S(q); p = (revolver([(0, 0), (11, 0), (14, 2.0), (14, 20), (10, 27), (0, 27)], n) - Manifold.sphere(18, n).translate([0, 0, -13.2])); h = revolver([(0, 15), (5.5, 15), (5.5, 27.2), (8, 28), (8, 120), (8, 222), (15, 224), (16, 225), (16, 236), (14.5, 238), (0, 238)], n); g = punho(q, 14.5, 95, 215, 6) - h; return {"cabo": (h, AE), "ponteira": (maior(p - h), PE_), "punho": (g, "silicone_preto")}


def saca_cabeca(q):
    """Saca-cabeça: rosca cônica de madeira com cabo em T. Ponta em z=0."""
    L = 38.0; r = lambda z: 1.0 + 5.2 * np.clip(z / L, 0, 1); m = rosca(lambda z: r(z), lambda z: r(z) * .55, 5.0, 0, L, [(0, 0), (.1, 0), (.42, 1), (.52, 1), (.9, 0)], 72 if fino(q) else 18) ^ revolver([(0, 0), (.4, .0), (6.3, 30), (6.3, L - 1), (4, L), (0, L)], S(q)); a, g, _ = cabo_T(q, L - 8, 190, 5.0, 120, 0); return {"rosca": (maior(m + a), AE), "punho": (g, "silicone_preto")}


def pistola(q):
    """Pistola de cimento com cartucho e bico. Ponta do bico em z=0, cartucho em +Z, gatilho em +X."""
    n = S(q); b = revolver([(4.0, 0), (5.2, 0), (5.6, 4), (6.0, 190), (9, 198), (9, 210), (4.5, 210), (4.5, 196), (4.2, 190)], n); cz = 205.0
    c = revolver([(4.55, cz + 3), (9.05, cz - 2 + 8), (12, cz + 8), (23, cz + 14), (24, cz + 17), (24, cz + 168), (28, cz + 169), (28, cz + 173), (22, cz + 173), (22, cz + 18), (10, cz + 11), (4.55, cz + 10)], n) - b; ci = revolver([(0, cz + 12.3), (9.5, cz + 11.2), (21.9, cz + 18.2), (21.9, cz + 118), (0, cz + 118)], n) - b; emb = cil(q, 21.9, cz + 118.1, cz + 132, 1); zt = cz + 173.1
    co = cil(q, 31, zt, zt + 14, 2) + Manifold.batch_hull([cil(q, 15, zt + 10, zt + 16, 1), cil(q, 15, zt + 60, zt + 66, 1)]); cabo_ = varrer(q, np.c_[np.linspace(6, 118, 24), np.zeros(24), zt + 46 + np.linspace(0, 16, 24)], 15, 11, 3, (0, 1, 0), 4); gat = varrer(q, np.c_[np.linspace(10, 100, 24), np.zeros(24), zt + 24 - 8 * np.sin(np.linspace(0, math.pi, 24)) + 6], 6, 8, 3, (0, 1, 0), 2.5); vao = cil(q, 4.2, cz + 120, zt + 200, .5)
    vao += soma([cil(q, 17, cz + 132.1, cz + 138, 1)]); pu = Manifold.cylinder(8, 13, 13, n // 2).translate([0, 0, zt + 192]) + vao; corpo = co + cabo_ - Manifold.cylinder(200, 4.3, 4.3, 32).translate([0, 0, zt - 5]) - Manifold.cylinder(9, 24, 24, n).translate([0, 0, zt - 5]); corpo = maior(corpo); gat = gat - corpo - co - Manifold.cylinder(200, 5, 5, 32).translate([0, 0, zt - 5]); return {"bico": (b, PE_), "cartucho": (maior(c), "polimero_translucido"), "cimento": (maior(ci), PM), "embolo": (maior(emb - pu), "polimero_azul"), "corpo": (corpo, AE), "gatilho": (maior(gat), AE), "haste": (pu, AE)}


PROVA = {28: "polimero_verde", 32: "polimero_azul", 36: "polimero_laranja"}
PECAS = {
    **{f"haste_nao_cimentada_{d}": _P(haste_cunha, d=d) for d in NC}, "haste_nao_cimentada_14_offset_alto": _P(haste_cunha, d=14, alto=7.8), "haste_nao_cimentada_colar_11": _P(haste_cunha, d=11, ha=True), "haste_nao_cimentada_colar_14": _P(haste_cunha, d=14, ha=True),
    "haste_cimentada_polida_30": _P(haste_cimentada, n=30), "haste_cimentada_polida_37": _P(haste_cimentada, n=37), "haste_cimentada_polida_44": _P(haste_cimentada, n=44), "haste_revisao_modular_16x170": _P(haste_revisao, d=16.0, comp=170.0), "haste_revisao_modular_20x230": _P(haste_revisao, d=20.0, comp=230.0),
    **{f"cabeca_metalica_{d}": _P(cabeca, d=float(d)) for d in (22, 28, 32, 36)}, **{f"cabeca_metalica_32_{n}": _P(cabeca, d=32.0, colo=k) for n, k in (("m3", -3.0), ("p3", 3.0), ("p6", 6.0))}, "cabeca_metalica_28_m3": _P(cabeca, d=28.0, colo=-3.0), **{f"cabeca_ceramica_{d}": _P(cabeca, d=float(d), material=CE) for d in (28, 32, 36)}, "cabeca_ceramica_36_m3": _P(cabeca, d=36.0, colo=-3.0, material=CE),
    **{f"copa_nao_cimentada_{d}": _P(copa, d=d) for d in (48, 50, 54, 58)}, "copa_multifuros_54": _P(copa, d=54, furos="multi"), "copa_multifuros_62": _P(copa, d=62, furos="multi"),
    "inserto_polietileno_48x28": _P(inserto, copa_=48, d=28), "inserto_polietileno_50x32": _P(inserto, copa_=50, d=32), "inserto_polietileno_54x32": _P(inserto, copa_=54, d=32), "inserto_polietileno_54x36": _P(inserto, copa_=54, d=36), "inserto_polietileno_58x36": _P(inserto, copa_=58, d=36), "inserto_polietileno_62x36": _P(inserto, copa_=62, d=36), "inserto_rebordo_54x32": _P(inserto, copa_=54, d=32, rebordo=5.0), "inserto_ceramica_54x36": _P(inserto, copa_=54, d=36, material=CE),
    "acetabulo_cimentado_40x28": _P(copa_cimentada, d=40, cab=28), "acetabulo_cimentado_44x28": _P(copa_cimentada, d=44, cab=28), "acetabulo_cimentado_48x28": _P(copa_cimentada, d=48, cab=28), "acetabulo_cimentado_52x32": _P(copa_cimentada, d=52, cab=32),
    **{f"cabeca_bipolar_{d}": _P(bipolar, d=d) for d in (42, 46, 48, 52)}, **{f"protese_thompson_{d}": _P(unipolar, d=d, tipo="thompson") for d in (44, 48)}, **{f"protese_moore_{d}": _P(unipolar, d=d, tipo="moore") for d in (44, 48)},
    **{f"copa_dupla_mobilidade_{d}": _P(copa_dm, d=d) for d in DM}, **{f"inserto_movel_{d}x28": _P(inserto_movel, d=d) for d in DM}, "anel_de_reforco_54": anel_muller, "gaiola_antiprotrusao_50": gaiola, "cunha_acetabular_54x15": cunha,
    **{f"parafuso_acetabular_6p5x{c}": _P(parafusos.convencional, comp=c, d=6.5, nucleo=3.6, passo=2.5, cabeca=8.8, chave=3.5, alt=2.3, material=TI) for c in (15, 20, 25, 30, 35, 40)}, **{f"restritor_cimento_{d}": _P(restritor, d=d) for d in (12, 14, 16)}, "manto_cimento_haste_37": manto_haste, "manto_cimento_acetabulo_40x45": _P(manto_acetabulo, d=40, ext=45.4), "manto_cimento_acetabulo_44x50": _P(manto_acetabulo, d=44, ext=49.8), "manto_cimento_acetabulo_48x54": _P(manto_acetabulo, d=48, ext=54),
    **{f"fresa_acetabular_{d}": _P(fresa, d=d) for d in (46, 50, 54)}, "cabo_de_fresa_acetabular": cabo_fresa, "raspa_femoral_11": _P(raspa, d=11), "raspa_femoral_14": _P(raspa, d=14), "prova_colo_11": _P(prova_colo, d=11), "prova_colo_14": _P(prova_colo, d=14), "cabo_de_raspa": cabo_raspa, "impactor_de_acetabulo_54": impactor_acetabulo, "impactor_de_cabeca": impactor_cabeca, "saca_cabeca_femoral": saca_cabeca, "pistola_de_cimento": pistola,
    **{f"prova_cabeca_{d}": _P(cabeca, d=float(d), material=PROVA[d], prova=True) for d in PROVA}, "prova_inserto_54x32": _P(inserto, copa_=54, d=32, material="polimero_azul", prova=True), "prova_inserto_54x36": _P(inserto, copa_=54, d=36, material="polimero_laranja", prova=True)}
ARTICULADAS = []
def obter(pid): return PECAS.get(pid)
def ids_lote(): return list(PECAS)
