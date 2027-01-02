"""Lote 15: instrumental geral de trauma (caixas de pequenos e grandes fragmentos). Medidas em mm; fontes em catalogo/gerar_fichas.py.
Broca, macho, escareador, camisa de guia: ponta em z=0 e corpo em +Z. Chave: face de apoio em z=0, nariz em -Z. Guia rosqueada e medidor: z=0 é a face da placa.
Pinça: articulação na origem, eixo de giro em Y, bocas para -Z e cabos para +Z, modelada fechada. Partes braco_a (boca em +X) e braco_b giram em sentidos opostos para abrir.
Desenho próprio e genérico; nenhuma forma foi copiada de fabricante."""
from __future__ import annotations
import functools, math
import numpy as np
from manifold3d import CrossSection, Manifold, OpType
from kit_hastes import cabo_T, cil, fino, helice, punho, secao_corte, suavizar, triflat, varrer
from kit_hastes import broca as _broca
from nucleo import *
_P = functools.partial
somar = lambda L: Manifold.batch_boolean(list(L), OpType.Add)
passo_ = lambda q: 1.0 if fino(q) else 4.0


# ------------------------------------------------------------------ corte e rosca
def broca(q, d, comp, canal, cor=None):
    """Broca de duas lâminas com engate rápido. Brocas finas têm cauda de 4,5 mm."""
    c = max(2.25, min(d / 2, 2.9)); p = _broca(q, d, comp, canal, cauda=c)["broca"][0]
    if not cor: return {"broca": (p, "aco")}
    a = cil(q, max(d / 2, 1) + .55, comp - 47, comp - 42, .3, max(d / 2, 1) - .02); return {"broca": (p, "aco"), "anel": (a - p, cor)}


def macho(q, d, nucleo, passo, comp, rosca_comp, haste=None, perfil=None):
    """Macho de três canais retos, com entrada cônica e engate rápido."""
    R, r, rh = d / 2, nucleo / 2, (haste or d) / 2; n = q["seg"]; L = rosca_comp; c = max(2.25, rh)
    m = rosca(R, r, passo, 0, L, perfil or CORTICAL, q["seg_rosca"]) ^ revolver([(0, 0), (r * .8, 0), (r, .8), (R, 3.2 * passo), (R, L - 2 * passo), (r, L), (0, L)], n)
    m += revolver([(0, L - 1.5 * passo), (r, L - 1.5 * passo), (r, L), (rh, L + 2), (rh, comp - 41), (c - .5, comp - 40), (0, comp - 40)], n) + triflat(q, c, comp - 40.6, comp); rc = .55 * r
    return {"macho": (m - somar(Manifold.cylinder(L + 4, rc, rc, 24).translate([(r + rc * .25) * math.cos(a), (r + rc * .25) * math.sin(a), -2]) for a in (0, 2 * math.pi / 3, 4 * math.pi / 3)), "aco")}


def escareador(q, cabeca, piloto, comp):
    """Escareador: guia lisa na ponta e fresa esférica com o raio da cabeça do parafuso."""
    R, r = cabeca / 2 + .15, piloto / 2 - .05; n = q["seg"]; a = np.linspace(0, math.pi / 2, 12); h = 9 + R
    m = (revolver([(0, 0), (r - .4, 0), (r, .6), (r, 9), *[(r + (R - r) * math.sin(t), 9 + R * .75 * (1 - math.cos(t))) for t in a[1:]], (R, h + 2), (R - .8, h + 3), (0, h + 3)], n))
    for k in range(5): m -= Manifold.cylinder(40, 1.15, 1.15, 20, True).rotate([12, 0, 0]).translate([R + .1, 0, h - 1]).rotate([0, 0, 72 * k]) ^ Manifold.cylinder(h, 20, 20, 16).translate([0, 0, 9.2])
    return {"escareador": (m + revolver([(0, h), (r + .8, h), (r + .8, comp - 41), (1.8, comp - 40), (0, comp - 40)], n) + triflat(q, 2.25, comp - 40.6, comp), "aco")}


# ------------------------------------------------------------------ guias de broca
def _luva(q, furo, ext, comp, dentes=6, ponta=None):
    """Camisa com ponta dentada (ou lisa e arredondada)."""
    R, r = ext / 2, furo / 2 + .05; rp = (ponta or ext) / 2; n = q["seg"]
    m = revolver([(0, 0), (rp - .3, 0), (rp, .5), (rp, 10), (R, 14), (R, comp - .6), (R - .6, comp), (0, comp)], n) - Manifold.cylinder(comp + 2, r, r, n).translate([0, 0, -1]) - revolver([(0, comp - .8), (r, comp - .8), (r + .9, comp + .1), (0, comp + .1)], n)
    return m - somar(Manifold.cylinder(3 * R, .6, .6, 4).rotate([0, 90, 0]).translate([0, 0, -.05]).rotate([0, 0, 360 * i / dentes]) for i in range(dentes)) if dentes else m


def _barra_guia(q, L, h1, h2, larg=6.5, esp=2.4):
    """Cabo chato entre duas camisas, com leve cotovelo, de (0, h1) a (L, h2)."""
    P = suavizar([[0, 0, h1], [.18 * L, 0, h1 + 1], [.5 * L, 0, (h1 + h2) / 2 + 7], [.82 * L, 0, h2 + 1], [L, 0, h2]], passo_(q)); s = np.linspace(0, 1, len(P)); return varrer(q, P, esp, larg * (.72 + .28 * np.sin(math.pi * s)), 3.6, (0, 1, 0), .8)


def guia_duplo(q, a, b, L=115.0):
    """Guia duplo: camisa da broca do núcleo na origem; na outra ponta, a do furo de deslizamento."""
    ea, eb = a + 3.4, b + 3.4; f = lambda d: Manifold.cylinder(80, d / 2 + .05, d / 2 + .05, q["seg"]).translate([0, 0, -2]); m = _luva(q, a, ea, 42) + _luva(q, b, eb, 42).translate([L, 0, 0]) + _barra_guia(q, L, 31, 31); m = m - f(a) - f(b).translate([L, 0, 0]); faixa = somar([cil(q, ea / 2 + .5, 37.5, 40.5, .3, ea / 2 - .02)]); return {"guia": (m, "aco_escovado"), "anel": (faixa - m, "titanio_ouro")}


def guia_universal(q, a, b, L=120.0):
    """Guia universal: ponta interna com mola, que centra a broca no furo de compressão ou a deixa excêntrica."""
    ea, eb = a + 1.0, b + 3.4; ec = ea + 4.2; n = q["seg"]; f = lambda d: Manifold.cylinder(90, d / 2 + .05, d / 2 + .05, n).translate([0, 0, -12])
    corpo = revolver([(0, 9), (ec / 2 - .7, 9), (ec / 2, 9.7), (ec / 2, 41.5), (ec / 2 - .5, 42), (0, 42)], n) - Manifold.cylinder(16, ea / 2 + 1.25, ea / 2 + 1.25, n).translate([0, 0, 8]) - f(ea); corpo = corpo + _luva(q, b, eb, 42).translate([L, 0, 0]) + _barra_guia(q, L, 32, 31); corpo = corpo - Manifold.cylinder(16, ea / 2 + 1.25, ea / 2 + 1.25, n).translate([0, 0, 8]) - f(ea) - f(b).translate([L, 0, 0])
    t = np.linspace(0, math.pi / 2, 8); interna = revolver([(0, 0), (ea / 2 - .5, 0), *[(ea / 2 - .5 + .5 * math.sin(k), .5 - .5 * math.cos(k)) for k in t[1:]], (ea / 2 - .03, 30), (0, 30)], n) + cil(q, ea / 2 + .55, 5.2, 6.6, .25) - f(a)
    k = np.linspace(0, 2 * math.pi * 5, 160 if fino(q) else 60); mola = varrer(q if fino(q) else q, np.c_[(ea / 2 + .62) * np.cos(k), (ea / 2 + .62) * np.sin(k), 7.3 + 13.5 * k / k[-1]], .38, .38, 2.0, (0, 0, 1), .2)
    return {"guia": (corpo, "aco_escovado"), "ponta": (interna, "aco"), "mola": (mola, "aco")}


def guia_rosqueada(q, furo, topo, h, ext, comp=42.0, cor="titanio_verde"):
    """Guia rosqueada no furo bloqueado: rosca cônica abaixo de z=0 e pega com anéis."""
    Rt, Rb = topo / 2 - .05, topo / 2 - .05 - h * math.tan(math.radians(10)); n = q["seg"]; c = lambda z: Rb + (Rt - Rb) * np.clip((z + h) / h, -.2, 1.05)
    m = rosca(c, lambda z: c(z) - .26, .4, -h - .5, .3, BLOQUEADA, q["seg_rosca"], entradas=2) ^ Manifold.cylinder(h + .2, 9, 9, 24).translate([0, 0, -h]); R = ext / 2
    perfil = [(0, -.1), (Rt - .3, -.1), (Rt - .1, 2.5), (R - .8, 5), (R - .8, comp - 19)]
    for z in np.arange(comp - 18.5, comp - 3, 3.1): perfil += [(R - .8, z), (R, z + .6), (R, z + 1.7), (R - .8, z + 2.3)]
    m += revolver([*perfil, (R - .8, comp - 1), (R - 1.6, comp), (0, comp)], n); m -= Manifold.cylinder(comp + 20, furo / 2 + .05, furo / 2 + .05, n).translate([0, 0, -10]); return {"guia": (m, cor)}


# ------------------------------------------------------------------ cabos e chaves
def fenolite(q, r, z0, z1, sulcos=6):
    """Cabo marrom das caixas clássicas: bojo, colo e sulcos ao comprido."""
    L = z1 - z0; z = np.linspace(0, 1, 90 if fino(q) else 30); f = np.interp(z, [0, .03, .14, .30, .55, .82, .95, 1], [.52, .60, .66, .84, 1, .97, .86, .55]); f = np.convolve(np.pad(f, 4, "edge"), np.ones(9) / 9, "valid"); t = np.linspace(0, math.pi / 2, 14 if fino(q) else 6)[1:]; zf = z1 - .42 * r; g = z * L < L - .42 * r; rf = float(np.interp(1 - .42 * r / L, z, f)) * r; m = revolver([(0, z0), *zip(r * f[g], z0 + z[g] * L), *[(rf * math.cos(k) ** .6, zf + .42 * r * math.sin(k)) for k in t[:-1]], (0, z1)], q["seg"]); k = np.linspace(.2, .88, 30 if fino(q) else 10)
    for i in range(sulcos): a = 2 * math.pi * i / sulcos; P = np.c_[np.zeros(len(k)) + r * np.interp(k, z, f) + 1.5, 0 * k, z0 + k * L]; m -= varrer(q, P, 2.7, 2.7, 2.0, (0, 1, 0), 2.0).rotate([0, 0, math.degrees(a)])
    return m


def _nariz(q, tipo, tam, h):
    """Ponta que entra na cabeça do parafuso, de z=-h a z=2."""
    c = sextavado(tam, -.05) if tipo == "hex" else estrela6(tam - .06, tam * .716 - .06, 96 if fino(q) else 36); r = np.hypot(*np.asarray(c).T).max(); return prisma(c, -h, 2.5) ^ revolver([(0, -h), (r * .8, -h), (r + .01, -h + r * .25), (r + .01, 2.5), (0, 2.5)], q["seg"]), r


def chave(q, tipo, tam, h, comp, rh, rc, cabo=112.0, luva=False):
    """Chave de parafuso com cabo de fenolite. luva: camisa deslizante que segura a cabeça do parafuso."""
    p, r = _nariz(q, tipo, tam, h); n = q["seg"]; zc = comp - cabo; m = p + revolver([(0, .2), (r, .2), (r, 7), (rh, 12), (rh, zc - 8), (rh + 2.2, zc - 6), (rh + 2.2, zc + 4), (rh, zc + 6), (rh, comp - 12), (0, comp - 12)], n); s = {"chave": (m, "aco_escovado"), "cabo": (fenolite(q, rc, zc, comp) - m, "fenolite_marrom")}
    return s


def ponteira(q, tipo, tam, h, comp, rh):
    """Ponteira de chave com engate rápido."""
    p, r = _nariz(q, tipo, tam, h); m = p + revolver([(0, .2), (r, .2), (r, 7), (rh, 12), (rh, comp - 41), (rh - .5, comp - 40), (0, comp - 40)], q["seg"]) + triflat(q, max(2.25, rh), comp - 40.6, comp); return {"ponteira": (m, "aco_escovado")}


def _engate(q, r=2.3, R=8.5):
    """Mandril de engate rápido, boca em z=0: luva que recua para soltar."""
    n = q["seg"]; corpo = revolver([(0, 0), (R - 2.6, 0), (R - 2, .6), (R - 2, 30), (0, 30)], n) - Manifold.cylinder(27, r, r, n).translate([0, 0, -1]); luva = revolver([(R - 1.96, 4), (R - .6, 4), (R, 4.7), (R, 19), (R - .7, 20), (R - 1.96, 20)], n) - Manifold.cylinder(40, R - 1.94, R - 1.94, n)
    return corpo, luva - somar(Manifold.cylinder(11, .5, .5, 10).translate([(R + .15) * math.cos(t), (R + .15) * math.sin(t), 6.5]) for t in np.linspace(0, 2 * math.pi, 30, endpoint=False))


def cabo_engate(q, comp=150.0):
    """Cabo reto de fenolite com engate rápido."""
    c, l = _engate(q); m = c + revolver([(0, 28), (6.5, 28), (6.5, 34), (4, 37), (4, comp - 12), (0, comp - 12)], q["seg"]); return {"engate": (m, "aco_escovado"), "luva": (l, "aco"), "cabo": (fenolite(q, 15, 36, comp) - m, "fenolite_marrom")}


def cabo_T_engate(q):
    c, l = _engate(q, 2.95, 9.5); a, g, _ = cabo_T(q, 28, 52, 5.0, 104, 0, 10.5); m = c + a; return {"engate": (m, "aco_escovado"), "luva": (l, "aco"), "punho": (g - m, "silicone_preto")}


def limitador(q, r, cor, comp=78.0, R=11.0):
    """Limitador de torque: boca para a ponteira em z=0, corpo com anel de cor e cauda de engate rápido."""
    c, l = _engate(q, r, 8.5); n = q["seg"]; m = c + revolver([(0, 24), (6.4, 24), (R - .8, 27), (R, 28), (R, comp - 38), (R - 1, comp - 36.5), (4, comp - 35), (0, comp - 35)], n) + triflat(q, r - .05, comp - 36, comp); a = cil(q, R + .25, 33, 36, .2, R - .4); m -= cil(q, R + 1, 32.95, 36.05, .01, R - .42)
    return {"limitador": (m, "aco_escovado"), "luva": (l, "aco"), "anel": (a, cor)}


def medidor(q, alcance, r_gancho, comp, R=4.2):
    """Medidor de profundidade: sonda com gancho que corre no corpo graduado. Modelado na leitura zero; para medir, mover a parte `sonda` em -Z."""
    n = q["seg"]; L = alcance + 34; rs = r_gancho * .8
    corpo = revolver([(0, 0), (rs + .75, 0), (rs + 1.1, .4), (rs + 1.5, 14), (R, 17), (R, L), (0, L)], n) - Manifold.cylinder(L + 4, rs + .12, rs + .12, n).translate([0, 0, -2]) - Manifold.cylinder(L, R - 1.0, R - 1.0, n).translate([0, 0, 18]); corpo -= Manifold.cube([2.6, 20, alcance + 6]).translate([-1.3, 0, 21]); asa = Manifold.batch_hull([cil(q, 3.2, -2, 2, .6).rotate([90, 0, 0]).translate([x, 0, L - 7]) for x in (-15, 15)]) - Manifold.cylinder(40, R - .9, R - .9, n).translate([0, 0, L - 20]); corpo += asa
    corpo -= somar(Manifold.cube([2.2 if k % 5 else 3.6, .3, .28], True).translate([2.3 if k % 5 else 3.0, R + .0, 22.0 + 2 * k]).rotate([0, 0, 0]) for k in range(int(alcance / 2) + 1)) if fino(q) else Manifold()
    z1 = comp; son = revolver([(0, -.35), (rs * .8, -.35), (rs, 0), (rs, 24), (R - 1.15, 24.5), (R - 1.15, z1 - 16), (R + 1, z1 - 14), (R + 2.8, z1 - 13), (R + 2.8, z1 - 1), (R + 1.8, z1), (0, z1)], n); son -= Manifold.cube([2 * rs, 4 * rs, 26]).translate([-3 * rs + rs * .1, -2 * rs, -1.5]) ^ Manifold.cylinder(23.5, 9, 9, 16).translate([0, 0, .0]); son += Manifold.batch_hull([Manifold.cylinder(.35, rs * .9, rs * .9, 20).translate([0, 0, -.35]), Manifold.cylinder(.3, .35, .35, 12).translate([r_gancho * 1.55, 0, -.35])])
    son -= somar(Manifold.cylinder(11, .55, .55, 10).translate([(R + 3) * math.cos(t), (R + 3) * math.sin(t), z1 - 12.5]) for t in np.linspace(0, 2 * math.pi, 22, endpoint=False)); return {"corpo": (corpo, "aco_escovado"), "sonda": (son, "aco")}


# ------------------------------------------------------------------ pinças

def _braco(q, boca, cabo, a_boca, b_boca, a_cabo, b_cabo, Rl, aro=None):
    """Um braço: boca em +X (z<0), cabo em -X (z>0), meia espessura na articulação. aro: (x, z, rx, rz, raio do arame)."""
    if aro: x, z, rx, rz, w = aro; cabo = [*cabo[:-1], [x + rx * math.cos(-.75), 0, z + rz * math.sin(-.75)]]
    P = np.array([*boca[::-1], [0, 0, 0], *cabo], float); S = suavizar(P, .7 if fino(q) else 3.0); s = np.r_[0, np.cumsum(np.linalg.norm(np.diff(S, axis=0), axis=1))]; k0 = s[np.argmin(np.hypot(S[:, 0], S[:, 2]))]; u = np.where(s < k0, (s - k0) / k0, (s - k0) / (s[-1] - k0))
    a = np.where(u < 0, np.interp(-u, np.linspace(0, 1, len(a_boca)), a_boca), np.interp(u, np.linspace(0, 1, len(a_cabo)), a_cabo)); b = np.where(u < 0, np.interp(-u, np.linspace(0, 1, len(b_boca)), b_boca), np.interp(u, np.linspace(0, 1, len(b_cabo)), b_cabo)); m = varrer(q, S, a, b, 3.0, (0, 1, 0), min(.5, .8 * min(a[0], b[0])))
    if aro:
        x, z, rx, rz, w = aro; t = np.linspace(0, 2 * math.pi, 97 if fino(q) else 33); C = np.c_[x + rx * np.cos(t), 0 * t, z + rz * np.sin(t)]; m += somar(Manifold.batch_hull([_gota(q, w, C[i]), _gota(q, w, C[i + 1])]) for i in range(len(t) - 1))
    else: t = (S[-1] - S[-4]) / np.linalg.norm(S[-1] - S[-4]); m += orientar(Manifold.sphere(1, q["seg"] // 2).scale([float(a[-1]) * .98, float(b[-1]) * .98, 3.2]), S[-1], t)
    bm = max(b) + 1; m -= Manifold.cylinder(2 * bm, Rl + .25, Rl + .25, q["seg"]).rotate([-90, 0, 0]).translate([0, -.03, 0]); e = float(np.interp(k0, s, b)); m += Manifold.cylinder(e - .03, Rl * .80, Rl * .80, q["seg"]).rotate([90, 0, 0]).translate([0, -.03, 0]); return m, S, s, k0


def _gota(q, w, c): return Manifold.sphere(w, 20 if fino(q) else 8).scale([1, .82, 1]).translate(list(c))


def _dentes(q, S, s, k0, de, ate, passo, r, lado, larg=30):
    """Sulcos transversais na face interna da boca. de/ate: distância da ponta. lado: meia-largura local."""
    L = []
    for d in np.arange(de, ate, passo):
        i = int(np.searchsorted(s, d)); t = S[min(i + 1, len(S) - 1)] - S[max(i - 1, 0)]; t /= np.linalg.norm(t); n = np.array([t[2], 0, -t[0]]); n = n if n[0] < 0 else -n; c = S[i] + n * (lado + .12); L.append(Manifold.cylinder(larg, r, r, 4, True).rotate([90, 0, 0]).translate(list(c)))
    return somar(L)


def _cremalheira(q, R, x0, x1, y0, esp, alt, dentes=True):
    """Arco dentado com centro na articulação, ao lado do outro braço."""
    a0, a1 = math.asin(x0 / R), math.asin(x1 / R); t = np.linspace(a0, a1, 60 if fino(q) else 16); ext = [(R + alt / 2) * np.array([math.sin(k), math.cos(k)]) for k in t]; inn = [(R - alt / 2) * np.array([math.sin(k), math.cos(k)]) for k in t[::-1]]; cs = CrossSection([[tuple(p) for p in [*ext, *inn]][::-1]]); cs = cs if cs.area() > 0 else CrossSection([[tuple(p) for p in [*ext, *inn]]])
    m = cs.extrude(esp).rotate([90, 0, 0]).translate([0, y0 + esp, 0]); m = m if m.volume() > 0 else m
    if dentes:
        p = 1.7 / R; L = [Manifold.cylinder(esp + 2, .95, .95, 3).rotate([90, 0, 0]).translate([0, y0 + esp + 1, R + alt / 2 + .1]).rotate([0, math.degrees(k), 0]) for k in np.arange(a0 + (a1 - a0) * .32, a1 - p, p)]; m -= somar(L)
    return m


def pinca(q, boca, cabo, a_boca, b_boca, a_cabo, b_cabo, Rl, aro=None, aro_b=None, boca_b=None, a_boca_b=None, b_boca_b=None, dentes=None, dentes_b="igual", trava=None, pino=2.4, extra_a=None, extra_b=None, material="aco_escovado"):
    """Pinça de dois braços. trava: (raio, avanço além do outro braço, espessura, altura) da cremalheira. Devolve braco_a, braco_b e pino."""
    A, S, s, k0 = _braco(q, boca, cabo, a_boca, b_boca, a_cabo, b_cabo, Rl, aro); aB = (boca_b or boca, cabo, a_boca_b or a_boca, b_boca_b or b_boca, a_cabo, b_cabo, Rl, aro_b or aro); B, Sb, sb, kb = _braco(q, *aB)
    if dentes: A -= _dentes(q, S, s, k0, *dentes)
    db = dentes if dentes_b == "igual" else dentes_b
    if db: B -= _dentes(q, Sb, sb, kb, *db)
    if extra_a: A = extra_a(A)
    if extra_b: B = extra_b(B)
    B = B.rotate([0, 0, 180]); bt = max(b_cabo)
    if trava:
        R, alem, e, h = trava; i = np.argmin(np.abs(np.hypot(S[:, 0], S[:, 2]) - R) + 1e3 * (S[:, 2] < 0)); xa = S[i, 0]; y0 = -(bt + .25 + e); A += _cremalheira(q, R, xa, -xa + alem, y0, e, h) + Manifold.batch_hull([cil(q, h * .62, y0, 0, .3).rotate([-90, 0, 0]).translate([xa, 0, S[i, 2]])])
        rl = R + h / 2 + .35; g = math.degrees(math.asin(-xa / R)); ling = Manifold.batch_hull([Manifold.cylinder(e + .2, 2.0, 2.0, 24).rotate([90, 0, 0]).translate([0, y0 + e + .1, rl + 2.2]), Manifold.cylinder(e + .2, .5, .5, 12).rotate([90, 0, 0]).translate([-1.0, y0 + e + .1, rl + .55])]).rotate([0, g, 0]); elo = Manifold.cylinder(-y0, 2.0, 2.0, 24).rotate([90, 0, 0]).translate([0, .0, rl + 2.2]).rotate([0, g, 0]); B += ling + elo
    e = max(float(np.interp(k0, s, np.where(s < k0, np.interp(-(s - k0) / k0, np.linspace(0, 1, len(b_boca)), b_boca), b_cabo[0]))), 1) ; p = revolver([(0, -e - .9), (pino * .9, -e - .9), (pino * 1.45, -e - .35), (pino * 1.45, -e), (pino, -e), (pino, e), (pino * 1.45, e), (pino * 1.45, e + .35), (pino * .9, e + .9), (0, e + .9)], q["seg"]).rotate([90, 0, 0]); p -= Manifold.cube([pino * 4, .9, .9], True).translate([0, e + .9, 0]); fura = Manifold.cylinder(60, pino, pino, q["seg"], True).rotate([90, 0, 0]); return {"braco_a": (A - fura - p, material), "braco_b": (B - fura - p, material), "pino": (p, "aco")}


def pontas(q, L):
    """Pinça de redução com pontas: bocas em arco, pontas agudas que se encontram."""
    k = L / 130.0; J = 47 * k; w = 1 + .35 * (k - 1); boca = [[7 * k, 0, -7 * k], [14.5 * k, 0, -18 * k], [16 * k, 0, -30 * k], [11 * k, 0, -41 * k], [.25, 0, -J]]; rz = 11.5 * (1 + .25 * (k - 1)); rx = 9.5 * (1 + .25 * (k - 1)); ra = 2.3 * w; zr = L - J - rz - ra; xr = -(rx + 4.2 * w); cabo = [[-6 * k, 0, 9 * k], [-9.5 * k, 0, 24 * k], [-9 * w, 0, .72 * zr], [-7.5 * w, 0, zr - rz * .6]]
    return pinca(q, boca, cabo, [4.2 * w, 3.6 * w, 3.1 * w, 2.5 * w, 1.7 * w, .32], [3.3 * w, 3.1 * w, 2.7 * w, 2.3 * w, 1.6 * w, .32], [4.2 * w, 3.0 * w, 2.5 * w, 2.3 * w], [3.3 * w, 2.9 * w, 2.5 * w, 2.3 * w], 10.5 * w, (xr, zr, rx, rz, ra), trava=(.66 * zr, 20 * k, 2.2, 4.2), pino=2.1 * w)


def serrilhada(q, L=143.0):
    """Pinça de redução com boca serrilhada: garras largas e curvas."""
    J = 46; boca = [[8, 0, -7], [15, 0, -19], [15.5, 0, -32], [10, 0, -42], [1.2, 0, -J]]; zr = L - J - 15.5; cabo = [[-6, 0, 10], [-9.5, 0, 26], [-9.5, 0, .72 * zr], [-8, 0, zr - 7]]
    return pinca(q, boca, cabo, [4.6, 4.0, 3.5, 3.1, 2.6, 1.1], [3.6, 3.5, 3.8, 4.4, 4.6, 4.2], [4.4, 3.2, 2.7, 2.4], [3.6, 3.0, 2.6, 2.4], 11.0, (-15, zr, 10.5, 12.5, 2.5), dentes=(3.0, 26, 2.0, .75, 2.7), trava=(.66 * zr, 24, 2.3, 4.4), pino=2.3)


def verbrugge(q, L=240.0):
    """Verbrugge: gancho semicircular liso que passa por baixo do osso e boca curta serrilhada que apoia na placa. Um aro grande."""
    J = 74; R = 15.0; a = np.radians(np.linspace(0, 172, 8)); boca = [[9, 0, -9], [17, 0, -24], *[[4.0 + R * math.cos(t), 0, -54 - R * 1.0 * math.sin(t) * 1.25] for t in a]]; bb = [[9, 0, -9], [15.5, 0, -22], [17.5, 0, -33], [15.2, 0, -43.0]]; zr = L - J - 19; cabo = [[-7, 0, 12], [-11, 0, 34], [-11.5, 0, .72 * zr], [-10, 0, zr - 10]]
    return pinca(q, boca, cabo, [5.6, 5.0, 4.2, 3.4, 2.7, 2.2, 1.3], [4.0, 4.2, 4.75, 4.75, 4.75, 4.75, 4.2], [5.6, 4.0, 3.2, 2.8], [4.0, 3.4, 3.0, 2.8], 13.0, (-18, zr, 12, 14, 2.9), (-20.5, zr - 4, 14.5, 20, 2.9), boca_b=bb, a_boca_b=[5.6, 5.2, 4.6, 3.6], b_boca_b=[4.0, 4.4, 4.75, 4.75], dentes=None, dentes_b=(1.5, 15, 2.1, .8, 3.9), trava=(.60 * zr, 40, 2.6, 5.0), pino=2.8)


def lane(q, L=330.0):
    """Lane: boca quadrada com dois dentes de cada lado e serrilha; cabos de alicate com trava na ponta e batente para a mão."""
    J = 72; boca = [[11, 0, -11], [20, 0, -28], [20.5, 0, -48], [12, 0, -64], [3.2, 0, -J]]; H = L - J - 5.5; cabo = [[-9, 0, 15], [-15, 0, 45], [-22, 0, 100], [-21, 0, 170], [-15, 0, H - 30], [-13, 0, H]]
    def garra(m): return m + Manifold.cube([3.4, 3.2, 5.0], True).translate([1.8, -3.6, -J + 1.5]) + Manifold.cube([3.4, 3.2, 5.0], True).translate([1.8, 3.2, -J + 1.5])
    def gancho(m): return garra(m) + varrer(q, suavizar([[-20, 0, 176], [-30, 0, 180], [-36, 0, 190]], passo_(q)), 3.0, 4.6, 2.6, (0, 1, 0), 1.2)
    return pinca(q, boca, cabo, [8, 7, 6, 5.2, 4.4, 3.0], [5.2, 5.4, 6.2, 7.0, 7.2, 7.2], [8, 6, 5.0, 4.8, 4.4, 4.0], [5.2, 4.8, 5.6, 6.2, 5.6, 4.6], 19.0, None, dentes=(7, 36, 2.6, 1.0, 4.9), trava=(H - 14, 92, 3.0, 6.5), pino=4.0, extra_a=garra, extra_b=gancho)


def autocentrante(q, L=190.0):
    """Autocentrante com trava rápida: bocas curvas serrilhadas, cabos em arco e porca que corre no fuso, na altura z=62. Ao abrir, fuso e porca acompanham cada braço em X."""
    J = 52; boca = [[8, 0, -8], [16, 0, -21], [17, 0, -35], [11, 0, -47], [1.3, 0, -J]]; H = L - J; cabo = [[-7, 0, 12], [-14, 0, 36], [-21, 0, 78], [-18.5, 0, 116], [-13, 0, H]]; zf = 62.0; xf = 19.0; n = q["seg"]
    d = pinca(q, boca, cabo, [5.2, 4.5, 3.8, 3.2, 2.6, 1.2], [3.8, 3.8, 4.2, 4.8, 5.0, 4.4], [5.2, 4.2, 4.0, 3.8, 3.2], [3.8, 4.6, 5.0, 4.8, 3.8], 12.0, None, dentes=(3, 30, 2.1, .8, 2.9), pino=2.6); A, B = d["braco_a"][0], d["braco_b"][0]
    fuso = rosca(2.5, 2.05, 1.5, -xf - 4, xf + 32, [(0, 0), (.2, 0), (.35, 1), (.65, 1), (.8, 0)], q["seg_rosca"] if fino(q) else 12) ^ cil(q, 2.5, -xf - 4, xf + 32, .6); fuso = fuso + cil(q, 2.05, -xf - 8, xf + 31, .3) + cil(q, 5.2, -xf - 10, -xf - 6, 1.2); fuso = fuso.rotate([0, 90, 0]).translate([0, 0, zf]); passa = Manifold.batch_hull([Manifold.cylinder(30, 3.2, 3.2, 32, True).rotate([0, 90, 0]).translate([xf, 0, zf + k]) for k in (-6, 6)]); A = A - passa.mirror([1, 0, 0]); B = B - passa
    porca = cil(q, 8.2, 0, 9, .9, 2.62).rotate([0, 90, 0]); porca -= somar(Manifold.cylinder(12, 1.0, 1.0, 12, True).rotate([0, 90, 0]).translate([4.5, 8.7 * math.cos(t), 8.7 * math.sin(t)]) for t in np.linspace(0, 2 * math.pi, 16, endpoint=False)); return {**d, "braco_a": (A, "aco_escovado"), "braco_b": (B, "aco_escovado"), "fuso": (fuso, "aco"), "porca": (porca.translate([xf + 7.2, 0, zf]), "aco")}


def lowman(q, L=178.0):
    """Lowman: gancho em C por baixo do osso e sapata de dois dentes que desce no fuso. Origem entre as bocas; para abrir, mover `sapata` e `fuso` em +Z."""
    n = q["seg"]; x = 27.0; P = suavizar([[x, 0, 74], [x, 0, 40], [x, 0, 12], [x - 3, 0, -6], [x - 14, 0, -17], [2, 0, -16.5], [-8, 0, -9], [-10, 0, -2.5]], .8 if fino(q) else 3); s = np.linspace(0, 1, len(P)); c = varrer(q, P, np.interp(s, [0, .55, .85, 1], [5, 5, 3.4, .9]), np.interp(s, [0, .55, .85, 1], [5, 5.5, 4.6, 1.2]), 3.0, (0, 1, 0), .7)
    for d in np.linspace(.74, .95, 7): i = int(d * (len(P) - 1)); t = P[i + 1] - P[i - 1]; t /= np.linalg.norm(t); nn = np.array([t[2], 0, -t[0]]); nn = nn if nn @ (np.array([5, 0, 8]) - P[i]) > 0 else -nn; c -= Manifold.cylinder(20, .8, .8, 4, True).rotate([90, 0, 0]).translate(list(P[i] + nn * (np.interp(s[i], [.55, .85, 1], [5, 3.4, .9]) + .1)))
    b = Manifold.batch_hull([cil(q, 8, 66, 82, 1.2), cil(q, 6.5, 66, 82, 1.2).translate([x, 0, 0])]); f = Manifold.cylinder(200, 3.35, 3.35, n).translate([0, 0, 20]); c = c + b - f; z1 = L - 17
    fu = (rosca(3.2, 2.65, 1.75, 16, z1 - 12, [(0, 0), (.2, 0), (.35, 1), (.65, 1), (.8, 0)], q["seg_rosca"] if fino(q) else 9) ^ cil(q, 3.2, 16, z1 - 12, .6)) + cil(q, 2.65, 13, z1 - 4, .3) + cil(q, 5.2, z1 - 14, z1, 1) + cil(q, 3.0, -27, 27, .8).rotate([0, 90, 0]).translate([0, 0, z1 - 7])
    for k in (-27, 27): fu += Manifold.sphere(4.6, n // 2).translate([k, 0, z1 - 7])
    sap = Manifold.batch_hull([cil(q, 6.5, 11, 19, 1), Manifold.cube([8, 24, 5], True).translate([0, 0, 9.5])]); sap += somar(Manifold.batch_hull([Manifold.cube([7, 5.5, 2], True).translate([0, y, 8]), Manifold.cube([1.0, 3.0, .6], True).translate([0, y * 1.06, .3])]) for y in (-9, 9)); sap = sap - Manifold.cylinder(30, 3.35, 3.35, n).translate([0, 0, 12.9])
    return {"gancho": (c, "aco_escovado"), "sapata": (sap, "aco_escovado"), "fuso": (fu, "aco")}


# ------------------------------------------------------------------ outros
def gancho_osso(q, L=230.0):
    """Gancho de osso agudo com cabo de fenolite. Ponta na origem, tração para +Z."""
    P = suavizar([[0, 0, 0], [3.5, 0, -7], [12, 0, -11.5], [21, 0, -8], [24.5, 0, 4], [22, 0, 26], [13, 0, 52], [12, 0, 90], [12, 0, 130]], .8 if fino(q) else 3); s = np.linspace(0, 1, len(P)); a = np.interp(s, [0, .1, .25, .5, 1], [.35, 1.9, 3.0, 3.4, 3.6]); m = varrer(q, P, a, np.interp(s, [0, .1, .25, .5, 1], [.35, 2.0, 3.4, 3.8, 3.6]), 2.4, (0, 1, 0), .28); z1 = L - 12
    m += cil(q, 3.6, 126, z1 - 14, .3).translate([12, 0, 0]) + cil(q, 6.4, 100, 108, .8).translate([12, 0, 0]); return {"gancho": (m, "aco_escovado"), "cabo": (fenolite(q, 15.5, 107, z1).translate([12, 0, 0]) - m, "fenolite_marrom")}


def empurrador(q, L=300.0, esfera=6.5):
    """Empurrador com esfera: a ponta aguda entra no osso e a esfera limita."""
    n = q["seg"]; r = esfera / 2; zc = 2.6 + r; a = np.linspace(math.asin(.9 / r), math.pi - .8, 30); m = revolver([(0, 0), (.9, 2.9), *[(r * math.sin(t), zc - r * math.cos(t)) for t in a], (2.4, zc + 6), (3.6, 40), (4, 60), (4, L - 14), (0, L - 14)], n) + cil(q, 7, L - 126, L - 117, .8); return {"empurrador": (m, "aco_escovado"), "cabo": (fenolite(q, 16.5, L - 118, L) - m, "fenolite_marrom")}


def rugina(q, L=185.0, larg=6.0):
    """Rugina de 6 mm: lâmina curva de borda redonda, afiada, com cabo de fenolite. Ponta na origem."""
    P = suavizar([[0, 0, 0], [-1.8, 0, 6], [-2.6, 0, 14], [-2, 0, 26], [0, 0, 44], [0, 0, 84]], .7 if fino(q) else 3); s = np.linspace(0, 1, len(P)); m = varrer(q, P, np.interp(s, [0, .08, .3, .5, 1], [.22, .6, 1.3, 2.6, 2.8]), np.interp(s, [0, .05, .3, .5, 1], [larg / 2 - .9, larg / 2, larg / 2, 2.8, 2.8]), 2.6, (0, 1, 0), .2); m += cil(q, 2.8, 80, L - 14, .3) + cil(q, 5.6, 68, 76, .8)
    return {"rugina": (m, "aco_escovado"), "cabo": (fenolite(q, 13, 75, L) - m, "fenolite_marrom")}


def entortador(q, L=190.0, fenda=3.9, prof=16.0):
    """Barra de entortar placas: fenda na ponta que abraça a placa. Usada em par. Fundo da fenda na origem, cabo em +Z, placa ao longo de Y."""
    z = L - prof; P = np.array([[0, 0, k] for k in np.linspace(-prof, z, 120 if fino(q) else 24)]); s = P[:, 2]; m = varrer(q, P, np.interp(s, [-prof, 4, 22, z - 50, z], [6.6, 6.8, 4.4, 4.4, 5.0]), np.interp(s, [-prof, 4, 30, 90, z], [8.5, 9, 7.5, 9, 9.5]), 5.0, (0, 1, 0), 1.6); m -= Manifold.cube([fenda, 40, prof + 2], True).translate([0, 0, -(prof + 2) / 2 + .6]).refine(1); m -= Manifold.cylinder(40, fenda / 2, fenda / 2, 32, True).rotate([90, 0, 0]).translate([0, 0, .6]); return {"entortador": (m - Manifold.cylinder(30, 3, 3, q["seg"], True).rotate([0, 90, 0]).translate([0, 0, z - 12]), "aco_escovado")}


def perfurador(q):
    """Perfurador a bateria, em pistola, com engate rápido. Boca em z=0, corpo em +Z, punho em +X."""
    n = q["seg"]; c, l = _engate(q, 2.95, 10.0); nariz = c + revolver([(0, 26), (8, 26), (11, 33), (15, 38), (17, 48), (0, 48)], n); P = lambda L: suavizar(L, 1.4 if fino(q) else 6)
    Z = np.array([[0, 0, z] for z in np.linspace(46, 176, 90 if fino(q) else 18)]); w = np.interp(Z[:, 2], [46, 54, 70, 150, 176], [17.5, 21, 22.5, 22.5, 19]); corpo = varrer(q, Z, w, w, 2.3, (0, 1, 0), 6.0); G = P([[8, 0, 118], [40, 0, 124], [75, 0, 131], [112, 0, 138]]); t = np.linspace(0, 1, len(G)); cabo = varrer(q, G, np.interp(t, [0, .3, .6, 1], [22, 18, 18.5, 21]), np.interp(t, [0, .3, .6, 1], [16, 14.5, 15, 17]), 2.6, (0, 1, 0), 3.0); corpo = corpo + cabo - nariz
    tam = cil(q, 15, 172, 181, 2.0); bat = Manifold.batch_hull([almofada(contorno_suave([(-26, 15), (26, 15)], .8 if fino(q) else 4), 0, 30, 4, 2.5, 6 if fino(q) else 3).translate([0, 0, 0])]).rotate([0, 90, 0]).rotate([0, -11, 0]).translate([107, 0, 138]); gat = lambda z: cil(q, 7.5, 0, 16, 2.2).rotate([0, -90, 0]).rotate([0, 90, 0]).translate([0, 0, 0]).rotate([0, 180, 0]).translate([z, 0, 112])
    g1, g2 = gat(38), gat(58); junta = revolver([(22.62, 70), (23.1, 70.5), (23.1, 73.5), (22.62, 74)], n) if False else Manifold(); tam = tam - corpo; bat = bat - corpo
    return {"nariz": (nariz, "aco_escovado"), "luva": (l, "aco"), "corpo": (corpo, "aluminio"), "tampa": (tam, "aluminio_escuro"), "bateria": (bat, "composito_preto"), "gatilho_1": (g1 - corpo, "aluminio_escuro"), "gatilho_2": (g2 - corpo, "aluminio_escuro")}


OURO, VERDE, AZUL = "titanio_ouro", "titanio_verde", "titanio_azul"
PECAS = {
    "broca_2p0x125": _P(broca, d=2.0, comp=125, canal=35), "broca_2p5x110": _P(broca, d=2.5, comp=110, canal=35, cor=OURO), "broca_2p7x125": _P(broca, d=2.7, comp=125, canal=40), "broca_2p8x165": _P(broca, d=2.8, comp=165, canal=60, cor=VERDE),
    "broca_3p5x110": _P(broca, d=3.5, comp=110, canal=35), "broca_3p2x145": _P(broca, d=3.2, comp=145, canal=60), "broca_4p3x180": _P(broca, d=4.3, comp=180, canal=75, cor=VERDE), "broca_4p5x145": _P(broca, d=4.5, comp=145, canal=55),
    "macho_3p5x110": _P(macho, d=3.5, nucleo=2.4, passo=1.25, comp=110, rosca_comp=50, haste=3.0), "macho_4p5x125": _P(macho, d=4.5, nucleo=3.1, passo=1.75, comp=125, rosca_comp=65, haste=4.3), "macho_6p5x195": _P(macho, d=6.5, nucleo=3.0, passo=2.75, comp=195, rosca_comp=36, haste=4.5),
    "escareador_3p5": _P(escareador, cabeca=6.0, piloto=2.4, comp=100), "escareador_4p5": _P(escareador, cabeca=8.0, piloto=3.2, comp=120),
    "guia_duplo_2p5_3p5": _P(guia_duplo, a=2.5, b=3.5), "guia_duplo_3p2_4p5": _P(guia_duplo, a=3.2, b=4.5, L=130), "guia_universal_3p5": _P(guia_universal, a=2.5, b=3.5), "guia_universal_4p5": _P(guia_universal, a=3.2, b=4.5, L=135),
    "guia_rosqueada_2p8": _P(guia_rosqueada, furo=2.8, topo=5.0, h=2.9, ext=8.0), "guia_rosqueada_4p3": _P(guia_rosqueada, furo=4.3, topo=6.55, h=3.8, ext=10.5, comp=52),
    "medidor_profundidade_pequeno": _P(medidor, alcance=60, r_gancho=.95, comp=168), "medidor_profundidade_grande": _P(medidor, alcance=110, r_gancho=1.3, comp=225, R=5.2),
    "chave_hexagonal_2p5": _P(chave, tipo="hex", tam=2.5, h=1.7, comp=205, rh=2.6, rc=13.5), "chave_hexagonal_3p5": _P(chave, tipo="hex", tam=3.5, h=2.4, comp=245, rh=3.4, rc=16.5), "chave_estrelada_T15": _P(chave, tipo="estrela", tam=3.35, h=1.8, comp=205, rh=2.6, rc=13.5), "chave_estrelada_T25": _P(chave, tipo="estrela", tam=4.42, h=2.4, comp=245, rh=3.4, rc=16.5),
    "ponteira_estrelada_T15": _P(ponteira, tipo="estrela", tam=3.35, h=1.8, comp=110, rh=2.25), "ponteira_estrelada_T25x165": _P(ponteira, tipo="estrela", tam=4.42, h=2.4, comp=165, rh=2.9),
    "cabo_engate_rapido": cabo_engate, "cabo_T_engate_rapido": cabo_T_engate, "limitador_torque_1p5": _P(limitador, r=2.3, cor=VERDE), "limitador_torque_4p0": _P(limitador, r=2.95, cor=AZUL, comp=84, R=13),
    "perfurador_a_bateria": perfurador,
    "pinca_pontas_130": _P(pontas, L=130.0), "pinca_pontas_205": _P(pontas, L=205.0), "pinca_serrilhada_143": serrilhada, "pinca_autocentrante_190": autocentrante, "pinca_verbrugge_240": verbrugge, "pinca_lane_330": lane, "pinca_lowman_178": lowman,
    "gancho_osso_230": gancho_osso, "empurrador_esfera_300": empurrador, "rugina_6": rugina, "entortador_placa_190": entortador}
PINCAS = [p for p in PECAS if p.startswith("pinca_") and "lowman" not in p]
def obter(pid): return PECAS.get(pid)
def ids_lote(): return list(PECAS)
