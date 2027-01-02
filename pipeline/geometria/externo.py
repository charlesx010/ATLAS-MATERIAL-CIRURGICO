"""Lote 13: fixador externo modular. Medidas em mm; fontes em catalogo/gerar_fichas.py.
Pinos: extremidade externa em z=0, ponta em -Z. Barras: eixo Z, centro na origem.
Garra (meia parte de um conector): plano de contato com a outra garra em z=0, corpo para +Z, parafuso no eixo Z; o pino ou a barra passa paralelo a Y em x=GARRAS[..]["a"], z=GARRAS[..]["h"].
Um conector são duas garras no mesmo eixo, viradas uma para a outra; cada uma gira livre, por isso aceita qualquer ângulo."""
from __future__ import annotations
import functools, math
import numpy as np
from manifold3d import CrossSection, Manifold
from nucleo import *
import parafusos as pf
_P = functools.partial

PINOS = {  # d da haste, d da rosca, núcleo, passo, comprimento da rosca
    "pino_schanz_3p0": dict(d=3.0, dr=3.0, nu=2.3, passo=1.0, rc=25), "pino_schanz_4p0": dict(d=4.0, dr=4.0, nu=3.1, passo=1.25, rc=30),
    "pino_schanz_5p0": dict(d=5.0, dr=5.0, nu=3.9, passo=1.75, rc=50), "pino_schanz_6p0": dict(d=6.0, dr=6.0, nu=4.7, passo=1.75, rc=60),
    "pino_schanz_hibrido_3p0_5p0": dict(d=5.0, dr=3.0, nu=2.3, passo=1.0, rc=20)}
COMP_PINOS = {"pino_schanz_3p0": (80, 100), "pino_schanz_4p0": (100, 120), "pino_schanz_5p0": (150, 180, 200), "pino_schanz_6p0": (150, 180, 200), "pino_schanz_hibrido_3p0_5p0": (120,)}
BARRAS = {5: (60, 100, 150, 200, 250), 8: (150, 200, 250, 300), 11: (100, 150, 200, 250, 300, 350, 400, 450)}
GARRAS = {  # a: distância do parafuso ao eixo preso; h: altura do eixo; r: raio preso; t: parede; rb: raio do parafuso
    "barra_11": dict(a=11.3, h=9.0, r=5.5, t=3.6, rb=4.0), "barra_8": dict(a=9.8, h=7.5, r=4.0, t=3.6, rb=4.0), "pino_6": dict(a=8.8, h=6.8, r=3.0, t=3.8, rb=4.0), "pino_5": dict(a=8.3, h=6.3, r=2.5, t=3.8, rb=4.0),
    "barra_5": dict(a=6.2, h=5.0, r=2.5, t=2.5, rb=2.5), "pino_4": dict(a=5.7, h=4.5, r=2.0, t=2.5, rb=2.5), "pino_3": dict(a=5.2, h=4.0, r=1.5, t=2.5, rb=2.5)}


def pino(q, pid, comp):
    k = PINOS[pid]; q = pf._q(q); r = k["d"] / 2; n = q["seg"]; zr = -comp + k["rc"]
    c = pf._corpo(q, k["dr"], k["nu"], k["passo"], comp, CORTICAL, -comp + k["rc"] + 6, rosca_comp=k["rc"], haste=k["dr"], canais=3, ponta=1.9 * k["nu"], prof=.5, romba=.10)
    t = abs(r - k["dr"] / 2) * 1.6 + .01; z1 = zr + 5
    c += revolver([(0, z1), (k["dr"] / 2, z1), (r, z1 + t), (r, -.8), (r - .8, 0), (0, 0)], n)
    for i in range(3): a = 2 * math.pi * i / 3; c -= Manifold.cube([r, 3 * r, 14]).translate([.80 * r, -1.5 * r, -14]).rotate([0, 0, math.degrees(a)])      # três faces para o mandril
    return {"pino": (c, "aco")}


def transfixante(q, d, dr, nu, comp, rc):
    """Pino com rosca central, entra de um lado e sai do outro."""
    q = pf._q(q); r, n = d / 2, q["seg"]; f = lambda z: nu / 2 + (dr / 2 - nu / 2) * suave(rc / 2 - np.abs(z + comp / 2), .1, 2.0); z0, z1 = -comp / 2 - rc / 2, -comp / 2 + rc / 2
    b = rosca(f, nu / 2, 1.75, z0, z1, CORTICAL, q["seg_rosca"]) ^ Manifold.cylinder(rc, dr, dr, n).translate([0, 0, z0])
    p = [(0, z0 + .2), (r, z0 - .6), (r, -comp + 2.2 * r)]
    c = b + revolver([(0, z1 - .2), (nu / 2, z1 - .2), (r, z1 + .6), (r, -.8), (r - .8, 0), (0, 0)], n) + revolver([(0, z0 + .2), (nu / 2, z0 + .2), (r, z0 - .6), (r, -comp + 2.4 * r), (.08, -comp), (0, -comp)], n)
    for i in range(3): a = 120 * i; c -= Manifold.cube([r, 3 * r, 14]).translate([.80 * r, -1.5 * r, -14]).rotate([0, 0, a])
    return {"pino": (c, "aco")}


def barra(q, d, comp):
    r = d / 2; return {"barra": (revolver([(0, -comp / 2), (r - .6, -comp / 2), (r, -comp / 2 + .6), (r, comp / 2 - .6), (r - .6, comp / 2), (0, comp / 2)], 96 if q["seg"] > 64 else 32), "fibra_carbono")}


def barra_arco(q, d=11.0, diam=220.0):
    """Meia-lua no plano XY, abertura para -Y."""
    import fios
    a = np.linspace(0, math.pi, 160 if q["seg"] > 64 else 40); R = diam / 2 - d / 2; return {"barra": (fios.tubo(np.c_[R * np.cos(a), R * np.sin(a), 0 * a], d / 2, 72 if q["seg"] > 64 else 24), "fibra_carbono")}


def _contorno(g, n):
    k = CrossSection.circle(g["rb"] + g["t"] * 1.45, n).translate([0, 0]); w = g["rb"] + g["t"] * .55; x = g["a"] + g["r"] * .55
    cs = CrossSection.batch_hull([k, CrossSection.circle(3.0, n).translate([x - 2, w - 2]), CrossSection.circle(3.0, n).translate([x - 2, 2 - w])]); return max(cs.to_polygons(), key=len)


def garra(q, tipo, fim):
    """Duas mandíbulas e metade do parafuso. fim: "parafuso" (cabeça sextavada) ou "porca"."""
    g = GARRAS[tipo]; n = 96 if q["seg"] > 64 else 32; fino = q["seg"] > 64; h, rb, t = g["h"], g["rb"], g["t"]; topo = h + g["r"] + t; gr = Manifold.cylinder(200, g["r"] + .03, g["r"] + .03, n, True).rotate([90, 0, 0]).translate([g["a"], 0, h]); fu = Manifold.cylinder(200, rb + .15, rb + .15, n, True)
    c = suavizar_contorno(np.asarray(_contorno(g, n)), .8, .5 if fino else 1.6); b = .8 if t > 3 else .5; k = 5 if fino else 3
    inf = almofada(c, 0, h - .35, .3, b, k); sup = almofada(c, h + .35, topo, b * 1.6, .3, k)
    for i in range(20 if t > 3 else 14):                                     # dentes radiais do plano de contato
        a = 360 * i / (20 if t > 3 else 14); inf -= Manifold.cube([40, .9, .9], True).rotate([45, 0, 0]).translate([20 + rb, 0, 0]).rotate([0, 0, a])
    for y in (-.45, .45): sup -= Manifold.cylinder(300, .5, .5, 20, True).rotate([0, 90, 0]).translate([0, y * (rb + t) * 1.3, topo + .15])   # frisos
    inf, sup = (m - gr - fu for m in (inf, sup)); ac = 1.75 * rb
    if fim == "parafuso":
        cab = Manifold.extrude(CrossSection([sextavado(1.7 * 2 * rb * .95)]), 1.3 * rb) ^ revolver([(0, 0), (ac * 1.08, 0), (ac * 1.08, 1.3 * rb - .25 * rb), (ac * .88, 1.3 * rb), (0, 1.3 * rb)], n)
        p = Manifold.cylinder(topo + .5, rb, rb, n) + Manifold.cylinder(.22 * rb + .05, 1.95 * rb, 1.95 * rb, n).translate([0, 0, topo]) + cab.translate([0, 0, topo + .22 * rb])
    else:
        e = topo + 1.15 * rb; p = Manifold.cylinder(topo + 1, rb, rb, n); pr = (Manifold.extrude(CrossSection([sextavado(1.62 * 2 * rb)]), 1.0 * rb) ^ revolver([(0, 0), (ac * 1.05, 0), (ac * 1.05, .78 * rb), (ac * .88, rb), (0, rb)], n)).translate([0, 0, topo])
        p += pr + (rosca(rb, .84 * rb, 1.25 if rb > 3 else .8, topo, e + .6 * rb, CORTICAL, q["seg_rosca"] // 2) ^ revolver([(0, topo), (rb * 1.02, topo), (rb * 1.02, e + .3 * rb), (.72 * rb, e + .6 * rb), (0, e + .6 * rb)], n))
    cor = "aluminio_escuro" if tipo.startswith("barra") else "aluminio"; return {"mandibula_interna": (inf, cor), "mandibula_externa": (sup, cor), "parafuso": (p, "aco")}


def conector(q, t1, t2, angulo=90):
    """Conector completo: garra t1 em cima (com a cabeça do parafuso) e t2 embaixo (com a porca)."""
    A, B = garra(q, t1, "parafuso"), garra(q, t2, "porca"); o = {}
    for k in ("mandibula_interna", "mandibula_externa"): o["cima_" + k] = A[k]; o["baixo_" + k] = (B[k][0].rotate([0, 180, angulo]), B[k][1])
    o["parafuso"] = (A["parafuso"][0] + B["parafuso"][0].rotate([0, 180, angulo]), "aco"); return o


POSTE = dict(y=17.0, z=0.0, ang=30.0, comp=62.0)                              # raiz, inclinação para longe do osso e comprimento útil
def multipino(q):
    """Pinça de 5 furos (fila em X, pinos em Z) com dois postes de 11 mm a 30 graus. Aceita pino de 5 mm."""
    n = 96 if q["seg"] > 64 else 32; fino = q["seg"] > 64; W, Hh = 66.0, 17.0; cs = CrossSection.square([W - 8, Hh - 8], True).offset(4.0); c = suavizar_contorno(np.asarray(max(cs.to_polygons(), key=len)), .5, .6 if fino else 2.0)
    m = almofada(c, .35, 14, 1.4, .3, 5 if fino else 3); fu = Manifold()
    for x in (-20, -10, 0, 10, 20): fu += Manifold.cylinder(60, 2.53, 2.53, n, True).translate([x, 0, 0])
    o = {}; paf = Manifold()
    for nome, sg in (("placa_a", 1), ("placa_b", -1)): o[nome] = (m.rotate([90, 0, 0] if sg < 0 else [90, 0, 180]) - fu - Manifold.cylinder(80, 3.1, 3.1, n, True).rotate([90, 0, 0]).translate([27.5, 0, 0]) - Manifold.cylinder(80, 3.1, 3.1, n, True).rotate([90, 0, 0]).translate([-27.5, 0, 0]), "aluminio")
    for nome, x in (("parafuso_a", 27.5), ("parafuso_b", -27.5)):
        p = Manifold.cylinder(30, 3, 3, n, True) + Manifold.extrude(CrossSection([sextavado(10)]), 5).translate([0, 0, 13.9]) + Manifold.extrude(CrossSection([sextavado(10)]), 4.5).translate([0, 0, -18.4]) ; o[nome] = (p.rotate([90, 0, 0]).translate([x, 0, 0]), "aco")
    a = math.radians(POSTE["ang"])
    for nome, sg in (("poste_a", 1), ("poste_b", -1)):
        d = [0, sg * math.cos(a), math.sin(a)]; ps = revolver([(0, 0), (5.5, 0), (5.5, POSTE["comp"] - .8), (4.7, POSTE["comp"]), (0, POSTE["comp"])], n); col = revolver([(0, -4), (8.2, -4), (8.2, 4), (7.2, 5), (0, 5)], n); o[nome] = ((orientar(ps + col, [0, sg * POSTE["y"], POSTE["z"]], d)) - Manifold.cube([200, 2 * 13.95, 200], True), "aco_escovado")
    return o


CONECTORES = {"conector_pino_barra_grande": ("barra_11", "pino_5"), "conector_barra_barra_grande": ("barra_11", "barra_11"), "conector_pino_barra_medio": ("barra_8", "pino_5"), "conector_barra_barra_medio": ("barra_8", "barra_8"), "conector_pino_barra_pequeno": ("barra_5", "pino_3"), "conector_barra_barra_pequeno": ("barra_5", "barra_5")}
PECAS = {**{f"{k}x{c}": _P(pino, pid=k, comp=float(c)) for k, cs in COMP_PINOS.items() for c in cs}, "pino_transfixante_calcaneo_5p0x300": _P(transfixante, d=5.0, dr=6.0, nu=5.0, comp=300.0, rc=40.0),
         **{f"barra_carbono_{d}x{c}": _P(barra, d=float(d), comp=float(c)) for d, cs in BARRAS.items() for c in cs}, "barra_carbono_semicircular_11x220": barra_arco,
         **{f"garra_{t}_{f}": _P(garra, tipo=t, fim=f) for t in GARRAS for f in ("parafuso", "porca") if not (t.startswith("pino") and f == "parafuso")}, **{k: _P(conector, t1=a, t2=b) for k, (a, b) in CONECTORES.items()}, "pinca_multipino_5f": multipino}


def obter(pid): return PECAS.get(pid)
def ids_lote(): return list(PECAS)
