"""Família de parafusos e arruelas (fase 2). Origem: topo da cabeça em z=0, ponta em -Z. Medidas em mm.

Cada linha de TIPOS descreve um parafuso; o comprimento vem do id: parafuso_<tipo>x<comprimento>.
Medidas e fontes: catalogo/gerar_fichas.py.
"""
from __future__ import annotations
import functools, math, re
import numpy as np
from manifold3d import Manifold
from nucleo import *
import trauma

ESPONJOSA = [(0.0, 0.0), (0.56, 0.0), (0.62, 0.05), (0.86, 0.95), (0.89, 1.0), (0.93, 1.0), (0.95, 0.95), (0.98, 0.05)]


def _q(q):
    """Hélices longas: menos segmentos que o piloto, sem perda visível."""
    return dict(q, seg_rosca=72 if q["seg"] > 64 else 20, seg=96 if q["seg"] > 64 else 32)


def _corpo(q, d, nucleo, passo, comp, perfil, z_topo, rosca_comp=None, haste=None, canula=0.0, canais=3, ponta=None, prof=.40, reverso=False, romba=.35):
    R, r, fim = d / 2, nucleo / 2, -comp
    ponta = ponta or 1.15 * nucleo
    z_r = z_topo if rosca_comp is None else fim + rosca_comp
    saida = 1.1 * passo
    crista = lambda z: r + (R - r) * suave(z_r - z, .1, .1 + saida)
    b = rosca(crista, r, passo, fim, z_r, perfil, q["seg_rosca"])
    rp = max(romba * r, canula / 2 + .12 if canula else 0)
    b ^= revolver([(0, fim), (rp * .8, fim), (rp, fim + .08 * r), (r, fim + ponta * .55), (R + .02, fim + ponta + .5 * (R - r)), (R + .02, z_r), (0, z_r)], q["seg"])
    if rosca_comp is not None:
        rh = (haste or nucleo) / 2; t = max(.3, abs(rh - r) * 1.3)
        b += revolver([(0, z_topo), (rh, z_topo), (rh, z_r), (r, z_r - t), (0, z_r - t)], q["seg"])
    rc = .62 * r
    for k in range(canais):                                         # canais de corte na ponta
        a = 2 * math.pi * k / canais; c, s = math.cos(a), math.sin(a); o = r + rc - prof * r
        b -= orientar(Manifold.cylinder(2.6 * nucleo, rc, rc * .8, 24).translate([0, 0, -.5]), [o * c, o * s, fim], [.11 * c, .11 * s, 1])
        if reverso:                                                 # canais reversos no início da rosca: facilitam a retirada
            b -= orientar(Manifold.cylinder(2.4 * passo + .6, rc * .8, rc * .55, 24), [(r + rc * .75) * c, (r + rc * .75) * s, z_r + .3], [.16 * c, .16 * s, -1])
    return b


def _cabeca(q, dc, chave, alt, pescoco, tipo="hex"):
    """Cabeça hemisférica com encaixe sextavado ou em estrela."""
    k = dc / 6.0; Rc = dc / 2
    a = np.linspace(0, math.pi / 2, 14)
    cab = revolver([(0, 0), (Rc * .62, 0)] + [(Rc * (.62 + .38 * math.sin(t)), -.30 * alt * (1 - math.cos(t))) for t in a[1:]]
                   + [(pescoco / 2 + (Rc - pescoco / 2) * math.cos(t), -.30 * alt - .70 * alt * math.sin(t)) for t in a[1:]] + [(0, -alt)], q["seg"])
    c = sextavado(chave, .03) if tipo == "hex" else estrela6(chave, chave * .716, 96 if q["seg"] > 64 else 36)
    cab -= cortador_encaixe(c, 0, .62 * alt)
    ext = chave / math.sqrt(3) if tipo == "hex" else chave / 2
    return cab - revolver([(0, -.25 * k), (ext - .02, -.25 * k), (ext + .30 * k, .1), (0, .1)], q["seg"])


def convencional(q, comp, d, nucleo, passo, cabeca, chave, alt, material, perfil=CORTICAL, haste=None, rosca_comp=None, canula=0.0, tipo="hex", **kw):
    q = _q(q)
    if callable(rosca_comp): rosca_comp = rosca_comp(comp)
    p = _cabeca(q, cabeca, chave, alt, haste or nucleo, tipo) + _corpo(q, d, nucleo, passo, comp, perfil, -alt + .05, rosca_comp, haste, canula, **kw)
    if canula: p -= Manifold.cylinder(comp + 4, canula / 2, canula / 2, 48 if q["seg"] > 64 else 16).translate([0, 0, -comp - 2])
    return {"parafuso": (p, material)}


def bloqueado(q, comp, d, nucleo, passo, cabeca, material, **kw):
    """Usa o bloqueado 3,5 do piloto em escala: cabeça, rosca dupla e estrela crescem juntas."""
    k = cabeca / 5.0
    p, _ = trauma.parafuso_bloqueado(_q(q), d / k, nucleo / k, passo / k, comp / k, **kw)["parafuso"]
    return {"parafuso": (p.scale([k] * 3), material)}


def cortical(q, comp, d, nucleo, passo, cabeca, chave, material="aco"):
    """Cortical 3,5 aprovado no piloto, em escala pela cabeça; rosca e chave na medida de cada diâmetro."""
    k = cabeca / 6.0
    p, _ = trauma.parafuso_cortical(_q(q), d / k, nucleo / k, passo / k, comp / k, sext=chave / k)["parafuso"]
    return {"parafuso": (p.scale([k] * 3), material)}


def sem_cabeca(q, comp, ponta_d, cauda_d, nucleo, passo, chave, canula, material="titanio"):
    """Compressão sem cabeça: passo contínuo, maior na ponta e menor na cauda."""
    q = _q(q); R1, R2, r = ponta_d / 2, cauda_d / 2, nucleo / 2
    f = lambda z: z * (1 + .22 * (-z / comp - 1))                   # 0 -> 0, -comp -> -comp; passo cresce para a ponta
    alarg = lambda z: suave(z, -.38 * comp, -.5)
    b = rosca(lambda z: R1 + (R2 - R1) * alarg(z), lambda z: r + (.80 * R2 - r) * alarg(z), passo, -comp - .5, .5, BLOQUEADA, q["seg_rosca"])
    me = b.to_mesh(); V = np.asarray(me.vert_properties[:, :3], float); V[:, 2] = f(V[:, 2]); b = de_malha(V, me.tri_verts)
    rp = canula / 2 + .15
    b ^= revolver([(0, -comp), (rp, -comp), (r, -comp + 1.3 * r), (R1 + .02, -comp + 2.0 * r), (R2 + .02, -.5 * comp), (R2 + .02, -.25), (R2 - .25, 0), (0, 0)], q["seg"])
    for k in range(3):
        a = 2 * math.pi * k / 3; c, s = math.cos(a), math.sin(a); rc = .6 * r; o = r + rc - .28 * r
        b -= orientar(Manifold.cylinder(2.4 * nucleo, rc, rc * .8, 24).translate([0, 0, -.5]), [o * c, o * s, -comp], [.1 * c, .1 * s, 1])
    b -= cortador_encaixe(sextavado(chave, .03), 0, 1.1 * chave)
    b -= Manifold.cylinder(comp + 4, canula / 2, canula / 2, 40 if q["seg"] > 64 else 14).translate([0, 0, -comp - 2])
    return {"parafuso": (b, material)}


def arruela(q, ext, furo, esp, espiculas=0, material="aco"):
    """Topo (lado da cabeça) em z=0, com assento esférico; espículas apontam para o osso."""
    Re, Ri, c = ext / 2, furo / 2, .12 * esp
    reb = min(.75 * esp, .55 * (Re - Ri))
    p = [(Ri, -esp), (Re - c, -esp), (Re, -esp + c), (Re, -c), (Re - c, 0), (Ri + reb * 1.25, 0), (Ri + reb * .55, -reb * .42), (Ri, -reb)]
    a = revolver(p, q["seg"])
    for k in range(espiculas):
        t = 2 * math.pi * k / espiculas; rm = Re - .95
        a += Manifold.cylinder(2.6, .85, .12, 24).rotate([180, 0, 0]).translate([rm * math.cos(t), rm * math.sin(t), -esp + .05])
    return {"arruela": (a, material)}


_C, _P = functools.partial(functools.partial, convencional), functools.partial
ESP = dict(perfil=ESPONJOSA, canais=0, romba=.45)
CAN = dict(perfil=ESPONJOSA, prof=.24, reverso=True)
TIPOS = {
    # corticais: mesma cabeça e perfil do piloto
    "cortical_1p5": _P(cortical, d=1.5, nucleo=1.0, passo=.5, cabeca=3.0, chave=1.5),
    "cortical_2p0": _P(cortical, d=2.0, nucleo=1.3, passo=.6, cabeca=4.0, chave=1.5),
    "cortical_2p4": _P(cortical, d=2.4, nucleo=1.7, passo=.8, cabeca=4.0, chave=2.0),
    "cortical_2p7": _P(cortical, d=2.7, nucleo=1.9, passo=1.0, cabeca=5.0, chave=2.5),
    "cortical_3p5": _P(cortical, d=3.5, nucleo=2.4, passo=1.25, cabeca=6.0, chave=2.5),
    "cortical_4p5": _P(cortical, d=4.5, nucleo=3.0, passo=1.75, cabeca=8.0, chave=3.5),
    "esponjoso_4p0_rp": _C(d=4.0, nucleo=1.9, passo=1.75, cabeca=6.0, chave=2.5, alt=2.6, haste=2.35, rosca_comp=lambda L: max(5, min(16, round(.32 * L))), material="aco", **ESP),
    "esponjoso_4p0_rt": _C(d=4.0, nucleo=1.9, passo=1.75, cabeca=6.0, chave=2.5, alt=2.6, material="aco", **ESP),
    "esponjoso_6p5_r16": _C(d=6.5, nucleo=3.0, passo=2.75, cabeca=8.0, chave=3.5, alt=4.0, haste=4.5, rosca_comp=16, material="aco", **ESP),
    "esponjoso_6p5_r32": _C(d=6.5, nucleo=3.0, passo=2.75, cabeca=8.0, chave=3.5, alt=4.0, haste=4.5, rosca_comp=32, material="aco", **ESP),
    "esponjoso_6p5_rt": _C(d=6.5, nucleo=3.0, passo=2.75, cabeca=8.0, chave=3.5, alt=4.0, material="aco", **ESP),
    "maleolar_4p5": _C(d=4.5, nucleo=3.0, passo=1.75, cabeca=8.0, chave=3.5, alt=4.0, haste=3.0, rosca_comp=lambda L: round(.5 * L), canais=3, ponta=5.0, romba=.06, prof=.30, material="aco"),
    "bloqueado_2p0": _P(bloqueado, d=2.0, nucleo=1.5, passo=.5, cabeca=2.75, material="titanio_ouro"),
    "bloqueado_2p4": _P(bloqueado, d=2.4, nucleo=1.8, passo=.6, cabeca=3.5, material="titanio_ouro"),
    "bloqueado_2p7": _P(bloqueado, d=2.7, nucleo=2.1, passo=.8, cabeca=3.5, material="titanio_azul"),
    "bloqueado_5p0": _P(bloqueado, d=5.0, nucleo=4.4, passo=1.0, cabeca=6.6, material="titanio_verde"),
    "periprotetico_5p0": _P(bloqueado, d=5.0, nucleo=4.4, passo=1.0, cabeca=6.6, material="titanio_verde", ponta=.9, canais=0),
    "canulado_4p0": _C(d=4.0, nucleo=2.6, passo=1.5, cabeca=6.0, chave=2.5, alt=2.6, haste=2.6, canula=1.35, rosca_comp=lambda L: max(5, round(.33 * L)), material="aco", **CAN),
    "canulado_4p5": _C(d=4.5, nucleo=3.1, passo=1.6, cabeca=6.5, chave=3.5, alt=3.2, haste=3.1, canula=1.7, rosca_comp=lambda L: round(.33 * L), material="aco", **CAN),
    "canulado_7p3_r16": _C(d=7.3, nucleo=4.5, passo=2.75, cabeca=8.0, chave=4.0, alt=4.3, haste=4.8, canula=2.95, rosca_comp=16, material="aco", **CAN),
    "canulado_7p3_r32": _C(d=7.3, nucleo=4.5, passo=2.75, cabeca=8.0, chave=4.0, alt=4.3, haste=4.8, canula=2.95, rosca_comp=32, material="aco", **CAN),
    "sem_cabeca_mini": _P(sem_cabeca, ponta_d=3.5, cauda_d=3.6, nucleo=2.2, passo=1.15, chave=2.0, canula=1.2),
    "sem_cabeca_padrao": _P(sem_cabeca, ponta_d=4.0, cauda_d=4.1, nucleo=2.6, passo=1.25, chave=2.0, canula=1.45),
    "bloqueio_haste_4p0": _C(d=4.0, nucleo=3.4, passo=1.5, cabeca=6.4, chave=3.5, alt=3.0, tipo="estrela", material="titanio_ouro"),
    "bloqueio_haste_3p5": _P(sem_cabeca, ponta_d=3.5, cauda_d=3.6, nucleo=2.5, passo=1.1, chave=1.9, canula=.02),
    "reconstrucao_6p5": _C(d=6.5, nucleo=4.5, passo=2.75, cabeca=8.0, chave=4.5, alt=4.0, haste=6.0, canula=2.9, rosca_comp=26, material="titanio_verde", **CAN),
    "bloqueio_haste_5p0": _C(d=5.0, nucleo=4.3, passo=1.75, cabeca=7.6, chave=4.5, alt=3.4, tipo="estrela", material="titanio_verde"),
}
ARRUELAS = {
    "arruela_lisa_7": _P(arruela, ext=7.0, furo=3.6, esp=1.0), "arruela_lisa_10": _P(arruela, ext=10.0, furo=4.6, esp=1.2),
    "arruela_lisa_13": _P(arruela, ext=13.0, furo=6.6, esp=1.5), "arruela_espiculada_13": _P(arruela, ext=13.5, furo=4.6, esp=1.5, espiculas=10),
}
LOTE_01 = {
    "cortical_1p5": (6, 12, 20), "cortical_2p0": (8, 16, 28), "cortical_2p4": (10, 20, 34), "cortical_2p7": (14, 26, 40),
    "cortical_3p5": (16, 50), "cortical_4p5": (24, 40, 64), "esponjoso_4p0_rp": (20, 35, 50), "esponjoso_4p0_rt": (28,),
    "esponjoso_6p5_r16": (50, 75, 100), "esponjoso_6p5_r32": (80,), "esponjoso_6p5_rt": (50,), "maleolar_4p5": (35, 50, 65),
    "bloqueado_2p7": (10, 20, 34), "bloqueado_5p0": (26, 42, 70), "periprotetico_5p0": (8, 12, 18),
    "canulado_4p0": (20, 36, 60), "canulado_4p5": (30, 50, 70), "canulado_7p3_r16": (70, 90, 110), "canulado_7p3_r32": (90,),
    "sem_cabeca_mini": (18, 24, 30), "sem_cabeca_padrao": (28,), "bloqueio_haste_5p0": (30, 36, 50),
}


def obter(pid):
    if pid in ARRUELAS: return ARRUELAS[pid]
    m = re.fullmatch(r"parafuso_(.+)x(\d+)", pid)
    if m and m[1] in TIPOS: return functools.partial(TIPOS[m[1]], comp=int(m[2]))


def ids_lote():
    return [f"parafuso_{t}x{c}" for t, cs in LOTE_01.items() for c in cs] + list(ARRUELAS)
