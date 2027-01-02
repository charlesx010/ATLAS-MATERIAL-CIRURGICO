"""Peças de trauma. Cada função devolve {nome_da_parte: (Manifold, material)}."""
from __future__ import annotations
import math
import numpy as np
from manifold3d import Manifold
from nucleo import *


# ---------------------------------------------------------------- parafusos
def _corpo_rosqueado(d, nucleo, passo, comp, perfil, q, ponta=2.6, canais=3, z_topo=0.0, saida=1.5):
    """Haste roscada de z_topo até -comp, ponta cônica e canais autorrosqueantes."""
    R, r = d / 2, nucleo / 2
    fim = -comp
    crista = lambda z: r + (R - r) * suave(-z, -z_topo + 0.2, -z_topo + 0.2 + saida)
    corpo = rosca(crista, r, passo, fim, z_topo, perfil, q["seg_rosca"])
    env = revolver([(0, fim), (r * 0.35, fim + 0.15), (r, fim + ponta * 0.62), (R + 0.02, fim + ponta),
                    (R + 0.02, z_topo), (0, z_topo)], q["seg"])
    corpo = corpo ^ env
    for k in range(canais):
        # canal longitudinal raso, com saída inclinada
        c = Manifold.cylinder(6.4, 0.62 * r, 0.50 * r, 24).translate([0, 0, -0.4])
        c = orientar(c, [1.16 * r * math.cos(2 * math.pi * k / canais), 1.16 * r * math.sin(2 * math.pi * k / canais), fim],
                     [0.10 * math.cos(2 * math.pi * k / canais), 0.10 * math.sin(2 * math.pi * k / canais), 1])
        corpo -= c
    return corpo


def parafuso_cortical(q, d=3.5, nucleo=2.4, passo=1.25, comp=32, cabeca=6.0, sext=2.5, h=2.6, material="aco"):
    """Cortical autorrosqueante. Origem: topo da cabeça em z=0; comp = comprimento total nominal."""
    Rc = cabeca / 2
    # perfil hemisférico inferior até o colo
    sob = [(Rc * math.cos(t), -0.9 - (h - 0.9 + 0.25) * math.sin(t)) for t in np.linspace(0, math.radians(66), 16)]
    topo = [(0, -0.12), (Rc - 1.0, -0.06), (Rc - 0.55, -0.02), (Rc - 0.2, -0.22), (Rc - 0.02, -0.55)]
    cab = revolver(topo + sob + [(nucleo / 2 + 0.05, -h - 0.5), (0, -h - 0.5)], q["seg"])
    corpo = _corpo_rosqueado(d, nucleo, passo, comp, CORTICAL, q, z_topo=-h + 0.1)
    p = cab + corpo
    p -= cortador_encaixe(sextavado(sext, 0.03), 0, 1.75)
    p -= revolver([(0, -0.30), (sext / math.sqrt(3) - 0.02, -0.30), (sext / math.sqrt(3) + 0.40, 0.1), (0, 0.1)], q["seg"])
    return {"parafuso": (p, material)}


def parafuso_bloqueado(q, d=3.5, nucleo=2.9, passo=0.8, comp=32, cabeca=5.0, h=2.9, material="titanio_verde", ponta=2.6, canais=3):
    """Bloqueado, cabeça cônica com rosca dupla e encaixe em estrela T15."""
    Rt, Rb = cabeca / 2, cabeca / 2 - h * math.tan(math.radians(10))
    cone = lambda z: Rb + (Rt - Rb) * np.clip((z + h) / h, -0.2, 1.1)
    cab = rosca(cone, lambda z: cone(z) - 0.26, 0.4, -h - 0.5, 0, BLOQUEADA, q["seg_rosca"], entradas=2)
    env = revolver([(0, 0), (Rt - 0.42, 0), (Rt - 0.02, -0.38), (Rt + 0.1, -0.5), (Rb + 0.14, -h + 0.25),
                    (Rb - 0.16, -h), (nucleo / 2, -h - 0.35), (0, -h - 0.35)], q["seg"])
    p = (cab ^ env) + _corpo_rosqueado(d, nucleo, passo, comp, BLOQUEADA, q, z_topo=-h + 0.05, saida=0.8, ponta=ponta, canais=canais)
    est = estrela6(3.35, 2.40, 96 if q["seg"] > 64 else 36)
    p -= cortador_encaixe(est, 0, 1.9)
    p -= revolver([(0, -0.22), (1.62, -0.22), (1.95, 0.1), (0, 0.1)], q["seg"])
    return {"parafuso": (p, material)}


# ---------------------------------------------------------------- furos de placa
def _furo_bloqueado(q, esp, d_topo=5.0, h=2.9):
    """Cortador do furo roscado cônico; topo local em z=0, atravessa para -Z."""
    Rt, Rb = d_topo / 2, d_topo / 2 - h * math.tan(math.radians(10))
    cone = lambda z: np.clip(Rb + (Rt - Rb) * (z + h) / h, Rb - 0.12, Rt + 0.3)
    fio = rosca(lambda z: cone(z) + 0.02, lambda z: cone(z) - 0.24, 0.4, -esp - 2, 1.0, BLOQUEADA, q["seg_rosca"], entradas=2)
    fio ^= Manifold.cylinder(esp + 2.5, 6, 6, 32).translate([0, 0, -esp - 1.6])
    esc = revolver([(0, -0.42), (Rt - 0.14, -0.42), (Rt + 0.36, 0.12), (Rt + 0.36, 2), (0, 2)], q["seg"])
    sub = revolver([(0, -esp - 2), (Rb + 0.5, -esp - 2), (Rb + 0.5, -esp - 0.05), (Rb - 0.1, -esp + 0.4), (0, -esp + 0.4)], q["seg"])
    return fio + esc + sub


def _furo_combinado(q, esp, sinal=1):
    """Furo combinado: lado roscado em x=-1.9*sinal e lado de compressão em +1.9*sinal."""
    bl = _furo_bloqueado(q, esp).translate([-2.0 * sinal, 0, 0])
    R = 3.05                       # assento esférico para cabeça de 6 mm
    r = 1.85                       # passagem de um cortical de 3,5
    bola = Manifold.sphere(R, q["seg"] // 2)
    a, b = 0.9 * sinal, 2.5 * sinal
    assento = Manifold.batch_hull([bola.translate([a, 0, -0.15]), bola.translate([b, 0, 0.45]),
                                   Manifold.cylinder(1, R, R, q["seg"] // 2).translate([a, 0, 1]),
                                   Manifold.cylinder(1, R, R, q["seg"] // 2).translate([b, 0, 1])])
    cil = Manifold.cylinder(esp + 3, r, r, q["seg"] // 2)
    passa = Manifold.batch_hull([cil.translate([a - 0.5 * sinal, 0, -esp - 2]), cil.translate([b, 0, -esp - 2])])
    alarg = Manifold.batch_hull([revolver([(0, -esp - 2), (r + .55, -esp - 2), (r + .55, -esp - .02), (r, -esp + .5), (0, -esp + .5)], q["seg"] // 2).translate([x, 0, 0]) for x in (a, b)])
    return bl + assento + passa + alarg


def placa_reta_bloqueada(q, furos=7, larg=11.0, esp=3.3, passo=13.0, material="titanio"):
    """Placa reta 3,5 com furos combinados, contato limitado e extremidades afiladas."""
    L = furos * passo + 7
    r = larg / 2 - 0.01
    corpo = almofada(contorno_suave([(-L / 2 + r * .92, r), (L / 2 - r * .92, r)], 0.45 if q["seg"] > 64 else 2.2), 0, esp, .7, .45,
                     7 if q["seg"] > 64 else 3)

    def afilar(V):
        t = suave(np.abs(V[:, 0]), L / 2 - 8.5, L / 2 + 0.5)
        y2 = (V[:, 1] / (larg / 2)) ** 2
        z = V[:, 2] / esp
        V[:, 2] = ((1 - z) * 0.55 * y2 + z * (esp - 0.55 * y2)) * (1 - 0.42 * t)   # faces levemente cilíndricas
        return V
    corpo = deformar(corpo, afilar, q["refino"])
    xs = (np.arange(furos) - (furos - 1) / 2) * passo
    cort = []
    for x in xs:
        cort.append(_furo_combinado(q, esp, 1 if x >= 0 else -1).translate([x, 0, esp - 0.06]))
    for x in (xs[:-1] + xs[1:]) / 2:        # alívios da face óssea
        cort.append(Manifold.cylinder(larg + 4, 6.2, 6.2, q["seg"], True).rotate([90, 0, 0]).translate([x, 0, -5.25]))
    for s in (-1, 1):                       # furo de fio guia na ponta
        cort.append(Manifold.cylinder(12, 0.85, 0.85, 32, True).translate([s * (L / 2 - 2.9), 0, 0]))
    return {"placa": (corpo - Manifold.batch_boolean(cort, m3.OpType.Add), material)}


# ---------------------------------------------------------------- úmero proximal
# Contorno anatômico ajustado ao úmero do open-ortho-atlas (ver a skill encaixe-no-atlas).
# x=0 é o polo proximal da placa; x cresce para distal. z = afastamento da linha da diáfise.
UMERO_X = np.array([0, 8, 16, 24, 32, 42, 54, 70, 90, 114.0])
UMERO_Z = np.array([5.3, 5.2, 4.4, 2.9, 2.0, 1.2, 0.8, 0.4, 0.2, 0.2])
UMERO_RAIO = np.array([24, 24, 23, 21, 18, 14, 12, 11.5, 11.5, 11.5])

# Furos proximais: (x, y, inclinação em x [graus, + = ponta para proximal], inclinação em y [graus])
UMERO_FUROS = [
    (8.3, -4.2, 11, 9), (8.3, 4.2, 11, -9),       # A (cabeça superior)
    (15.6, -6.2, 7, 14), (15.6, 6.2, 7, -14),       # B
    (22.5, -4.6, 8, 19), (22.5, 4.6, 8, -19),       # C
    (30.5, 0.0, 15, 0),                             # D
    (39.5, -3.1, 27, 14), (43.0, 3.1, 28, -14),       # E (calcar, inferomedial)
]


def _umero_z(x):
    from scipy.interpolate import PchipInterpolator
    return PchipInterpolator(UMERO_X, UMERO_Z)(np.clip(x, 0, 114))


def placa_umero_proximal(q, furos_diafise=3, material="titanio_ouro"):
    comp = {3: 90.0, 5: 114.0}[furos_diafise]
    esp = 3.2
    meia = [(8.0, 8.9), (12, 10.0), (17, 10.3), (25, 9.2), (34, 7.5), (44, 6.3), (54, 5.9), (comp - 5.4, 5.9)]
    passo = 0.45 if q["seg"] > 64 else 1.6
    corpo = almofada(suavizar_contorno(contorno_suave(meia, 0.45), 1.8, passo), 0, esp, .9, .5, 7 if q["seg"] > 64 else 3)

    def curvar(V):
        x, y, z = V[:, 0], V[:, 1], V[:, 2].copy()
        h = z * (0.78 + 0.22 * suave(x, 30, 52))            # cabeça mais fina que a diáfise
        h *= 1 - 0.35 * suave(x, comp - 10, comp + 1)
        R = np.interp(x, UMERO_X, UMERO_RAIO) + 1.5
        a = y / (R + h)
        V[:, 1] = (R + h) * np.sin(a)
        V[:, 2] = _umero_z(x) + (R + h) * np.cos(a) - R
        return V
    corpo = deformar(corpo, curvar, q["refino"])

    def quadro(x, y):
        R = np.interp(x, UMERO_X, UMERO_RAIO) + 1.5
        h = esp * (0.78 + 0.22 * float(suave(np.array(x), 30, 52)))
        a = y / (R + h)
        dz = float(_umero_z(x + .5) - _umero_z(x - .5))
        n = np.array([-dz, math.sin(a), math.cos(a)])
        return np.array([x, (R + h) * math.sin(a), float(_umero_z(x)) + (R + h) * math.cos(a) - R]), n / np.linalg.norm(n), h

    cort, eixos = [], []
    for x, y, ix, iy in UMERO_FUROS:
        o, n, h = quadro(x, y)
        n = np.array([n[0] + math.tan(math.radians(ix)), n[1] + math.tan(math.radians(iy)), n[2]])
        n /= np.linalg.norm(n)
        extra = 0.25 + 1.6 * max(0, math.tan(math.radians(abs(ix))) - 0.3)
        cort.append(orientar(_furo_bloqueado(q, h + 1.2), o - n * extra, n))
        if extra > 0.5:
            cort.append(orientar(Manifold.cylinder(6, 2.75, 2.75, q["seg"] // 2), o - n * (extra - 0.15), n))
            # entrada lisa até o anel em que a rosca fica inteira sob a face: evita dentes soltos no furo oblíquo
            cort.append(orientar(Manifold.cylinder(8, 2.62, 2.62, q["seg"]).translate([0, 0, -1.5]), o - n * extra, n))
        eixos.append(((o - n * extra).tolist(), n.tolist()))
    xd0 = comp - 8.0 - (furos_diafise - 1) * 13.0 + 0.0
    for k in range(furos_diafise):
        o, n, h = quadro(xd0 + 13.0 * k, 0)
        cort.append(orientar(_furo_combinado(q, h, 1), o - n * 0.06, n))
        eixos.append(((o - n * .06).tolist(), n.tolist()))
    # furos de sutura: 5 de cada lado, perto da borda
    for x, yb in ((3.4, 5.0), (11.4, 8.3), (19.9, 8.4), (27.4, 7.2), (34.6, 5.8)):
        for s in (-1, 1):
            o, n, h = quadro(x, s * yb)
            furo = revolver([(0, -6), (1.25, -6), (1.25, -h - .0), (0.82, -h + .45), (0.82, -0.5), (1.3, 0.08), (1.3, 2), (0, 2)], q["seg"] // 2)
            cort.append(orientar(furo, o, n))
    for x in (3.2, 49.5):                   # fios guia
        o, n, h = quadro(x, 0)
        cort.append(orientar(Manifold.cylinder(12, .85, .85, 32, True), o, n))
    placa_umero_proximal.eixos = eixos
    return {"placa": (corpo - Manifold.batch_boolean(cort, m3.OpType.Add), material)}


# ---------------------------------------------------------------- haste cefalomedular
def haste_cefalomedular(q, comp=240.0, d_prox=17.0, d_dist=10.0, ccd=130.0, ang_ml=6.0, lamina=90.0, d_lam=10.3,
                        material="titanio_verde", material_lam="titanio_ouro"):
    """Haste curta com lâmina helicoidal e parafuso distal.

    Origem: cruzamento do eixo da lâmina com o eixo proximal. +Z proximal; +X = medial (lado da cabeça).
    """
    topo, zc = 36.0, 0.0
    fundo = topo - comp
    Rp, Rd = d_prox / 2, d_dist / 2
    ext = [(0, topo), (Rp - 1.3, topo), (Rp - .3, topo - .5), (Rp, topo - 1.4), (Rp, -34)]
    ext += [(Rd + (Rp - Rd) * (1 - float(suave(np.array(t), 0, 1))), -34 - 34 * t) for t in np.linspace(.08, 1, 14)]
    ext += [(Rd, fundo + 9), (Rd * .93, fundo + 5), (Rd * .74, fundo + 1.8), (Rd * .5, fundo + .25), (2.4, fundo), (0, fundo)]
    densos = []
    for (r0, z0), (r1, z1) in zip(ext, ext[1:]):
        n = max(1, int(abs(z1 - z0) / (1.5 if q["seg"] > 64 else 8)))
        densos += [(r0 + (r1 - r0) * k / n, z0 + (z1 - z0) * k / n) for k in range(n)]
    corpo = revolver(densos + [ext[-1]], q["seg"])
    canal = [(0, topo + 1), (4.1, topo + 1), (4.1, topo - 16), (2.6, topo - 18), (2.0, topo - 60), (2.0, fundo - 1), (0, fundo - 1)]
    dc = []
    for (r0, z0), (r1, z1) in zip(canal, canal[1:]):
        n = max(1, int(abs(z1 - z0) / (1.5 if q["seg"] > 64 else 8)))
        dc += [(r0 + (r1 - r0) * k / n, z0 + (z1 - z0) * k / n) for k in range(n)]
    oco = revolver(dc + [canal[-1]], q["seg"] // 2)
    oco += rosca(4.75, 4.05, 1.25, topo - 13, topo + 1, BLOQUEADA, q["seg_rosca"]) ^ \
        Manifold.cylinder(13.5, 6, 6, 32).translate([0, 0, topo - 13])
    corpo -= oco
    # encaixe do guia: dois rasgos no topo
    corpo -= Manifold.cube([d_prox + 2, 3.4, 5.4], True).translate([0, 0, topo])

    # Curva mediolateral: porção distal desvia ang_ml graus em relação à proximal
    k0, k1 = -30.0, -58.0
    th = math.radians(ang_ml)

    def dobrar(V):
        z = V[:, 2]
        s = np.clip((k0 - z) / (k0 - k1), 0, 1)
        a = th * s
        Lc = k0 - k1
        Rc = Lc / th
        xc = Rc * (1 - np.cos(a))
        zcn = np.where(z > k0, z, k0 - Rc * np.sin(a))
        alem = np.maximum(0, k1 - z)
        xc, zcn = xc + alem * np.sin(a), zcn - alem * np.cos(a)
        x = V[:, 0]
        return np.c_[xc + x * np.cos(a), V[:, 1], zcn + x * np.sin(a)]
    me = corpo.to_mesh()
    V = dobrar(np.asarray(me.vert_properties[:, :3], float))
    corpo = de_malha(V, me.tri_verts)
    p_dist = lambda z: dobrar(np.array([[0.0, 0, z]]))[0]
    d_eixo = p_dist(fundo + 30) - p_dist(fundo + 40)          # direção distal
    d_eixo /= np.linalg.norm(d_eixo)
    lat = np.array([-d_eixo[2], 0, d_eixo[0]])                 # perpendicular no plano ML

    # Eixo da lâmina: CCD medido em relação ao eixo distal
    b = math.radians(ccd)
    e_lam = d_eixo * math.cos(b) + lat * math.sin(b) * (1 if lat[0] > 0 else -1)
    e_lam /= np.linalg.norm(e_lam)
    furo = Manifold.cylinder(60, d_lam / 2 + .12, d_lam / 2 + .12, q["seg"], True)
    corpo -= orientar(furo, [0, 0, zc], e_lam)
    z_est = fundo + 26
    o = p_dist(z_est)
    lat_n = lat if lat[0] > 0 else -lat
    fd = Manifold.cylinder(40, 2.62, 2.62, q["seg"] // 2, True)
    corpo -= orientar(fd, o, lat_n)
    o2, o3 = p_dist(fundo + 13.5), p_dist(fundo + 18.0)
    corpo -= Manifold.batch_hull([orientar(fd, o2, lat_n), orientar(fd, o3, lat_n)])
    # fenda distal de flexibilidade
    fenda = Manifold.cube([1.1, d_dist + 4, 9.0], True)
    corpo -= orientar(fenda, p_dist(fundo + 3.0), -d_eixo)

    # Lâmina helicoidal
    Rl = d_lam / 2
    haste_lam = revolver([(0, 0), (Rl - .5, 0), (Rl, .5), (Rl, lamina - 42), (Rl - .35, lamina - 39), (2.75, lamina - 36), (2.75, lamina - 4), (0, lamina - 4)], q["seg"])
    n = 160 if q["seg"] > 64 else 56
    a = np.linspace(0, 2 * math.pi, n, endpoint=False)
    c4 = np.abs(np.cos(2 * a))
    r = 2.45 + (Rl - 2.45) * np.clip((c4 - .80) / .17, 0, 1) ** .7
    alas = prisma(np.c_[r * np.cos(a), r * np.sin(a)], lamina - 40, lamina, 100, 60 if q["seg"] > 64 else 12)
    alas ^= revolver([(0, lamina - 41), (Rl + .1, lamina - 41), (Rl + .1, lamina - 4.0), (Rl - .5, lamina - 2.0), (Rl - 1.9, lamina - .4), (2.2, lamina), (0, lamina)], q["seg"])
    lam = haste_lam + alas
    lam -= Manifold.cylinder(lamina + 4, 1.75, 1.75, q["seg"] // 2).translate([0, 0, -2])
    lam -= cortador_encaixe(sextavado(5.5), 0, 9).mirror([0, 0, 1])
    lam = orientar(lam, -e_lam * 32.0, e_lam)

    par = parafuso_cortical(q, 5.0, 4.3, 1.75, 34, 8.0, 3.5, 3.4)["parafuso"][0]
    par = orientar(par, o - lat_n * 12.8, -lat_n)
    haste_cefalomedular.info = dict(e_lam=e_lam.tolist(), e_dist=d_eixo.tolist())
    return {"haste": (corpo, material), "lamina": (lam, material_lam), "parafuso_distal": (par, material)}


# ---------------------------------------------------------------- instrumental
def afastador_hohmann(q, comp=240.0, larg=18.0, cabo=13.0, esp=3.6, material="aco_escovado"):
    """Hohmann das caixas de fragmentos: cabo reto e plano com furo, lâmina pouco curva, ponta curta e estreita.
    Eixo longo X; cabo em +X; ponta para +Z."""
    from scipy.interpolate import PchipInterpolator
    from scipy.ndimage import gaussian_filter1d
    h, c, fino, k = larg / 2, cabo / 2, q["seg"] > 64, comp / 240
    g = np.linspace(0, comp, int(comp * 10) + 1)                            # perfis a cada 0,1 mm
    perfil = lambda p, s: gaussian_filter1d(PchipInterpolator(*np.array(p, float).T)(g), s * 10, mode="nearest")
    w = perfil([(0, 1.2), (4 * k, 1.5 + .03 * h), (9 * k, 1.9 + .09 * h), (17 * k, .68 * h), (27 * k, h), (70 * k, h), (100 * k, .55 * h + .45 * c), (118 * k, c), (comp, c)], 1.6)
    w *= np.sqrt(np.clip(1 - ((1.2 - g) / 1.2).clip(0) ** 2, 1e-3, 1))       # ponta arredondada
    w *= np.sqrt(np.clip(1 - ((g - comp + c) / c).clip(0) ** 2, 1e-3, 1))    # fim do cabo em semicírculo
    e = perfil([(0, .5), (8 * k, .8), (30 * k, .30 * esp), (70 * k, .38 * esp), (105 * k, .5 * esp), (comp, .5 * esp)], 4)
    e *= np.sqrt(np.clip(1 - ((1.2 - g) / 1.2).clip(0) ** 2, .12, 1))
    ang = np.radians(perfil([(0, -46), (10 * k, -36), (26 * k, -20), (60 * k, -11), (88 * k, -12), (112 * k, -2), (125 * k, 0), (comp, 0)], 5))
    px = np.r_[0, np.cumsum(np.cos(ang[:-1]) * np.diff(g))]
    pz = np.r_[0, np.cumsum(np.sin(ang[:-1]) * np.diff(g))]
    passo = 0.8 if fino else 4.0
    ponta = lambda r, n: r * (1 - np.cos(np.linspace(0, math.pi / 2, n)))
    xs = np.r_[ponta(1.3, 7 if fino else 4), np.arange(1.3 + passo, comp - c, passo), comp - ponta(c, 22 if fino else 8)[::-1]]
    m = lamina_forjada(xs, np.interp(xs, g, w), np.interp(xs, g, e), 1.6, 24 if fino else 8, 8 if fino else 3)

    def forjar(V):
        x, y, z = V[:, 0], V[:, 1], V[:, 2]
        z = z + .17 * y ** 2 / h * (1 - suave(x, 60 * k, 100 * k))                       # lâmina levemente côncava
        an = np.interp(x, g, ang)
        return np.c_[np.interp(x, g, px) - np.sin(an) * z, y, np.interp(x, g, pz) + np.cos(an) * z]
    me = m.to_mesh()
    m = de_malha(forjar(np.asarray(me.vert_properties[:, :3], float)), me.tri_verts)
    me = np.asarray(m.to_mesh().vert_properties[:, :3])
    fim = me[me[:, 0] > me[:, 0].max() - 2 * c]
    centro = np.array([me[:, 0].max() - 1.15 * c, 0, fim[:, 2].mean()])
    rf, t = .42 * c, esp / 2
    furo = revolver([(0, -9), (rf + .5, -9), (rf + .5, -t), (rf, -t + .5), (rf, t - .5), (rf + .5, t), (rf + .5, 9), (0, 9)], q["seg"])
    return {"afastador": (m - furo.translate(centro.tolist()), material)}


PECAS = {
    "parafuso_cortical_3p5x32": parafuso_cortical,
    "parafuso_bloqueado_3p5x32": parafuso_bloqueado,
    "placa_reta_bloqueada_3p5_7f": placa_reta_bloqueada,
    "placa_umero_proximal_3f": placa_umero_proximal,
    "haste_cefalomedular_curta_240": haste_cefalomedular,
    "afastador_hohmann_18": afastador_hohmann,
    "afastador_hohmann_8": lambda q: afastador_hohmann(q, 160.0, 8.0, 8.0, 2.8),
}


def obter(pid):
    """Resolve também variantes de comprimento: parafuso_{cortical|bloqueado}_3p5xNN."""
    import functools, re
    if pid in PECAS:
        return PECAS[pid]
    import anatomicas, cotovelo, especiais, femur, fios, hastes, externo, joelho, kit_corte, kit_hastes, kit_trauma, mao, ombro, parafusos, pe, pelve, placas, quadril_artro, joelho_artro
    if joelho.obter(pid): return joelho.obter(pid)
    if pe.obter(pid): return pe.obter(pid)
    if pelve.obter(pid): return pelve.obter(pid)
    if hastes.obter(pid): return hastes.obter(pid)
    if externo.obter(pid): return externo.obter(pid)
    if kit_hastes.obter(pid): return kit_hastes.obter(pid)
    if kit_trauma.obter(pid): return kit_trauma.obter(pid)
    if kit_corte.obter(pid): return kit_corte.obter(pid)
    if especiais.obter(pid): return especiais.obter(pid)
    if quadril_artro.obter(pid): return quadril_artro.obter(pid)
    if joelho_artro.obter(pid): return joelho_artro.obter(pid)
    if femur.obter(pid):
        return femur.obter(pid)
    if mao.obter(pid):
        return mao.obter(pid)
    if cotovelo.obter(pid):
        return cotovelo.obter(pid)
    if ombro.obter(pid):
        return ombro.obter(pid)
    if anatomicas.obter(pid):
        return anatomicas.obter(pid)
    if placas.obter(pid):
        return placas.obter(pid)
    if fios.obter(pid):
        return fios.obter(pid)
    if parafusos.obter(pid):
        return parafusos.obter(pid)
    m = re.fullmatch(r"parafuso_(cortical|bloqueado)_3p5x(\d+)", pid)
    if not m:
        raise KeyError(pid)
    return functools.partial(parafuso_cortical if m[1] == "cortical" else parafuso_bloqueado, comp=int(m[2]))
