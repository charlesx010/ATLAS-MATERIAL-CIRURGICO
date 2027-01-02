"""Placas retas gerais (fase 3, lote 03). x = comprimento, y = largura, z = 0 na face óssea. Medidas em mm.
Os centros dos furos ficam em FUROS[id] = (x, y, z do topo, tipo), para as montagens."""
from __future__ import annotations
import functools, math, re
import numpy as np
import manifold3d as m3
from manifold3d import Manifold, CrossSection
from nucleo import *
import trauma

_P = functools.partial


def _f(q): return q["seg"] > 64
def _q(q, n):
    """Placas longas: a rosca web perde segmentos para caber no orçamento."""
    return q if _f(q) else dict(q, seg_rosca=max(12, min(q["seg_rosca"], int(150 / n))), seg=max(16, min(q["seg"], int(260 / n))))


# ---------------------------------------------------------------- furos
def furo_dcp(q, esp, rc=3.05, rp=1.85, curso=1.3, lados=1):
    """Furo oval de compressão: assento esférico inclinado. lados=2 deixa simétrico (baixo contato)."""
    s = q["seg"] // 2; bola = Manifold.sphere(rc, s); k = rc / 3.05; h = .46 * rc
    za, zb = (-.10 * k, .40 * k) if lados == 1 else (.15 * k, .15 * k)
    bolas = [bola.translate([-curso, 0, esp + .28 * rc - .55 * k + za]), bola.translate([curso, 0, esp + .28 * rc - .55 * k + zb])]
    topo = [Manifold.cylinder(3, rc * .97, rc * .97, s).translate([x, 0, esp + .9 * k]) for x in (-curso, curso)]
    passa = Manifold.batch_hull([Manifold.cylinder(esp + 4, rp, rp, s).translate([x, 0, -2]) for x in (-curso, curso)])
    alarg = Manifold.batch_hull([revolver([(0, -1), (rp + .5 * k, -1), (rp + .5 * k, .02), (rp, .5 * k), (0, .5 * k)], s).translate([x, 0, 0]) for x in (-curso, curso)])
    return Manifold.batch_hull(bolas + topo) + passa + alarg


def furo_combinado(q, esp, k, sinal):
    return trauma._furo_combinado(q, esp / k, sinal).scale([k] * 3).translate([0, 0, esp - .06 * k])


def furo_redondo(q, esp, rc, rp):
    s = q["seg"] // 2
    return Manifold.sphere(rc, s).translate([0, 0, esp + .12 * rc]) + Manifold.cylinder(esp + 4, rp, rp, s).translate([0, 0, -2])


def _dobrar(m, curva, refino):
    """Leva x para o comprimento de arco da curva [(x, z)] e z para a normal."""
    c = np.asarray(curva, float); s = np.r_[0, np.cumsum(np.hypot(*np.diff(c, axis=0).T))]; s -= s[-1] / 2
    t = np.gradient(c, s, axis=0); t /= np.linalg.norm(t, axis=1)[:, None]
    def f(V):
        X, Z, tx, tz = (np.interp(V[:, 0], s, a) for a in (c[:, 0], c[:, 1], t[:, 0], t[:, 1]))
        return np.c_[X - tz * V[:, 2], V[:, 1], Z + tx * V[:, 2]]
    return deformar(m, f, refino)


# ---------------------------------------------------------------- placas retas
def reta(q, furos, larg, esp, passo, comp, tipo, k=1.0, alivio=False, zigue=0.0, entalhe=0.0, vao_central=0.0, afila=.0, onda=None, arco=None, curso=1.3, material="aco"):
    """tipo: dcp | lc (simétrico) | combinado. zigue: furos alternados em y. entalhe: recorte lateral entre furos."""
    fino = _f(q); q = _q(q, furos); r = larg / 2 - .01; L = comp
    xs = (np.arange(furos) - (furos - 1) / 2) * passo + np.sign(np.arange(furos) - (furos - 1) / 2) * vao_central / 2
    meia = [(-L / 2 + r * .92, r), (L / 2 - r * .92, r)]
    if entalhe:
        meia = [(-L / 2 + r * .92, r)]
        for a, b in zip(xs[:-1], xs[1:]):
            m = (a + b) / 2; meia += [(m - 2.9, r), (m - 1.1, r - entalhe), (m + 1.1, r - entalhe), (m + 2.9, r)]
        meia += [(L / 2 - r * .92, r)]
    corpo = almofada(contorno_suave(meia, .45 if fino else (1.2 if entalhe else 2.4)), 0, esp, .22 * esp, .14 * esp, 7 if fino else 3)
    arc = .05 * larg
    def faces(V):
        t = suave(np.abs(V[:, 0]), L / 2 - .8 * larg, L / 2 + .5); y2 = (V[:, 1] / (larg / 2)) ** 2; z = V[:, 2] / esp
        V[:, 2] = ((1 - z) * -arc * y2 * 0 + (1 - z) * arc * (1 - y2) + z * (esp - arc * y2)) * (1 - afila * t) if tipo != "combinado" else ((1 - z) * arc * y2 + z * (esp - arc * y2)) * (1 - afila * t)
        return V
    corpo = deformar(corpo, faces, q["refino"] * (1 if fino else 1.3)); cort, pos = [], []
    for i, x in enumerate(xs):
        y = zigue * (1 if i % 2 else -1); s = 1 if x >= 0 else -1
        if tipo == "combinado":
            cort.append(furo_combinado(q, esp, k, s).translate([x, y, 0])); pos.append((x - 2.0 * k * s, y, esp - .06 * k, "bloqueado"))
        else:
            c = furo_dcp(q, esp, 3.05 * k, 1.85 * k, curso * k, 2 if tipo == "lc" else 1)
            cort.append((c if s > 0 else c.rotate([0, 0, 180])).translate([x, y, 0])); pos.append((x, y, esp + .45 * k, "cortical"))
    if alivio:
        for a in (xs[:-1] + xs[1:]) / 2:
            R = 6.2 * k; cort.append(Manifold.cylinder(larg + 4, R, R, q["seg"], True).rotate([90, 0, 0]).translate([a, 0, -R + .29 * esp]))
    m = corpo - Manifold.batch_boolean(cort, m3.OpType.Add)
    if onda:                                                            # placa em onda: trecho central afastado do osso
        alt, meio, rampa = onda; x = np.linspace(-L / 2, L / 2, 1200); z = alt * (1 - suave(np.abs(x), meio / 2, meio / 2 + rampa))
        m = _dobrar(m, np.c_[x, z], 1.6 if fino else 5)
    if arco:                                                            # curva no plano da placa (pelve)
        def girar(V):
            a = V[:, 0] / arco; rr = arco + V[:, 1]; return np.c_[rr * np.sin(a), arco - rr * np.cos(a) - arco * 0, V[:, 2]] * [1, -1, 1]
        m = deformar(m, girar, 1.6 if fino else 4)
    reta.furos = pos
    return {"placa": (m, material)}


def terco_tubo(q, furos, comp, molde=None, passo=12.0, larg=9.0, esp=1.0, R=5.5, bloqueada=False, material="aco"):
    """Terço de tubo: casca de 1 mm com colar em volta dos furos."""
    fino = _f(q); ang = math.asin(larg / 2 / R); w = R * ang; L = comp
    c = contorno_suave([(-L / 2 + w * .92, w), (L / 2 - w * .92, w)], .4 if fino else 1.8)
    corpo = almofada(c, 0, esp, .3, .3, 5 if fino else 3); Ri = R - esp
    def enrolar(V):
        a = V[:, 1] / R; rr = Ri + V[:, 2]; return np.c_[V[:, 0], rr * np.sin(a), rr * np.cos(a) - Ri]
    m = deformar(corpo, enrolar, .8 if fino else 1.7); xs = (np.arange(furos) - (furos - 1) / 2) * passo; pos = []
    n = q["seg"] // 2; col, cort = [], []
    for i, x in enumerate(xs):
        if bloqueada:
            col.append(revolver([(0, .05), (3.15, .05), (3.15, .7), (2.95, esp + .55), (0, esp + .55)], q["seg"]).translate([x, 0, 0]))
            f = rosca(2.42, 2.18, .5, -1, esp + 1.2, BLOQUEADA, q["seg_rosca"] if fino else 20) + revolver([(0, esp + .22), (2.2, esp + .22), (2.75, esp + .7), (0, esp + .7)], q["seg"])
            cort.append(f.translate([x, 0, 0])); pos.append((x, 0, esp + 1.35, "cortical"))
        else:
            s = 1 if x >= 0 else -1; e = [.55 * s, -.55 * s]
            col.append(Manifold.batch_hull([revolver([(0, -.35), (2.45, -.35), (2.8, -.12), (0, -.12)], n).translate([x + d, 0, 0]) for d in e]))
            cort.append(Manifold.batch_hull([Manifold.sphere(3.05, n).translate([x + d, 0, 2.55 - .12 * (d * s > 0)]) for d in e] + [Manifold.cylinder(1, 3.0, 3.0, n).translate([x + d, 0, 3]) for d in e]))
            cort.append(Manifold.batch_hull([Manifold.cylinder(6, 1.85, 1.85, n).translate([x + d, 0, -3]) for d in e])); pos.append((x, 0, esp + 1.05, "cortical"))
    m = m + Manifold.batch_boolean(col, m3.OpType.Add) - Manifold.batch_boolean(cort, m3.OpType.Add); terco_tubo.furos = pos
    if molde:                                                           # versão moldada ao osso para montagem
        import anatomicas as an
        c = an.molde(molde); m = an.moldar(m, c, .9 if fino else 2.4); terco_tubo.furos = an.moldar_furos([([x, y, z], [0, 0, 1], t) for x, y, z, t in pos], c)
    return {"placa": (m, material)}


def reta_ulna(q, pid="placa_reta_bloqueada_3p5_7f_ulna"):
    """Placa reta 3,5 de 7 furos, a mesma do piloto, dobrada e torcida no contorno da ulna (catalogo/moldes.json, feito por encaixar_trauma.py)."""
    import anatomicas as an
    m, mat = trauma.placa_reta_bloqueada(q)["placa"]; return {"placa": (an.moldar(m, an.molde(pid), .9 if _f(q) else 2.6), mat)}


# ---------------------------------------------------------------- minifragmentos
MINI = {   # raio da cabeça, passagem, raio da aba em volta do furo, meia-largura da ponte, espessura, passo
    1.5: dict(rc=1.55, rp=.80, ra=2.15, rb=1.15, esp=.8, p=5.0), 2.0: dict(rc=2.05, rp=1.06, ra=2.75, rb=1.55, esp=1.2, p=6.5),
}


def mini(q, d, pontos, ligas, pino=None, material="titanio"):
    """Placa fina recortada em volta dos furos. pontos em passos; ligas = pares ligados por ponte."""
    c = MINI[d]; fino = _f(q); pts = np.array(pontos, float) * c["p"]; n = 64 if fino else 24
    circ = lambda r, p: CrossSection.circle(r, n).translate(list(p)); S = CrossSection()
    for p in pts: S = S + circ(c["ra"], p)
    for a, b in ligas: S = S + CrossSection.batch_hull([circ(c["rb"], pts[a]), circ(c["rb"], pts[b])])
    if pino: S = S + CrossSection.batch_hull([circ(c["ra"] * .85, np.array(pino[0]) * c["p"]), circ(c["ra"] * .85, pts[-1])])
    S = S.offset(.7 * c["rb"], m3.JoinType.Round, 2, n).offset(-.7 * c["rb"], m3.JoinType.Round, 2, n)
    pol = max(S.to_polygons(), key=len); pol = suavizar_contorno(np.asarray(pol), .22, .18 if fino else .7)
    m = almofada(pol, 0, c["esp"], .24 * c["esp"], .15 * c["esp"], 6 if fino else 3)
    f = Manifold.batch_boolean([furo_redondo(q, c["esp"], c["rc"], c["rp"]).translate([*p, 0]) for p in pts], m3.OpType.Add)
    m -= f
    if pino:                                                            # lâmina-pino da placa condilar
        (x, y), dp, lp = np.array(pino[0]) * c["p"], pino[1], pino[2]
        base = Manifold.cylinder(c["esp"] - .1, c["ra"] * .8, c["ra"] * .8, n).translate([x, y, .05])
        m += base + revolver([(0, -lp), (.15, -lp), (dp / 2, -lp + 1.6), (dp / 2, -.35), (dp / 2 + .35, .1), (0, .1)], n).translate([x, y, 0])
    mini.furos = [(*p, c["esp"] + .45 * c["rc"], "mini") for p in pts]
    return {"placa": (m, material)}


_lin = lambda n: ([(i, 0) for i in range(n)], [(i, i + 1) for i in range(n - 1)])
def _com(pts, lig, extra, el): return dict(pontos=pts + extra, ligas=lig + el)
_s4, _l4 = _lin(4)
K = 1.32                                                                # sistema 3,5 -> 4,5 (cabeça roscada de 5,0 para 6,6)
PLACAS = {
    "placa_terco_tubo_3p5_6f": _P(terco_tubo, furos=6, comp=73), "placa_terco_tubo_3p5_8f": _P(terco_tubo, furos=8, comp=97),
    "placa_terco_tubo_3p5_6f_fibula": _P(terco_tubo, furos=6, comp=73, molde="placa_terco_tubo_3p5_6f_fibula"),
    "placa_reta_bloqueada_3p5_7f_ulna": reta_ulna,
    "placa_terco_tubo_bloqueada_3p5_7f": _P(terco_tubo, furos=7, comp=81, bloqueada=True, material="titanio"),
    "placa_dcp_3p5_6f": _P(reta, furos=6, larg=10, esp=3.0, passo=12, comp=73, tipo="dcp", vao_central=4, curso=.9),
    "placa_dcp_3p5_8f": _P(reta, furos=8, larg=10, esp=3.0, passo=12, comp=97, tipo="dcp", vao_central=4, curso=.9),
    "placa_baixo_contato_3p5_8f": _P(reta, furos=8, larg=11, esp=4.0, passo=13, comp=103, tipo="lc", alivio=True, curso=1.35, material="titanio"),
    "placa_reconstrucao_3p5_8f": _P(reta, furos=8, larg=10, esp=2.8, passo=12, comp=94, tipo="lc", entalhe=2.0, curso=.75),
    "placa_reconstrucao_curva_3p5_10f": _P(reta, furos=10, larg=10, esp=2.8, passo=13.9, comp=139, tipo="combinado", entalhe=2.0, arco=98.0),
    "placa_bloqueada_4p5_estreita_8f": _P(reta, furos=8, larg=13.5, esp=4.6, passo=18, comp=152, tipo="combinado", k=K, alivio=True, afila=.40),
    "placa_bloqueada_4p5_larga_10f": _P(reta, furos=10, larg=17.5, esp=6.0, passo=18, comp=188, tipo="combinado", k=K, alivio=True, zigue=2.6, afila=.40),
    "placa_bloqueada_4p5_larga_14f": _P(reta, furos=14, larg=17.5, esp=6.0, passo=18, comp=260, tipo="combinado", k=K, alivio=True, zigue=2.6, afila=.40),
    "placa_onda_4p5_12f": _P(reta, furos=12, larg=17.5, esp=6.0, passo=18, comp=224, tipo="combinado", k=K, zigue=2.6, afila=.40, onda=(8.0, 52.0, 26.0)),
    "placa_mini_1p5_reta_6f": _P(mini, d=1.5, **dict(zip(("pontos", "ligas"), _lin(6)))),
    "placa_mini_1p5_T": _P(mini, d=1.5, **_com(_s4, _l4, [(4, 0), (4.0, 1.0), (4.0, -1.0)], [(3, 4), (4, 5), (4, 6)])),
    "placa_mini_2p0_reta_6f": _P(mini, d=2.0, **dict(zip(("pontos", "ligas"), _lin(6)))),
    "placa_mini_2p0_L": _P(mini, d=2.0, **_com(_s4, _l4, [(4, 0), (4.0, 1.0)], [(3, 4), (4, 5)])),
    "placa_mini_2p0_Y": _P(mini, d=2.0, **_com(_s4, _l4, [(3.75, .72), (3.75, -.72), (4.6, 1.15), (4.6, -1.15)], [(3, 4), (3, 5), (4, 6), (5, 7)])),
    "placa_mini_2p0_condilar": _P(mini, d=2.0, **_com(_s4, _l4, [(4.0, .55)], [(3, 4)]), pino=((4.0, -.55), 1.9, 13.0)),
}


def obter(pid): return PLACAS.get(pid)
def ids_lote(): return list(PLACAS)
def furos(pid):
    """Posição dos furos sem exportar: gera em qualidade web."""
    f = PLACAS[pid]; f(QUALIDADE["web"]); return f.func.furos
