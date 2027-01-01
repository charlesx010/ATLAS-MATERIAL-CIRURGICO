"""Lote 07: placas de metacarpo (2,0 mm, furos bloqueados) e de falange (1,5 mm), lado direito.
Plano local: x = distal, y = lateral da placa, z = para fora do osso. São moldadas pelo catalogo/moldes.json."""
from __future__ import annotations
import functools, math
import numpy as np
import manifold3d as m3
from manifold3d import Manifold, CrossSection
from nucleo import *
import fios, placas, trauma
from anatomicas import molde, moldar, moldar_furos
_P = functools.partial
KB = .55                                                                # cabeça roscada do bloqueado 2,0
# raio da aba do furo, meia-largura da ponte, espessura, passo
SIS = {2.0: dict(ra=2.75, rb=1.75, esp=1.3, p=6.5), 1.5: dict(ra=2.15, rb=1.25, esp=1.1, p=5.0)}

# inclinação dos furos (graus em x e em y), para os parafusos não se cruzarem onde a placa abraça o osso. Nos furos de 1,5 só o parafuso inclina.
INCL = {
    "placa_metacarpo_colo_2p0": {1: (0, 6), 4: (-6, -6), 5: (6, 0)},
    "placa_metacarpo_grade_2p0_8f": {0: (-6, 0), 1: (24, 0), 2: (-6, -6), 3: (18, 0), 5: (24, 0), 6: (-6, 0), 7: (18, 0)},
    "placa_metacarpo_base_polegar_2p0": {4: (6, 0), 5: (18, 0), 6: (-6, 0)},
    "placa_falange_T_1p5": {4: (-6, -6), 5: (-6, 6)},
    "placa_falange_T_pequena_1p5": {3: (-12, 0)},
    "placa_falange_Y_1p5": {4: (-12, 0), 5: (6, 0)},
    "placa_falange_condilar_1p5": {0: (0, -6)},
}


def mao(q, pid, d, pontos, ligas, furos, ganchos=None, pino=None, sis=None, material="titanio"):
    """pontos e furos em mm. Tipos de furo: B bloqueado 2,0; M redondo 1,5; F fenda transversal (curso em mm)."""
    c = {**SIS[d], **(sis or {})}; fino = q["seg"] > 64; n = 72 if fino else 28; qq = placas._q(q, max(6, len(furos))); esp = c["esp"]; P = [(*p, c["ra"])[:3] for p in pontos]; S = CrossSection()
    circ = lambda r, x, y: CrossSection.circle(r, n).translate([x, y])
    for x, y, r in P: S = S + circ(r, x, y)
    for a, b in ligas: S = S + CrossSection.batch_hull([circ(c["rb"], *P[a][:2]), circ(c["rb"], *P[b][:2])])
    f = .8 * c["rb"]; S = S.offset(f, m3.JoinType.Round, 2, n).offset(-f, m3.JoinType.Round, 2, n); ps = sorted(S.to_polygons(), key=lambda p: -abs(CrossSection([p]).area()) if CrossSection([p]).area() else -abs(CrossSection([p[::-1]]).area()))
    suav = lambda p: suavizar_contorno(np.asarray(p), .22, .18 if fino else .7)
    m = almofada(suav(ps[0]), 0, esp, .26 * esp, .15 * esp, 6 if fino else 3); cort, pos = [], []
    for j in ps[1:]:                                                    # janelas da placa em grade
        j = suav(j[::-1]); w = CrossSection([j]); w = w if w.area() > 0 else CrossSection([j[::-1]]); cort.append(w.extrude(esp * 3).translate([0, 0, -esp]))
        for k in range(5): cort.append(w.offset(.16 * (k + 1) / 5 * esp * 1.6, m3.JoinType.Round, 2, n).extrude(esp).translate([0, 0, esp * (1 - .2 * ((5 - k) / 5) ** 1.5 * .9)]))
    for i, (x, y, t, *k) in enumerate(furos):
        ax, ay = INCL.get(pid, {}).get(i, (0, 0)); a, b = math.radians(ax), math.radians(ay); eixo = [math.sin(a) * math.cos(b), -math.sin(b), math.cos(a) * math.cos(b)]
        if t == "B":
            top = esp - .06 * KB
            cort.append(trauma._furo_bloqueado(qq, esp / KB).scale([KB] * 3).rotate([ay, ax, 0]).translate([x, y, top])); pos.append(([x, y, top], eixo, "B"))
        elif t == "M": cort.append(placas.furo_redondo(qq, esp, 1.55, .80).translate([x, y, 0])); pos.append(([x, y, esp + .45 * 1.55], eixo, "M"))
        else:                                                           # fenda: o parafuso de 2,0 desliza de lado
            u = k[0] / 2; cort += [Manifold.batch_hull([placas.furo_redondo(qq, esp, 2.05, 1.06).translate([x, y + s * u, 0]) for s in (-1, 1)]) ^ Manifold.batch_hull([Manifold.cylinder(esp * 3, 1.06, 1.06, n, True).translate([x, y + s * u, 0]) for s in (-1, 1)])]
            for h in range(8): z = esp * (1 - .1 * h); r = max(1.06, math.sqrt(max(0, 2.1 ** 2 - (h / 7 * 1.8) ** 2))); cort.append(Manifold.batch_hull([Manifold.cylinder(esp, r, r, n).translate([x, y + s * u, z]) for s in (-1, 1)]))
            pos.append(([x, y, esp + .45 * 2.05], [0, 0, 1], "F"))
    if cort: m -= Manifold.batch_boolean(cort, m3.OpType.Add)
    if ganchos and furos:                                                         # duas pontas finas que prendem o fragmento avulsionado
        for s in (-1, 1):
            t = np.linspace(0, math.radians(95), 14); R = 1.5; x0, L = ganchos
            A = np.vstack([[[2.2, s * 1.0, esp / 2], [x0 + 1.0, s * 1.35, esp / 2]], np.c_[x0 - R * np.sin(t), np.full(14, s * 1.45), esp / 2 - R + R * np.cos(t)]]); A = np.vstack([A, A[-1] + (A[-1] - A[-2]) / np.linalg.norm(A[-1] - A[-2]) * L]); A = fios.densificar(A, .15 if fino else .5)
            m += fios.tubo(A, np.interp(np.linspace(0, 1, len(A)), [0, .7, 1], [.42, .40, .06]), 20 if fino else 10)
    if pino and furos:                                                            # lâmina-pino da placa condilar
        x, y, dp, lp = pino; m += Manifold.cylinder(esp - .1, 1.3, 1.3, n).translate([x, y, .05]) + revolver([(0, -lp), (.12, -lp), (dp / 2, -lp + 1.3), (dp / 2, -.3), (dp / 2 + .3, .1), (0, .1)], n).translate([x, y, 0])
    k = molde(pid); m = moldar(m, k, .6 if fino else 1.8); mao.furos = moldar_furos(pos, k)
    return {"placa": (m, material)}


def _reta(n, p): return [(i * p, 0) for i in range(n)], [(i, i + 1) for i in range(n - 1)]
def _placa(d, n, extra=(), lig=(), x0=0, tipos=None, **k):
    """n furos em linha a partir de x0 mais os extras (x, y); lig usa a numeração completa."""
    p = SIS[d]["p"]; pts, el = _reta(n, p); pts = [(x + x0, y) for x, y in pts] + [e[:2] for e in extra]; t = "B" if d == 2.0 else "M"
    furos = [(x, y, t) for x, y in pts[:n]] + [(e[0], e[1], t) for e in extra]
    return dict(d=d, pontos=k.pop("pontos", [tuple(z for z in e[:2]) for e in pts]), ligas=el + list(lig), furos=furos, **k)


def rotacao():
    """Fenda transversal na base: corrige a rotação antes de travar os outros parafusos."""
    d = _placa(2.0, 4, x0=7.0); k = len(d["pontos"]); d["pontos"] += [(0, -3.6), (0, 3.6)]; d["ligas"] += [(k, k + 1), (0, k), (0, k + 1)]; d["furos"].append((0, 0, "F", 5.6)); return d


def grade():
    """Duas fileiras de quatro furos ligadas por travessas."""
    p = 6.8; y = 3.2; pts = [(i * p, s * y) for i in range(4) for s in (-1, 1)]; lig = [(i, i + 2) for i in range(6)] + [(i, i + 1) for i in range(0, 8, 2)]
    return dict(d=2.0, sis=dict(ra=2.4, rb=.95), pontos=pts, ligas=lig, furos=[(x, v, "B") for x, v in pts])


D = {
    "placa_metacarpo_reta_2p0_4f": _placa(2.0, 4), "placa_metacarpo_reta_2p0_6f": _placa(2.0, 6),
    "placa_metacarpo_colo_2p0": _placa(2.0, 4, [(24.6, -3.1), (24.6, 3.1), (29.8, 0)], [(3, 4), (3, 5), (4, 6), (5, 6), (4, 5)]),
    "placa_metacarpo_rotacao_2p0": rotacao(), "placa_metacarpo_grade_2p0_8f": grade(),
    "placa_metacarpo_base_polegar_2p0": _placa(2.0, 4, [(0, -5.2), (0, 0), (0, 5.2)], [(0, 5), (4, 5), (5, 6)], x0=6.5),
    "placa_falange_reta_1p5_4f": _placa(1.5, 4), "placa_falange_reta_1p5_6f": _placa(1.5, 6),
    "placa_falange_T_1p5": _placa(1.5, 4, [(0, -4.6), (0, 0), (0, 4.6)], [(0, 5), (4, 5), (5, 6)], x0=5.0),
    "placa_falange_T_pequena_1p5": _placa(1.5, 3, [(0, -2.4), (0, 2.4)], [(0, 3), (0, 4), (3, 4)], x0=4.6),
    "placa_falange_Y_1p5": _placa(1.5, 4, [(19.4, -2.8), (19.4, 2.8)], [(3, 4), (3, 5)]),
    "placa_falange_Z_1p5": dict(d=1.5, pontos=[(0, 0), (4.6, 0), (9.2, 0), (11.2, 4.4), (15.8, 4.4), (20.4, 4.4)], ligas=[(0, 1), (1, 2), (2, 3), (3, 4), (4, 5)], furos=[(x, y, "M") for x, y in [(0, 0), (4.6, 0), (9.2, 0), (11.2, 4.4), (15.8, 4.4), (20.4, 4.4)]]),
    "placa_falange_condilar_1p5": _placa(1.5, 4, pino=(20.0, 1.7, 1.4, 7.0)),
    "placa_falange_gancho_1p5": _placa(1.5, 3, x0=3.0, ganchos=(-.6, 1.3)),
}
D["placa_falange_condilar_1p5"]["pontos"].append((20.0, 1.7, 1.5)); D["placa_falange_condilar_1p5"]["pontos"].append((20.0, -1.9)); D["placa_falange_condilar_1p5"]["ligas"] += [(3, 4), (3, 5), (4, 5)]; D["placa_falange_condilar_1p5"]["furos"].append((20.0, -1.9, "M"))
PECAS = {k: _P(mao, pid=k, **v) for k, v in D.items()}
def obter(pid): return PECAS.get(pid)
def ids_lote(): return list(PECAS)
