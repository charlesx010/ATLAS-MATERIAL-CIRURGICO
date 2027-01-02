"""Lote 12: hastes intramedulares (lado direito), tampões e parafusos próprios.
Quadro da haste, igual ao do atlas: +X medial, +Y posterior, +Z proximal. Origem no centro da ponta motora, por onde o guia prende.
s = distância em mm a partir da ponta motora. sobe = -1 quando a haste entra de cima para baixo e +1 quando entra de baixo para cima."""
from __future__ import annotations
import functools, math
import numpy as np
from manifold3d import Manifold
import trauma
from nucleo import BLOQUEADA, cortador_encaixe, de_malha, orientar, revolver, rosca, sextavado
_P = functools.partial


def linha(h, passo=.5):
    """Linha central: s, pontos C(s) e matrizes R(s) (colunas = eixos da seção)."""
    L = h["comp"]; u = h["sobe"]; s = np.linspace(0, L, int(L / passo) + 1); a = {"AP": np.zeros(len(s)), "ML": np.zeros(len(s))}
    for s0, s1, g, pl in h.get("curvas", []): a[pl] += math.radians(g) * np.clip((s - s0) / (s1 - s0), 0, 1)
    T = np.c_[np.sin(a["ML"]), np.sin(a["AP"]), np.zeros(len(s))]; T[:, 2] = u * np.sqrt(1 - (T ** 2).sum(1)); z = T * u
    C = np.vstack([[0, 0, 0], np.cumsum((T[1:] + T[:-1]) / 2 * np.diff(s)[:, None], axis=0)])
    x = np.c_[z[:, 2], np.zeros(len(s)), -z[:, 0]]; x /= np.linalg.norm(x, axis=1)[:, None]; return s, C, np.stack([x, np.cross(z, x), z], -1)


def em(h, s):
    """Centro e quadro da haste na distância s."""
    S, C, R = h.get("_l") or h.setdefault("_l", linha(h)); i = int(round(s / (S[1] - S[0]))); return C[i], R[i]


def raio(h, s):
    """Raio externo: ponta motora, transição cônica, corpo e ponta arredondada."""
    L, rp, rd = h["comp"], h["d_motor"] / 2, h["d"] / 2; a, b = h["transicao"]; s = np.asarray(s, float); t = np.clip((s - a) / (b - a), 0, 1); t = t * t * (3 - 2 * t); r = rp + (rd - rp) * t
    k = np.clip((s - (L - 1.6 * rd)) / (1.6 * rd), 0, 1); return np.where(k > 0, r * (1 - .55 * k ** 2.2), r)


def furo(h, f):
    """(centros, direção para o lado da cabeça do parafuso). f = (s ou (s0, s1), ângulo em volta do eixo a partir de medial, inclinação proximal, diâmetro)."""
    p, az, el, d = f[:4]; az, el = math.radians(az), math.radians(el); ps = p if isinstance(p, tuple) else (p,); cs = [em(h, x) for x in ps]; R = cs[0][1]
    return [c for c, _ in cs], R @ np.array([math.cos(az) * math.cos(el), math.sin(az) * math.cos(el), math.sin(el)]), d


def haste(q, pid):
    h = D[pid]; fino = q["seg"] > 64; n = 96 if fino else 28; L, u = h["comp"], h["sobe"]; cv = [(a, b) for a, b, g, _ in h.get("curvas", []) if abs(g) / (b - a) > .1]; can = h["canula"] / 2; rt = min(h["d_motor"] / 2 - 1.3, 4.0)
    ss = [0.0]
    while ss[-1] < L: x = ss[-1]; k = any(a - 2 < x < b + 2 for a, b in cv) or h["transicao"][0] - 2 < x < h["transicao"][1] + 2; ss.append(min(L, x + ((1.0 if fino else 3.0) if k else (.5 if fino else 2.0) if x > L - 2 * h["d"] else (3.0 if fino else 12.0))))
    ss = np.array(ss); r = raio(h, ss); c = .5; ext = [(0, 0), (r[0] - c, 0), (r[0] - .25 * c, .25 * c), (r[0], c)] + [(a, b) for a, b in zip(r[1:], ss[1:])] + [(can + .2, L), (0, L)]
    M = revolver([(a, u * b) for a, b in ext], n); fundo = 16 if h["d_motor"] > 8 else 9
    oco = [(0, -1), (rt + .1, -1), (rt + .1, fundo), (can, fundo + 2)] + [(can, x) for x in ss if fundo + 2 < x < L] + [(can, L + 1), (0, L + 1)]
    V = revolver([(a, u * b) for a, b in oco], n // 2); ro = rosca(rt + .55, rt - .05, 1.25, 2.5, fundo - 1, BLOQUEADA, q["seg_rosca"]); V += ro if u > 0 else ro.mirror([0, 0, 1]); M -= V
    for g in (0, 90) if h.get("rasgos", 2) == 2 else (0,): M -= Manifold.cube([h["d_motor"] + 2, .3 * h["d_motor"], .42 * h["d_motor"]], True).rotate([0, 0, g])
    me = M.to_mesh(); v = np.asarray(me.vert_properties[:, :3], float); sz = np.clip(v[:, 2] * u, 0, L); S, C, R = linha(h)
    c_ = np.stack([np.interp(sz, S, C[:, k]) for k in range(3)], -1); ix = np.stack([np.interp(sz, S, R[:, k, 0]) for k in range(3)], -1); iy = np.stack([np.interp(sz, S, R[:, k, 1]) for k in range(3)], -1)
    M = de_malha(c_ + ix * v[:, :1] + iy * v[:, 1:2], me.tri_verts); W = []
    for f in h["furos"]:
        cs, d, dm = furo(h, f); s0 = f[0][0] if isinstance(f[0], tuple) else f[0]; rs = float(raio(h, s0)) / max(.35, math.cos(math.radians(f[2]))); rc = dm / 2; m = n // 2
        um = Manifold.cylinder(4 * rs + 20, rc, rc, m, True)
        for sg in (1, -1): k = Manifold.cylinder(1.0, rc - .05, rc + .5, m).translate([0, 0, rs - .75]); um += k if sg > 0 else k.mirror([0, 0, 1])
        W.append(orientar(um, cs[0], d) if len(cs) == 1 else _oblongo(um, cs, d, rs, rc, m))
    for w in W: M -= w
    return {"haste": (M, h.get("material", "titanio"))}


def _oblongo(um, cs, d, rs, rc, m):
    reto = Manifold.batch_hull([orientar(Manifold.cylinder(4 * rs + 20, rc, rc, m, True), c, d) for c in cs]); out = reto
    for sg in (1, -1):
        k = Manifold.cylinder(1.0, rc - .05, rc + .5, m).translate([0, 0, rs - .75]); k = k if sg > 0 else k.mirror([0, 0, 1]); out += Manifold.batch_hull([orientar(k, c, d) for c in cs])
    return out


def tampao(q, alt=0.0, d=11.5, r=4.0, material="titanio_verde"):
    """Tampão: rosca que entra na ponta motora e corpo que alonga a haste. z = 0 no apoio, +z para fora."""
    fino = q["seg"] > 64; n = 96 if fino else 28; R = d / 2 if alt else r + .75; t = max(alt, 1.6); M = revolver([(0, -9), (r - .9, -9), (r - .35, -8), (r - .35, 0), (R - .6, 0), (R, .5), (R, t - 1.0), (R - .35, t - .3), (R - 1.1, t), (0, t)], n)
    M += rosca(r + .4, r - .4, 1.25, -8.2, -1.2, BLOQUEADA, q["seg_rosca"]); M -= cortador_encaixe(sextavado(4.0), t, 4.5) if alt else cortador_encaixe(sextavado(3.5), t, 4.0)
    M -= Manifold.cylinder(40, 1.6, 1.6, n // 2, True); return {"tampao": (M, material)}


def lamina(q, comp=95):
    """Lâmina helicoidal da haste curta aprovada, avulsa: z = 0 na cabeça e ponta em -comp."""
    p, mat = trauma.haste_cefalomedular(q, lamina=float(comp))["lamina"]; e = np.array(trauma.haste_cefalomedular.info["e_lam"]); z = np.array([0, 0, 1.0]); x = np.cross([0, 1, 0], e); x /= np.linalg.norm(x); B = np.c_[x, np.cross(e, x), e]
    me = p.to_mesh(); v = (np.asarray(me.vert_properties[:, :3], float) + e * 32.0) @ B; v[:, 2] *= -1; v[:, 0] *= -1; return {"lamina": (de_malha(v, me.tri_verts), mat)}


arco = lambda s0, s1, raio_: (s0, s1, math.degrees((s1 - s0) / raio_), "AP")                   # arco com convexidade anterior
DIST_F = lambda L: [(L - 45, 180, 0, 5.1), (L - 37.5, -90, 0, 5.1), ((L - 30, L - 25), 180, 0, 5.1), (L - 10, 180, 0, 5.1)]
RECON = lambda s: [(s, 170, -35, 6.6), (s + 12.8, 170, -35, 6.6)]
U_PROX = [(9.5, -140, 5, 4.1), (15, 150, 5, 4.1), (20, 180, 0, 4.1), (25.5, -125, 0, 4.1), (30, 165, 0, 4.1)]
D = {
    "haste_femoral_trocanterica_10x380": dict(comp=380, d=10, d_motor=13, transicao=(84, 104), canula=4.6, sobe=-1, curvas=[(60, 80, -4, "ML"), arco(90, 370, 1100)], furos=[(33, 180, 45, 5.1), ((57, 67), 180, 0, 5.1), (82, 180, 0, 5.1), *RECON(31), *DIST_F(380)]),
    "haste_femoral_piriforme_10x380": dict(comp=380, d=10, d_motor=13, transicao=(76, 96), canula=4.6, sobe=-1, curvas=[arco(80, 370, 1100)], furos=[(21, 180, 50, 5.1), ((47, 57), 180, 0, 5.1), (72, 180, 0, 5.1), *RECON(19), *DIST_F(380)]),
    "haste_femoral_retrograda_10x340": dict(comp=340, d=10, d_motor=11.5, transicao=(78, 92), canula=4.6, sobe=1, curvas=[(72, 95, 4, "AP"), arco(100, 330, 1000)], furos=[(6, 180, 0, 5.1), (14, -150, 0, 5.1), (21, -30, 0, 5.1), (32, 180, 0, 5.1), ((45, 55), 180, 0, 5.1), (70, 180, 0, 5.1), (295, 180, 0, 5.1), (305, -90, 0, 5.1), (315, 180, 0, 5.1), ((325, 330), -90, 0, 5.1)]),
    "haste_femoral_retrograda_curta_10x200": dict(comp=200, d=10, d_motor=11.5, transicao=(70, 84), canula=4.6, sobe=1, curvas=[(60, 80, 4, "AP")], furos=[(6, 180, 0, 5.1), (14, -150, 0, 5.1), (21, -30, 0, 5.1), (32, 180, 0, 5.1), (170, 180, 0, 5.1), (190, 180, 0, 5.1)]),
    "haste_cefalomedular_longa_10x380": dict(comp=380, d=10, d_motor=17, transicao=(68, 104), canula=4.6, sobe=-1, curvas=[(66, 94, -6, "ML"), arco(100, 370, 1100)], material="titanio_verde", furos=[(36, 170, -40, 10.6), (340, 180, 0, 5.1), ((353, 358), 180, 0, 5.1)]),
    "haste_tibial_10x315": dict(comp=315, d=10, d_motor=11.5, transicao=(66, 82), canula=4.6, sobe=-1, curvas=[(40, 62, -10, "AP"), (243, 259, -4, "AP")], furos=[(12, -45, 0, 5.1), (19, -135, 0, 5.1), ((27, 34), 0, 0, 5.1), (46, 0, 0, 5.1), (294, 0, 0, 5.1), (302, -90, 0, 5.1), (310, 0, 0, 5.1)]),
    "haste_umeral_curta_8x150": dict(comp=150, d=8, d_motor=10, transicao=(44, 62), canula=3.0, sobe=-1, furos=[*U_PROX, (81.5, 180, 0, 4.1), ((91.5, 97.5), 180, 0, 4.1), (107.5, -140, 0, 4.1)]),
    "haste_umeral_longa_8x255": dict(comp=255, d=8, d_motor=10, transicao=(80, 96), canula=3.0, sobe=-1, furos=[*U_PROX, ((57, 63), 180, 0, 4.1), (74, 180, 0, 4.1), (217.6, -90, 0, 4.1), (229.9, -130, 0, 4.1), (238.2, 180, 0, 4.1), (246.5, -90, 0, 4.1)]),
    "haste_fibula_3p0x145": dict(comp=145, d=3.0, d_motor=6.35, transicao=(50, 70), canula=1.3, sobe=1, curvas=[(52, 72, -5, "ML")], rasgos=1, material="titanio_azul", furos=[(12, -90, 0, 3.6), (20, -90, 0, 3.6), (34, 180, -8, 3.6), (44, 180, -8, 3.6)]),
    "haste_ulna_3p6x230": dict(comp=230, d=3.6, d_motor=6.35, transicao=(50, 74), canula=1.3, sobe=-1, curvas=[(50, 80, 6, "ML")], rasgos=1, material="titanio_magenta", furos=[(9, 90, 0, 3.6), (17, 0, 0, 3.6), (27, 90, 0, 3.6), (35, 90, 0, 3.6), (43, 180, 0, 3.6)]),
    "haste_artrodese_tornozelo_10x200": dict(comp=200, d=10, d_motor=11.5, transicao=(48, 62), canula=4.0, sobe=1, furos=[(10, 97, -10, 5.1), ((20, 26), 180, 0, 5.1), (34, 77, -57, 5.1), ((100, 107), 0, 0, 5.1), (122, 0, 0, 5.1), (180, 0, 0, 5.1)]),
}
PECAS = {i: _P(haste, pid=i) for i in D}
PECAS |= {"tampao_haste_0": tampao, "tampao_haste_10": _P(tampao, alt=10.0), "tampao_haste_umeral_0": _P(tampao, r=3.7), "lamina_cefalomedular_10p3x90": _P(lamina, comp=90), "lamina_cefalomedular_10p3x95": _P(lamina, comp=95), "lamina_cefalomedular_10p3x85": _P(lamina, comp=85)}
def obter(pid): return PECAS.get(pid)
def ids_lote(): return list(PECAS)
