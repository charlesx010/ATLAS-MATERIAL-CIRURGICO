"""Posiciona os implantes do lote 08 no fêmur do atlas. Uso: python encaixar_femur.py <pasta com femur.npz>
Placas de ângulo fixo são rígidas: o eixo do barril ou da lâmina aponta para a cabeça e a placa desce até tocar a cortical lateral."""
import json, os, sys
import numpy as np, trimesh
from scipy.optimize import linprog, minimize
from scipy.spatial.transform import Rotation
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import anatomicas as an, femur
from encaixar_anatomicas import RAIZ, M4, conferir, osso, parafuso, quadro, raios
from encaixar_ombro import eixo, encaixe
from nucleo import QUALIDADE
W, NOME = QUALIDADE["web"], "bone.femur.R"
COMP45, COMP50 = range(20, 71, 2), range(14, 91, 2)


def M4_R(r): return np.array(r["matriz_mm"])[:3, :3]
def vertices(m): return np.asarray(m.to_mesh().vert_properties[:, :3], float)


def cabeca(f):
    V = f.vertices; c = V[(V[:, 0] > 3) & (V[:, 2] > -18)]; s = np.linalg.lstsq(np.c_[2 * c, np.ones(len(c))], (c ** 2).sum(1), rcond=None)[0]; return s[:3], float(np.sqrt(s[3] + s[:3] @ s[:3]))


def centro(f, z): v = f.section([0, 0, 1], [0, 0, z]).vertices; return (v.min(0) + v.max(0)) / 2


def assentar(f, pid, ang, abaixo, peso_eixo=.10, anterior=0, colo_livre=((0, 8.0),)):
    """Três giros e o alvo na cabeça livres em poucos mm; a altura sai do primeiro contato com o osso."""
    g = femur.PECAS[pid]; v = vertices(g(W, so_placa=True)["placa"][0]); u = femur.direcao(ang); C = cabeca(f)[0] - [0, anterior, 0]; L = v[:, 0].max()
    ex = centro(f, -190) - centro(f, -90); ex /= np.linalg.norm(ex); colo = np.array([-21.5, 6.3, -18.5])
    xs, ys = np.meshgrid(np.linspace(v[:, 0].min() + 2, L - 3, 21), np.linspace(-v[:, 1].max() + .8, v[:, 1].max() - .8, 5)); xy = np.c_[xs.ravel(), ys.ravel()]
    fundo = np.array([v[np.hypot(v[:, 0] - x, v[:, 1] - y) < 3][:, 2].min(initial=9) for x, y in xy]); ok = fundo < 3; xy, fundo = xy[ok], fundo[ok]
    meio = np.array([centro(f, z) for z in np.linspace(-85, -85 - .8 * L, 6)])
    def pose(p):
        R = quadro(ex, [-1, 0, 0]) @ Rotation.from_euler("xyz", p[:3], degrees=True).as_matrix(); alvo = C + R @ [abaixo + p[3], p[4], 0]
        o = alvo - (R @ u) * 75
        for _ in range(3):                                               # escorrega ao longo do eixo até encostar
            z = raios(f, R, o, xy, 70); k = np.isfinite(z); d = np.nanmax((z - fundo)[k]) + .12 if k.any() else 0; o = o - (R @ u) * (d / -u[2])
        return R, o, fundo - z, k
    prox = np.array([-1., 0, 0]); prox = prox - u * (prox @ u); prox /= np.linalg.norm(prox); ts = np.linspace(22, 80, 10)[:, None]
    def custo(p):
        R, o, h, k = pose(p); a = R @ u; t = meio - o; w = colo - o; w = w - a * (w @ a)
        colo_ = sum(max(0, need - float(trimesh.proximity.signed_distance(f, o + ts * a + R @ prox * d).min())) ** 2 for d, need in colo_livre)     # (afastamento proximal do eixo, distância mínima à cortical)
        return .5 * colo_ + np.nanmean(h[k]) + 12 * (1 - k.mean()) + .02 * ((t @ R[:, 1]) ** 2).mean() + peso_eixo * np.linalg.norm(w) + .004 * np.sum(np.maximum(0, np.abs(p[:3] - [-0, 0, 0]) - [25, 4, 8]) ** 2) + .15 * np.sum(p[3:] ** 2)
    b = min((minimize(custo, [a, 0, 0, 0, 0], method="Nelder-Mead", options=dict(maxiter=500, initial_simplex=np.array([a, 0, 0, 0, 0]) + np.vstack([np.zeros(5), np.diag([8, 3, 4, 2, 2])]))) for a in (-15, 8, 15, 19, 24)), key=lambda r: r.fun)
    R, o, h, k = pose(b.x); mi = conferir(f, v, R, o)
    if mi < .05: o = o + R[:, 2] * (.1 - mi); mi = .1
    a = R @ u; w = C - o; h = -trimesh.proximity.signed_distance(f, np.c_[xy, fundo] @ R.T + o)
    L_ = f.ray.intersects_location([o + a * 40], [a])[0]; sup = float(np.min((L_ - o) @ a)); dist = float(np.linalg.norm(w - a * (w @ a)))
    print(pid, "folga", h.mean().round(2), h.max().round(2), round(mi, 2), "| eixo a", round(dist, 1), "mm do centro da cabeça; superfície a", round(sup, 1), "| giros", b.x.round(1), "| entrada", o.round(0), flush=True)
    reg = dict(osso=NOME, regiao="02_membro_inferior", matriz_mm=M4(R, o), folga_media_mm=round(float(h.mean()), 2), folga_max_mm=round(float(h.max()), 2), folga_min_mm=round(mi, 2), eixo_centro_cabeca_mm=round(dist, 1))
    g(W); return R, o, u, sup, reg, list(g.func.furos)


def no_colo(f, M, raio, comp):
    """Menor distância entre a superfície do parafuso e a cortical, do início do colo até perto da ponta."""
    M = np.array(M); p = M[:3, 3] - np.linspace(20, comp - 5, 30)[:, None] * M[:3, 2]; return round(float(trimesh.proximity.signed_distance(f, p).min()) - raio, 1)


def no_eixo(R, o, u, cauda, peca, sup=None, comp=None, prox=None, **kw):
    """Peça coaxial: origem na cauda, -Z para a ponta. prox: direção local que vira +X da peça."""
    a = R @ u; z = -a; x = R @ (np.array([-1., 0, 0]) if prox is None else prox); x = x - z * (x @ z); x /= np.linalg.norm(x)
    d = dict(peca=peca, local="eixo", matriz_mm=M4(np.c_[x, np.cross(z, x), z], o + a * cauda), **kw)
    if sup is not None: d["ponta_superficie_mm"] = round(sup - cauda - comp, 1)
    return d


def escolher(sup, esp, alvo=8.0, minimo=-1.0):
    """Comprimento em passos de 5 mm: ponta a 6-11 mm da superfície da cabeça e cauda dentro do barril."""
    L = int((sup - alvo - minimo) // 5 * 5); return L, sup - alvo - L


def main():
    pasta = sys.argv[1]; E = os.path.join(RAIZ, "catalogo/encaixes.json"); e = json.load(open(E, encoding="utf-8")); M = e["_montagens"]; f = osso(pasta, "femur")
    def parafusar(R, o, fs, quais):
        it = [parafuso(f, R, o, fs[i], t, c, md) for i, t, c, md in quais]; print("   ", [(x["peca"].split("_")[-1], x["sobra_ponta_mm"], x["margem_lateral_mm"]) if x else None for x in it], flush=True); return [x for x in it if x]
    def barril(pid, chave, ang, abaixo, esp, furos, anterior=0, colo_livre=((0, 8.0),), peca="parafuso_deslizante_dhs_12p7"):
        R, o, u, sup, reg, fs = assentar(f, pid, ang, abaixo, anterior=anterior, colo_livre=colo_livre); e[pid] = [reg]; L, cauda = escolher(sup, esp); s = esp / -u[2]
        it = [dict(peca=pid, matriz_mm=M4(R, o)), no_eixo(R, o, u, cauda, f"{peca}x{L}", sup, L)]
        if "deslizante" in peca: it.append(no_eixo(R, o, u, -s + 1.2, "parafuso_compressao_dhs_4p0x36"))
        print("   eixo:", L, "cauda", round(cauda, 1), "compressão em", round(-s + 1.2, 1)); it += parafusar(R, o, fs, furos)
        if chave: M[chave] = it
        return R, o, u, sup, fs, it
    C45 = lambda *i: [(k, "cortical_4p5", COMP45, "bi") for k in i]
    R, o, u, sup, fs, base = barril("placa_dhs_135_4f", "dhs_no_femur", 135, 3, 5.8, C45(0, 1, 2, 3), colo_livre=((0, 8.0), (14.1, 5.8)))
    for pid, n in (("placa_dhs_135_2f", 2), ("placa_dhs_135_4f_barril_curto", 4)):
        e[pid] = [dict(e["placa_dhs_135_4f"][0])]
    M["dhs_com_lamina_helicoidal"] = [dict(base[0]), None] + [dict(x) for x in base[3:]]; L, cauda = escolher(sup, 5.8); M["dhs_com_lamina_helicoidal"][1] = no_eixo(R, o, u, cauda, f"lamina_dhs_12p4x{L}", sup, L)
    # placa estabilizadora: perfil medido no osso, na posição da placa com barril
    pid = "placa_estabilizadora_trocanterica"; d = json.load(open(an.MOLDES)); esp = 5.8; xs = np.arange(-56, -3.9, 2.0); ys = np.linspace(-13, 13, 11); H = np.array([raios(f, R, o, np.c_[np.full(11, x), ys], 70) for x in xs]); n = len(xs)
    larg = np.interp(xs, [-52, -40, -28, -15, 0], [12, 13.5, 12.5, 10, 10]); A, b = [], []                           # variáveis: z_i, k_i (queda transversal)
    for i in range(n):
        for j, y in enumerate(ys):
            if abs(y) <= larg[i] and np.isfinite(H[i, j]): r = np.zeros(2 * n); r[i] = -1; r[n + i] = y * y; A.append(r); b.append(-(H[i, j] + .8))
    for i in range(1, n - 1):
        for s in (-1, 1):
            r = np.zeros(2 * n); r[i - 1], r[i], r[i + 1] = s, -2 * s, s; A.append(r); b.append(.28); r = np.zeros(2 * n); r[n + i - 1], r[n + i] = s, -s; A.append(r); b.append(.0014)
    Eq = np.zeros((4, 2 * n)); Eq[0, n - 1] = 1; Eq[1, n - 1], Eq[1, n - 2] = 1, -1; Eq[2, 2 * n - 1] = 1; Eq[3, n - 2] = 0
    r = linprog(np.r_[np.ones(n), -np.full(n, 55.0)], A_ub=np.array(A), b_ub=b, A_eq=Eq[:3], b_eq=[esp + .08, 0, 0], bounds=[(-30, 60)] * n + [(0, .026)] * n)
    zc, kc = r.x[:n], r.x[n:]; X = np.r_[xs, np.arange(-2, 100, 2.0)]; Z = np.r_[zc, np.full(len(X) - n, esp + .08)]; K = np.r_[kc, np.zeros(len(X) - n)]
    sa = np.r_[0, np.cumsum(np.hypot(np.diff(X), np.diff(Z)))]; sa -= np.interp(0, X, sa); d[pid] = {k: np.round(a, 4).tolist() for k, a in dict(s=sa, x=X, z=Z, k=K).items()}; json.dump(d, open(an.MOLDES, "w"), indent=1)
    g = femur.PECAS[pid]; v = vertices(g(W)["placa"][0]); ft = list(femur.trocanterica.furos); q = v[v[:, 0] < -8]; h = -trimesh.proximity.signed_distance(f, q @ R.T + o); mi = conferir(f, v, R, o)
    print(pid, "folga da colher", h.mean().round(2), h.max().round(2), round(mi, 2), "altura", zc.round(1)[::4]); e[pid] = [dict(osso=NOME, regiao="02_membro_inferior", matriz_mm=M4(R, o), folga_media_mm=round(float(h.mean()), 2), folga_max_mm=round(float(h.max()), 2), folga_min_mm=round(mi, 2))]
    a = R @ u; x = np.interp(-15.5, sa, X); z = np.interp(-15.5, sa, Z) + 1.5; p = o + R @ [x, 0, z]
    lo = f.ray.intersects_location([p + a * 30], [a])[0]; sp = float(np.min((lo - p) @ a)); La = int((sp - 7) // 5 * 5); ar = no_eixo(R, p, u, 0, f"parafuso_canulado_7p3_r16x{La}", sp, La); print("   antirrotação", La, ar["ponta_superficie_mm"], "distância entre eixos", round(float(np.linalg.norm(np.cross(p - o, a))), 1))
    M["dhs_com_placa_trocanterica"] = [dict(x) for x in base[:3]] + [dict(peca=pid, matriz_mm=M4(R, o)), ar] + parafusar(R, o, ft, C45(0, 1, 2, 3))
    barril("placa_dhs_130_4f", None, 130, 1, 5.8, [])
    barril("placa_dcs_95_8f", "dcs_no_femur", 95, 9, 5.4, [(0, "esponjoso_6p5_r32", range(40, 111, 5), "cabeca")] + C45(2, 3, 5, 7), 3)
    for pid, chave, ang, ab, lam, fu in (("placa_lamina_95_9f", "placa_lamina_95_no_femur", 95, 9, 80, [(0, "esponjoso_6p5_r32", range(40, 111, 5), "cabeca")] + C45(2, 3, 5, 7, 8)), ("placa_lamina_130_4f", "placa_lamina_130_no_femur", 130, 3, 95, C45(0, 1, 2, 3))):
        R, o, u, sup, reg, fs = assentar(f, pid, ang, ab, colo_livre=((0, 9.5 if ang == 95 else 8.0),)); reg["bordas_da_lamina_ao_colo_mm"] = [round(float(trimesh.proximity.signed_distance(f, o + np.linspace(18, lam - 4, 30)[:, None] * (R @ u) + R[:, 1] * y).min()), 1) for y in (-8, 8)]; print("   bordas da lâmina", reg["bordas_da_lamina_ao_colo_mm"]); reg["ponta_lamina_superficie_mm"] = round(sup - lam, 1); print("   lâmina a", reg["ponta_lamina_superficie_mm"], "mm da superfície"); e[pid] = [reg]; M[chave] = [dict(peca=pid, matriz_mm=M4(R, o))] + parafusar(R, o, fs, fu)
    for pid, chave, fu in (("placa_colo_femoral_1f", "sistema_de_colo_no_femur", [(0, "bloqueado_5p0", COMP50, "bi")]), ("placa_colo_femoral_2f", None, [])):
        R, o, u, sup, reg, fs = assentar(f, pid, 130, 1, .15); e[pid] = [reg]; L, cauda = escolher(sup, 5.6, 6.0, -6.5)
        if not chave: continue
        g = np.radians(femur.COLO["graus"]); px = np.array([-1., 0, 0]); px = px - u * (px @ u); px /= np.linalg.norm(px); ua = u * np.cos(g) + px * np.sin(g); oa = o + R @ (u * cauda + px * femur.COLO["desvio"])
        so = float(np.min((f.ray.intersects_location([oa + R @ ua * 50], [R @ ua])[0] - oa) @ (R @ ua))); La = min(L, int((so - 5) // 5 * 5)); print("   pino", L, "cauda", round(cauda, 1), "| antirrotação", La, "ponta a", round(so - La, 1))
        M[chave] = [dict(peca=pid, matriz_mm=M4(R, o)), no_eixo(R, o, u, cauda, f"pino_colo_femoral_10x{L}", sup, L, px), no_eixo(R, oa, ua, 0, f"parafuso_antirrotacao_colo_6p4x{La}", so, La)] + parafusar(R, o, fs, fu)
    # placas bloqueadas, moldadas na face lateral
    R0, oq = assentar(f, "placa_lamina_95_9f", 95, 9, colo_livre=())[:2]      # a placa-lâmina de 95 graus já segue a anteversão do colo e o meio da diáfise
    mapa = (("placa_femur_proximal_6f", "placa_proximal_no_femur", -26, 156, None, [(0, "bloqueado_canulado_7p3", range(50, 116, 5), "cabeca"), (1, "bloqueado_canulado_7p3", range(50, 116, 5), "cabeca"), (2, "bloqueado_canulado_5p0", range(40, 66, 5), "sub")], 3),
             ("placa_femur_proximal_gancho_6f", "placa_gancho_no_femur", -24, 142, lambda v: (v[:, 0] > -12) & ((v[:, 0] > 5) | (v[:, 2] > -8)), [(0, "bloqueado_canulado_7p3", range(50, 116, 5), "cabeca"), (1, "bloqueado_canulado_5p0", range(30, 51, 5), "sub")], 2))
    for pid, chave, z0, comp, livre, fu, k0 in mapa:
        o = oq + R0[:, 1] * 4 + R0[:, 0] * ((z0 - oq[2]) / R0[2, 0]); pts = [o + R0[:, 0] * k for k in np.linspace(-40, comp + 5, 32)]; ei = eixo(R0, o, pts, 1, 0.0)
        R, o, v = encaixe(e, femur.PECAS, pid, f, NOME, R0, o, ei, (6, 2), [], regiao="02_membro_inferior", livre=livre, raso=5, arco=3, lisa=True, faixa=None if livre is None else (-14, 999)); fs = list(femur.perfilada.furos)
        if livre:
            g = vertices(femur._ganchos(W, 6.0)); w = an._pontos(an.molde(pid), g) @ R.T + o; d = trimesh.proximity.signed_distance(f, w)
            e[pid][0]["ganchos_dentro_do_osso_mm"] = [round(float(d[k & (g[:, 2] < g[k][:, 2].min() + .4)].mean()), 1) for k in (g[:, 1] < 0, g[:, 1] > 0)]; print("   ganchos", e[pid][0]["ganchos_dentro_do_osso_mm"])
        M[chave] = [dict(peca=pid, matriz_mm=M4(R, o))] + parafusar(R, o, fs, fu + [(k0 + i, "bloqueado_5p0", COMP50, "bi") for i in (0, 1, 3, 5)])
    RAIO = {"deslizante_dhs_12p7": 4.0, "lamina_dhs_12p4": 4.0, "pino_colo_femoral_10": 5.0, "antirrotacao_colo_6p4": 3.2, "canulado_7p3": 3.65, "canulado_5p0": 2.5}          # no colo passa a haste, não a rosca, nos parafusos com haste
    for k in ("dhs_no_femur", "dhs_com_lamina_helicoidal", "dhs_com_placa_trocanterica", "dcs_no_femur", "sistema_de_colo_no_femur", "placa_proximal_no_femur", "placa_gancho_no_femur"):
        for i in M[k][1:]:
            r = [v for n, v in RAIO.items() if n in i["peca"]]
            if r and "compressao" not in i["peca"]: i["folga_no_colo_mm"] = no_colo(f, i["matriz_mm"], r[0], int(i["peca"].split("x")[-1])); print("   colo", k, i["peca"], i["folga_no_colo_mm"])
    json.dump(e, open(E, "w", encoding="utf-8"), indent=1, ensure_ascii=False)


if __name__ == "__main__": main()
