"""Monta a artroplastia de quadril (lote 18) no fêmur com canal e na bacia do atlas. Rodar depois de ossos.py e posicoes.py.
Uso: python encaixar_quadril.py <pasta npz> [ajustar]   ("ajustar" refaz a busca da posição das hastes; sem ele, usa a já gravada em `_artroplastia`)
Regra: o centro da prótese fica no centro da cabeça do fêmur do atlas. A haste é posta no canal; o fêmur inteiro é levado até ela encaixar na copa (pose só na cena)."""
import json, os, sys
import numpy as np, trimesh
from scipy.optimize import minimize
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import quadril_artro as qa
from encaixar_anatomicas import RAIZ, osso
from nucleo import QUALIDADE
W = QUALIDADE["web"]; E = os.path.join(RAIZ, "catalogo/encaixes.json"); C = np.array([-1.227, .091, 1.877])                      # centro da cabeça do fêmur do atlas (esfera ajustada, raio 24,0)
un = lambda v: np.asarray(v, float) / np.linalg.norm(v)
def malha(m): g = m.to_mesh(); return trimesh.Trimesh(np.asarray(g.vert_properties[:, :3], float), np.asarray(g.tri_verts))
def M4(R, t): M = np.eye(4); M[:3, :3], M[:3, 3] = R, t; return M
def por(M, p): return np.asarray(p) @ M[:3, :3].T + M[:3, 3]
lista = lambda M: np.asarray(M).round(4).tolist()
sd = trimesh.proximity.signed_distance                                     # positivo dentro


def canal():
    z = np.load(f"{RAIZ}/build/ossos/femur/cortical.npz", allow_pickle=True); n = int(z["externa"]); V, T = z["v"].astype(float), z["t"]; return trimesh.Trimesh(V, T[:n]), trimesh.Trimesh(V, T[n:][:, ::-1])


def quadro_haste(p, desvio):
    """p: inclinações do eixo (x/z e y/z) e giro em graus. desvio: centro da cabeça no quadro da haste; ele cai sempre em C."""
    ez = un([p[0], p[1], 1]); g = np.radians(p[2]); ex = np.array([np.cos(g), np.sin(g), 0]); ex = un(ex - ez * (ex @ ez)); R = np.c_[ex, np.cross(ez, ex), ez]; return R, C - R @ desvio


def ajustar(I, pid, ang, k, partes=("haste", "corpo", "protese")):
    """Procura a inclinação e o giro em que a haste menos invade a cortical, com a cabeça no centro anatômico."""
    d = qa.PECAS[pid](W); v = np.vstack([malha(d[x][0]).sample(500, seed=1) for x in partes if x in d]); v = v[v[:, 2] < -qa.VERT - 4]; neck = qa.no_colo(ang, k)[:3, 3]; m = None
    def custo(p): R, o = quadro_haste(p, neck); f = np.clip(.15 - sd(I, v @ R.T + o), 0, None); return (f ** 2).mean() * 60 + f.max() * 2
    for g in (-28, -16):
        p0 = np.array([-.035, .06, g]); r = minimize(custo, p0, method="Nelder-Mead", options=dict(maxiter=140, initial_simplex=np.vstack([p0, *(p0 + np.diag([.03, .03, 9]))]))); m = r if m is None or r.fun < m.fun else m
    R, o = quadro_haste(m.x, neck); s = sd(I, v @ R.T + o); dist = s[v[:, 2] < -60].min(); return R, o, dict(invade_cortical_mm=round(float(max(0, -s.min())), 2), giro_graus=round(float(-m.x[2]), 1), colo_mm=k)


# peça: (ângulo do colo, comprimento de colo da cabeça)
HASTES = {"haste_nao_cimentada_11": (133.0, 0.0), "haste_nao_cimentada_colar_11": (133.0, 0.0), "haste_cimentada_polida_37": (126.0, -3.0), "haste_revisao_modular_16x170": (133.0, 0.0), "protese_moore_48": (133.0, 0.0), "protese_thompson_48": (130.0, 0.0)}
INCLINACAO, ANTEVERSAO = 45.0, 20.0                                        # alvo da copa, no plano coronal do atlas


def quadro_copa():
    i, v = np.radians(INCLINACAO), np.radians(ANTEVERSAO); P = np.array([np.sin(i) * np.cos(v), np.sin(v), np.cos(i) * np.cos(v)]); a = np.array([0, .45, 1.0]); ex = un(a - P * (a @ P)); return np.c_[ex, np.cross(P, ex), P]


def mover(M, v): N = np.array(M, float); N[:3, 3] += N[:3, :3] @ np.asarray(v, float); return N
def girar_x(M): return np.asarray(M) @ np.diag([1, -1, -1, 1.0])


def main():
    Hb = osso(sys.argv[1], "hip_bone"); Fe, I = canal(); e = json.load(open(E, encoding="utf-8")); mont = e["_montagens"]; A = e.setdefault("_artroplastia", {}); guard = A.get("hastes", {})
    if "ajustar" in sys.argv or set(HASTES) - set(guard):
        guard = {}
        for h, (ang, k) in HASTES.items(): R, o, inf = ajustar(I, h, ang, k); guard[h] = dict(matriz_mm=lista(M4(R, o)), **inf); print(h, inf, flush=True)
    A.clear(); A["hastes"] = guard; A["centro_mm"] = C.tolist(); Rc = quadro_copa(); MC = M4(Rc, C); P = Rc[:, 2]; A["copa"] = dict(matriz_mm=lista(MC), inclinacao_graus=INCLINACAO, anteversao_graus=ANTEVERSAO)
    item = lambda pid, M, **k: dict(peca=pid, matriz_mm=lista(M), **k); MH = {h: np.array(g["matriz_mm"]) for h, g in guard.items()}; nc, co, ci, rv, mo, th = HASTES
    def cabeca(h, pid): return item(pid, MH[h] @ qa.no_colo(*HASTES[h]))
    def raio_osso(o, d, m=None): L = (m or Hb).ray.intersects_location([o], [d])[0]; return np.sort((L - o) @ d)
    def parafuso(M, **k):
        """Comprimento: o maior que fica 2 mm antes da saída do osso, até 40 mm."""
        o, d = M[:3, 3], -M[:3, 2]; s = raio_osso(o + d * 1.0, d) + 1; s = s[s > 3.0]
        if not len(s): return None
        sai = s[-1] if len(s) % 2 == 0 and len(s) < 3 else s[1] if len(s) > 1 and s[0] < 12 else s[0]; c = [x for x in (15, 20, 25, 30, 35, 40) if x <= sai - 2]
        return item(f"parafuso_acetabular_6p5x{max(c)}", M, saida_mm=round(float(sai), 1), **k) if c else None
    def furo_copa(d, t, g): u = Rc @ qa.radial(t, g); r0 = qa.INS[d] + .1; a = un(np.cross([0, 0, 1.0], u)); return M4(np.c_[np.cross(a, -u), a, -u], C + u * (r0 + .15))
    trauma_obter = lambda pid: qa.PECAS[pid]
    sol = {}
    def solido(pid, M): sol.setdefault(pid, qa.soma(x[0] for x in trauma_obter(pid)(W).values())); return sol[pid].transform(np.asarray(M)[:3])
    def sem_cruzar(L):
        """Encurta o parafuso que cruza um anterior, de 5 em 5 mm; sai da lista se nem o de 15 mm couber."""
        out = []
        for x in L:
            c = int(x["peca"].split("x")[-1]) if x else 0
            while x and c >= 15:
                x = dict(x, peca=f"parafuso_acetabular_6p5x{c}"); m = solido(x["peca"], x["matriz_mm"])
                if all((m ^ solido(y["peca"], y["matriz_mm"])).volume() < .05 and m.min_gap(solido(y["peca"], y["matriz_mm"]), 3) >= .5 for y in out): out.append(x); break
                c -= 5
        return out
    def melhores(d, furos, n, fora=None):
        furos = [f for f in furos if seguro(f[1])]; v = [(x["saida_mm"], x, f) for f in furos for x in [parafuso(furo_copa(d, *f))] if x]; v.sort(key=lambda k: -k[0]); print("  parafusos da copa", [(f, s) for s, _, f in v]); v = [x for _, x, _ in v if fora is None or (solido(x['peca'], x['matriz_mm']) ^ solido(*fora)).volume() < .5]; return sem_cruzar(v)[:n]
    v = Hb.vertices; eias = v[v[:, 2] > 60][v[v[:, 2] > 60][:, 1].argmin()]; l = (eias - C) @ Rc; f_eias = float(np.degrees(np.arctan2(l[1], l[0]))); A["copa"]["linha_eias_graus"] = round(f_eias, 1); print("linha da EIAS em", round(f_eias), "graus")
    seguro = lambda f: f_eias - 180 < (f + 180) % 360 - 180 < f_eias            # só a metade posterior à linha EIAS-centro (quadrantes posteriores)
    par = melhores(54, qa.FUROS["limitado"], 2); copa = lambda pid: item(pid, MC)
    # cobertura óssea: fração da calota que fica a menos de 1,5 mm do osso fresado
    u = np.random.default_rng(0).normal(size=(3000, 3)); u /= np.linalg.norm(u, axis=1)[:, None]; u = u[u[:, 2] > 0] @ Rc.T; d = np.array([(s[0] if len(s := raio_osso(C, k)) else 99) for k in u]); A["copa"]["cobertura"] = round(float((d < 28.5).mean()), 2); parede = np.array([(raio_osso(C, k)[-1] if x < 90 else 99) for k, x in zip(u, d)]); A["copa"]["parede_restante_mm"] = round(float(parede.min() - 27), 1); print("copa 54:", A["copa"])
    fresa = lambda r: dict(raio_mm=r, centro_mm=C.tolist(), eixo=P.round(5).tolist())
    def corte(h, d=None):
        """Contorno XZ do que sai do fêmur (colo e cabeça), no quadro da haste: plano do colo e degrau vertical junto ao trocanter."""
        V = qa.VERT
        if h in (nc, co): off, w = qa.NC[11][0], 11; xm = -off + w / 2 + 2.6 + 13; z = -V; t = 47
        elif h == ci: off, w, _ = qa.CIM[37]; xm = -off + w / 2 + 3; z = -V; t = 45
        elif h == rv: off = 36; xm = -off + 17; z = -V - 8; t = 47
        else: n = qa.no_colo(HASTES[h][0]); q = n @ np.array([0, 0, -36.0 - 3.2 if h == th else -33.0 - 3.2, 1]); t = 180 - HASTES[h][0]; xm, z = q[0], q[2]; off = qa.UNI
        k = np.tan(np.radians(t)); xl = -off - (1 if h in (mo, th) else 6); return [[xm + 45, z - 45 * k], [xl, z + (xm - xl) * k], [xl, z + 120], [xm + 45, z + 120]]
    def prep(nome, h=None, r=None, cav=()): A[nome] = dict(**({"corte": dict(matriz_mm=lista(MH[h]), contorno_xz_mm=np.round(corte(h), 3).tolist())} if h else {}), **({"fresa": fresa(r)} if r else {}), cavidade=[dict(peca=x["peca"], matriz_mm=x["matriz_mm"]) for x in cav])
    def gravar(nome, L, h=None, r=None, cav=None): mont[nome] = [x for x in L if x]; prep(nome, h, r, cav if cav is not None else [x for x in mont[nome] if x["peca"].startswith(("haste_", "manto_cimento_haste", "restritor", "protese"))]); print(nome, [x["peca"] for x in mont[nome]])
    for k in [k for k in mont if k.startswith("quadril_artro_")]: del mont[k]
    # ------------------------------------------------------------ cimento da haste: no molde do canal
    M = MH[ci]; Mi = np.linalg.inv(M); ca = trimesh.Trimesh(por(Mi, I.vertices), I.faces); sec = []; off, w0, h0 = qa.CIM[37]
    for z in np.linspace(-198.0, -22.0, 60):
        v = ca.section([0, 0, 1], [0, 0, z]).vertices; lo, hi = v.min(0), v.max(0); c = qa.corpo_polido(W, 37) ^ qa.Manifold.cube([300, 300, 1.0], True).translate([0, 0, max(z, -181)]); b = c.bounding_box(); L = []
        for i, f in ((0, 4.5), (1, 4.0)): a0, a1 = max(lo[i] + .5, b[i] - f), min(hi[i] - .5, b[i + 3] + f); L += [(a0 + a1) / 2, (a1 - a0) / 2]
        sec.append([z, L[0], L[2], L[1], L[3]])
    from scipy.ndimage import gaussian_filter1d
    sec = np.array(sec); sec[:, 1:] = gaussian_filter1d(sec[:, 1:], 2.0, axis=0, mode="nearest"); md = json.load(open(qa.MOLDES, encoding="utf-8")); md["manto_cimento_haste_37"] = dict(secoes=sec.round(3).tolist(), topo=-22.0); json.dump(md, open(qa.MOLDES, "w", encoding="utf-8"), indent=1)
    v = ca.section([0, 0, 1], [0, 0, -206.0]).vertices; c = (v.min(0) + v.max(0)) / 2; dr = float(np.ptp(v, axis=0)[:2].mean()); tam = min((12, 14, 16), key=lambda k: abs(k - dr)); print("canal no restritor", round(dr, 1), "->", tam); rest = item(f"restritor_cimento_{tam}", mover(M, [c[0], c[1], -198.2])); cimento = [item("manto_cimento_haste_37", M), rest]
    # ------------------------------------------------------------ gaiola e anel
    H = trimesh.Trimesh(por(np.linalg.inv(MC), Hb.vertices), Hb.faces); loc = lambda o, d: (lambda s: s[0] if len(s) else np.nan)(np.sort((H.ray.intersects_location([o], [d])[0] - o) @ np.asarray(d, float)))
    from scipy.ndimage import maximum_filter
    def suav(G, s): G = np.where(np.isfinite(G), G, np.nanmedian(G)); return gaussian_filter1d(gaussian_filter1d(maximum_filter(G, 3, mode="nearest"), s, axis=0, mode="nearest"), s, axis=1, mode="nearest")
    zs, ys = np.linspace(7, 52, 10), np.linspace(-15, 15, 7); lg = np.sqrt(1 - np.clip((zs - 34) / 20, 0, 1) ** 2); X = suav(np.array([[90 - loc([90.0, y * k, z], [-1, 0, 0]) for y in ys] for z, k in zip(zs, lg)]), 1.2) + .35; borda = np.array([[[24.3 * np.cos(a := np.arcsin(y / 26)), 24.3 * np.sin(a), zz] for y in ys] for zz in (-1.2, 1.8)]); borda[1, :, 0] += 1.5
    G1 = np.concatenate([borda, np.stack([X, lg[:, None] * ys[None], np.tile(zs[:, None], (1, 7))], -1)]); g0 = np.radians(float(np.degrees(np.arctan2(*(H.vertices[Hb.vertices[:, 2] < -45].mean(0)[[1, 0]]))))); u_, w_ = np.array([np.cos(g0), np.sin(g0), 0]), np.array([-np.sin(g0), np.cos(g0), 0])
    # aba do ísquio: lâmina que entra no osso, no meio da espessura, sem parafuso
    def meio(a, r, w):
        o = np.array([np.cos(a), np.sin(a), 0]) * r + np.array([-np.sin(a), np.cos(a), 0]) * w + [0, 0, -80.0]; s = np.sort((H.ray.intersects_location([o], [[0, 0, 1.0]])[0] - o)[:, 2]) - 80; return (s[0], s[1]) if len(s) > 1 else (0.0, 0.0)
    rs, ws = np.linspace(34, 54, 6), np.linspace(-7, 7, 5); mi = {(x, r, w): meio(g0 + np.radians(x), r, w) for x in range(0, 60, 4) for r in rs for w in (-7, 0, 7)}
    def margem(x, a, b): return min(min(z - l, h - z - 2.4) for r in rs for z in [a + (b - a) * (r - 22) / 32] for w in (-7, 0, 7) for l, h in [mi[x, r, w]])
    gx, za, zb = max(((x, a, b) for x in range(0, 60, 4) for a in range(1, 15) for b in range(-6, 16)), key=lambda k: margem(*k)); gi = g0 + np.radians(gx); u_, w_ = np.array([np.cos(gi), np.sin(gi), 0]), np.array([-np.sin(gi), np.cos(gi), 0])   # lâmina reta, do lado da calota até o meio do osso
    ra = np.sqrt(24.3 ** 2 - za ** 2); rr = np.linspace(ra, 54, 11); lp = np.sqrt(1 - np.clip((rr - 45) / 12, 0, 1) ** 2); G2 = np.array([[u_ * (r - (ra - np.sqrt(ra ** 2 - w * w) if i == 0 else 0)) + w_ * w * k + [0, 0, za + (zb - za) * (r - 22) / 32] for w in ws] for i, (r, k) in enumerate(zip(rr, lp))])
    print("  aba do ísquio: ângulo", gx, "altura", za, zb, "folga mínima até a superfície do osso", round(float(margem(gx, za, zb)), 1))
    def livrar(G, d):
        """Empurra cada ponto da aba (e o meio de cada malha) até ficar 0,3 mm fora do osso."""
        G = G.copy()
        for _ in range(12):
            K = trimesh.Trimesh(H.vertices, H.faces); f = np.clip(.3 + sd(K, G[2:].reshape(-1, 3)), 0, None).reshape(G[2:].shape[:2]); m = (G[2:-1, :-1] + G[3:, :-1] + G[2:-1, 1:] + G[3:, 1:]) / 4; fm = np.clip(.3 + sd(K, m.reshape(-1, 3)), 0, None).reshape(m.shape[:2])
            if max(f.max(), fm.max()) < .05: break
            f[:-1, :-1] = np.maximum(f[:-1, :-1], fm); f[1:, 1:] = np.maximum(f[1:, 1:], fm); f[1:, :-1] = np.maximum(f[1:, :-1], fm); f[:-1, 1:] = np.maximum(f[:-1, 1:], fm); G[2:] += f[..., None] * np.asarray(d)
        print("  aba da gaiola: sobra dentro do osso", round(float(max(f.max(), fm.max())), 2)); return G
    G1 = livrar(G1, [1.0, 0, 0])
    def normal(G, i, j): return un(np.cross(G[i + 1, j] - G[i - 1, j], G[i, j + 1] - G[i, j - 1]))
    f1 = []
    for i, j in ((4, 1), (4, 5), (7, 1), (7, 3), (7, 5), (10, 3)): n = normal(G1, i, j); n = n if n[0] > 0 else -n; f1.append((G1[i, j], n))
    f2 = []
    md["gaiola_antiprotrusao_50"] = dict(r=25.0, abas=[dict(grade=G.round(3).tolist(), fora=s, furos=[[p.round(3).tolist(), n.round(4).tolist()] for p, n in f]) for G, f, s in ((G1, f1, [1, 0, 0]), (G2, f2, [0, 0, -1]))]); json.dump(md, open(qa.MOLDES, "w", encoding="utf-8"), indent=1)
    def em_furo(p, n, alt): n = Rc @ un(n); a = un(np.cross([.3, .5, .8], n)); return M4(np.c_[np.cross(a, n), a, n], por(MC, [p])[0] + n * alt)
    pg = [parafuso(em_furo(p, n, 3.4)) for p, n in f1 + f2]; print("  parafusos da gaiola", [(x and (x["peca"], x["saida_mm"])) for x in pg])
    GA = np.radians(-14.0); MA = MC @ np.array([[np.cos(GA), -np.sin(GA), 0, 0], [np.sin(GA), np.cos(GA), 0, 0], [0, 0, 1, 0], [0, 0, 0, 1.0]]); pa = []   # aba girada 14 graus para trás: a ponta anterior não entra no ilíaco
    for g in np.array(qa.ABA) - 14.0: Rz = np.array([[np.cos(np.radians(g)), -np.sin(np.radians(g)), 0], [np.sin(np.radians(g)), np.cos(np.radians(g)), 0], [0, 0, 1]]); t = np.radians(35); n = Rz @ np.array([np.sin(t), 0, -np.cos(t)]); pa.append(parafuso(em_furo(Rz @ np.array([33.2, 0, 4.3]), n, 1.8)))
    print("  parafusos do anel", [(x and (x["peca"], x["saida_mm"])) for x in pa])
    # ------------------------------------------------------------ montagens
    gravar("quadril_artro_nao_cimentada", [copa("copa_nao_cimentada_54"), *par, copa("inserto_polietileno_54x36"), cabeca(nc, "cabeca_ceramica_36"), item(nc, MH[nc])], nc, 27)
    gravar("quadril_artro_com_colar", [copa("copa_nao_cimentada_54"), *par, copa("inserto_rebordo_54x32"), cabeca(co, "cabeca_metalica_32"), item(co, MH[co])], co, 27)
    gravar("quadril_artro_cimentada", [copa("acetabulo_cimentado_48x28"), copa("manto_cimento_acetabulo_48x54"), cabeca(ci, "cabeca_metalica_28_m3"), item(ci, M), *cimento], ci, 27)
    gravar("quadril_artro_bipolar", [item("cabeca_bipolar_48", MC), cabeca(ci, "cabeca_metalica_28_m3"), item(ci, M), *cimento], ci)
    gravar("quadril_artro_thompson", [item(th, MH[th])], th); gravar("quadril_artro_moore", [item(mo, MH[mo])], mo)
    gravar("quadril_artro_dupla_mobilidade", [copa("copa_dupla_mobilidade_53"), copa("inserto_movel_53x28"), cabeca(co, "cabeca_metalica_28"), item(co, MH[co])], co, 26.5)
    gravar("quadril_artro_revisao", [copa("copa_multifuros_54"), *melhores(54, qa.FUROS["multi"], 4), copa("inserto_polietileno_54x36"), cabeca(rv, "cabeca_metalica_36"), item(rv, MH[rv])], rv, 27)
    gravar("quadril_artro_anel_de_reforco", [item("anel_de_reforco_54", MA), *sem_cruzar(pa), copa("acetabulo_cimentado_44x28"), copa("manto_cimento_acetabulo_44x50")], None, 27)
    gravar("quadril_artro_gaiola", [copa("gaiola_antiprotrusao_50"), *sem_cruzar(pg), copa("acetabulo_cimentado_40x28"), copa("manto_cimento_acetabulo_40x45")], None, 25, [copa("gaiola_antiprotrusao_50")])
    cu = item("cunha_acetabular_54x15", MC); gravar("quadril_artro_cunha", [copa("copa_multifuros_54"), cu, *melhores(54, [f for f in qa.FUROS["multi"] if f != (74, 0)], 2, ("cunha_acetabular_54x15", MC)), copa("inserto_polietileno_54x36")], None, 27, [cu])
    # ------------------------------------------------------------ passos
    Mn = MH[nc]; pino = mover(Mn, [-qa.NC[11][0] + 2, 0, -qa.VERT + 7]); nk = (Mn @ qa.no_colo(133.0))[:3, 2]; a = un(np.cross([0, 1.0, 0], -nk)); rp = [copa("copa_nao_cimentada_54"), *par, copa("inserto_polietileno_54x36")]
    gravar("quadril_artro_passo_1_retirar_a_cabeca", [item("saca_cabeca_femoral", M4(np.c_[a, np.cross(-nk, a), -nk], C + nk * 4), no_osso_mm=round(4 + 20.0, 1))], nc)
    gravar("quadril_artro_passo_2_fresar", [item("fresa_acetabular_54", MC), item("cabo_de_fresa_acetabular", mover(girar_x(MC), [0, 0, -4.2]))], nc, 27)
    gravar("quadril_artro_passo_3_impactar_a_copa", [rp[0], item("impactor_de_acetabulo_54", MC)], nc, 27)
    gravar("quadril_artro_passo_4_inserto", rp, nc, 27); raspa = item("raspa_femoral_11", Mn)
    gravar("quadril_artro_passo_5_raspar", [raspa, item("cabo_de_raspa", pino)], nc, None, [raspa])
    gravar("quadril_artro_passo_6_provas", [raspa, item("prova_colo_11", Mn), cabeca(nc, "prova_cabeca_36"), *rp[:-1], copa("prova_inserto_54x36")], nc, 27, [raspa])
    gravar("quadril_artro_passo_7_impactar_a_cabeca", [item(nc, Mn), cabeca(nc, "cabeca_ceramica_36"), item("impactor_de_cabeca", mover(Mn @ qa.no_colo(133.0), [0, 0, 13.45]))], nc)
    gravar("quadril_artro_passo_8_cimentar", [rest, item("pistola_de_cimento", mover(M, [c[0], c[1], -190.0]))], ci, None, [item(ci, M), *cimento])
    json.dump(e, open(E, "w", encoding="utf-8"), indent=1, ensure_ascii=False)


if __name__ == "__main__": main()
