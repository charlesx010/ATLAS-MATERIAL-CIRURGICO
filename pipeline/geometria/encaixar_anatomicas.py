"""Molda placas anatômicas ao osso do atlas e monta os parafusos. Rodar depois de encaixar_placas.py.
Uso: python encaixar_anatomicas.py <pasta com radius, ulna, fibula, lunate, scaphoid, capitate, third_metacarpal .npz>
Ordem: mede a superfície -> grava catalogo/moldes.json -> gera a placa web já moldada -> confere folga -> escolhe parafusos."""
import json, math, os, sys
import numpy as np, trimesh
from scipy.optimize import linprog
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import anatomicas as an, placas
from nucleo import QUALIDADE
RAIZ = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))


def osso(pasta, *ns):
    m = []
    for n in ns:
        d = np.load(os.path.join(pasta, n + ".npz")); k = trimesh.Trimesh(d["v"], d["t"]); k.merge_vertices(); m.append(k)
    return trimesh.util.concatenate(m) if len(m) > 1 else m[0]


def quadro(eixo, fora):
    ex = np.array(eixo, float); ex /= np.linalg.norm(ex); ez = np.array(fora, float); ez -= ex * (ez @ ex); ez /= np.linalg.norm(ez)
    return np.c_[ex, np.cross(ez, ex), ez]


def raios(m, R, o, xy, h=45):
    A = o + xy[:, :1] * R[:, 0] + xy[:, 1:] * R[:, 1] + h * R[:, 2]
    L, i, _ = m.ray.intersects_location(A, np.tile(-R[:, 2], (len(A), 1)), multiple_hits=False)
    z = np.full(len(A), np.nan); z[i] = h - (A[i] - L) @ R[:, 2]; return z


def pegada(mn):
    """Pontos da face óssea da placa plana: (x, y) -> altura da face inferior."""
    me = mn.to_mesh(); v = np.asarray(me.vert_properties[:, :3], float); t = me.tri_verts; n = np.cross(v[t[:, 1]] - v[t[:, 0]], v[t[:, 2]] - v[t[:, 0]])
    c = v[t].mean(1); ok = (n[:, 2] < -.75 * np.linalg.norm(n, axis=1)); return c[ok] if ok.sum() > 50 else v


def moldar(m, pid, R, o, graus, gerar_plana, folga=.15, suave=1.0, eixo=None, faixa=None, rigido=None, raso=None, arco=None, raio=None):
    """Ajusta o polinômio por cima do osso: toca sem penetrar e fica o mais perto possível (programação linear)."""
    p = pegada(gerar_plana()); p = p[np.random.default_rng(0).choice(len(p), min(len(p), 900), replace=False)]
    xy = p[:, :2]
    if eixo is not None: C, T = an.linha(dict(eixo=eixo), p[:, 0]); xy = C + np.c_[-T[:, 1], T[:, 0]] * p[:, 1:2]
    if faixa: k = (p[:, 0] >= faixa[0]) & (p[:, 0] <= faixa[1]) & (p[:, 2] > -1) & (np.abs(p[:, 1]) < 9); p, xy = p[k], xy[k]
    z = raios(m, R, o, xy); ok = np.isfinite(z); z = z - p[:, 2]
    x0 = (p[:, 0].min() + p[:, 0].max()) / 2; ex = np.ptp(p[:, 0]) / 2; ey = max(np.ptp(p[:, 1]) / 2, 1); gx, gy = graus
    if raio: ey = np.abs(p[:, 1]).max()                                  # cabeça deslocada: a escala cobre o lado mais largo
    u, v = (p[:, 0] - x0) / ex, p[:, 1] / ey; B = np.stack([u ** i * v ** j for i in range(gx + 1) for j in range(gy + 1)], 1)
    A, h = B[ok], z[ok]; perto = np.ones(len(h), bool)
    if raso:                                                            # bordas que passam do osso não puxam a placa: fora da conta quem está raso mm abaixo do ponto mais alto da mesma seção
        s = p[ok, 0]; perto = np.array([h[i] > h[np.abs(s - s[i]) < 2.5].max() - raso for i in range(len(h))])
    c = A[perto].mean(0); esc = np.array([1e-3 * suave * (i + j) ** 2 for i in range(gx + 1) for j in range(gy + 1)]); k = len(c)
    U, w = np.hstack([-A, A]), -(h + folga)
    if arco:                                                            # curva transversal máxima em mm: evita que a placa se enrole em ossos finos
        j2 = np.array([float(j >= 2) for i in range(gx + 1) for j in range(gy + 1)]); U, w = np.vstack([U, np.r_[j2, j2]]), np.r_[w, arco]
    if raio:                                                            # raio mínimo de curvatura da placa em mm, nas duas direções e na diagonal: evita dobra nos cantos
        D2 = lambda t, n: np.stack([i * (i - 1) * t ** max(i - 2, 0) for i in range(n + 1)], 1); D1 = lambda t, n: np.stack([i * t ** max(i - 1, 0) for i in range(n + 1)], 1); D0 = lambda t, n: np.stack([t ** i for i in range(n + 1)], 1)
        s_ = np.random.default_rng(1).choice(len(u), min(len(u), 700), replace=False); us, vs = u[s_], v[s_]; pr = lambda X, Y: np.einsum("ki,kj->kij", X, Y).reshape(len(us), -1)
        XX, YY, XY = pr(D2(us, gx), D0(vs, gy)) / ex ** 2, pr(D0(us, gx), D2(vs, gy)) / ey ** 2, pr(D1(us, gx), D1(vs, gy)) / (ex * ey)
        for K in (XX, YY, .5 * (XX + YY) + XY, .5 * (XX + YY) - XY): U, w = np.vstack([U, np.hstack([K, -K]), np.hstack([-K, K])]), np.r_[w, np.full(2 * len(K), 1 / raio)]
    r = linprog(np.r_[c + esc, -c + esc], A_ub=U, b_ub=w, bounds=[(0, None)] * (2 * k))
    a = (r.x[:k] - r.x[k:]).reshape(gx + 1, gy + 1); d = json.load(open(an.MOLDES)) if os.path.exists(an.MOLDES) else {}
    d[pid] = dict(x0=round(float(x0), 3), ex=round(float(ex), 3), ey=round(float(ey), 3), a=np.round(a, 4).tolist(), **({"eixo": np.round(eixo, 3).tolist()} if eixo is not None else {}), **({"rigido": rigido} if rigido else {})); json.dump(d, open(an.MOLDES, "w"), indent=1)


def apoiar(m, R, o, b, folga=.15, voltas=4, rolar=.15):
    """Encosta uma peça rígida: altura, inclinação e rolamento que deixam a menor folga média sem entrar no osso."""
    for _ in range(voltas):
        z = raios(m, R, o, b[:, :2], 60); ok = np.isfinite(z); q, z = b[ok], z[ok]; A = np.c_[np.ones(len(q)), q[:, 0], q[:, 1]]
        h, a, r = linprog(A.mean(0), A_ub=-A, b_ub=-(z - q[:, 2] + folga), bounds=[(None, None), (-.12, .12), (-rolar, rolar)]).x
        o = o + R[:, 2] * h; ex = R[:, 0] + a * R[:, 2]; ex /= np.linalg.norm(ex); ez = R[:, 2] - a * R[:, 0] - r * R[:, 1]; ez -= ex * (ez @ ex); ez /= np.linalg.norm(ez); R = np.c_[ex, np.cross(ez, ex), ez]
    return R, o


def conferir(m, v, R, t):
    w = v @ R.T + t; w = w[:: max(1, len(w) // 2500)]; s = trimesh.proximity.signed_distance(m, w); k = np.flatnonzero(s > .3)
    if len(k): s[k] = np.where(m.contains(w[k]), s[k], -np.abs(s[k]))       # o sinal da distância falha em pontos isolados: confirma por raios
    return float(-s.max())


def M4(R, t):
    M = np.eye(4); M[:3, :3], M[:3, 3] = R, t; return M.round(4).tolist()


def parafuso(m, R, t, furo, tipo, comps, modo):
    """modo bi1: sai na primeira cortical oposta (escápula). modo: bi (bicortical, +1 mm) ou sub (para 2 mm antes da cortical oposta)."""
    p, e, _ = furo; o = t + R @ p; d = R @ e; d /= np.linalg.norm(d); L = m.ray.intersects_location([o + d * .01], [-d])[0]
    if not len(L): return None
    s = np.sort((o - L) @ d); s = s[s > 0]; saida = s[-1] if modo == "bi" else s[1] if modo == "bi1" and len(s) > 1 else s[min(1, len(s) - 1)]; ent = s[0]
    c = [k for k in comps if (k >= saida + .3 if modo in ("bi", "bi1") else k <= saida - (6 if modo == "cabeca" else 1.5))]; k = (min(c) if modo in ("bi", "bi1") else max(c)) if c else None
    if k is None: return None
    if isinstance(modo, int): k = modo                                         # para antes dos parafusos da outra placa
    corpo = [o - d * (ent + (min(k, saida) - ent) * f) for f in (.35, .5, .65)]; margem = float(trimesh.proximity.signed_distance(m, corpo).min())
    a = np.cross([0, 1, 0] if abs(d[1]) < .9 else [1, 0, 0], d); a /= np.linalg.norm(a)
    return dict(peca=f"parafuso_{tipo}x{k}", local={"bi": "bicortical", "bi1": "bicortical", "sub": "subcondral", "cabeca": "subcondral", "uni": "unicortical"}.get(modo, "subcondral"), margem_lateral_mm=round(margem, 1), sobra_ponta_mm=round(float(k - saida), 1), matriz_mm=M4(np.c_[a, np.cross(d, a), d], o))

EXT = 15.0                                                               # o punho do atlas está 5 graus fletido: 15 levam a 10 de extensão
GRAU = 1.0


def main():
    pasta = sys.argv[1]; E = os.path.join(RAIZ, "catalogo/encaixes.json"); e = json.load(open(E)); mont = e["_montagens"]; W = QUALIDADE["web"]
    rad, uln, fib = (osso(pasta, n) for n in ("radius", "ulna", "fibula")); zr, zu = rad.bounds[0][2], uln.bounds[0][2]; pares = range(6, 71, 2)
    def centro(m, z): v = m.section([0, 0, 1], [0, 0, z]).vertices; return (v.min(0) + v.max(0)) / 2
    def eixo(m, a, b): z0 = m.bounds[0][2]; d = centro(m, z0 + b) - centro(m, z0 + a); return d / np.linalg.norm(d)
    def fazer(pid, m, nome_osso, regiao, R, o, graus, funcs, plano, suave=1.0):
        d = json.load(open(an.MOLDES)) if os.path.exists(an.MOLDES) else {}; d.pop(pid, None); json.dump(d, open(an.MOLDES, "w"), indent=1)
        g = plano or an.PECAS.get(pid); gerar = lambda: g(W)["placa"][0]
        moldar(m, pid, R, o, graus, gerar, suave=suave); mn = gerar(); v = np.asarray(mn.to_mesh().vert_properties[:, :3], float); mi = conferir(m, v, R, o)
        if mi < .05: o = o + R[:, 2] * (.1 - mi); mi = .1
        b = pegada(mn); q = b @ R.T + o; fo = -trimesh.proximity.signed_distance(m, q[:: max(1, len(q) // 400)])
        e[pid] = [dict(osso=nome_osso, regiao=regiao, matriz_mm=M4(R, o), folga_media_mm=round(float(fo.mean()), 2), folga_max_mm=round(float(fo.max()), 2), folga_min_mm=round(mi, 2))]
        fs = (g.func.furos); it = [x for x in (parafuso(m, R, o, fs[i], t, pares, md) for i, t, md in funcs)]
        print(pid, e[pid][0]["folga_media_mm"], e[pid][0]["folga_max_mm"], round(mi, 2), [(x["peca"].split("_")[-1], x["sobra_ponta_mm"], x["margem_lateral_mm"]) if x else None for x in it], flush=True)
        return [dict(peca=pid, matriz_mm=M4(R, o))] + [x for x in it if x]
    # terço de tubo moldado na fíbula: mesma posição aprovada
    M = np.array(e["placa_terco_tubo_3p5_6f"][0]["matriz_mm"]); pid = "placa_terco_tubo_3p5_6f_fibula"
    it = fazer(pid, fib, "bone.fibula.R", "02_membro_inferior", M[:3, :3], M[:3, 3], (4, 0), [(0, "cortical_3p5", "uni"), (1, "cortical_3p5", "uni")] + [(i, "cortical_3p5", "bi") for i in (3, 4, 5)], placas.PLACAS[pid]); mont["terco_de_tubo_na_fibula"] = it
    er = eixo(rad, 35, 100); c0 = centro(rad, zr + 40); pos = lambda dz: c0 + er * ((zr + dz - c0[2]) / er[2])
    R = quadro(er, [0, -1, 0]); V = [(i, "bloqueado_2p4", "sub") for i in range(5)] + [(i, "bloqueado_2p7", "bi") for i in (6, 7)]
    mont["placa_volar_no_radio"] = fazer("placa_volar_radio_5x3", rad, "bone.radius.R", "01_membro_superior", R, pos(11.5) + R[:, 1] * -.8, (3, 2), V, None)
    for pid, n, h in (("placa_volar_radio_4x3", 4, 2), ("placa_volar_radio_longa_4x8", 4, 7)): fazer(pid, rad, "bone.radius.R", "01_membro_superior", R, pos(11.5) + R[:, 1] * -.8, (4 if h > 3 else 3, 2), [(i, "bloqueado_2p4", "sub") for i in range(n)], None)
    R = quadro(er, [.12, 1, 0]); a = fazer("placa_dorsal_radio_L_3x4", rad, "bone.radius.R", "01_membro_superior", R, pos(8.5) + R[:, 1] * 2.6, (3, 2), [(0, "bloqueado_2p4", "sub"), (1, "bloqueado_2p4", "sub")] + [(i, "bloqueado_2p7", "bi") for i in (4, 6)], None)
    R = quadro(er, [-1, .35, 0]); b = fazer("placa_dorsal_radio_reta_6f", rad, "bone.radius.R", "01_membro_superior", R, pos(7.5), (3, 1), [(0, "bloqueado_2p4", "sub"), (1, "bloqueado_2p4", 10)] + [(i, "bloqueado_2p7", "bi") for i in (3, 5)], None)
    mont["placas_dorsais_no_radio"] = a + b
    R = quadro(er, [0, 1, 0]); mont["placa_dorsal_T_no_radio"] = fazer("placa_dorsal_radio_T_3x3", rad, "bone.radius.R", "01_membro_superior", R, pos(10) + R[:, 1] * 4.5, (3, 2), [(i, "bloqueado_2p4", "sub") for i in range(3)], None)
    eu = eixo(uln, 25, 100); p = centro(uln, zu + 2.5); R = quadro(centro(uln, zu + 45) - p, [1, 0, 0]); o = p - R[:, 0] * 1.2      # os ganchos abraçam o estiloide
    mont["placa_gancho_na_ulna"] = fazer("placa_ulna_distal_gancho", uln, "bone.ulna.R", "01_membro_superior", R, o, (3, 0), [(0, "bloqueado_2p0", "sub"), (1, "bloqueado_2p0", "sub"), (2, "bloqueado_2p0", "sub"), (4, "bloqueado_2p0", "bi"), (6, "bloqueado_2p0", "bi")], None)
    # peças rígidas: apoiam no osso sem moldagem
    def rigida(pid, m, nome_osso, R, o, funcs, rolar=.15):
        g = an.PECAS[pid]; mn = g(W); mn = next(iter(mn.values()))[0]; b = pegada(mn); R, o = apoiar(m, R, o, b[np.random.default_rng(0).permutation(len(b))[:900]], rolar=rolar); v = np.asarray(mn.to_mesh().vert_properties[:, :3], float); mi = conferir(m, v, R, o)
        if mi < .05: o = o + R[:, 2] * (.1 - mi); mi = conferir(m, v, R, o)
        z = raios(m, R, o, b[:, :2], 60); z = (b[:, 2] - z)[np.isfinite(z)]
        e[pid] = [dict(osso=nome_osso, regiao="01_membro_superior", matriz_mm=M4(R, o), folga_media_mm=round(float(z.mean()), 2), folga_max_mm=round(float(z.max()), 2), folga_min_mm=round(mi, 2))]
        fs = getattr(g, "func", g).furos; fs = [f if len(f) == 3 else (np.array(f[:3]), np.array([0, 0, 1.0]), "") for f in fs]; it = [parafuso(m, R, o, fs[i], t, pares, md) for i, t, md in funcs]
        print(pid, e[pid][0]["folga_media_mm"], e[pid][0]["folga_max_mm"], round(mi, 2), [(x["peca"].split("_")[-1], x["sobra_ponta_mm"], x["margem_lateral_mm"]) if x else None for x in it], flush=True)
        return [dict(peca=pid, matriz_mm=M4(R, o))] + [x for x in it if x]
    mao = osso(pasta, "radius", "lunate", "scaphoid", "capitate", "trapezoid", "hamate", "triquetrum", "second_metacarpal", "third_metacarpal", "fourth_metacarpal"); mc = {n: osso(pasta, n + "_metacarpal") for n in ("second", "third")}
    def punho(pid, xm, alvo, funcs, chave, dedo):
        """xm: posição no eixo da placa que fica sobre o meio do metacarpo; alvo: altura do centro do rádio usada na direção."""
        cm = centro(mc[dedo], mc[dedo].bounds[0][2] + 33); ex = centro(rad, zr + alvo) - cm; R = quadro(ex, [0, 1, 0]); mont[chave] = rigida(pid, mao, "bone.radius.R", R, cm - R[:, 0] * xm, funcs, .02)
    punho("placa_ponte_punho_171", -53, 75, [(i, "cortical_2p7", "bi") for i in (0, 2, 3)] + [(i, "cortical_3p5", "bi") for i in (7, 9, 10)], "placa_ponte_no_punho", "third")
    A9 = [(i, "cortical_3p5", "bi") for i in (0, 1, 2, 3)] + [(i, "bloqueado_2p7", "bi") for i in (4, 5, 6, 7)] + [(8, "bloqueado_2p7", "sub")]
    # pose de cena: punho em 10 graus de extensão, rotação dividida: metade na radiocarpal e metade na mediocarpal. O atlas não muda.
    def gira(c, graus):
        M = trimesh.transformations.rotation_matrix(math.radians(graus), np.cross([0, 1, 0], er), c); return M
    lun, cap = osso(pasta, "lunate"), osso(pasta, "capitate"); c1 = np.r_[lun.centroid[:2], lun.bounds[1][2]]; c2 = np.r_[cap.centroid[:2], cap.bounds[1][2]]
    A = gira(c1, EXT / 2); D = A @ gira(c2, EXT / 2); prox = ("scaphoid", "lunate", "triquetrum", "pisiform")
    e.setdefault("_poses", {})["punho_em_extensao"] = [dict(ossos=list(prox), matriz_mm=A.round(5).tolist()), dict(ossos=["trapezium", "trapezoid", "capitate", "hamate", "metacarpal", "phalanx"], matriz_mm=D.round(5).tolist())]
    def posto(n): m = osso(pasta, n); m.apply_transform(A if n in prox else D); return m
    mao = trimesh.util.concatenate([rad] + [posto(n) for n in ("lunate", "scaphoid", "capitate", "trapezoid", "hamate", "triquetrum", "second_metacarpal", "third_metacarpal", "fourth_metacarpal")]); mc["third"] = posto("third_metacarpal")
    cm = centro(mc["third"], mc["third"].bounds[0][2] + 33); R = quadro(centro(rad, zr + 75) - [4, 0, 0] - cm, [0, 1, 0])
    for n, x, itens, chave in (("padrao", -40.5, [i for i in A9 if i[0] != 3], "artrodese_do_punho"), ("curta", -32, [], None)):
        it = fazer(f"placa_artrodese_punho_{n}", mao, "bone.radius.R", "01_membro_superior", R, cm - R[:, 0] * x, (4, 0), itens, None, suave=GRAU)
        if chave: mont[chave] = it
    R = quadro(eu, [0, -1, 0]); c0 = centro(uln, zu + 62)
    mont["encurtamento_da_ulna"] = rigida("placa_encurtamento_ulna_6f", uln, "bone.ulna.R", R, c0, [(i, "bloqueado_2p7", "bi") for i in (0, 1, 4, 5)])
    json.dump(e, open(E, "w"), indent=1, ensure_ascii=False)


if __name__ == "__main__":
    main()
