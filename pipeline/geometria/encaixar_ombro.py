"""Molda e monta as placas de clavícula, escápula e tubérculo maior. Rodar depois de encaixar_anatomicas.py.
Uso: python encaixar_ombro.py <pasta com clavicle, scapula, humerus .npz>"""
import functools, json, os, sys
import numpy as np, trimesh
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import anatomicas as an, ombro
from encaixar_anatomicas import RAIZ, M4, conferir, moldar, osso, parafuso, pegada, quadro
from nucleo import QUALIDADE
W, PARES = QUALIDADE["web"], range(8, 71, 2)


def eixo(R, o, pts, grau, x0, margem=25):
    """Linha central suave por pontos do osso: [s, x, y] com s = 0 em x = x0 (coordenadas do quadro R, o)."""
    q = (np.asarray(pts) - o) @ R; k = np.polynomial.Polynomial.fit(q[:, 0], q[:, 1], grau); a, b = q[:, 0].min(), q[:, 0].max(); X = np.linspace(a - margem, b + margem, 1500); d = k.deriv()
    Y = np.where(X < a, k(a) + d(a) * (X - a), np.where(X > b, k(b) + d(b) * (X - b), k(X))); s = np.r_[0, np.cumsum(np.hypot(np.diff(X), np.diff(Y)))]; s -= np.interp(x0, X, s); i = np.linspace(0, len(X) - 1, 160).astype(int)
    return np.c_[s, X, Y][i]


def secao(m, n, p):
    s = m.section(n, p); return None if s is None else s.vertices


def encaixe(e, pecas, pid, m, nome, R, o, ei, graus, funcs, chave=None, faixa=None, rigido=None, lisa=False, raso=None, arco=None, pares=PARES, livre=None, regiao="01_membro_superior", raio=None):
    """lisa: o molde é calculado sem os furos, e não muda quando a inclinação deles muda."""
    d = json.load(open(an.MOLDES)); d.pop(pid, None); json.dump(d, open(an.MOLDES, "w"), indent=1)
    g = pecas[pid]; gerar = lambda: g(W)["placa"][0]; plana = pegada(gerar()); moldar(m, pid, R, o, graus, (lambda: g.func(W, **{**g.keywords, "furos": []})["placa"][0].refine_to_length(2.0)) if lisa else gerar, eixo=ei, faixa=faixa, rigido=rigido, raso=raso, arco=arco, raio=raio)
    mn = gerar(); v = np.asarray(mn.to_mesh().vert_properties[:, :3], float); fs = g.func.furos; mi = conferir(m, v if livre is None else v[livre(v)] if callable(livre) else v[(v[:, 0] > livre[0]) & (v[:, 0] < livre[1])], R, o)   # livre: fora dessa faixa de x (ganchos, lâmina) a peça pode entrar no osso
    if mi < .05: o = o + R[:, 2] * (.1 - mi); mi = .1
    b = plana if faixa is None else plana[(plana[:, 0] >= faixa[0]) & (plana[:, 2] > -1)]; b = an._pontos(an.molde(pid), b); fo = -trimesh.proximity.signed_distance(m, (b @ R.T + o)[:: max(1, len(b) // 400)])
    e[pid] = [dict(osso=nome, regiao=regiao, matriz_mm=M4(R, o), folga_media_mm=round(float(fo.mean()), 2), folga_max_mm=round(float(fo.max()), 2), folga_min_mm=round(mi, 2))]
    it = [parafuso(m, R, o, fs[i], t, pares, md) for i, t, md in funcs]
    print(pid, e[pid][0]["folga_media_mm"], e[pid][0]["folga_max_mm"], round(mi, 2), [(x["peca"].split("_")[-1], x["sobra_ponta_mm"], x["margem_lateral_mm"]) if x else None for x in it], flush=True)
    if chave: e["_montagens"][chave] = [dict(peca=pid, matriz_mm=M4(R, o))] + [x for x in it if x]
    return R, o, v


def main():
    pasta = sys.argv[1]; E = os.path.join(RAIZ, "catalogo/encaixes.json"); e = json.load(open(E, encoding="utf-8"))
    cla, esc, ume = (osso(pasta, n) for n in ("clavicle", "scapula", "humerus"))

    fazer = functools.partial(encaixe, e, ombro.PECAS)

    # clavícula: x de lateral para medial, z para cima
    R = quadro([1, -.5, 0], [0, 0, 1]); o = np.array([12.3, 8, 36.0]); q = (cla.vertices - o) @ R; a, b = q[:, 0].min(), q[:, 0].max(); pts = []
    for x in np.linspace(a + 5, b - 8, 40):
        v = secao(cla, R[:, 0], o + R[:, 0] * x); w = (v - o) @ R; pts.append(o + R @ [x, (w[:, 1].min() + w[:, 1].max()) / 2, 0])
    L = b - a; B35, B27, C27 = "bloqueado_3p5", "bloqueado_2p7", "cortical_2p7"
    for n in (6, 7, 8):
        fazer(f"placa_clavicula_superior_{n}f", cla, "bone.clavicle.R", R, o, eixo(R, o, pts, 6, a + .50 * L), (5, 2), [(i, B35, "bi") for i in (0, 1, 2, n - 3, n - 2, n - 1)] if n == 7 else [], "placa_superior_na_clavicula" if n == 7 else None)
    for n in (5, 3):
        fazer(f"placa_clavicula_lateral_{n}f", cla, "bone.clavicle.R", R, o, eixo(R, o, pts, 6, a + 6.5), (4, 2), [(i, B27, "bi") for i in range(6)] + [(6 + i, B35, "bi") for i in (1, 2, 4)] if n == 5 else [], "placa_lateral_na_clavicula" if n == 5 else None)
    for p in (12, 15, 18):
        Rg, og, v = fazer(f"placa_gancho_clavicula_{p}", cla, "bone.clavicle.R", R, o, eixo(R, o, pts, 6, a + 1.0), (4, 2), [(i, B35, "bi") for i in (0, 1, 2, 3, 4)], "placa_gancho_na_clavicula" if p == 18 else None, faixa=(3, 99), rigido=[7.5, 4.0, 10.0])
        w = v @ Rg.T + og; d = -trimesh.proximity.signed_distance(esc, w[v[:, 2] < v[:, 2].min() + 5]); h = w[(v[:, 2] < v[:, 2].min() + 5) & (v[:, 0] < v[:, 0].min() + 14)]
        L_, _, _ = esc.ray.intersects_location(h - [0, 0, 20], np.tile([0, 0, 1.0], (len(h), 1)), multiple_hits=False); print("   gancho", p, "distância à escápula", d.min().round(2), "| pontas", h.mean(0).round(1), "| face inferior do acrômio z", L_[:, 2].min().round(1) if len(L_) else None, "| topo do gancho", h[:, 2].max().round(1))

    # escápula: x para cima, y para medial, z para posterior
    R = quadro([0, 0, 1], [-.72, .69, 0]); o = np.array([50, 35, -50.0])
    def borda(zs, lado, dentro):
        r = []
        for z in zs:
            w = (secao(esc, [0, 0, 1], [0, 0, z]) - o) @ R; y = w[:, 1].min() + dentro if lado == "lat" else w[:, 1].max() - dentro; r.append(o + R @ [z - o[2], y, 0])
        return r
    fazer("placa_escapula_borda_lateral_10f", esc, "bone.scapula.R", R, o, eixo(R, o, borda(np.linspace(-112, -18, 30), "lat", 6.0), 4, -65 - o[2]), (5, 1), [(i, B27 if i % 3 else C27, "bi1") for i in (0, 1, 2, 4, 7, 8, 9)], "placa_lateral_na_escapula")
    fazer("placa_escapula_borda_medial_9f", esc, "bone.scapula.R", R, o, eixo(R, o, borda(np.linspace(-105, -12, 30), "med", 6.0), 4, -62 - o[2]), (5, 1), [(i, B27 if i % 3 else C27, "bi1") for i in (0, 1, 2, 5, 7, 8)], "placa_medial_na_escapula")
    fazer("placa_escapula_glenoide_4f", esc, "bone.scapula.R", R, o, eixo(R, o, borda(np.linspace(-28, 6, 16), "lat", 7.0), 2, -9 - o[2]), (3, 1), [(i, B27, "bi1") for i in range(4)], "placa_na_glenoide")
    # acrômio e espinha: crista vista de trás e de cima
    ex = np.array([.72, .55, -.42]); R = quadro(ex, [-.45, .55, .75]); o = np.array([5, 32, 30.0]); pts = []
    for x in np.linspace(-8, 55, 30):
        v = secao(esc, R[:, 0], o + R[:, 0] * x); w = (v - o) @ R; k = w[w[:, 2] > w[:, 2].max() - 2.0]; pts.append(o + R @ [x, k[:, 1].mean(), 0])
    fazer("placa_escapula_acromio_6f", esc, "bone.scapula.R", R, o, eixo(R, o, pts, 3, 2), (4, 2), [(i, C27 if i == 4 else B27, "bi1") for i in range(5)], "placa_no_acromio")
    # tubérculo maior: x para cima, y para posterior, z para lateral
    R = quadro([0, 0, 1], [-1, .1, 0]); M = np.array(e["placa_umero_proximal_3f"][0]["matriz_mm"]); o = np.array([M[0, 3], M[1, 3], 3.0])
    fazer("placa_tuberculo_maior", ume, "bone.humerus.R", R, o, None, (3, 2), [(i, B35, "sub") for i in range(5)] + [(5, "cortical_3p5", "bi"), (6, B35, "bi")], "placa_no_tuberculo_maior")
    json.dump(e, open(E, "w", encoding="utf-8"), indent=1, ensure_ascii=False)


if __name__ == "__main__":
    main()
