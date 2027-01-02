"""Molda e monta as placas de pelve e acetábulo. Rodar depois de encaixar_pe.py.
Uso: python encaixar_pelve.py <pasta com hip_bone, sacrum, femur .npz> [inclinar]
O sacro e o osso do quadril oposto vêm da camada L1_contexto da região do membro inferior do atlas (linha média em x = MEIO)."""
import functools, json, os, sys
import numpy as np, trimesh
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import anatomicas as an, pelve
from scipy.interpolate import PchipInterpolator
from encaixar_anatomicas import RAIZ, M4, osso, parafuso, quadro, conferir
from encaixar_ombro import encaixe
MEIO = 82.38
C35, C27 = "cortical_3p5", "cortical_2p7"
COMPS = list(range(10, 41, 2)) + list(range(45, 121, 5))                 # a fonte vende de 2 em 2 até 40 e de 5 em 5 acima


def caminho(pts, x0=0.0, margem=25):
    """Linha suave por pontos (x, y) do quadro da placa: [s, x, y], com s = 0 no ponto de ordem x0."""
    p = np.array(pts, float); t = np.r_[0, np.cumsum(np.linalg.norm(np.diff(p, axis=0), axis=1))]; from_ = np.linspace(0, t[-1], 400)
    from scipy.interpolate import UnivariateSpline
    q = np.c_[UnivariateSpline(t, p[:, 0], s=len(p) * .3)(from_), UnivariateSpline(t, p[:, 1], s=len(p) * .3)(from_)]; a, b = q[0] - q[1], q[-1] - q[-2]; a /= np.linalg.norm(a); b /= np.linalg.norm(b)
    q = np.vstack([q[0] + a * margem, q, q[-1] + b * margem]); s = np.r_[0, np.cumsum(np.linalg.norm(np.diff(q, axis=0), axis=1))]; s -= margem + t[-1] * x0
    i = np.r_[0, np.linspace(1, len(q) - 2, 158).astype(int), len(q) - 1]; return np.c_[s, q][i]


def iliossacral(e, hip, sac, L=90):
    """Parafuso canulado 7,3 x 90 em S1: entra pela face externa do ilíaco, cruza a articulação e para no corpo de S1. Procura o trajeto com mais osso em volta."""
    d_ = trimesh.proximity.signed_distance; melhor = []
    for px, py, pz in np.stack(np.meshgrid(np.arange(MEIO - 10, MEIO + 11, 5), np.arange(2, 27, 4), np.arange(78, 103, 4), indexing="ij"), -1).reshape(-1, 3):
        U = np.array([[-np.cos(a) * np.cos(b), np.sin(a) * np.cos(b), np.sin(b)] for a in np.radians(np.arange(-8, 41, 6)) for b in np.radians(np.arange(-32, 13, 6))]); q = np.array([px, py, pz])
        h, raio, _ = hip.ray.intersects_location(np.repeat([q], len(U), 0), U)
        for i, u in enumerate(U):
            t = np.sort((h[raio == i] - q) @ u)
            if len(t) != 2 or not L - 9 <= t[1] <= L - 1: continue              # atravessa o ilíaco uma vez só
            x = q + np.linspace(t[1] + 3.6 - L, t[1] - 2, 31)[:, None] * u; ds, dh = d_(sac, x), d_(hip, x); m = np.where((ds > -3.5) & (dh > -3.5), 9, np.maximum(ds, dh))  # o vão da articulação não conta
            melhor.append((float(m.min()), float(ds[0]), q, u, t[1]))
    def casca(k):
        """Menor folga de um cilindro de 7,3 mm em volta do eixo: negativo quando o parafuso sai do osso."""
        _, pt, q, u, t = k; a = np.cross([0, 0, 1], u); a /= np.linalg.norm(a); b = np.cross(u, a); g = np.linspace(0, 2 * np.pi, 8, endpoint=False); s = np.linspace(t + 3.6 - L, t - 6, 31)
        x = (q + s[:, None, None] * u + 3.65 * (np.cos(g)[None, :, None] * a + np.sin(g)[None, :, None] * b)).reshape(-1, 3); ds, dh = d_(sac, x), d_(hip, x); return float(np.where((ds > -3.5) & (dh > -3.5), 9, np.maximum(ds, dh)).min()) + .03 * min(pt, 8)
    melhor = sorted(melhor, key=lambda k: -k[0])[:400]; f = [casca(k) for k in melhor]; (_, pt, q, u, fim) = melhor[int(np.argmax(f))]; m = max(f) - .03 * min(pt, 8); x = np.cross([0, 0, 1], u); x /= np.linalg.norm(x); cab = q + u * fim
    print("iliossacral: osso em volta do parafuso", round(m, 1), "| ponta", (cab + u * (3.6 - L)).round(0), "| entrada", cab.round(0), flush=True)
    e["_montagens"]["parafuso_iliossacral"] = [dict(peca=f"parafuso_canulado_7p3_r16x{L}", local="iliossacral", margem_lateral_mm=round(m, 1), osso="hip_bone", matriz_mm=M4(np.c_[x, np.cross(u, x), u], cab + u * 3.6))]


def main():
    pasta = sys.argv[1]; E = os.path.join(RAIZ, "catalogo/encaixes.json"); e = json.load(open(E, encoding="utf-8")); pedidos = []
    hip, fem = osso(pasta, "hip_bone"), osso(pasta, "femur"); sac = osso(pasta, "sacrum"); con = hip.copy(); con.vertices[:, 0] = 2 * MEIO - con.vertices[:, 0]; con.invert()
    sac.merge_vertices(digits_vertex=3); sac = max(sac.split(only_watertight=False), key=lambda k: len(k.faces))      # o atlas traz quatro faces soltas dentro do sacro
    print("sacro fechado:", sac.is_watertight, "| quadril oposto:", con.is_watertight, con.volume > 0)
    if "iliossacral" in sys.argv: iliossacral(e, hip, sac); json.dump(e, open(E, "w", encoding="utf-8"), indent=1, ensure_ascii=False); return
    F0 = functools.partial(encaixe, e, pelve.PECAS, lisa=True, regiao="02_membro_inferior")
    def F(pid, m, R, o, ei, graus, furos, chave, viz, raio=10, de=None, minimo=10, **kw):
        """furos: {furo: (comprimento máximo, diâmetro)}; de: {furo: malha}, quando a placa une dois ossos separados."""
        inc = pelve.INCL.get(pid, {}); R, o, v = F0(pid, m, "bone.hip_bone.R", R, np.array(o, float), ei, graus, [], None, raio=raio, **kw); fs = pelve.PECAS[pid].func.furos; it = []; tx = []
        for i, (L, d) in furos.items():
            q = (de or {}).get(i, m); x = parafuso(q, R, o, fs[i], C27 if d < 3 else C35, [c for c in COMPS if c <= L], int(inc[i][2]) if i in inc else "sub")
            if x is None: tx.append((i, None)); continue
            k = int(x["peca"].split("x")[-1]); k2 = max(c for c in COMPS if c <= k); X = np.array(x["matriz_mm"]); livre = lambda K: [(round(-float(trimesh.proximity.signed_distance(z, X[:3, 3] - np.linspace(0, K, 50)[:, None] * X[:3, 2]).max()) - d / 2, 1), n) for n, z in viz.items() if z is not q]
            while k2 > 10 and min(livre(k2), default=(9, ""))[0] < 1: k2 = max(c for c in COMPS if c < k2)        # pelo menos 1 mm da cabeça do fêmur e dos outros ossos
            if pid == pelve.SM:                                                   # direção herdada da placa isolada: o parafuso para antes de sair do osso
                s = trimesh.proximity.signed_distance(q, X[:3, 3] - np.arange(0, k2 + 1)[:, None] * X[:3, 2]); a = int(np.argmax(s > .5)); fora = np.where(s[a:] < .5)[0]
                if len(fora): k2 = max(c for c in COMPS if c < a + fora[0])
            x.update(peca=f"parafuso_{C27 if d < 3 else C35}x{k2}", sobra_ponta_mm=round(x["sobra_ponta_mm"] - (k - k2), 1), local="subcondral"); l = livre(k2)
            x["osso"] = "sacrum" if q is sac else "hip_bone"; it.append((x, min(l) if l else (99, "-"))); tx.append((i, k2, x["sobra_ponta_mm"], x["margem_lateral_mm"]))
        dv = min((round(conferir(z, v, R, o), 1), n) for n, z in viz.items()); e[pid][0]["osso_vizinho_mais_perto"] = [dv[1], dv[0]]
        if it: e[pid][0]["parafuso_osso_vizinho_mm"] = [*min(a[1] for a in it)]; e["_montagens"][chave] = [dict(peca=pid, matriz_mm=M4(R, o))] + [a[0] for a in it]
        print("  ", tx, "| placa-vizinho", dv, "| parafuso-vizinho", min(a[1] for a in it) if it else None, flush=True)
        # distância entre furos sobre a placa dobrada
        c = an.molde(pid); h = pelve.plano(pid)["furos"]; A = an._pontos(c, np.array([[a, b, 0] for a, b, t, *_ in h if t in "PO"])); print("   furos vizinhos", np.linalg.norm(np.diff(A, axis=0), axis=1).round(1).tolist())
        g = {}
        for i, f in furos.items() if fs[0][2] != "O" else (): g.setdefault(id((de or {}).get(i, m)), ((de or {}).get(i, m), {}))[1][i] = f
        pedidos.append((pid, list(g.values()), e[pid][0]["matriz_mm"], minimo)); return R, o
    n = lambda q, L=40, d=3.5: {i: (L, d) for i in q}; dois = trimesh.util.concatenate([hip, con]); uniao = trimesh.boolean.union([hip, sac], engine="manifold"); tudo = {"femur": fem, "sacrum": sac}

    # sínfise: x para a esquerda do paciente, y posterior
    R = quadro([1, 0, 0], [0, -.35, .94]); o = [MEIO, -47.0, -4.0]; arco = lambda y0: np.array([[s, 75 * np.sin(s / 75), y0 + 75 * (1 - np.cos(s / 75))] for s in np.linspace(-75, 75, 151)])
    F("placa_sinfise_pubica_4f", dois, R, o, arco(-3), (4, 2), n(range(4), 50), "placa_na_sinfise", tudo, raso=5)
    F("placa_sinfise_pubica_6f", dois, R, o, arco(-4), (6, 2), n(range(6), 50), "placa_de_6_furos_na_sinfise", tudo, raso=5)
    # rebordo pélvico: do púbis para a sacroilíaca
    R = quadro([-1, .25, .5], [.15, -.72, .68]); o = R[:, 2] * 45; viz = {"femur": fem, "sacrum": sac, "hip_contra": con}; f = lambda p: [(-x, -y) for x, y in p]
    F("placa_borda_pelvica_12f", hip, R, o, caminho(f([(74, -7), (60, -5.5), (46, -3), (34, -.5), (23, 5), (13, 14), (3, 24), (-6, 34), (-14, 45), (-21, 56), (-28, 67)])), (8, 2), n((0, 1, 2), 30) | n((3, 8, 9, 10, 11), 70), "placa_na_borda_pelvica", viz, raso=5)
    F("placa_coluna_anterior_14f", hip, R, o, caminho(f([(74, -7), (60, -5.5), (46, -3), (34, -.5), (23, 5), (12, 14), (2, 24), (-8, 34), (-18, 44), (-27, 56), (-35, 70), (-41, 85)])), (8, 2), n((0, 1, 2), 30) | n((3, 9, 10, 12, 13), 70), "placa_na_coluna_anterior", viz, raso=5)
    R = quadro([.55, -.75, -.35], [.72, -.3, .62]); o = R[:, 2] * 45
    F("placa_suprapectinea_flexivel_12f", hip, R, o, None, (6, 5), n((0, 1, 2), 30) | n((3, 7, 8), 70), "placa_suprapectinea_flexivel_no_acetabulo", viz, raso=8, raio=8)
    F("placa_suprapectinea_16f", hip, R, o, None, (6, 5), n((0, 1, 2), 30) | n((3, 8, 9), 70), "placa_suprapectinea_no_acetabulo", viz, raso=8, raio=8)
    R = quadro([.3, -.9, -.2], [.93, .33, .1]); o = R[:, 2] * 35
    F("placa_infrapectinea_14f", hip, R, o, None, (6, 4), n((13, 0, 1, 2), 20) | n((5, 6, 7), 40), "placa_infrapectinea_no_acetabulo", viz, raso=6, raio=8)
    R = quadro([1, -.25, -.5], [.15, -.72, .68]); o = R[:, 2] * 55
    F("placa_sacroiliaca_anterior_5f", uniao, R, o, None, (3, 3), n((0, 1, 2, 3, 4), 40), "placa_sacroiliaca_anterior", {"femur": fem, "hip_contra": con}, raso=5, de={0: hip, 1: sac, 2: hip, 3: hip, 4: sac})
    # coluna e parede posteriores: x proximal
    N = [-.35, .93, .05]; R = quadro([0, 0, 1], N); o = R[:, 2] * 30; viz = {"femur": fem, "sacrum": sac}
    F("placa_pelvica_curva_r88_7f", hip, R, o, PAREDE := caminho([(-42, 35), (-30, 30), (-18, 24), (-6, 18.5), (6, 14.5), (18, 12), (30, 10.5), (42, 10), (54, 10), (66, 11)]), (6, 2), n((0, 1, 2, 4, 5, 6), 50), "placa_na_parede_posterior", viz, raso=5, raio=13)
    sai = lambda v: v[:, 0] > 4
    for pid, x, y, fu, ch in (("placa_mola_3f", 12, 6.5, (0, 1, 2), "placa_mola_na_parede_posterior"), ("placa_mola_2f", 20, 4.5, (0, 1), "placa_mola_de_2_furos_na_parede_posterior"), ("placa_rebordo_posterior_estreita_2f", 14, 6, (2, 3), "placa_de_rebordo_posterior"), ("placa_rebordo_posterior_larga_2f", 13, 6, (4, 5), "placa_larga_de_rebordo_posterior")):
        R1 = quadro(R @ [.12, 1, 0], N); ori = R @ [x, y, 30]
        F(pid, hip, R1, ori, None, (3, 2), n(fu, 18 if "mola" in pid else 40), ch, viz, raso=4, livre=sai)

    # placa da parede posterior por cima da mola de 3 furos: o primeiro furo da mola fica coberto e sem parafuso
    from nucleo import QUALIDADE
    IM = e["_montagens"]["placa_mola_na_parede_posterior"]; mola = [IM[0], *IM[2:]]; mo = pelve.PECAS["placa_mola_3f"](QUALIDADE["web"])["placa"][0].to_mesh(); mo = trimesh.Trimesh(np.asarray(mo.vert_properties[:, :3], float), mo.tri_verts); mo.apply_transform(np.array(mola[0]["matriz_mm"]))
    def pino(i):
        k = int(i["peca"].split("x")[-1]); c = trimesh.util.concatenate([trimesh.creation.cylinder(1.75, k, sections=16, transform=trimesh.transformations.translation_matrix([0, 0, -k / 2])), trimesh.creation.cylinder(3, 2.4, sections=16, transform=trimesh.transformations.translation_matrix([0, 0, -1.2]))]); c.apply_transform(np.array(i["matriz_mm"])); return c
    par = trimesh.util.concatenate([pino(i) for i in mola[1:]]); ch = "placa_da_parede_posterior_sobre_mola"; todo = (0, 1, 2, 4, 5, 6)
    F(pelve.SM, trimesh.boolean.union([hip, mo], engine="manifold"), R, o, PAREDE, (6, 2), n(todo, 50), ch, {**viz, "parafusos_da_mola": par}, raso=5, raio=13, de={i: hip for i in todo})
    print("   rosca da placa até a mola", min(round(-float(trimesh.proximity.signed_distance(mo, np.array(i["matriz_mm"])[:3, 3] - np.linspace(0, 50, 101)[:, None] * np.array(i["matriz_mm"])[:3, 2]).max()) - 1.75, 1) for i in e["_montagens"][ch][1:])); e["_montagens"][ch] += mola
    iliossacral(e, hip, sac)

    json.dump(e, open(E, "w", encoding="utf-8"), indent=1, ensure_ascii=False)
    if "inclinar" in sys.argv:
        from inclinar import inclinar
        for pid, gs, M, mi in pedidos:
            r = {}
            for m, cab in gs: r.update(inclinar(m, [(pid, pelve.plano(pid), M, cab)], minimo=mi, margem=2.3, folga=.7).get(pid, {}))
            print(pid, {pid: r}, flush=True)


if __name__ == "__main__":
    main()
