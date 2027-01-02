"""Molda e monta as placas de tornozelo e pé. Rodar depois de encaixar_joelho.py.
Uso: python encaixar_pe.py <pasta com os ossos .npz> [inclinar]"""
import functools, json, os, sys
import numpy as np, trimesh
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import anatomicas as an, pe
from encaixar_anatomicas import RAIZ, M4, osso, quadro, conferir
from encaixar_ombro import eixo, encaixe, secao
from encaixar_joelho import esse, exato
B35, B27, C35, C27 = "bloqueado_3p5", "bloqueado_2p7", "cortical_3p5", "cortical_2p7"
F1, C1, C2, M1, M2 = "proximal_phalanx_of_first_finger_of_foot", "medial_cuneiform", "intermediate_cuneiform", "first_metatarsal", "second_metatarsal"
DORSAL = 0.6                                                            # graus a mais de dorsiflexão no hálux, para a placa dobrar os 8 da fonte
VIZINHOS = {"tibia": ["fibula", "talus"], "fibula": ["tibia", "talus", "calcaneus"], "calcaneus": ["talus", "cuboid", "fibula"], "talus": ["tibia", "fibula", "calcaneus", "navicular"], "navicular": ["talus", C1, C2, "lateral_cuneiform", "cuboid"],
            "cuboid": ["calcaneus", "navicular", "lateral_cuneiform", "fourth_metatarsal", "fifth_metatarsal"], (C1, M1): ["navicular", C2, M2], (C2, M2): ["navicular", C1, "lateral_cuneiform", M1, "third_metatarsal"], (M1, F1): ["distal_phalanx_of_first_finger_of_foot", M2], M1: [C1, M2, F1]}


def gira(R, graus):
    """Gira a placa sobre a própria face, para livrar os ossos vizinhos."""
    c, s = np.cos(np.radians(graus)), np.sin(np.radians(graus)); return R @ np.array([[c, -s, 0], [s, c, 0], [0, 0, 1]])


def eixo_osso(m):
    """Direção do osso para os dedos, pelos centros das fatias do meio."""
    v = m.vertices; c = v.mean(0); a = np.linalg.svd(v - c, full_matrices=False)[2][0]
    for _ in range(4): s = (v - c) @ a; p = np.array([m.section(a, c + a * (s.min() + f * np.ptp(s))).centroid for f in np.linspace(.2, .8, 13)]); a = np.linalg.svd(p - p.mean(0))[2][0]
    return a * -np.sign(a[1])


def artrodese(met, fal, dorsal, valgo):
    """Pose do hálux: gira a falange em torno do centro da cabeça do metatarso. dorsal: graus a mais que no repouso; valgo: ângulo final entre os eixos."""
    a, b = eixo_osso(met), eixo_osso(fal); lat = np.cross(a, [0, 0, 1.0]); lat /= np.linalg.norm(lat); cima = np.cross(lat, a); s = (met.vertices - met.centroid) @ a; c = met.centroid + a * (s.max() - 9)
    hoje = np.degrees(np.arctan2(-b[0], b @ a)) - np.degrees(np.arctan2(-a[0], a @ a)); rot = trimesh.transformations.rotation_matrix; v = np.radians(hoje - valgo); V = min((rot(t, cima, c) for t in (v, -v)), key=lambda T: abs((T[:3, :3] @ b)[0] + np.sin(np.radians(valgo)) - a[0]))
    d = np.radians(dorsal); J = max((rot(t, lat, c) for t in (d, -d)), key=lambda T: (T[:3, :3] @ b)[2] * np.sign(dorsal or 1)) @ V; J[:3, 3] += a * .7; return J                        # 0,7 mm para os ossos só encostarem


def main():
    pasta = sys.argv[1]; E = os.path.join(RAIZ, "catalogo/encaixes.json"); e = json.load(open(E, encoding="utf-8")); pedidos = []
    F0 = functools.partial(encaixe, e, pe.PECAS, lisa=True, pares=range(8, 97, 2), regiao="02_membro_inferior")
    def F(pid, ossos, R, o, ei, graus, cabeca, haste, chave, minimo=8, raio=10, pose=None, **kw):
        """cabeca: {furo: (comprimento desejado, diâmetro)}; a inclinação vem de pe.INCL."""
        nomes = (ossos,) if isinstance(ossos, str) else ossos; m = osso(pasta, *nomes) if pose is None else pose; inc = pe.INCL.get(pid, {}); tipo = {3.5: B35, 2.7: B27}
        R, o, v = F0(pid, m, f"bone.{nomes[0]}.R", R, np.array(o, float), ei, graus, [(i, tipo[cabeca[i][1]], inc[i][2] if i in inc else "sub") for i in cabeca] + haste, chave, raio=raio, **kw)
        if "gancho" in pid:
            k = v[v[:, 0] < 4]; d = trimesh.proximity.signed_distance(m, k @ R.T + o); e[pid][0]["ganchos_dentro_do_osso_mm"] = [round(float(np.sort(d[q])[-12:].mean()), 1) for q in (k[:, 1] < 0, k[:, 1] > 0)]; print("   ganchos", e[pid][0]["ganchos_dentro_do_osso_mm"])
        viz = {n: osso(pasta, n) for n in VIZINHOS[ossos]}; d = {n: round(conferir(k, v, R, o), 1) for n, k in viz.items()}; n = min(d, key=d.get); e[pid][0]["osso_vizinho_mais_perto"] = [n, d[n]]
        livre = lambda X, L: min((round(-float(trimesh.proximity.signed_distance(k, X[:3, 3] - np.linspace(0, L, 40)[:, None] * X[:3, 2]).max()), 1), a) for a, k in viz.items()); q = []
        for x in e["_montagens"][chave][1:]:                              # parafuso a menos de 0,5 mm de outro osso perde 2 mm de cada vez
            X = np.array(x["matriz_mm"]); b, L = x["peca"].rsplit("x", 1); L = int(L); r = 1.75 if "3p5" in b else 1.35; l = livre(X, L)
            while l[0] < r + .5 and L > 8: L -= 2; x.update(peca=f"{b}x{L}", sobra_ponta_mm=round(x["sobra_ponta_mm"] - 2, 1), local="subcondral"); l = livre(X, L)
            q.append((round(l[0] - r, 1), l[1], x["peca"], x["sobra_ponta_mm"]))
        e[pid][0]["parafuso_osso_vizinho_mm"] = list(min(q)); print("   vizinho", n, d[n], "| parafuso mais perto de outro osso", min(q), flush=True); pedidos.append((pid, m, e[pid][0]["matriz_mm"], cabeca, minimo))

    Z = [0, 0, 1]; bi = lambda t, *i: [(k, t, "bi") for k in i]; dic = lambda n, L, d: {i: (L, d) for i in range(n)}
    # tíbia distal: x proximal
    R = quadro(Z, [-.6, -.8, 0]); o = [-6.0, 20.0, -763.0]; ln = esse(R, (-768, -660), -752, -715, 11, 14, 13)
    F("placa_tibia_distal_anterolateral_7f", "tibia", R, o, exato(R, o, ln), (6, 2), dic(4, 40, 3.5), bi(B35, 5, 8, 10) + bi(C35, 6), "placa_anterolateral_na_tibia_distal", 20, 14, raso=6, arco=3)
    R = quadro(Z, [.85, -.5, 0]); o = [34.0, 32.0, -775.0]; ln = esse(R, (-779, -630), -762, -715, -40, -28, -25)
    F("placa_tibia_distal_medial_6f", "tibia", R, o, exato(R, o, ln), (6, 2), {0: (36, 3.5), 1: (36, 3.5), 2: (40, 3.5), 3: (40, 3.5), 4: (36, 3.5), 5: (32, 3.5)}, bi(B35, 8, 11, 13) + bi(C35, 9), "placa_medial_na_tibia_distal", 16, 14, raso=6, arco=3)
    R = quadro(Z, [0, 1, 0]); o = [8.0, 55.0, -767.0]
    F("placa_tibia_distal_posterior_T_3f", "tibia", R, o, None, (4, 2), dic(5, 34, 3.5), bi(C35, 5, 6, 7), "placa_posterior_na_tibia_distal", 14, 10, raso=5, arco=3)
    # fíbula distal: x proximal
    R = quadro(Z, [-1, -.1, 0]); o = [-26.0, 44.0, -794.0]; ln = esse(R, (-800, -690), -775, -745, 44, 42, 43); ln = [p + R[:, 1] * 0 for p in ln]
    F("placa_fibula_distal_lateral_5f", "fibula", R, o, exato(R, o, ln), (4, 2), {i: (16, 2.7) for i in range(6)}, [(6, C35, "sub"), (7, C35, "sub")] + bi(B35, 8, 10), "placa_lateral_na_fibula_distal", 8, 12, raso=3, arco=2)
    R = quadro(Z, [-.7, .71, 0]); o = [-15.0, 54.0, -788.0]; fib = osso(pasta, "fibula"); ln = []
    for z in np.linspace(-795, -700, 40): w = secao(fib, Z, [0, 0, z]) @ R; k = w[w[:, 2] > w[:, 2].max() - .8]; ln.append(R @ [z, (k[:, 1].min() + k[:, 1].max()) / 2, 0])
    F("placa_fibula_distal_posterolateral_6f", "fibula", R, o, eixo(R, o, ln, 3, 0), (4, 2), {i: (16, 2.7) for i in range(6)}, [(6, C27, "sub"), (7, C27, "sub")] + bi(C27, 9, 11), "placa_posterolateral_na_fibula_distal", 8, 12, raso=3, arco=2)
    livre = lambda v: v[:, 0] > 7
    R = quadro(Z, [-1, -.1, 0]); o = [-26.0, 46.0, -800.2]
    F("placa_gancho_maleolo_lateral_4f", "fibula", R, o, None, (3, 1), {}, [(0, C35, "sub"), (1, C35, "sub"), (2, C35, "sub"), (3, C35, "sub")], "placa_gancho_no_maleolo_lateral", livre=livre, raso=3)
    R = quadro([-.15, 0, 1], [.9, -.43, 0]); o = [32.0, 26.0, -780.2]
    F("placa_gancho_maleolo_medial_3f", "tibia", R, o, None, (3, 1), {}, [(0, C35, "sub"), (1, C35, "sub"), (2, C35, "sub")], "placa_gancho_no_maleolo_medial", livre=livre, raso=3)
    # calcâneo, face lateral: x anterior, y proximal
    R = quadro([-.19, -.95, .15], [-.97, .19, 0]); o = [-12.0, 47.5, -822.0]
    F("placa_calcaneo_perimetral_13f", "calcaneus", R, o, None, (4, 3), {i: (32, 3.5) for i in range(12)}, [], "placa_perimetral_no_calcaneo", 14, 10, raso=5)
    F("placa_calcaneo_seio_tarso_8f", "calcaneus", R, o, None, (4, 2), {i: (32, 3.5) for i in range(8)}, [], "placa_do_seio_do_tarso_no_calcaneo", 14, 10, raso=5)
    R = quadro([.12, -.97, -.2], [-.75, -.1, .6])
    F("placa_talus_colo_4f", "talus", R, [1.6, 1.0, -792.7], None, (3, 2), {0: (14, 2.7), 1: (14, 2.7), 2: (14, 2.7), 3: (12, 2.7)}, [], "placa_no_colo_do_talus", raio=7, raso=5)
    F("placa_navicular_8f", "navicular", gira(quadro([1, 0, 0], [0, -.5, .85]), -8), [8, 0, -793.7], None, (4, 2), {i: (16, 2.7) for i in range(8)}, [], "placa_no_navicular", raio=7, raso=5)
    F("placa_cuboide_6f", "cuboid", gira(quadro([-.25, -.9, -.35], [-.6, -.3, .75]), -8), [-18.9, 3.8, -814.9], None, (3, 2), {i: (16, 2.7) for i in range(6)}, [], "placa_no_cuboide", raio=7, raso=5)
    # mediopé e antepé: x distal
    F("placa_lisfranc_tmt1_6f", (C1, M1), quadro([.04, -.88, -.48], [.6, -.4, .7]), [17, -35, -803], None, (4, 2), {0: (18, 2.7), 1: (18, 2.7), 2: (18, 2.7), 4: (16, 2.7), 5: (16, 2.7)}, [(3, C27, "sub")], "placa_na_primeira_tarsometatarsal", raio=8, raso=4)
    F("placa_lisfranc_tmt2_6f", (C2, M2), quadro([-.06, -.87, -.49], [0, -.49, .87]), [-4.2, -23.9, -796.0], None, (4, 2), {0: (16, 2.7), 1: (16, 2.7), 2: (12, 2.7), 3: (12, 2.7), 4: (12, 2.7), 5: (12, 2.7)}, [], "placa_na_segunda_tarsometatarsal", raio=8, raso=4)
    met, fal = osso(pasta, M1), osso(pasta, F1); T = artrodese(met, fal, DORSAL, 5); fal.apply_transform(T); e.setdefault("_poses", {})["halux_em_artrodese"] = [dict(ossos=[F1, "distal_phalanx_of_first_finger_of_foot"], matriz_mm=T.round(5).tolist())]
    a, b = eixo_osso(met), eixo_osso(fal); g = lambda v: (np.degrees(np.arctan2(-v[2], -v[1])), np.degrees(np.arctan2(-v[0], -v[1]))); d = trimesh.proximity.signed_distance(met, fal.vertices); print("   hálux: dorsiflexão", round(g(a)[0] - g(b)[0], 1), "valgo", round(g(b)[1] - g(a)[1], 1), "| falange-metatarso", round(-d.max(), 1))
    F("placa_artrodese_mtf1_8f", (M1, F1), quadro([.02, -.94, -.33], [0, -.33, .94]), [12, -87, -832], None, (4, 2), {0: (14, 2.7), 1: (14, 2.7), 2: (12, 2.7), 3: (12, 2.7), 4: (12, 2.7), 5: (12, 2.7), 6: (10, 2.7)}, [(7, C27, "sub")], "artrodese_metatarsofalangica_do_halux", pose=trimesh.util.concatenate([met, fal]), raio=8, raso=4)
    F("placa_hallux_osteotomia_4f", M1, quadro([.04, -.88, -.48], [1, 0, 0]), [20, -45, -814], None, (3, 2), {i: (16, 2.7) for i in range(4)}, [], "osteotomia_proximal_do_primeiro_metatarso", raio=8, raso=4)

    json.dump(e, open(E, "w", encoding="utf-8"), indent=1, ensure_ascii=False)
    if "inclinar" in sys.argv:
        from inclinar import inclinar
        for pid, m, M, cab, mi in pedidos:
            if cab: print(pid, inclinar(m, [(pid, pe.D[pid], M, cab)], minimo=mi, margem=1.5 if cab[0][1] < 3 else 2.3, folga=.7), flush=True)


if __name__ == "__main__":
    main()
