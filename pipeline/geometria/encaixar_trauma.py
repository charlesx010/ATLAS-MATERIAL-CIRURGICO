"""Passos de cirurgia com o instrumental geral de trauma (lote 15): placa 3,5 moldada na ulna e placa larga no fêmur. Rodar depois de encaixar_placas.py e encaixar_kit.py.
Uso: python encaixar_trauma.py <pasta com os ossos .npz>
Cada passo é uma montagem. A pinça leva `abertura_graus`; o medidor leva `deslocar_mm` (quanto a sonda desce)."""
import json, math, os, sys
import numpy as np, trimesh
sys.path[:0] = [os.path.dirname(os.path.abspath(__file__))]
import anatomicas as an, placas, encaixar_anatomicas as ea
from nucleo import QUALIDADE
from encaixar_hastes import fechado
from encaixar_kit import eixo, malha
from encaixar_placas import RAIZ, assentar

PINCA = {"pinca_pontas_130": 47.0, "pinca_serrilhada_143": 46.0, "pinca_autocentrante_190": 52.0, "pinca_lane_330": 72.0}      # distância da articulação à ponta


def gy(g): a = math.radians(g); return np.array([[math.cos(a), 0, math.sin(a)], [0, 1, 0], [-math.sin(a), 0, math.cos(a)]])


def pincar(pid, p_a, p_b, lado, entra=(0.0, 0.0)):
    """Fecha a pinça entre p_a (boca do braco_a) e p_b, com os cabos para `lado`. Devolve matriz, abertura e pontos dos braços."""
    n = p_a - p_b; D = float(np.linalg.norm(n)); n /= D; p_a, p_b = p_a - n * entra[0], p_b + n * entra[1]; D -= sum(entra); J = PINCA[pid]; th = 2 * math.asin(D / 2 / J); z = np.asarray(lado, float); z -= n * (z @ n); z /= np.linalg.norm(z)
    M = np.eye(4); M[:3, :3] = np.c_[n, np.cross(z, n), z]; M[:3, 3] = (p_a + p_b) / 2 + z * J * math.cos(th / 2); g = math.degrees(th)
    V = [malha(pid, [b]) @ gy(s * g / 2).T @ M[:3, :3].T + M[:3, 3] for b, s in (("braco_a", -1), ("braco_b", 1))]; return M, g, V


def main():
    pasta = sys.argv[1]; E = os.path.join(RAIZ, "catalogo/encaixes.json"); e = json.load(open(E, encoding="utf-8")); mont = e["_montagens"]; U, RA, F = (fechado(pasta, n) for n in ("ulna", "radius", "femur"))
    dist = lambda m, v, k=3: round(float((-trimesh.proximity.signed_distance(m, v[::k])).min()), 1)
    def item(pid, M, **k): return dict(peca=pid, **{"local": "instrumental", **k}, matriz_mm=np.round(M, 4).tolist())
    def gravar(n, it): mont[n] = it; print(f"{n}: " + ", ".join(i["peca"] + "".join(f" [{k}={i[k]}]" for k in i if k.endswith(("_mm", "graus")) and k != "matriz_mm") for i in it), flush=True)
    def no_lugar(pid, M, *ossos, partes=None): v = malha(pid, partes) @ M[:3, :3].T + M[:3, 3]; return min(dist(b, v) for b in ossos)
    def acima(M, z, giro=None): K = np.eye(4); K[2, 3] = z; return M @ K
    def prender(pid, p_a, p_b, lado, entra, nome, placa=None):
        M, g, V = pincar(pid, p_a, p_b, lado, entra); d = [dist(nome, v) for v in V]; return item(pid, M, abertura_graus=round(g, 2), braco_a_ao_osso_mm=d[0], braco_b_ao_osso_mm=d[1])
    # ------------------------------------------------------------ ulna: LCP 3,5 de 7 furos
    centro = lambda m, z: (lambda v: (v.min(0) + v.max(0)) / 2)(m.section([0, 0, 1], [0, 0, z]).vertices); pid = "placa_reta_bloqueada_3p5_7f"; z0, z1 = U.bounds[:, 2]; melhor = None
    for zc in (z0 + .54 * (z1 - z0), z0 + .57 * (z1 - z0)):
        c = centro(U, zc); ex = centro(U, zc + 45) - centro(U, zc - 45); ex /= np.linalg.norm(ex); ao_radio = centro(RA, zc) - c
        for a in (105, 120, 135):                                                # face posterolateral: onde a placa reta assenta melhor
            ez = np.array([math.cos(math.radians(a)), math.sin(math.radians(a)), 0.0]); ez -= ex * (ez @ ex); ez /= np.linalg.norm(ez)
            r = assentar(U, pid, c, ez, ex, 11.0, 98.0); print("ulna", round(zc), a, [round(k, 2) for k in r[2:]], flush=True)
            if melhor is None or r[2] < melhor[0]: melhor = (r[2], r, c, ao_radio)
    _, (R, t, me, mx, mi), c, ao_radio = melhor; MP = np.eye(4); MP[:3, :3], MP[:3, 3] = R, t; n = R[:, 2]; ex = R[:, 0]; lado = np.cross(ex, n); lado = lado if lado @ ao_radio < 0 else -lado
    e[pid] = [dict(osso="bone.ulna.R", regiao="01_membro_superior", matriz_mm=MP.round(4).tolist(), folga_media_mm=round(me, 2), folga_max_mm=round(mx, 2), folga_min_mm=round(mi, 2))]; placa = dict(peca=pid, matriz_mm=MP.round(4).tolist())
    sinal = lambda i: 1 if i >= 3 else -1; esp = 3.3; pm = pid + "_ulna"; W = QUALIDADE["web"]
    # versão moldada: dobra e torção no contorno do osso, raio mínimo de 180 mm. Gira -15 graus: face mais plana, com a placa centrada no osso
    a = math.radians(-15.0); K = np.eye(3); K[1:, 1:] = [[math.cos(a), -math.sin(a)], [math.sin(a), math.cos(a)]]; R = R @ K; t = centro(U, (t - n * 7)[2]) + R[:, 2] * 8; MP = np.eye(4); MP[:3, :3], MP[:3, 3] = R, t
    n = R[:, 2]; ex = R[:, 0]; lado = np.cross(ex, n); lado = lado if lado @ ao_radio < 0 else -lado
    d = json.load(open(an.MOLDES)); d.pop(pm, None); json.dump(d, open(an.MOLDES, "w"), indent=1); gerar = lambda: placas.reta_ulna(W)["placa"][0]
    ea.moldar(U, pm, R, t, (5, 1), gerar, raio=180); mn = gerar(); v = np.asarray(mn.to_mesh().vert_properties[:, :3], float); mi = ea.conferir(U, v, R, t)
    if mi < .05: t = t + R[:, 2] * (.1 - mi); mi = .1; MP[:3, 3] = t
    G_ = np.stack(np.meshgrid(np.linspace(-44, 44, 23), [-4.5, -2.2, 0, 2.2, 4.5]), -1).reshape(-1, 2); G_ = np.c_[G_, .55 * (G_[:, 1] / 5.5) ** 2]; face = lambda c_, M_: -trimesh.proximity.signed_distance(U, (an._pontos(c_, G_) if c_ else G_) @ M_[:3, :3].T + M_[:3, 3])
    fo = face(an.molde(pm), MP); r_ = face(None, np.array(e[pid][0]["matriz_mm"])); print("face de apoio da placa reta: média", r_.mean().round(2), "máxima", r_.max().round(2))      # sem contar os rebaixos de contato limitado
    CM = an.molde(pm); print("moldada na ulna: média", round(float(fo.mean()), 2), "máxima", round(float(fo.max()), 2), "mínima", round(mi, 2), flush=True)
    e[pm] = [dict(osso="bone.ulna.R", regiao="01_membro_superior", matriz_mm=MP.round(4).tolist(), folga_media_mm=round(float(fo.mean()), 2), folga_max_mm=round(float(fo.max()), 2), folga_min_mm=round(mi, 2))]; placa = dict(peca=pm, matriz_mm=MP.round(4).tolist())
    def na_placa(x, z):                                                  # quadro (eixo Z para fora) num ponto da placa já moldada
        p_, d_, _ = an.moldar_furos([([x, 0, z], [0, 0, 1], "")], CM)[0]; K = np.eye(4); d_ = d_ / np.linalg.norm(d_); x_ = np.array([1., 0, 0]) - d_ * d_[0]; x_ /= np.linalg.norm(x_); K[:3, :3] = np.c_[x_, np.cross(d_, x_), d_]; K[:3, 3] = p_; return MP @ K
    def furo(i, tipo): return na_placa((i - 3) * 13.0 + (-2.0 if tipo == "bloqueado" else 1.7) * sinal(i), esp - .06 if tipo == "bloqueado" else esp + .70)
    def saida(M, m=U): o = M[:3, 3] + n_(M) * 20; L = m.ray.intersects_location([o], [-n_(M)])[0]; d = np.sort((o - L) @ n_(M)) - 20; return d[0], d[-1]
    n_ = lambda M: M[:3, 2]
    def paraf(i, tipo):
        M = furo(i, tipo); s = saida(M)[1]; k = min(k for k in range(10, 61, 2) if k >= s + .5); return dict(peca=f"parafuso_{tipo}_3p5x{k}", local="bicortical", sobra_ponta_mm=round(k - s, 1), margem_lateral_mm=round(float(trimesh.proximity.signed_distance(U, [M[:3, 3] - n_(M) * np.mean(saida(M))])[0]), 1), matriz_mm=M.round(4).tolist())
    cort = [paraf(i, "cortical") for i in (2, 4)]; bloq = [paraf(i, "bloqueado") for i in (0, 1, 5, 6)]; gravar("placa_reta_na_ulna", [placa, *cort, *bloq])
    def grampo(pid, x, entra, com_placa):
        Q = na_placa(x, 0); o, n = Q[:3, 3], Q[:3, 2]; L = U.ray.intersects_location([o + n * 40], [-n])[0]; k = np.sort((L - o) @ n); return prender(pid, o + n * (esp if com_placa else k[-1]), o + n * k[0], lado, entra, U)
    gravar("ulna_passo_1_reduzir_com_pontas", [grampo("pinca_pontas_130", -16, (.6, .6), False), grampo("pinca_pontas_130", 14, (.6, .6), False)])
    seg = [grampo("pinca_serrilhada_143", -32.5, (0, .3), True), grampo("pinca_autocentrante_190", 32.5, (0, .3), True)]; gravar("ulna_passo_2_segurar_a_placa", [placa, *seg])
    def brocar(M, broca, comp, guia, zg, nome, m, passa=2.0, giro=None):
        s = saida(M, m)[1]; K = np.eye(4); K[:3, :3] = gy(0); xg = lado if giro is None else giro; G = eixo(M[:3, 3] + n_(M) * zg, n_(M), xg); B = eixo(M[:3, 3] - n_(M) * (s + passa), n_(M)); P = eixo(B[:3, 3] + n_(M) * (comp - 25), n_(M), xg)
        return [item(guia, G, ao_osso_mm=no_lugar(guia, G, m)), item(broca, B, passa_da_cortical_mm=passa), item("perfurador_a_bateria", P, ao_osso_mm=no_lugar("perfurador_a_bateria", P, m))]
    M4_ = furo(4, "cortical"); gravar("ulna_passo_3_brocar_com_guia_universal", [placa, *seg, *brocar(M4_, "broca_2p5x110", 110, "guia_universal_3p5", -esp - .70 + .6, "", U)])
    s = saida(M4_)[1]; zn = -1.6; G = eixo(M4_[:3, 3] + n_(M4_) * zn, n_(M4_), ex); gravar("ulna_passo_4_medir", [placa, *seg, item("medidor_profundidade_pequeno", G, deslocar_mm={"sonda": round(float(-(s + zn)), 2)}, leitura_mm=round(float(s), 1))])
    gravar("ulna_passo_5_parafuso_cortical", [placa, *seg, cort[1], item("chave_hexagonal_2p5", furo(4, "cortical"))])
    M6 = furo(6, "bloqueado"); gravar("ulna_passo_6_brocar_para_bloqueado", [placa, seg[0], *cort, *brocar(M6, "broca_2p8x165", 165, "guia_rosqueada_2p8", 0.0, "", U)])
    def apertar(M, pont, cp, lim, cl, cabo): return [item(pont, M), item(lim, acima(M, cp - 25)), item(cabo, acima(M, cp - 25 + cl - 25))]
    gravar("ulna_passo_7_parafuso_bloqueado", [placa, seg[0], *cort, bloq[3], *apertar(M6, "ponteira_estrelada_T15", 110, "limitador_torque_1p5", 78, "cabo_engate_rapido")])
    # ------------------------------------------------------------ fêmur: placa larga 4,5
    pf = mont["placa_ponte_no_femur"]; MP = np.array(pf[0]["matriz_mm"]); R = MP[:3, :3]; n, ex = R[:, 2], R[:, 0]; lado = np.array([0, -1.0, 0]); lado -= n * (lado @ n); esp = 6.0; fur = placas.furos(pf[0]["peca"])
    def grampo_f(x): o = MP[:3, 3] + ex * x; L = F.ray.intersects_location([o + n * 60], [-n])[0]; k = np.sort((L - o) @ n); return prender("pinca_lane_330", o + n * esp, o + n * k[0], lado, (0.0, 0.3), F)
    lanes = [grampo_f(-37), grampo_f(37)]; gravar("femur_passo_1_segurar_com_lane", [pf[0], *lanes])
    u = pf[1]; M = np.array(u["matriz_mm"]); gravar("femur_passo_2_brocar_para_bloqueado", [pf[0], *lanes, *brocar(M, "broca_4p3x180", 180, "guia_rosqueada_4p3", 0.0, "", F)])
    gravar("femur_passo_3_parafuso_bloqueado", [pf[0], *lanes, u, *apertar(M, "ponteira_estrelada_T25x165", 165, "limitador_torque_4p0", 84, "cabo_T_engate_rapido")])
    json.dump(e, open(E, "w", encoding="utf-8"), indent=1, ensure_ascii=False)


if __name__ == "__main__":
    main()
