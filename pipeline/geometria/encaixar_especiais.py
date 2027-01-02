"""Monta os fixadores especiais: Ilizarov e hexápode na tíbia, grampo em C na bacia e minifixador na mão. Rodar depois de encaixar_corte.py.
Uso: python encaixar_especiais.py <pasta com os ossos .npz> [montagem ...]
Os fios escolhem os furos do anel que mais se aproximam do trajeto pedido; os cubos giram no parafuso até o pino apontar para o centro do osso."""
import itertools, json, os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import especiais as es, externo, trauma
from manifold3d import Manifold
from nucleo import QUALIDADE, de_malha
from encaixar_anatomicas import RAIZ, M4
from encaixar_externo import base, centro, u
from encaixar_hastes import fechado
Z = np.array([0, 0, 1.0]); _m = {}


def solido(pid):
    if pid not in _m: _m[pid] = {k: m for k, (m, _) in (es.obter(pid) or trauma.obter(pid))(QUALIDADE["web"]).items()}
    return _m[pid]


def giro(a): c, s = np.cos(np.radians(a)), np.sin(np.radians(a)); return np.array([[c, -s, 0], [s, c, 0], [0, 0, 1.0]])


class Quadro:
    def __init__(s, nome): s.nome, s.itens, s.sol = nome, [], []
    def por(s, pid, R, t, **k):
        s.itens.append(dict(peca=pid, **k, matriz_mm=M4(R, t))); d = k.get("deslocar_mm", {}); s.sol.append((f"{len(s.itens) - 1:02d} {pid}", es.soma(m.translate([0, 0, d.get(n, 0)]) for n, m in solido(pid).items()).transform(np.c_[R, t])))
    def fechar(s, e, ossos, livres=()):
        """livres: começos de nome de peças que podem entrar no osso."""
        for (a, x), (b, y) in itertools.combinations(s.sol, 2):
            v = (x ^ y).volume()
            if v > .5: print("   COLIDE", a, "|", b, round(v, 1))
        M = [de_malha(o.vertices, o.faces) for o in ossos]; menor = 99
        for a, x in s.sol:
            if a.split(" ", 1)[1].startswith(tuple(livres) or "-"): continue
            menor = min(menor, *(x.min_gap(m, 99) for m in M))
        print(f"{s.nome}: {len(s.itens)} peças, resto do quadro a {menor:.1f} mm do osso", flush=True); s.itens[0]["quadro_ao_osso_mm"] = round(menor, 1); e["_montagens"][s.nome] = s.itens


class Anel:
    """Anel no plano horizontal. furos: {índice: ângulo}; cima/baixo: z das faces."""
    def __init__(s, k, c, z, diam, rot=90.0, hexa=False):
        s.k, s.c, s.z, s.e, s.uso = k, np.array([*c, z], float), z, (es.HEX if hexa else es.ANEL)["esp"], {}
        if hexa: n = int(round(2 * np.pi * (diam / 2 + es.HEX["larg"] / 2) / 13 / 6)) * 6; s.R = diam / 2 + es.HEX["larg"] / 2; s.ang = [rot + 360 * i / n + 180 / n for i in range(n)]; k.por(f"anel_hexapode_{diam:.0f}", giro(rot), s.c, local="anel")
        else:
            n = es.n_furos(diam); s.R = es.raio_furos(diam); s.ang = [rot + 180 * i / n for i in range(2 * n)]; [k.por(f"meio_anel_{diam:.0f}", giro(rot + g), s.c, local="anel") for g in (0, 180)]
            for i in (0, n): s.uso[i] = 1; s.parafuso("parafuso_conexao_16", i, 1, giro(0)); s.porca(i, -1)
    def furo(s, i): a = np.radians(s.ang[i % len(s.ang)]); return s.c + s.R * np.array([np.cos(a), np.sin(a), 0])
    def parafuso(s, pid, i, lado, R): s.k.por(pid, R, s.furo(i) + Z * lado * s.e / 2, local="parafuso")
    def porca(s, i, lado, extra=0.0, R=None): s.k.por("porca_10", (np.eye(3) if lado > 0 else np.diag([1.0, -1, -1])) if R is None else R, s.furo(i) + Z * lado * (s.e / 2 + extra), local="porca")
    def livre(s, i, g=2): n = len(s.ang); return all(min((i - j) % n, (j - i) % n) >= g for j in s.uso)
    def fio(s, alvo, d, lado, pid, oliva=None, folga_ang=14.0):
        """Fio reto preso em dois furos. alvo: ponto do osso; d: direção pretendida; lado: face do anel (1 em cima)."""
        d = u(d); n = len(s.ang); melhor = None
        for i, j, o in itertools.product(range(n), range(n), (-1, 0, 1)):
            p, q = s.furo(i), s.furo(j); v = q - p
            if v @ d < s.R or not (s.livre(i) and s.livre(j)): continue
            v = u(v); w = np.cross(Z, v); ang = np.degrees(np.arccos(min(1, v @ d))); dist = abs((alvo - p) @ w - o * es.FIO["ranhurado"][0])
            if ang < folga_ang and (melhor is None or dist + .12 * ang < melhor[0]): melhor = (dist + .12 * ang, i, j, o, v, w, dist, ang)
        _, i, j, o, v, w, dist, ang = melhor; tipo = "ranhurado" if o else "canulado"; x, h = es.FIO[tipo]; zf = s.z + lado * (s.e / 2 + h); X = w * (o or 1); R = np.c_[X, np.cross(Z * lado, X), Z * lado]
        for k in (i, j): s.uso[k] = 1; s.parafuso(f"parafuso_fio_{tipo}", k, lado, R); s.porca(k, -lado)
        m = (s.furo(i) + s.furo(j)) / 2 + w * o * x; m[2] = zf; L = float(pid.split("_")[-1].split("x")[-1]); desl = 0.0
        if oliva is not None:                                                    # encosta a oliva na cortical de entrada (lado -v)
            os_, D, a = oliva; t = np.sort((os_.ray.intersects_location([m - v * 120], [v])[0] - m) @ v)[0]; desl = t - .75 * D * .8 - (L / 2 - a); v_ = -v; t_ = m + v * desl; s.k.por(pid, base(v_), t_ + v_ * L / 2, local="fio")
        else: s.k.por(pid, base(v), m + v * L / 2, local="fio")
        print(f"   fio z={zf:.0f}: {tipo}, a {dist:.1f} mm do alvo, {ang:.0f} graus do pedido, sobra {(L - np.linalg.norm(s.furo(j) - s.furo(i))) / 2:.0f} mm, oliva anda {desl:.1f}"); return i, j, m, v
    def cubo(s, alvo, f, lado, n, osso, pid="pino_schanz_5p0x150", passa=1.5):
        """Cubo com n pinos apontados para `alvo`, vindos da direção f."""
        d = es.CUBO["y"]; f0 = np.degrees(np.arctan2(f[1], f[0])); op = []
        for i, sg in itertools.product(range(len(s.ang)), (1, -1)):
            v = (alvo - s.furo(i))[:2]; r = np.hypot(*v)
            if r < 20 or not s.livre(i, 3): continue
            for raiz in (1, -1):                                                 # direção f tal que (alvo - furo)·X = 9, com X = Y x Z e Y = sg f
                a = np.arctan2(v[1], v[0]) + raiz * np.arccos(d / r); X = np.array([np.cos(a), np.sin(a), 0]); zl = Z * lado; Y = np.cross(zl, X); g = Y if Y @ f > 0 else -Y
                if (s.furo(i) - alvo) @ g < 20: continue
                dif = np.degrees(np.arccos(np.clip(g @ u([*f[:2], 0]), -1, 1))); op.append((dif, i, X, Y, g))
        dif, i, X, Y, g = min(op, key=lambda o: o[0]); zl = Z * lado; R = np.c_[X, Y, zl]; h = s.furo(i) + zl * s.e / 2; s.uso[i] = 1; H = es.CUBO["h"] * n; s.k.por(f"cubo_pino_{n}f", R, h, local="cubo"); s.k.por(f"parafuso_conexao_{30 if n == 1 else 42}", np.c_[X, -Y, -zl], h - zl * s.e, local="parafuso"); s.k.por("porca_10", R, h + zl * H, local="porca")
        for k in range(n):
            c = h + X * d + zl * es.CUBO["h"] * (k + .5); t = np.sort((osso.ray.intersects_location([c + g * 200], [-g])[0] - c) @ g); c = c + g * t[0]; L = float(pid.split("x")[-1]); s.k.por(pid, base(g), c - g * passa + g * L, local="pino", osso="tibia", dentro_mm=round(float(np.ptp(t)) + passa, 1)); print(f"   pino a {dif:.0f} graus do pedido, {np.ptp(t):.0f} mm de osso")
    def livres_em(s, outro, querem, g=2):
        r = []
        for a in querem:
            i = min((i for i in range(len(s.ang)) if s.livre(i, g) and outro.livre(i, g)), key=lambda i: abs((s.ang[i] - a + 180) % 360 - 180)); s.uso[i] = outro.uso[i] = 1; r.append(i)
        return r


def main():
    pasta, so = sys.argv[1], sys.argv[2:]; E = os.path.join(RAIZ, "catalogo/encaixes.json"); e = json.load(open(E, encoding="utf-8")); quer = lambda n: not so or n in so; T, F = fechado(pasta, "tibia"), fechado(pasta, "fibula")
    am = u([.72, -.69, 0]); C = (-5, 42); A, B = np.array([1.0, 0, 0]), u([1, .85, 0]); olv = (T, 4.5, 110.0)   # A: transfixa à frente da fíbula; B: paralelo à face medial
    if quer("ilizarov_na_tibia"):
        k = Quadro("ilizarov_na_tibia"); zs = (-470, -550, -665, -745); an = [Anel(k, C, z, 160) for z in zs]
        for i, a in enumerate(an):
            c = centro(T, zs[i]); a.fio(c + [0, -2 if i else -4, 0], A, 1, "fio_ilizarov_cortado_200"); com = i in (1, 2); a.fio(c, -B, -1, "fio_ilizarov_oliva_cortado_200" if com else "fio_ilizarov_cortado_200", olv if com else None)
        for a, b in ((0, 1), (2, 3)):
            for i in an[a].livres_em(an[b], (55, 125, 235, 305)):
                p = an[a].furo(i); k.por("haste_roscada_6x100", np.eye(3), [p[0], p[1], (zs[a] + zs[b]) / 2], local="haste"); [x.porca(i, l) for x in (an[a], an[b]) for l in (1, -1)]
        for i in an[1].livres_em(an[2], (40, 140, 220, 320)): p = an[2].furo(i); k.por("haste_telescopica_100", np.eye(3), [p[0], p[1], zs[2] + 2.5 + 50], local="haste"); an[2].porca(i, -1); an[1].porca(i, 1); an[1].porca(i, -1)
        k.fechar(e, [T, F], ("fio_",))
    if quer("ilizarov_tensionar_fio"):
        k = Quadro("ilizarov_tensionar_fio"); z = -550; a = Anel(k, C, z, 160); c = centro(T, z); a.fio(c, -B, -1, "fio_ilizarov_oliva_cortado_200", olv); i, j, m, v = a.fio(c + [0, -2, 0], A, 1, "fio_ilizarov_1p8x400")
        f = m + v * ((a.furo(j) - m) @ v); k.por("tensionador_de_fio", base(v), f + v * 10.5, local="tensionador"); H = u(v * .35 - np.cross(Z, v) * .94); Xc = np.cross(Z, H); R = np.c_[Xc, np.cross(H, Xc), H]; n = R @ [np.cos(np.radians(15)), 0, np.sin(np.radians(15))]
        alvo = a.furo(j) - Z * (2.5 + 2.6); k.por("chave_combinada_10", R, alvo, local="chave"); it = next(x for x in range(len(k.itens)) if k.itens[x]["peca"] == "porca_10" and np.linalg.norm(np.array(k.itens[x]["matriz_mm"])[:2, 3] - a.furo(j)[:2]) < .1); Rn = np.c_[np.cross(n, -Z), n, -Z]; k.itens[it]["matriz_mm"] = M4(Rn, a.furo(j) - Z * 2.5); k.sol[it] = (k.sol[it][0], es.soma(solido("porca_10").values()).transform(np.c_[Rn, a.furo(j) - Z * 2.5])); k.fechar(e, [T, F], ("fio_",))
    if quer("hexapode_na_tibia"):
        k = Quadro("hexapode_na_tibia"); D = 155; J = es.HEX["junta"] + es.HEX["esp"] / 2; Rh = es.raio_haste(D); z1, z2 = -525, -690; r1, r2 = 90.0, 30.0; a1, a2 = Anel(k, C, z1, D, r1, True), Anel(k, C, z2, D, r2, True); ah = es.angulos_haste(D); P = lambda z, a: np.array([C[0] + Rh * np.cos(np.radians(a)), C[1] + Rh * np.sin(np.radians(a)), z])
        for g in range(3):
            for s in (0, 1):
                a = r1 + ah[2 * g + s]; b = min((r2 + x for x in ah), key=lambda x: abs((x - a + 180) % 360 - 180)); p, q = P(z2 + J, b), P(z1 - J, a); d = q - p; L = float(np.linalg.norm(d)); d = d / L; X = u(np.cross(Z, d)); k.por("haste_hexapode_media", np.c_[X, np.cross(d, X), d], p, local="haste", deslocar_mm={"haste": round(L - 145, 2)})
                k.por("junta_hexapode", np.c_[X, np.cross(Z, X), Z], q, local="junta"); k.por("junta_hexapode", np.c_[X, np.cross(-Z, X), -Z], p, local="junta")
        print("   haste", round(L, 1)); fa = u([.10, -1, 0])
        for a, z, l in ((a1, z1, 1), (a2, z2, -1)): x, y = (am, fa) if l > 0 else (fa, am); a.cubo(centro(T, z + l * 16), x, l, 2, T); a.cubo(centro(T, z - l * 10), y, -l, 1, T)
        k.fechar(e, [T, F], ("pino_",))
    if quer("grampo_em_c_na_bacia"):
        H, Hc = fechado(pasta, "hip_bone"), fechado(pasta, "hip_contra"); y, z = 42.0, 82.0; x1 = np.sort(H.ray.intersects_location([[-200, y, z]], [[1, 0, 0]])[0][:, 0])[0]; x2 = np.sort(Hc.ray.intersects_location([[400, y, z]], [[-1, 0, 0]])[0][:, 0])[-1]; print(f"   entrada em x {x1:.1f} e {x2:.1f}: vão {x2 - x1:.1f}")
        k = Quadro("grampo_em_c_na_bacia"); R = np.array([[1, 0, 0], [0, 0, -1.0], [0, 1, 0]]); c = np.array([(x1 + x2) / 2, y, z]); k.por("grampo_pelvico_em_c", R, c, local="grampo")
        for s in (1, -1): k.por("prego_grampo_c_190", base([s, 0, 0]), c + [s * 70, 0, 0], local="prego")
        k.fechar(e, [H, Hc, fechado(pasta, "sacrum")], ("prego_",))
    for nome, o, f, d, comp, barra, ab, alt, viz in (("minifixador_no_quinto_metacarpo", "fifth_metacarpal", [.62, .78, 0], "1p6", 55, 45, 15.5, 32, "fourth_metacarpal"), ("minifixador_na_falange_proximal", "proximal_phalanx_of_second_finger_of_hand", [-.70, .70, 0], "1p25", 50, 45, 9.5, 30, "proximal_phalanx_of_third_finger_of_hand")):
        if not quer(nome): continue
        m = fechado(pasta, o); k = Quadro(nome); X = np.linalg.svd(m.vertices - m.centroid, full_matrices=False)[2][0]; X = X if X[2] > 0 else -X; f = np.array(f); f = u(f - X * (f @ X)); W = np.cross(X, f); q = (m.vertices - m.centroid) @ X; c0 = m.centroid + X * (q.max() + q.min()) / 2; cs = []
        for s in (ab, -ab):
            p = c0 + X * s; t = np.sort(m.section(X, p).vertices @ W); cs.append((t[0] + t[-1]) / 2)
        dw = np.mean(cs) - c0 @ W; print("   desvio do centro", (np.array(cs) - np.mean(cs)).round(2)); O = c0 + W * (dw - es.MINI["h"]) + f * alt; R = np.c_[X, f, W]
        for s in (ab, -ab):
            k.por(f"conector_mini_fio_{d}", R, O + X * s, local="conector")
            for g in (-1, 1):
                p = O + X * (s + g * es.MINI["xf"]) + W * es.MINI["h"]; t = np.sort((m.ray.intersects_location([p], [-f])[0] - p) @ f); fim = p + f * (t[0] + .4); k.por(f"fio_mini_cortado_{d}x{comp}", base(f), fim + f * comp, local="fio", osso=o, dentro_mm=round(float(np.ptp(t)) - .4, 1))
        k.por(f"barra_mini_3x{barra}", base(X), O + f * es.MINI["yb"] - W * es.MINI["h"], local="barra"); k.fechar(e, [m, fechado(pasta, viz)], ("fio_",))
    json.dump(e, open(E, "w", encoding="utf-8"), indent=1, ensure_ascii=False)


if __name__ == "__main__": main()
