"""Monta os fixadores externos: pinos no osso, barras posicionadas por cálculo e conectores no ângulo real. Rodar depois de encaixar_hastes.py.
Uso: python encaixar_externo.py <pasta com os ossos .npz> [montagem ...]
Cada barra é uma reta que precisa ficar à distância exata da soma das duas garras de cada pino ou barra a que se prende."""
import itertools, json, os, sys
import numpy as np, trimesh
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import externo
from manifold3d import Manifold
from nucleo import QUALIDADE, de_malha
from encaixar_anatomicas import RAIZ, M4, osso
from encaixar_hastes import fechado
G = externo.GARRAS; u = lambda v: np.asarray(v, float) / np.linalg.norm(v)
_m = {}


def solido(pid):
    if pid not in _m: _m[pid] = Manifold.batch_boolean([p for p, _ in externo.obter(pid)(QUALIDADE["web"]).values()], __import__("manifold3d").OpType.Add)
    return _m[pid]


class Quadro:
    """Uma montagem em construção. linhas: nome -> (ponto, direção, tipo de garra, meio comprimento para cada lado)."""
    def __init__(s, nome, ossos): s.nome, s.ossos, s.itens, s.linhas, s.solidos, s.folgas = nome, ossos, [], {}, [], []
    def por(s, pid, R, t, **k): s.itens.append(dict(peca=pid, **k, matriz_mm=M4(R, t))); s.solidos.append((pid, k.get("local"), solido(pid).transform(np.c_[R, t])))
    def pino(s, n, o, centro, fora, pid, passa=1.5, prof=None):
        """Pino por `centro`, saindo do osso na direção `fora`. passa: mm além da segunda cortical; prof: profundidade fixa a partir da entrada."""
        m = s.ossos[o]; f = u(fora); c = np.asarray(centro, float); x = m.ray.intersects_location([c - f * 150], [f])[0]; h = np.sort((x - c) @ f)
        dentro = [(a, b) for a, b in zip(h[::2], h[1::2]) if a - .5 <= 0 <= b + .5] or [(h[0], h[-1])]; longe, perto = dentro[0]; L = float(pid.split("x")[-1]); fim = perto - prof if prof else longe - passa; rosca = externo.PINOS[pid.rsplit("x", 1)[0]]["rc"]
        d = externo.PINOS[pid.rsplit("x", 1)[0]]["d"]; s.por(pid, base(f), c + f * (fim + L), local="pino", osso=o, dentro_mm=round(perto - fim, 1), passa_da_cortical_mm=round(longe - fim, 1) if not prof else None); s.linhas[n] = (c + f * perto, f, f"pino_{d:.0f}", (0, L - (perto - fim)))
    def barra(s, n, p, d, pid, liga, resto=None):
        """p, d: palpite. liga: [(linha, parte)], ou seja, a que ela se prende. O cálculo anda o mínimo a partir do palpite até encostar nas garras."""
        p, d = np.asarray(p, float), u(d); tipo = "barra_" + pid.split("_")[-1].split("x")[0]; alvo = []; H = G[tipo]["h"]
        for l in liga: q, e, t, _ = s.linhas[l]; w = np.cross(e, d); sg = np.sign((p - q) @ w) or 1; alvo.append((q, e, (H + G[t]["h"]), sg))
        def erro(x):
            D = u(d + x[3:] / 100); return np.array([sg * ((p + x[:3] - q) @ u(np.cross(e, D))) - h for q, e, h, sg in alvo])
        x = np.zeros(6)
        for _ in range(60):
            r = erro(x)
            if abs(r).max() < 1e-7: break
            J = np.array([(erro(x + 1e-4 * np.eye(6)[k]) - r) / 1e-4 for k in range(6)]).T; dx = np.linalg.pinv(J) @ r; x -= dx * min(1, 25 / max(1e-9, np.linalg.norm(dx)))
        assert abs(erro(x)).max() < 1e-3, (s.nome, n, erro(x)); P_, D_ = p + x[:3], u(d + x[3:] / 100); L = float(pid.split("x")[-1]); s.por(pid, base(D_), P_, local="barra", anda_mm=round(float(np.linalg.norm(x[:3])), 1)); s.linhas[n] = (P_, D_, tipo, (-L / 2, L / 2)); s._liga = getattr(s, "_liga", []) + [(l, n) for l in liga]
    def prender(s):
        """Escolhe, para cada conector, o lado do parafuso sem colisão."""
        for a, b in s._liga:
            (p1, d1, t1, e1), (p2, d2, t2, e2) = s.linhas[a], s.linhas[b]; n = u(np.cross(d1, d2)); n = n if (p2 - p1) @ n > 0 else -n; g1, g2 = G[t1], G[t2]; fixo = [x for x in s.solidos]
            A = np.array([np.cross(n, d1), np.cross(n, d2)]); melhor = None; f2 = "parafuso"
            for s1, s2 in itertools.product((1, -1), (1, -1)):                          # parafuso a a1 de uma reta e a a2 da outra
                x = np.linalg.lstsq(np.vstack([A, n]), [A[0] @ p1 + s1 * g1["a"], A[1] @ p2 + s2 * g2["a"], p1 @ n + g1["h"]], rcond=None)[0]; pecas = []
                for p, d, t, g, z, fim in ((p1, d1, t1, g1, -n, "porca"), (p2, d2, t2, g2, n, f2)):
                    X = p - x; X = u(X - z * (X @ z) - d * (X @ d)); R = np.c_[X, np.cross(z, X), z]; pecas.append((f"garra_{t}_{fim}", R))
                so = [solido(q).transform(np.c_[R, x]) for q, R in pecas]; col = sum((k ^ m).volume() for k in so for _, _, m in fixo) + sum(200 * s.toca(k) for k in so); w1, w2 = (x - p1) @ d1, (x - p2) @ d2; r = 12; col += 500 * (w1 < e1[0] + r) + 500 * (w1 > e1[1] - r) + 500 * (w2 < e2[0] + r) + 500 * (w2 > e2[1] - r)
                if melhor is None or col < melhor[0] - 1e-6: melhor = (col, x, pecas, so)
            col, x, pecas, so = melhor; print(f"   {a}–{b}: ângulo {np.degrees(np.arccos(abs(d1 @ d2))):.0f}, distância {abs((p2 - p1) @ n):.2f} de {g1['h'] + g2['h']:.2f}, colisão {col:.1f}", "<<<" if col > 3 else "", flush=True)
            for (q, R), _ in zip(pecas, so): s.por(q, R, x, local="garra", liga=[a, b])
    def toca(s, k):
        b = np.array(k.bounding_box()).reshape(2, 3); return sum((k ^ m).volume() > 1 for m in s.mos if not (np.any(np.array(m.bounding_box()).reshape(2, 3)[0] > b[1]) or np.any(np.array(m.bounding_box()).reshape(2, 3)[1] < b[0])))
    def fechar(s, e):
        s.prender(); bar = [x for x in s.solidos if x[1] in ("garra", "barra", "pinca")]; pin = [x for x in s.solidos if x[1] == "pino"]; V = np.vstack([np.asarray(m.to_mesh().vert_properties[:, :3]) for _, _, m in bar]); dist = min(float(-trimesh.proximity.signed_distance(o, V[::5]).max()) for o in s.ossos.values())
        pp = min([float((a[2].min_gap(b[2], 60))) for a, b in itertools.combinations(pin, 2)] or [99]); print(f"{s.nome}: {len(s.itens)} peças, quadro a {dist:.0f} mm do osso, pinos a {pp:.1f} mm entre si | " + ", ".join(f"{i['osso']} {i['dentro_mm']} mm" for i in s.itens if i.get("osso")), flush=True)
        s.itens.sort(key=lambda i: {"pino": 0, "pinca": 1, "barra": 2, "garra": 3}[i["local"]]); [i.pop("passa_da_cortical_mm") for i in s.itens if i.get("passa_da_cortical_mm", 0) is None]; s.itens[0]["quadro_ao_osso_mm"] = round(dist, 1); e["_montagens"][s.nome] = s.itens


def eixo_dos_pinos(k, ns):
    """Direção da barra: no plano dos pinos e perpendicular a eles."""
    a, b = k.linhas[ns[0]], k.linhas[ns[-1]]; v = a[0] - b[0]; return u(v - a[1] * (v @ a[1]))


def base(z):
    z = u(z); r = np.array([1.0, 0, 0]) if abs(z[0]) < .9 else np.array([0, 1.0, 0]); x = u(r - z * (r @ z)); return np.c_[x, np.cross(z, x), z]


def centro(m, z):
    """Centro da seção do osso na altura z."""
    from shapely.ops import polylabel
    s = m.section([0, 0, 1], [0, 0, z]); p, T = s.to_2D(); q = max(p.polygons_full, key=lambda k: k.area); c = polylabel(q, .5); return (T @ [c.x, c.y, 0, 1])[:3]


def alinhados(ms, zs, f):
    """Centros do osso em cada altura, deslocados o mínimo para os pinos paralelos a f ficarem no mesmo plano (como com o guia de pinos)."""
    C = np.array([centro(m, z) for m, z in zip(ms, zs)]); w = u(np.cross([0, 0, 1.0], f)); y = C @ w; a = np.polyfit(zs, y, 1); dy = np.polyval(a, zs) - y; print("   pinos fora do centro do osso:", dy.round(1)); return C + dy[:, None] * w


def corredor(m, pts, dirs, prof, n=40):
    """Melhor entrada e direção: maior distância mínima até a superfície ao longo de `prof` mm, depois dos 8 mm iniciais."""
    melhor = None
    for d in dirs:
        d = u(d); q = pts[:, None] + d * np.linspace(10, prof, 12)[None, :, None]; s = trimesh.proximity.signed_distance(m, q.reshape(-1, 3)).reshape(len(pts), -1).min(1); i = int(s.argmax())
        if melhor is None or s[i] > melhor[0]: melhor = (float(s[i]), pts[i], d)
    return melhor


def main():
    pasta, so = sys.argv[1], sys.argv[2:]; E = os.path.join(RAIZ, "catalogo/encaixes.json"); e = json.load(open(E, encoding="utf-8")); B = {n: fechado(pasta, n) for n in ("femur", "tibia", "fibula", "talus", "calcaneus", "patella", "first_metatarsal", "second_metatarsal", "medial_cuneiform", "navicular", "hip_bone", "hip_contra", "radius", "ulna", "second_metacarpal", "third_metacarpal", "first_metacarpal", "scaphoid", "trapezium")}
    def q(n, *os_): k = Quadro(n, {o: B[o] for o in os_}); k.mos = [de_malha(B[o].vertices, B[o].faces) for o in os_]; return k
    quer = lambda n: not so or n in so; Z = np.array([0, 0, 1.0]); T, F = B["tibia"], B["femur"]; am = u([.72, -.69, 0]); pe = ("tibia", "fibula", "talus", "calcaneus", "first_metatarsal", "second_metatarsal", "medial_cuneiform", "navicular")
    lado = lambda f, s=1: u(np.cross(Z, f)) * s

    if quer("fixador_uniplanar_na_tibia"):
        k = q("fixador_uniplanar_na_tibia", "tibia", "fibula")
        for n, c in zip("abcd", alinhados([T] * 4, (-505, -560, -655, -710), am)): k.pino(n, "tibia", c, am, "pino_schanz_5p0x150")
        for n, h in (("b1", 42), ("b2", 78)): k.barra(n, np.mean([k.linhas[i][0] for i in "abcd"], 0) + am * h + lado(am) * 15.3, eixo_dos_pinos(k, "abcd"), "barra_carbono_11x300", "abcd")
        k.fechar(e)
    if quer("fixador_modular_na_tibia"):
        k = q("fixador_modular_na_tibia", "tibia", "fibula"); f1, f2 = u([.62, -.78, 0]), u([.80, -.60, 0])
        for n, z, f in (("a", -490, f1), ("b", -560, am), ("c", -660, am), ("d", -725, f2)): k.pino(n, "tibia", centro(T, z), f, "pino_schanz_5p0x150")
        for n, i, j, sg in (("b1", "a", "b", 1), ("b2", "c", "d", -1)): k.barra(n, (k.linhas[i][0] + k.linhas[j][0]) / 2 + am * 46 + lado(am) * 15.3 * sg - Z * 25 * sg, eixo_dos_pinos(k, (i, j)), "barra_carbono_11x150", (i, j))
        (x, dx, *_), (y, dy, *_) = k.linhas["b1"], k.linhas["b2"]; p, q_ = x - dx * 30, y + dy * 30; k.barra("b3", (p + q_) / 2 + am * 18, p - q_, "barra_carbono_11x150", ("b1", "b2")); k.fechar(e)
    if quer("fixador_com_pinca_multipino_na_tibia"):
        k = q("fixador_com_pinca_multipino_na_tibia", "tibia", "fibula")
        for n, z in (("p", -530), ("d", -690)):
            c = (centro(T, z + 20) + centro(T, z - 20)) / 2; ex = u(centro(T, z + 20) - centro(T, z - 20)); f = u(am - ex * (am @ ex))
            for i, g in (("1", 20), ("2", -20)): k.pino(n + i, "tibia", c + ex * g, f, "pino_schanz_5p0x150")
            pinca(k, n, (k.linhas[n + "1"][0] + k.linhas[n + "2"][0]) / 2 + f * 45, ex, f)
        for n, sg in (("b1", "a"), ("b2", "b")): x, y = k.linhas["p" + sg], k.linhas["d" + sg]; w = u(np.cross(Z, x[1])); w = w if w @ am > 0 else -w; k.barra(n, (x[0] + y[0]) / 2 + x[1] * 44 + w * 18, Z, "barra_carbono_11x250", ("p" + sg, "d" + sg))
        k.fechar(e)
    if quer("fixador_no_femur"):
        k = q("fixador_no_femur", "femur", "hip_bone", "patella"); f = u([-1, -.18, 0])
        for n, c in zip("abcd", alinhados([F] * 4, (-95, -150, -260, -315), f)): k.pino(n, "femur", c, f, "pino_schanz_5p0x200")
        for n, h in (("b1", 78), ("b2", 114)): k.barra(n, np.mean([k.linhas[i][0] for i in "abcd"], 0) + f * h + lado(f, -1) * 15.3, eixo_dos_pinos(k, "abcd"), "barra_carbono_11x350", "abcd")
        k.fechar(e)
    if quer("fixador_de_joelho_em_ponte"):
        k = q("fixador_de_joelho_em_ponte", "femur", "tibia", "fibula", "patella"); fa = u([-.45, -.89, 0]); ta = u([.55, -.83, 0])
        for n, o, z, f, pid in (("a", "femur", -190, fa, "pino_schanz_5p0x200"), ("b", "femur", -270, fa, "pino_schanz_5p0x200"), ("c", "tibia", -580, ta, "pino_schanz_5p0x150"), ("d", "tibia", -650, ta, "pino_schanz_5p0x150")): k.pino(n, o, centro(B[o], z), f, pid)
        k.barra("b1", (k.linhas["a"][0] + k.linhas["b"][0]) / 2 + fa * 75 + lado(fa) * 15.3 - Z * 62, eixo_dos_pinos(k, "ab"), "barra_carbono_11x250", "ab"); k.barra("b2", (k.linhas["c"][0] + k.linhas["d"][0]) / 2 + ta * 75 + lado(ta) * 15.3 + Z * 62, eixo_dos_pinos(k, "cd"), "barra_carbono_11x250", "cd")
        (x, dx, *_), (y, dy, *_) = k.linhas["b1"], k.linhas["b2"]; n = u(np.cross(Z, y - x)); n = n if n[1] < 0 else -n
        for n_, sg, g in (("b3", 1, (8, 92)), ("b4", -1, (92, 8))): p, q_ = x - dx * g[0], y + dy * g[1]; k.barra(n_, (p + q_) / 2 + n * sg * 18, p - q_, "barra_carbono_11x300", ("b1", "b2"))
        k.fechar(e)
    if quer("fixador_de_tornozelo_em_delta"):
        k = q("fixador_de_tornozelo_em_delta", *pe); z = -640; f = u([.35, -.94, 0]); c = (centro(T, z + 20) + centro(T, z - 20)) / 2; ex = u(centro(T, z + 20) - centro(T, z - 20)); f = u(f - ex * (f @ ex))
        for i, g in (("1", 20), ("2", -20)): k.pino("p" + i, "tibia", c + ex * g, f, "pino_schanz_5p0x150")
        pinca(k, "p", (k.linhas["p1"][0] + k.linhas["p2"][0]) / 2 + f * 48, ex, f); m = B["calcaneus"]; cc = np.array([0, 66, -823.0]); x = m.ray.intersects_location([cc - [100, 0, 0]], [[1, 0, 0]])[0][:, 0]; cc[0] = (x.min() + x.max()) / 2
        k.por("pino_transfixante_calcaneo_5p0x300", base([1, 0, 0]), cc + [150, 0, 0], local="pino", osso="calcaneus", dentro_mm=round(float(np.ptp(x)), 1)); k.linhas["cal"] = (cc, np.array([1.0, 0, 0]), "pino_5", (-150, 150))
        mt = B["first_metatarsal"]; r = mt.vertices; c1 = r[abs(r[:, 1] + 62) < 6].mean(0); fm = u([.75, -.15, .55]); k.pino("mt", "first_metatarsal", c1, fm, "pino_schanz_hibrido_3p0_5p0x120")
        for n, sg, px in (("med", "a" if k.linhas["pa"][1][0] > 0 else "b", 1), ("lat", "b" if k.linhas["pa"][1][0] > 0 else "a", -1)):
            y = k.linhas["p" + sg]; x1, x2 = y[0] + y[1] * 42, cc + np.array([px * 92, 0, 0]); d = x1 - x2; w = u(np.cross(d, [1, 0, 0])); w = w if w[1] > 0 else -w; k.barra(n, (x1 + x2) / 2 + w * 8, d, "barra_carbono_11x350", ("p" + sg, "cal"))
        y = k.linhas["mt"]; x1, x2 = y[0] + y[1] * 62, cc + np.array([66, 0, 0]); k.barra("pe", (x1 + x2) / 2 + [0, 0, -8], x1 - x2, "barra_carbono_11x200", ("mt", "cal")); k.fechar(e)
    esp = lambda p: np.array([164 - p[0], p[1], p[2]])                                       # lado oposto da bacia
    H = B["hip_bone"]; V = H.vertices
    if quer("fixador_pelvico_supra_acetabular"):
        k = q("fixador_pelvico_supra_acetabular", "hip_bone", "hip_contra"); P_ = trimesh.sample.sample_surface(H, 60000, seed=1)[0]; z0 = 48; P_ = P_[(P_[:, 2] > 36) & (P_[:, 2] < 62) & (P_[:, 1] < -18) & (P_[:, 0] < 10)][::4]
        dirs = [[np.sin(np.radians(a)) * np.cos(np.radians(b)), np.cos(np.radians(a)) * np.cos(np.radians(b)), np.sin(np.radians(b))] for a in range(20, 31, 2) for b in range(10, 21, 2)]; g, p, d = corredor(H, P_, dirs, 75); print(f"supra-acetabular: raio livre {g:.1f} mm, entrada {p.round()}, direção {d.round(2)}")
        k.pino("r", "hip_bone", p + d * 20, -d, "pino_schanz_5p0x200", prof=75); k.pino("l", "hip_contra", esp(p + d * 20), esp(-d) - [164, 0, 0], "pino_schanz_5p0x200", prof=75)
        a, b = k.linhas["r"], k.linhas["l"]; meio = np.array([82, a[0][1] - 128, a[0][2] + 8]); x = a[0] + a[1] * 88
        k.barra("b1", (x + meio) / 2 + [12, 0, 14], meio - x, "barra_carbono_11x300", ("r",)); cruzar(k, "l", esp(x), "barra_carbono_11x300"); k.fechar(e)
    if quer("fixador_pelvico_na_crista"):
        k = q("fixador_pelvico_na_crista", "hip_bone", "hip_contra"); eias = V[(V[:, 2] > 60)][V[(V[:, 2] > 60)][:, 1].argmin()]; P_ = trimesh.sample.sample_surface(H, 90000, seed=2)[0]; n_ = []; print("EIAS", eias.round())
        dirs = [[np.sin(np.radians(a)), np.cos(np.radians(a)) * np.sin(np.radians(b)), -np.cos(np.radians(a)) * np.cos(np.radians(b))] for a in range(-5, 46, 5) for b in range(15, 61, 5)]; grupos = []
        for dist in (24, 52): q_ = P_[(abs(np.linalg.norm(P_ - eias, axis=1) - dist) < 4) & (P_[:, 2] > eias[2]) & (P_[:, 1] > eias[1])]; grupos.append(q_[q_[:, 2] > q_[:, 2].max() - 7])
        m_ = max(([corredor(H, q_, [d], 45) for q_ in grupos] for d in dirs), key=lambda c: min(x[0] for x in c))                       # a mesma direção nos dois pinos
        for i, (g, p, d) in enumerate(m_): print(f"crista {i}: raio livre {g:.1f} mm, entrada {p.round()}, direção {d.round(2)}"); k.pino(f"r{i}", "hip_bone", p + d * 15, -d, "pino_schanz_5p0x200", prof=45); k.pino(f"l{i}", "hip_contra", esp(p + d * 15), esp(-d) - [164, 0, 0], "pino_schanz_5p0x200", prof=45)
        for s_ in "rl":
            a, b = k.linhas[s_ + "0"], k.linhas[s_ + "1"]; x, y = a[0] + a[1] * 95, b[0] + b[1] * 95; k.barra("s" + s_, (x + y) / 2 + [(-15 if s_ == "r" else 15), 0, 0] + u(x - y) * 42, x - y, "barra_carbono_11x200", (s_ + "0", s_ + "1"))
        a, b = k.linhas["sr"], k.linhas["sl"]; x, y = a[0] + a[1] * 62 * np.sign(-a[1][1]), b[0] + b[1] * 62 * np.sign(-b[1][1]); meio = np.array([82, min(x[1], y[1]) - 45, (x[2] + y[2]) / 2 - 10])
        k.barra("b1", (x + meio) / 2 + [12, 0, 18], meio - x, "barra_carbono_11x250", ("sr",)); cruzar(k, "sl", y, "barra_carbono_11x250"); k.fechar(e)
    if quer("fixador_de_punho_em_ponte"):
        k = q("fixador_de_punho_em_ponte", "radius", "ulna", "second_metacarpal", "third_metacarpal", "first_metacarpal", "scaphoid", "trapezium"); f = u([-.62, .78, 0]); M2 = B["second_metacarpal"]
        os_ = ("radius", "radius", "second_metacarpal", "second_metacarpal")
        for n, o, c in zip("abcd", os_, alinhados([B[o] for o in os_], (-395, -425, -566, -592), f)): k.pino(n, o, c, f, "pino_schanz_3p0x100", passa=.8)
        for n, h in (("b1", 32), ("b2", 52)): k.barra(n, np.mean([k.linhas[i][0] for i in "abcd"], 0) + f * h + lado(f, 1) * 9, eixo_dos_pinos(k, "abcd"), "barra_carbono_5x250", "abcd")
        k.fechar(e)
    json.dump(e, open(E, "w", encoding="utf-8"), indent=1, ensure_ascii=False)


def cruzar(k, preso, y, pid):
    """Segunda barra da pelve: do lado esquerdo até cruzar a primeira (b1) na linha média (x = 82 mm)."""
    p, d, *_ = k.linhas["b1"]; m = p + d * ((82 - p[0]) / d[0]); n = u(np.cross(d, y - m)); n = n if n[2] > 0 else -n; q, e_, *_ = k.linhas[preso]; w = u(np.cross(e_, d)); w = w if w[2] > 0 else -w; y = y + w * 15 * (1 if preso == "l" else 0); m = m + n * 18; v = u(m - y); L = float(pid.split("x")[-1]); k.barra("b2", y + v * (L / 2 - 30), -v, pid, (preso, "b1"))


def pinca(k, n, c, ex, f):
    """Pinça multipino: fila de furos em ex, pinos em f."""
    ex, f = u(ex), u(f); R = np.c_[ex, np.cross(f, ex), f]; k.por("pinca_multipino_5f", R, c, local="pinca"); a = np.radians(externo.POSTE["ang"])
    for nome, sg in (("a", 1), ("b", -1)): k.linhas[n + nome] = (c + R @ [0, sg * externo.POSTE["y"], externo.POSTE["z"]], R @ [0, sg * np.cos(a), np.sin(a)], "barra_11", (6, externo.POSTE["comp"]))


if __name__ == "__main__": main()
