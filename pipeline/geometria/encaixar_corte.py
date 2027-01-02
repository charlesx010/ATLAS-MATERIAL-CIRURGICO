"""Cenas de uso dos afastadores e do corte (lote 16). Rodar depois de encaixar_trauma.py.
Uso: python encaixar_corte.py <pasta com os ossos .npz>
O osso do atlas fica inteiro: serra, osteótomo e cureta aparecem na posição de trabalho, com a profundidade gravada em `no_osso_mm`."""
import json, math, os, sys
import numpy as np, trimesh
sys.path[:0] = [os.path.dirname(os.path.abspath(__file__)), os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")]
from curvar import curvar
from encaixar_hastes import fechado
from encaixar_kit import eixo, malha
from encaixar_placas import RAIZ
from encaixar_trauma import gy
un = lambda v: np.asarray(v, float) / np.linalg.norm(v)


def quadro(o, x, z):
    """Matriz com +Z da peça em z e +X o mais perto possível de x."""
    return eixo(np.asarray(o, float), z, x)


def main():
    pasta = sys.argv[1]; E = os.path.join(RAIZ, "catalogo/encaixes.json"); e = json.load(open(E, encoding="utf-8")); mont = e["_montagens"]
    F, TB, FB, H, SC, HU, M5, M4 = (fechado(pasta, n) for n in ("femur", "tibia", "fibula", "hip_bone", "scapula", "humerus", "fifth_metatarsal", "fourth_metatarsal"))
    sd = lambda m, v: -trimesh.proximity.signed_distance(m, v)             # positivo fora do osso
    def por(M, V): return V @ M[:3, :3].T + M[:3, 3]
    def item(pid, M, **k): return dict(peca=pid, **{"local": "instrumental", **k}, matriz_mm=np.round(M, 4).tolist())
    def gravar(n, it): mont[n] = it; print(f"{n}: " + ", ".join(i["peca"] + "".join(f" [{k}={i[k]}]" for k in i if k.endswith(("_mm", "graus")) and k != "matriz_mm") for i in it), flush=True)
    def chegar(pid, M, d, ossos, folga=.6, longe=70.0, partes=None, k=2):
        """Traz a peça de longe, no sentido -d, até ficar a `folga` do osso."""
        t = ler(pid); t.apply_transform(M); V = np.vstack([t.vertices[::k], t.sample(4000, seed=1)]); d = un(d); pb = [np.vstack([b.vertices, b.sample(20000, seed=1)]) for b in ossos]; lo, hi = t.bounds[0] - 3, t.bounds[1] + 3      # malha de vídeo, conferida nos dois sentidos
        def perto(s, fino=True):
            r = min(float(sd(b, V[::1 if fino else 9] + d * s).min()) for b in ossos)
            if fino:
                for q in pb: q = q - d * s; q = q[((q > lo) & (q < hi)).all(1)]; r = min(r, float(sd(t, q).min())) if len(q) else r
            return r
        a, b = None, longe
        for s in np.arange(longe, -longe, -4.0):
            if perto(s, False) < folga: a = s; break
            b = s
        while perto(b) < folga: a, b = b, b + 2
        for _ in range(8): c = (a + b) / 2; a, b = (c, b) if perto(c) < folga else (a, c)
        M = M.copy(); M[:3, 3] += d * b; return M, round(perto(b), 1)
    corte = lambda m, o, n: m.section(n, o)
    # ------------------------------------------------------------ tíbia: osteotomia de abertura medial
    ent, dob = np.array([35.0, 0, -463.0]), np.array([-19.0, 0, -446.0]); med = lambda x, z: float(TB.ray.intersects_location([[x, -200.0, z]], [[0, 1.0, 0]])[0][:, 1].mean()); ent[1] = med(24, -463); dob[1] = med(-14, -446); d = un(ent - dob)
    L = TB.ray.intersects_location([dob + d * 200], [-d])[0]; s = np.sort((L - dob) @ d); prof = float(s[-1]); print("tíbia: corte de", round(prof, 1), "mm; dobradiça a", round(float(-s[0]), 1), "mm da cortical lateral"); up = np.array([0, 0, 1.0]); AP = un(np.cross(up, d)); AP = AP if AP[1] > 0 else -AP; info = dict(no_osso_mm=round(prof, 1), dobradica_mm=round(float(-s[0]), 1))
    B = quadro([0, 0, 0], -AP * -1, d); B[:3, 3] = (ent + dob) / 2 + AP * 30 - d * 46 - up * 3; B, fb = chegar("afastador_bennett_45", B, AP, (TB, FB)); ben = item("afastador_bennett_45", B, ao_osso_mm=fb)
    dr = un([.80, -.35, -.75]); pr = np.array([0, 0, -474.0]); v = TB.section([0, 0, 1], pr).vertices; pr = v[(v @ un([1, -.45, 0])).argmax()]; nr = un([1, -.45, 0]); dr = un(nr * .55 + np.array([0, 0, -.85])); Rg = quadro(pr, nr, dr); Rg, fr = chegar("rugina_lambotte_20", Rg, nr, (TB,), .1, 40)
    gravar("tibia_osteotomia_passo_1_expor", [ben, item("rugina_lambotte_20", Rg, ao_osso_mm=fr)])
    Ms = quadro(dob, -up, d); gravar("tibia_osteotomia_passo_2_serra", [ben, item("serra_sagital", Ms, ao_osso_mm=round(float(sd(TB, por(Ms, malha("serra_sagital"))[::4]).min()), 1)), item("lamina_serra_90x19", Ms, **info)])
    e["_cortes"] = {"osteotomia_medial_da_tibia": dict(osso="tibia", dobradica_mm=dob.round(3).tolist(), direcao=d.round(5).tolist(), eixo=AP.round(5).tolist(), espessura_mm=1.3, profundidade_mm=round(prof, 1), acompanham=["femur", "patella"])}
    def bater(pid, M, cabo, L=200.0): d_ = M[:3, 2]; cabo = un(cabo - d_ * (cabo @ d_)); return item("martelo_osseo_540g", quadro(M[:3, 3] + d_ * (L + 26), d_, cabo), contato_mm=0.0)
    Mo = quadro(dob, up, d); gravar("tibia_osteotomia_passo_3_osteotomo", [ben, item("osteotomo_25", Mo, **info), bater("osteotomo_25", Mo, un(up * .9 - AP * .45))])
    # ------------------------------------------------------------ fêmur: via lateral com Bennett e serra de Gigli
    v = F.section([0, 0, 1], [0, 0, -120]).vertices; c = (v.min(0) + v.max(0)) / 2; out = []
    for pid, z, lado in (("afastador_bennett_45", -95.0, -1), ("afastador_bennett_45", -185.0, -1)):
        v = F.section([0, 0, 1], [0, 0, z]).vertices; c = (v.min(0) + v.max(0)) / 2; n = np.array([0, float(lado), 0]); db = un([-1, .10 * lado, 0]); B = quadro(c - db * 20 + n * 30, n, db); B, fb = chegar(pid, B, n, (F,)); out.append(item(pid, B, ao_osso_mm=fb))
    gravar("femur_via_lateral_com_bennett", out)
    z = -235.0; v = F.section([0, 0, 1], [0, 0, z]).vertices; c = (v.min(0) + v.max(0)) / 2; a = np.radians(np.linspace(0, 180, 37)); W = np.c_[np.cos(a), np.sin(a), 0 * a]; r = np.array([max((v - c) @ w) for w in W]); arco = None
    casco = trimesh.convex.convex_hull(np.vstack([v + [0, 0, k] for k in (-1, 1)])); pol = casco.vertices[casco.vertices[:, 2] > z][:, :2]; from scipy.spatial import ConvexHull; h = ConvexHull(pol); pol = pol[h.vertices]; c2 = pol.mean(0); pol = c2 + (pol - c2) * (1 + 2.0 / np.linalg.norm(pol - c2, axis=1))[:, None]
    ang = 62.0; d1, d2 = np.array([math.sin(math.radians(ang)), -math.cos(math.radians(ang))]), np.array([-math.sin(math.radians(ang)), -math.cos(math.radians(ang))])      # sentido das duas trações
    tang = lambda d_, s_: pol[(pol @ np.array([-d_[1], d_[0]]) * s_).argmax()]; i1, i2 = tang(d1, 1), tang(d2, -1); i = [int(np.where((pol == k).all(1))[0][0]) for k in (i1, i2)]; n_ = len(pol); cam = [pol[(i[0] + k) % n_] for k in range((i[1] - i[0]) % n_ + 1)]; cam = cam if np.mean([p[1] for p in cam]) > c2[1] else [pol[(i[0] - k) % n_] for k in range((i[0] - i[1]) % n_ + 1)]; cam = np.array(cam)
    vol = float(np.linalg.norm(np.diff(cam, axis=0), axis=1).sum()); reto = (500 - vol) / 2; T = np.vstack([cam[0] + d1 * reto, cam[0] + d1 * 30, cam, cam[-1] + d2 * 30, cam[-1] + d2 * reto]); T = np.c_[T, np.full(len(T), z)]; s = np.r_[0, np.cumsum(np.linalg.norm(np.diff(T, axis=0), axis=1))]; S_ = np.arange(0, s[-1], 2.0); T = np.stack([np.interp(S_, s, T[:, k]) for k in range(3)], 1); e["_trajetos"]["gigli_no_femur"] = np.round(np.c_[T, np.full(len(T), 1.0)], 2).tolist(); fio = curvar(malha("fio_gigli_50"), T, 499.0, 500.0); print("gigli: contato", round(float(sd(F, fio[::3]).min()), 2), "pontas", fio[malha("fio_gigli_50")[:, 2] < 2].mean(0).round(1), fio[malha("fio_gigli_50")[:, 2] > 498].mean(0).round(1))
    G = []
    for d_, zz in ((d2, 1.5), (d1, 498.5)): p_ = fio[abs(malha("fio_gigli_50")[:, 2] - zz) < 1.6].mean(0); d3 = np.r_[d_, 0]; G.append(item("cabo_gigli", quadro(p_ - d3 * .2, [0, 0, 1], d3)))
    gravar("femur_serra_de_gigli", [dict(peca="fio_gigli_50", local="instrumental", trajeto="gigli_no_femur", avanco_mm=499.0, comprimento_mm=500, contato_mm=round(float(sd(F, fio[::3]).min()), 2)), *G])
    # ------------------------------------------------------------ crista ilíaca: retirada de enxerto
    def crista(y):
        k = H.section([0, 1, 0], [0, y, 0]).vertices; top = k[k[:, 2] > k[:, 2].max() - 14]; z1 = k[:, 2].max(); f = lambda z_: (lambda q_: q_.mean(0))(k[(abs(k[:, 2] - z_) < 3)]); p, b = f(z1 - 4), f(z1 - 34); dz = un(p - b); o = H.ray.intersects_location([p + dz * 60], [-dz])[0]; return o[((o - p) @ dz).argmax()], dz
    (p0, u0), (p1, _), (p2, _) = crista(-18), crista(-30), crista(-4); tg = un(p2 - p1); Mc = quadro(p0 - u0 * 14, np.cross(u0, tg), u0); gravar("crista_iliaca_passo_1_osteotomo", [item("osteotomo_25", Mc, no_osso_mm=14.0), bater("osteotomo_25", Mc, un([.35, -1, .25]))])
    p3, u3 = crista(-18); dc = un(u3 + tg * .45 - np.array([.25, 0, 0])); Mk = quadro(p3 - dc * 6, tg, dc); gravar("crista_iliaca_passo_2_cureta", [item("cureta_8p5", Mk, no_osso_mm=6.0)])
    # ------------------------------------------------------------ quinto raio do pé: cortador de osso
    ex = un(np.linalg.svd(M5.vertices - M5.vertices.mean(0), full_matrices=False)[2][0]); c = M5.vertices.mean(0) + ex * 6 * (1 if ex[1] > 0 else -1); q_ = M5.section(ex, c).vertices; c = (q_.min(0) + q_.max(0)) / 2; lado = un(np.array([-1, -.1, .55]) - ex * (np.array([-1, -.1, .55]) @ ex)); g = 20.0
    Mc = quadro(c + lado * 31, np.cross(ex, lado), lado); V = np.vstack([por(Mc, malha("cortador_osso_dupla_acao_18", [f"mandibula_{b}"]) @ gy(s_ * g / 2).T) for b, s_ in (("a", -1), ("b", 1))]); cs = [b for b in (M5, M4)]; gravar("quinto_raio_cortador_de_osso", [item("cortador_osso_dupla_acao_18", Mc, abertura_graus=g, ao_osso_mm=round(min(float(sd(b, V).min()) for b in cs), 1))])
    # ------------------------------------------------------------ ombro: Fukuda atrás da glenoide, com o úmero afastado
    dh = sd(HU, SC.triangles_center); k = dh < 9; from scipy.optimize import least_squares; ch = HU.triangles_center; k2 = sd(SC, ch) < 9; A = ch[k2]; f = least_squares(lambda x: np.linalg.norm(A - x[:3], axis=1) - x[3], [*(A.mean(0) + [-20, 0, 0]), 24]); cc, rc = f.x[:3], f.x[3]; vis = k & ((SC.face_normals * un3(cc - SC.triangles_center)).sum(1) > .75); G_ = SC.triangles_center[vis]; ar = SC.area_faces[vis]; c = (G_ * ar[:, None]).sum(0) / ar.sum(); n = un((SC.face_normals[vis] * ar[:, None]).sum(0)); print("cabeça", cc.round(1), round(rc, 1), "glenoide", c.round(1), "normal", n.round(2), "área", round(float(ar.sum())))
    atras = un(np.array([0, 1.0, 0]) - n * n[1]); borda = float(((G_ - c) @ atras).max()); Mf = quadro(c + atras * (borda + 4.5 - 54.0) + n * 3, n, -atras); Mf, ff = chegar("afastador_fukuda", Mf, n, (SC,), .4, 40, k=1); Fk = ler("afastador_fukuda"); Fk.apply_transform(Mf); VF = np.vstack([Fk.vertices[::2], Fk.sample(4000, seed=1)]); mv = un(n * .8 + atras * .6); Vh = HU.vertices[HU.vertices[:, 2] > cc[2] - 60]; livre = lambda s_: min(float(sd(SC, Vh[::2] + mv * s_).min()), float(sd(HU, VF - mv * s_).min()), float(sd(Fk, Vh[::2] + mv * s_).min())); s_ = next(x for x in np.arange(0, 60, 1.0) if livre(x) > .8); print("úmero afastado", s_, "mm", "antes", round(livre(0), 1))
    K = np.eye(4); K[:3, 3] = mv * s_; e["_poses"]["umero_afastado"] = [{"ossos": ["humerus", "ulna", "radius", "scaphoid", "lunate", "triquetrum", "pisiform", "trapezium", "trapezoid", "capitate", "hamate", "metacarpal", "phalanx"], "matriz_mm": np.round(K, 4).tolist()}]; gravar("ombro_fukuda_na_glenoide", [item("afastador_fukuda", Mf, ao_osso_mm=ff, umero_a_mm=round(float(sd(HU, VF - mv * s_).min()), 1))])
    json.dump(e, open(E, "w", encoding="utf-8"), indent=1, ensure_ascii=False)


def un3(v): return v / np.linalg.norm(v, axis=1)[:, None]


def ler(pid):
    p = os.path.join(RAIZ, "build/hi", pid); return trimesh.util.concatenate([trimesh.Trimesh(d["v"], d["t"], process=False) for d in (np.load(os.path.join(p, f)) for f in sorted(os.listdir(p)) if f.endswith(".npz"))])


if __name__ == "__main__":
    main()
