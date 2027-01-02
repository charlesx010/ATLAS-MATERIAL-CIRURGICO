"""Monta a artroplastia de joelho (lote 19) no fêmur, na tíbia e na patela do atlas. Rodar depois de ossos.py e posicoes.py.
Uso: python encaixar_joelho_artro.py <pasta npz>
Regra: o fêmur do atlas não se move. O corte distal tira 9 mm do côndilo medial; a tíbia é cortada onde o inserto de 10 mm encosta no componente femoral, com 3 graus de inclinação posterior. A patela é levada para a frente só na cena.
Grava em `_montagens` as peças e em `_artroplastia` os cortes do osso (malhas pequenas, em mm, no osso do lado direito em extensão) e as cavidades."""
import json, os, sys
import numpy as np, trimesh
from manifold3d import Manifold
from scipy.optimize import minimize_scalar
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import joelho_artro as ja
from encaixar_anatomicas import RAIZ, osso
from encaixar_quadril import M4, lista, malha, por, sd, un
from nucleo import QUALIDADE, de_malha
W = QUALIDADE["web"]; E = os.path.join(RAIZ, "catalogo/encaixes.json"); R = np.radians
FLEXAO, INCLINACAO, EXTERNA = 4.0, 3.0, 3.0                                # flexão do fêmur, inclinação posterior da tíbia, rotação externa sobre a linha dos côndilos posteriores


def canal(nome):
    z = np.load(f"{RAIZ}/build/ossos/{nome}/cortical.npz", allow_pickle=True); n = int(z["externa"]); V, T = z["v"].astype(float), z["t"]; return trimesh.Trimesh(V, T[:n]), trimesh.Trimesh(V, T[n:][:, ::-1])


def base(z, giro):
    """Quadro com eixo +Z dado e giro (graus) em torno dele a partir do eixo X do atlas."""
    z = un(z); x = un(np.array([1.0, 0, 0]) - z * z[0]); y = np.cross(z, x); c, s = np.cos(R(giro)), np.sin(R(giro)); return np.c_[x * c + y * s, y * c - x * s, z]


_c = {}
def solido(pid):
    if pid not in _c: _c[pid] = ja.soma(x[0] for x in ja.PECAS[pid](W).values())
    return _c[pid]
def em(pid, M): return solido(pid).transform(np.asarray(M, float)[:3])
def T(v): return M4(np.eye(3), v)


def prisma_x(pts, x0, x1): return ja.xprisma(pts, x0, x1)


def main():
    Fe, Ic = canal("femur"); Ti, It = canal("tibia"); Pa = osso(sys.argv[1], "patella"); e = json.load(open(E, encoding="utf-8")); mont = e["_montagens"]; A = e["_artroplastia"]; item = lambda pid, M, **k: dict(peca=pid, matriz_mm=lista(M), **k)
    for k in [k for k in mont if k.startswith("joelho_artro_")]: del mont[k]; A.pop(k, None)
    # ------------------------------------------------------------ quadros
    V = Ti.vertices; zb = V[:, 2].min(); s = Ti.section([0, 0, 1], [0, 0, zb + 18]).vertices; torno = (s.min(0) + s.max(0)) / 2; joelho = np.array([7.0, 25.5, -438.6]); eixo = un(joelho - torno)
    v = Fe.vertices; post = [v[(v[:, 2] < -385) & (abs(v[:, 0] - x) < 12)] for x in (-19.7, 32.1)]; p0, p1 = [q[q[:, 1].argmax()] for q in post]; linha = float(np.degrees(np.arctan2(p1[1] - p0[1], p1[0] - p0[0]))); giro = linha - EXTERNA
    incl = lambda g, a: un(a + np.cross(np.cross(a, [0, 1.0, 0]), a) * np.tan(R(g)))      # inclina o eixo para trás (g > 0)
    RF = base(incl(0, un([eixo[0], -np.sin(R(FLEXAO)), 1])), giro); RT = base(incl(INCLINACAO, eixo), giro); R0 = base(eixo, giro); print("linha dos côndilos posteriores", round(linha, 2), "giro", round(giro, 2), "eixo da tíbia", eixo.round(4))
    L = (v[v[:, 2] < -380] - [0, 0, -428.6]) @ RF; med, lat = L[L[:, 0] > 12], L[L[:, 0] < -2]; dist = med[:, 2].min(); cut = dist + ja.ESP; sec = L[abs(L[:, 2] - cut) < .8]; xc = (sec[:, 0].min() + sec[:, 0].max()) / 2 - 2.0; yp = (med[:, 1].max() + lat[:, 1].max()) / 2; o = RF @ np.array([xc, yp - ja.AP_POST, dist]) + [0, 0, -428.6]; MF = M4(RF, o)
    inv = lambda M, q: (np.asarray(q) - M[:3, 3]) @ M[:3, :3]; lf = inv(MF, v[v[:, 2] < -340]); dl = -lf[lf[:, 0] < -8][:, 2].min() + 0.0
    ant = [lf[(abs(lf[:, 2] - z) < 2)][:, 1].min() for z in (30, 40, 50)]; print("fêmur: origem", o.round(1), "ressecção distal medial 9,0 lateral", round(float(ja.ESP + dl), 1), "posterior med/lat", *(round(float(ja.ESP - ja.AP_POST + q.max()), 1) for q in (lf[lf[:, 0] > 12][:, 1], lf[lf[:, 0] < -8][:, 1])), "cortical anterior em y", np.round(ant, 1), "largura no corte", round(float(np.ptp(sec[:, 0])), 1))
    def pousar(fem, ins, RT=RT, MF=MF, dx=0.0, tray=None, ys=None):
        """Acha a altura e o y da bandeja em que o inserto encosta no fêmur, com o fundo do prato sob o côndilo."""
        fm = em(fem, MF); im = solido(ins); best = None; base0 = MF[:3, 3] + RT @ np.array([dx, ja.CONTATO_Y, 0]); esp = float(ins.split("x")[-1]) if "uni" not in ins else float(ins.split("_")[-1])
        for dy in (ys if ys is not None else np.arange(-7, 3.1, 1.0)):
            a, b = -6.0, 4.0
            for _ in range(12):
                m = (a + b) / 2; M = M4(RT, base0 + RT @ np.array([0, dy, -esp + m]))
                if (fm ^ im.transform(M[:3])).volume() > .02: b = m
                else: a = m
            if best is None or a > best[0]: best = (a, dy, M4(RT, base0 + RT @ np.array([0, dy, -esp + a - .08])))
        print("  ", fem, ins, "altura", round(best[0], 2), "dy", best[1], "folga", round(fm.min_gap(im.transform(best[2][:3]), 5), 3)); return best[2]
    cr, ps = "componente_femoral_cr_5", "componente_femoral_ps_5"
    MT = pousar(cr, "inserto_tibial_cr_71x10"); MPS = pousar(ps, "inserto_tibial_ps_71x10"); MUC = pousar(cr, "inserto_tibial_ultracongruente_71x10", ys=[-5.0]); MR = pousar(cr, "inserto_tibial_rotatorio_71x10")
    def cobertura(M, w, t=Ti):
        s = t.section(M[:3, 2], M[:3, 3] - M[:3, 2] * .3); P2 = [inv(M, d)[:, :2] for d in s.discrete]; P2 = max(P2, key=len); from matplotlib.path import Path
        c = np.vstack([np.asarray(k) for k in ja.contorno_tibial(w).to_polygons()]); osso_ = Path(P2); from scipy.spatial import cKDTree
        d = cKDTree(np.vstack([np.linspace(a, b, 8) for a, b in zip(P2[:-1], P2[1:])])).query(c)[0]; f = ~osso_.contains_points(c); g = np.stack(np.meshgrid(np.linspace(-50, 50, 200), np.linspace(-40, 40, 160)), -1).reshape(-1, 2); a = osso_.contains_points(g); b = Path(c).contains_points(g); return dict(ultrapassa_mm=round(float(d[f].max() if f.any() else 0), 1), cobertura=round(float((a & b).sum() / a.sum()), 2))
    for w in ja.AP_T: print("  bandeja", w, cobertura(MT, w), "PS", cobertura(MPS, w))
    def plat(M):
        """Espessura de osso retirada nos pontos de contato lateral e medial."""
        k = [M[:3, 3] + M[:3, :3] @ np.array([x, 2.0, 40.0]) for x in (-21, 21)]; return [round(float(40 - min((h - o_) @ -M[:3, 2] for h in Ti.ray.intersects_location([o_], [-M[:3, 2]])[0])), 1) for o_ in k]
    print("tíbia: ressecção lateral/medial", plat(MT), "bandeja em", MT[:3, 3].round(1))
    A["joelho"] = dict(femur_mm=lista(MF), tibia_mm=lista(MT), flexao_graus=FLEXAO, inclinacao_posterior_graus=INCLINACAO, rotacao_externa_graus=EXTERNA, resseccao_lateral_medial_tibia_mm=plat(MT), **cobertura(MT, 71))
    # ------------------------------------------------------------ patela
    vp = Pa.vertices; esp = float(np.ptp(vp[:, 1])); yc = vp[:, 1].max() - 8.5; sp = Pa.section([0, 1.0, 0], [0, yc, 0]).vertices; cp = (sp.min(0) + sp.max(0)) / 2; print("patela: espessura", round(esp, 1), "resta", round(esp - 8.5, 1), "corte", np.ptp(sp, axis=0).round(1)[[0, 2]], "centro", cp.round(1))
    RP = np.c_[[-1.0, 0, 0], [0, 0, 1.0], [0, 1.0, 0]]; fs = solido(cr).transform(MF[:3]); sb = solido("botao_patelar_32")
    def contato_patela(fm, bx=0.0):
        """Recuo anterior e ajuste lateral da patela (só na cena) até o botão encostar no fundo da tróclea."""
        best = None
        for dx in np.arange(-2, 6.1, 1.0):
            a, b = -20.0, 6.0
            for _ in range(13):
                m = (a + b) / 2; M = M4(RP, [cp[0] + 1.5 + dx, yc + m, cp[2]])
                if (fm ^ sb.transform(M[:3])).volume() > .02: b = m
                else: a = m
            if best is None or a > best[0]: best = (a, dx)
        return [float(best[1]), float(best[0]) - .05, 0.0]
    MB = M4(RP, [cp[0] + 1.5, yc, cp[2]]); dp = contato_patela(fs); dpt = contato_patela(em("troclea_patelofemoral_2", MF)); print("patela deslocada", np.round(dp, 1), "na patelofemoral", np.round(dpt, 1)); botao = lambda d, pid="botao_patelar_32": item(pid, T(d) @ MB)
    # ------------------------------------------------------------ cortes do osso
    def corte(osso_, m):
        g = m.to_mesh(); return dict(osso=osso_, v=np.asarray(g.vert_properties[:, :3], float).round(3).tolist(), t=np.asarray(g.tri_verts).tolist())
    def anel(M, tam=5, x0=-60, x1=60, e_=ja.ESP, topo=52.0, dz=0.0): c = ja.cortes(tam, e_); pts = [(c[0][0], topo), *c[1:5], (c[5][0], topo), (90, topo), (90, -45), (-60, -45), (-60, topo)]; return corte("femur", prisma_x(pts, x0, x1).transform(M[:3]))
    def so_distal(M): return corte("femur", ja.caixa((-60, 60), (-60, 90), (-45, ja.ESP)).transform(M[:3]))
    def plano_t(M, x0=-60, x1=60, z=0.0): return corte("tibia", ja.caixa((x0, x1), (-60, 60), (z, 45)).transform(M[:3]))
    cpat = corte("patella", Manifold.cube([80, 40, 80]).translate([cp[0] - 40, yc, cp[2] - 40])); cav = lambda osso_, *L: [dict(osso=osso_, peca=x["peca"], matriz_mm=x["matriz_mm"]) for x in L]
    def gravar(nome, L, cortes=(), cavidade=(), patela=None, pose=None):
        if pose: TP = np.array(next(g["matriz_mm"] for g in e["_poses"][pose] if g["ossos"] == ["femur"])); L = [dict(x, matriz_mm=lista(TP @ np.array(x["matriz_mm"]))) for x in L]
        mont[nome] = L; A[nome] = dict(cortes=list(cortes), cavidade=list(cavidade), **({"patela_mm": np.round(patela, 3).tolist()} if patela else {}), **({"pose": pose} if pose else {})); print(nome, [x["peca"] for x in L])
    def completa(nome, fem, tray, ins, M, extra=(), cf=(), ct=(), MF=MF, cortes=None, patela=True):
        f, b, i = item(fem, MF), item(tray, M), item(ins, M); L = [f, b, i, *extra]; gravar(nome, L + ([botao(dp)] if patela else []), cortes or [anel(MF), plano_t(M), *([cpat] if patela else [])], [*cav("femur", f, *cf), *cav("tibia", b, *ct), *(cav("patella", item("botao_patelar_32", MB)) if patela else [])], dp if patela else None)
    completa("joelho_artro_cr", cr, "bandeja_tibial_fixa_71", "inserto_tibial_cr_71x10", MT); completa("joelho_artro_ps", ps, "bandeja_tibial_fixa_71", "inserto_tibial_ps_71x10", MPS); completa("joelho_artro_ultracongruente", cr, "bandeja_tibial_fixa_71", "inserto_tibial_ultracongruente_71x10", MUC); completa("joelho_artro_rotatoria", cr, "bandeja_tibial_rotatoria_71", "inserto_tibial_rotatorio_71x10", MR)
    # ------------------------------------------------------------ patelofemoral e unicompartimental
    t = solido("troclea_patelofemoral_2"); P2 = [np.asarray(c) for c in ja.PECAS["troclea_patelofemoral_2"](W)["troclea"][0].rotate([90, 0, 0]).project().to_polygons()]
    C, N, AA = ja.perfil(1.0, 44); i = (AA <= -98) & (C[:, 1] < 50); q = C[i] - N[i] * 7.0; fora = np.vstack([q, [[30, -40], [-60, -40], [-60, q[0, 1]]]]); from manifold3d import CrossSection
    pol = max(P2, key=len); pol = CrossSection([pol.tolist()]).offset(.4); sil = Manifold.extrude(pol, 200).rotate([-90, 0, 0]); sil = sil if sil.volume() > 0 else sil.mirror([1, 0, 0]); sil = sil.translate([0, -100, 0]); fr = prisma_x(fora, -60, 60) ^ sil; print("  tróclea no corte", round((fr ^ t).volume() / t.volume(), 2), fr.bounding_box()); tro = item("troclea_patelofemoral_2", MF)
    gravar("joelho_artro_patelofemoral", [tro, botao(dpt)], [corte("femur", fr.transform(MF[:3])), cpat], [*cav("femur", tro), *cav("patella", item("botao_patelar_32", MB))], dpt)
    Mu = MF.copy(); Mu[:3, 3] += RF @ np.array([0, 0, -1.5]); fu = "uni_componente_femoral"; med_ = inv(Mu, v[v[:, 2] < -385]); med_ = med_[med_[:, 0] > 12]; Mu[:3, 3] += RF @ np.array([med_[med_[:, 2] < 6][:, 0].mean() - ja.XU, med_[:, 1].max() + 1.5 - ja.AP_POST, 0]); MUT = pousar(fu, "uni_inserto_9", RT=base(incl(5.0, eixo), giro), MF=Mu, ys=np.arange(-6, 1.1, 1.0)); c6 = 6.5; ypp = ja.YC + 21
    an = prisma_x([(1.5, 11.8), (6.5, 9.5), (15, c6), (31, c6), (ypp - c6, c6 + ypp - c6 - 31), (ypp - c6, 48), (90, 48), (90, -45), (1.5, -45)], .33 * 35, 60); sg = inv(MUT, V[(V[:, 2] > -450)]); print("  uni: borda medial da tíbia no quadro da bandeja", round(float(sg[abs(sg[:, 2] + 1) < 1.5][:, 0].max()), 1), "ressecção medial", plat(MUT)[1])
    fi, bi = item(fu, Mu), item("uni_bandeja_tibial", MUT); gravar("joelho_artro_unicompartimental", [fi, bi, item("uni_inserto_9", MUT)], [corte("femur", an.transform(Mu[:3])), plano_t(MUT, 9.3)], [*cav("femur", fi), *cav("tibia", bi)])
    def giro_rel(M, g): c, s = np.cos(R(g)), np.sin(R(g)); return M @ np.array([[c, -s, 0, 0], [s, c, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1.0]])
    # ------------------------------------------------------------ revisão, cones e dobradiça
    RV = base(eixo, giro); rf = "componente_femoral_constrito_5"; ri = "inserto_tibial_constrito_71x12"; MV = pousar(rf, ri, RT=RV, ys=[-5.0]); BF = MF @ ja.boca_femoral("cck"); virar = np.diag([1.0, -1, -1, 1]); BT = lambda M, h: M @ T([0, ja.Y_REV, -h]) @ virar; hf = item("extensao_joelho_12x75", BF); ct = item("cunha_tibial_10", MV); cf = item("cunha_femoral_distal_5", MF @ T([-44.0, 0, 0]))
    def no_canal(h, I, nome): p = por(np.array(h["matriz_mm"]), malha(solido(h["peca"])).sample(900, seed=1)); z = np.array([(p - np.array(h["matriz_mm"])[:3, 3]) @ np.array(h["matriz_mm"])[:3, 2]])[0]; d = sd(I, p[z > 20]); print("  haste", nome, "passa da cortical interna", round(float(max(0, -d.min())), 1)); return round(float(max(0, -d.min())), 1)
    def melhor(M, h):
        """Gira a extensão com desvio de 6 mm até ficar o mais longe possível da cortical."""
        pid = "extensao_joelho_12x75_offset_6"; q = malha(solido(pid)).sample(700, seed=1); q = q[q[:, 2] > 15]; return item(pid, max((giro_rel(BT(M, h), g) for g in range(0, 360, 10)), key=lambda X: sd(It, por(X, q)).min()))
    ht = melhor(MV, 34.0)
    A["joelho"]["haste_femoral_fresa_cortical_mm"] = no_canal(hf, Ic, "femoral"); A["joelho"]["haste_tibial_fresa_cortical_mm"] = no_canal(ht, It, "tibial")
    completa("joelho_artro_revisao", rf, "bandeja_tibial_revisao_71", ri, MV, [hf, ht, ct, cf], [hf, cf], [ht, ct])
    cot, cof = item("cone_tibial_m", MV @ T([0, ja.Y_REV + 1, 0])), item("cone_femoral_m", MF @ ja.boca_femoral("cck") @ T([0, 0, -24.0])); completa("joelho_artro_cones", rf, "bandeja_tibial_revisao_71", ri, MV, [hf, ht, cot, cof], [hf, cof], [ht, cot])
    hd = "componente_femoral_dobradica_5"; Mh = M4(RV, MF[:3, 3] + RF @ np.array([0, 27, 21]) - RV @ np.array([0, ja.DOB_Y, 21.0 + 12])); BH = MF @ ja.boca_femoral("dobradica"); h1, h2 = item("extensao_joelho_12x75", BH), melhor(Mh, 52.0); no_canal(h1, Ic, "femoral da dobradiça"); no_canal(h2, It, "tibial da dobradiça"); mg = item("manga_tibial_m", Mh @ T([0, ja.Y_REV, 0])); print("  dobradiça: cruza inserto x fêmur", round((em(hd, MF) ^ em("inserto_tibial_dobradica_71x12", Mh)).volume(), 2))
    completa("joelho_artro_dobradica", hd, "bandeja_tibial_dobradica_71", "inserto_tibial_dobradica_71x12", Mh, [item("forquilha_dobradica_12", Mh), item("eixo_dobradica", MF), h1, h2, mg], [h1], [h2, mg])
    # ------------------------------------------------------------ passos: fêmur em flexão de 100 graus, tíbia em extensão
    G = solido("guia_intramedular_femoral"); pose = "joelho_fletido"; gi = item("guia_intramedular_femoral", MF); d = sd(Ic, por(MF, (lambda q: q[q[:, 2] > 45])(malha(ja.PECAS["guia_intramedular_femoral"](W)["haste"][0]).sample(900, seed=2)))); print("  haste-guia: folga mínima no canal", round(float(d.min()), 1))
    gravar("joelho_artro_passo_guia_femoral", [gi, item("guia_corte_distal_femoral", MF)], [], cav("femur", gi), pose=pose); gravar("joelho_artro_passo_corte_distal", [item("guia_corte_distal_femoral", MF)], [so_distal(MF)], cav("femur", gi), pose=pose)
    Mm = giro_rel(MF @ T([0, 0, 0]), EXTERNA); lm = inv(Mm, v[v[:, 2] < -380]); Mm = Mm @ T([0, max(lm[lm[:, 0] > 12][:, 1].max(), lm[lm[:, 0] < -8][:, 1].max()) - ja.AP_POST, 0]); gravar("joelho_artro_passo_medidor", [item("medidor_femoral", Mm)], [so_distal(MF)], cav("femur", gi), pose=pose)
    g4 = item("guia_4_em_1_5", MF); gravar("joelho_artro_passo_4_em_1", [g4], [anel(MF)], cav("femur", gi, g4), pose=pose); gravar("joelho_artro_passo_guia_caixa", [item("guia_caixa_ps_5", MF)], [anel(MF)], cav("femur", item(ps, MF)), pose=pose); gravar("joelho_artro_passo_impactor_femoral", [item(cr, MF), item("impactor_femoral_joelho", MF)], [anel(MF)], cav("femur", item(cr, MF)), pose=pose)
    Me = M4(R0, MT[:3, 3]); tg = item("guia_corte_tibial", MT); gravar("joelho_artro_passo_guia_tibial", [tg, item("guia_extramedular_tibial", Me)]); gravar("joelho_artro_passo_corte_tibial", [dict(tg, partes=["guia"])], [plano_t(MT)])
    b = item("bandeja_tibial_fixa_71", MT); pr = item("placa_prova_tibial_71", MT); gravar("joelho_artro_passo_broca_tibial", [pr, item("torre_e_broca_tibial", MT)], [plano_t(MT)], cav("tibia", item("torre_e_broca_tibial", MT))); gravar("joelho_artro_passo_raspa_tibial", [pr, item("raspa_quilha_tibial", MT)], [plano_t(MT)], cav("tibia", b)); gravar("joelho_artro_passo_impactor_tibial", [b, item("impactor_tibial_joelho", MT)], [plano_t(MT)], cav("tibia", b))
    gravar("joelho_artro_passo_espacador", [item("espacador_joelho_10", MT)], [anel(MF), plano_t(MT)], cav("tibia", b)); gravar("joelho_artro_passo_provas", [item("prova_femoral_5", MF), dict(pr, partes=["placa"]), item("prova_inserto_tibial_71x10", MT), item("prova_patelar_32", T(dp) @ MB)], [anel(MF), plano_t(MT), cpat], [*cav("femur", item("prova_femoral_5", MF)), *cav("tibia", b), *cav("patella", item("botao_patelar_32", MB))], dp)
    gravar("joelho_artro_passo_pinca_patelar", [item("pinca_de_corte_patelar", T(dp) @ MB)], [cpat], [], dp)
    json.dump(e, open(E, "w", encoding="utf-8"), ensure_ascii=False, indent=1)


if __name__ == "__main__": main()
