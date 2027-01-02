"""Integração com o open-ortho-atlas SEM modificá-lo.
Uso: python testes/testar_ponte_atlas.py <clone do open-ortho-atlas> <ossos_membro_superior_descompactado.glb> [ossos_membro_inferior_descompactado.glb]
Monta uma região mínima (só ossos públicos) porque os .blend mestres ficam no Drive."""
import json, os, sys, tempfile
import bpy
from mathutils import Vector
R = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
sys.path[:0] = [R + "/pipeline/blender", sys.argv[1] + "/pipeline/blender"]
import atlas_loader as atlas, materiais_loader as mat

raiz = tempfile.mkdtemp(); reg = f"{raiz}/regioes/01_membro_superior"; os.makedirs(reg)
bpy.ops.wm.read_factory_settings(use_empty=True)
bpy.ops.import_scene.gltf(filepath=sys.argv[2])
c = bpy.data.collections.new("L1_ossos"); bpy.context.scene.collection.children.link(c)
for o in list(bpy.data.objects):
    for k in list(o.users_collection): k.objects.unlink(o)
    c.objects.link(o)
bpy.ops.wm.save_as_mainfile(filepath=f"{reg}/01_membro_superior.blend")

def caixa(obs):
    P = [o.matrix_world @ Vector(v) for o in obs for v in o.bound_box]
    return [max(p[i] for p in P) - min(p[i] for p in P) for i in range(3)], sum(P, Vector()) / len(P)

for lado in "RL":
    atlas.load_region("01_membro_superior", side=lado, layers=["L1"], catalog_root=raiz)
    um = next(o for o in bpy.data.objects if o.name == f"bone.humerus.{lado}")
    ims = mat.montar("osteossintese_umero_proximal", side=lado)
    assert len(ims) == 13
    d, ce = caixa(ims); _, cu = caixa([um])
    assert .05 < max(d) < .12, d
    assert (ce.x < 0) == (lado == "R") , (lado, ce)
    assert all(o.matrix_world.to_3x3().determinant() > 0 for o in ims), "matriz espelhada inverteria a rosca"
    dg = bpy.context.evaluated_depsgraph_get()
    placa = ims[0]; im = um.matrix_world.inverted()
    ds = []
    for v in list(placa.data.vertices)[::97]:
        p = im @ (placa.matrix_world @ v.co); q = um.closest_point_on_mesh(p); ds.append((p - q[1]).length)
    assert min(ds) < .0015 and max(ds) < .012, (min(ds), max(ds))
    assert {o["atlas_id"] for o in ims if o.type == "MESH"} and placa["layer"] == "implants"
    print(f"PASS montagem lado {lado}: 13 peças, placa a {min(ds)*1000:.2f}-{max(ds)*1000:.2f} mm do osso")

# lado esquerdo: placas assimétricas são espelhadas e as normais continuam para fora
for lado in "RL":
    atlas.load_region("01_membro_superior", side=lado, layers=["L1"], catalog_root=raiz)
    antes = next(o for o in bpy.data.objects if o.name == f"bone.third_metacarpal.{lado}").matrix_world.copy(); orig = {o: o.matrix_world.copy() for o in bpy.data.objects if o.name.startswith("bone.")}; n = mat.posar("punho_em_extensao", side=lado); o3 = next(o for o in bpy.data.objects if o.name == f"bone.third_metacarpal.{lado}")
    assert n >= 13, n; c3 = sum((v.co for v in o3.data.vertices), Vector()) / len(o3.data.vertices); dy = (o3.matrix_world @ c3 - antes @ c3).y; assert .008 < dy < .025, dy          # a mão vai para dorsal nos dois lados
    MAOS = ("placa_reta_no_metacarpo_3", "placa_de_colo_no_metacarpo_5", "placa_de_rotacao_no_metacarpo_4", "placa_em_grade_no_metacarpo_2", "placa_na_base_do_metacarpo_1", "placa_reta_na_falange", "placa_em_T_na_falange", "placa_em_T_pequena_na_falange_media", "placa_em_Y_na_falange", "placa_em_Z_na_falange", "placa_condilar_na_falange", "placa_gancho_na_falange")
    OSSO = dict(ulna="ulna", clavicula="clavicle", escapula="scapula", acromio="scapula", glenoide="scapula", maior="humerus", distal="humerus", apoio="humerus", umero="humerus", olecrano="ulna", coronoide="ulna")
    for m in ("placa_volar_no_radio", "placas_dorsais_no_radio", "placa_gancho_na_ulna", "artrodese_do_punho", "placa_superior_na_clavicula", "placa_lateral_na_clavicula", "placa_gancho_na_clavicula", "placa_lateral_na_escapula", "placa_no_acromio", "placa_na_glenoide", "placa_no_tuberculo_maior", "placas_no_umero_distal", "placa_posterolateral_com_apoio", "placa_extra_articular_no_umero", "placa_no_olecrano", "placa_no_coronoide", "placa_no_colo_do_radio", "placa_na_borda_da_cabeca_do_radio", *MAOS):
        if m == MAOS[0]:                                                  # as placas da mão são medidas na posição original do atlas
            for o, w in orig.items(): o.matrix_world = w
            bpy.context.view_layer.update()
        ims = [o for o in mat.montar(m, side=lado) if o.type == "MESH"]; os_ = next(o for o in bpy.data.objects if o.name == (mat._encaixes()[mat._encaixes()["_montagens"][m][0]["peca"]][0]["osso"][:-1] if m in MAOS else f"bone.{OSSO.get(m.split('_')[-1], 'radius')}.") + lado); im = os_.matrix_world.inverted()
        me = ims[0].data; cn = me.corner_normals; ruim = sum(cn[l].vector.dot(f.normal) < 0 for f in me.polygons if f.area > 1.5e-5 * max((me.vertices[a].co - me.vertices[b].co).length for a, b in f.edge_keys) for l in f.loop_indices)      # lascas com menos de 0,03 mm de altura não contam
        ds = [(im @ (ims[0].matrix_world @ v.co) - os_.closest_point_on_mesh(im @ (ims[0].matrix_world @ v.co))[1]).length for v in list(me.vertices)[::97]]
        assert ruim < .001 * len(cn), (m, lado, ruim, len(cn)); assert min(ds) < (.0005 if m in MAOS else .002), (m, lado, min(ds))
        if m == "placa_gancho_na_clavicula":                              # o gancho passa livre sob o acrômio
            e = next(o for o in bpy.data.objects if o.name == f"bone.scapula.{lado}"); ie = e.matrix_world.inverted(); pior = 1
            for v in list(me.vertices)[::23]:
                q = ie @ (ims[0].matrix_world @ v.co); _, c, n, _ = e.closest_point_on_mesh(q); pior = min(pior, (q - c).dot(n))
            assert pior > -.0003, (lado, pior)
        print(f"PASS {m} lado {lado}: placa encosta a {min(ds)*1000:.2f} mm")

# membro inferior: implantes do fêmur proximal nos dois lados
if len(sys.argv) > 3:
    r2 = f"{raiz}/regioes/02_membro_inferior"; os.makedirs(r2); bpy.ops.wm.read_factory_settings(use_empty=True); bpy.ops.import_scene.gltf(filepath=sys.argv[3]); c = bpy.data.collections.new("L1_ossos"); bpy.context.scene.collection.children.link(c)
    for o in list(bpy.data.objects):
        for k in list(o.users_collection): k.objects.unlink(o)
        c.objects.link(o)
    bpy.ops.wm.save_as_mainfile(filepath=f"{r2}/02_membro_inferior.blend")
    for lado in "RL":
        atlas.load_region("02_membro_inferior", side=lado, layers=["L1"], catalog_root=raiz); fe = next(o for o in bpy.data.objects if o.name == f"bone.femur.{lado}"); im = fe.matrix_world.inverted()
        for m in ("dhs_no_femur", "dhs_com_lamina_helicoidal", "dhs_com_placa_trocanterica", "dcs_no_femur", "placa_lamina_95_no_femur", "placa_lamina_130_no_femur", "sistema_de_colo_no_femur", "placa_proximal_no_femur", "placa_gancho_no_femur"):
            ims = [o for o in mat.montar(m, side=lado) if o.type == "MESH"]; itens = mat._encaixes()["_montagens"][m]
            def dentro(p):                                                # mm positivos: dentro do osso
                q = im @ p; _, c_, n_, _ = fe.closest_point_on_mesh(q); return -(q - c_).dot(n_) * 1000
            ds = [(im @ (ims[0].matrix_world @ v.co) - fe.closest_point_on_mesh(im @ (ims[0].matrix_world @ v.co))[1]).length for v in list(ims[0].data.vertices)[::31]]; assert min(ds) < .002, (m, lado, min(ds))
            pontas = []
            for o, i in zip(ims, itens):
                if i.get("local") in ("eixo", "subcondral"):
                    L = int(i["peca"].split("x")[-1]) / 1000; pontas.append(dentro(o.matrix_world @ Vector((0, 0, -L))))
            assert all(p > 2 for p in pontas), (m, lado, pontas); assert all(o.matrix_world.to_3x3().determinant() > 0 for o in ims)
            print(f"PASS {m} lado {lado}: placa a {min(ds)*1000:.2f} mm; pontas dentro da cabeça e do colo: {[round(p, 1) for p in pontas]}")

    # joelho: placa encosta no osso certo e nenhum parafuso toca a fíbula
    for lado in "RL":
        atlas.load_region("02_membro_inferior", side=lado, layers=["L1"], catalog_root=raiz)
        osso = lambda n: next(o for o in bpy.data.objects if o.name == f"bone.{n}.{lado}")
        perto = lambda o, p: ((o.matrix_world.inverted() @ p) - o.closest_point_on_mesh(o.matrix_world.inverted() @ p)[1]).length * 1000
        for m, n in (("placa_lateral_no_femur_distal", "femur"), ("placa_medial_no_femur_distal", "femur"), ("osteotomia_medial_do_femur", "femur"), ("placa_oito_no_femur_distal", "femur"), ("placa_lateral_3p5_no_plato", "tibia"), ("placa_lateral_4p5_no_plato", "tibia"), ("placa_medial_no_plato", "tibia"),
                     ("osteotomia_de_abertura_da_tibia", "tibia"), ("placa_posteromedial_no_plato", "tibia"), ("placa_posterior_no_plato", "tibia"), ("placa_em_malha_na_patela", "patella"), ("placa_de_borda_na_patela", "patella")):
            ims = [o for o in mat.montar(m, side=lado) if o.type == "MESH"]; itens = mat._encaixes()["_montagens"][m]; o_ = osso(n)
            d = min(perto(o_, ims[0].matrix_world @ v.co) for v in list(ims[0].data.vertices)[::31]); assert d < 1, (m, lado, d); txt = ""
            if n == "tibia":
                fi = osso("fibula"); livre = []
                for o, i in zip(ims[1:], itens[1:]):
                    L = int(i["peca"].split("x")[-1]) / 1000; raio = 2.5 if "4p5" in i["peca"] or "5p0" in i["peca"] else 1.75; livre.append(min(perto(fi, o.matrix_world @ Vector((0, 0, -L * u))) for u in [k / 20 for k in range(21)]) - raio)
                assert min(livre) > .5, (m, lado, livre); txt = f"; fíbula livre por {min(livre):.1f} mm"
            print(f"PASS {m} lado {lado}: placa a {d:.2f} mm{txt}")

    # tornozelo e pé: placa no osso certo, placa e parafusos livres dos vizinhos, nos dois lados
    PE = ("tibia", "fibula", "talus", "calcaneus", "navicular", "cuboid", "medial_cuneiform", "intermediate_cuneiform", "lateral_cuneiform", "first_metatarsal", "second_metatarsal", "proximal_phalanx_of_first_finger_of_foot")
    for lado in "RL":
        atlas.load_region("02_membro_inferior", side=lado, layers=["L1"], catalog_root=raiz); O = {n: next(o for o in bpy.data.objects if o.name == f"bone.{n}.{lado}") for n in PE}
        def dist(o, p):                                                   # mm positivos: fora do osso
            q = o.matrix_world.inverted() @ p; _, c_, n_, _ = o.closest_point_on_mesh(q); d = (q - c_).length * 1000
            if (q - c_).dot(n_) > 0: return d
            dentro = 0                                                    # o sinal pela normal erra junto a arestas: confirma contando quantas faces três raios cruzam
            for r in (Vector((.31, .52, .80)), Vector((-.71, .13, .69)), Vector((.2, -.95, -.24))):
                r = r.normalized(); k, x = 0, q.copy()
                while k < 50:
                    ok_, h, _, _ = o.ray_cast(x, r)
                    if not ok_: break
                    k += 1; x = h + r * 1e-6
                dentro += k % 2
            return -d if dentro >= 2 else d
        for m, ns in (("placa_anterolateral_na_tibia_distal", "tibia"), ("placa_medial_na_tibia_distal", "tibia"), ("placa_posterior_na_tibia_distal", "tibia"), ("placa_lateral_na_fibula_distal", "fibula"), ("placa_posterolateral_na_fibula_distal", "fibula"), ("placa_gancho_no_maleolo_lateral", "fibula"), ("placa_gancho_no_maleolo_medial", "tibia"),
                      ("placa_perimetral_no_calcaneo", "calcaneus"), ("placa_do_seio_do_tarso_no_calcaneo", "calcaneus"), ("placa_no_colo_do_talus", "talus"), ("placa_no_navicular", "navicular"), ("placa_no_cuboide", "cuboid"), ("placa_na_primeira_tarsometatarsal", "medial_cuneiform first_metatarsal"),
                      ("placa_na_segunda_tarsometatarsal", "intermediate_cuneiform second_metatarsal"), ("artrodese_metatarsofalangica_do_halux", "first_metatarsal proximal_phalanx_of_first_finger_of_foot"), ("osteotomia_proximal_do_primeiro_metatarso", "first_metatarsal")):
            if "halux" in m:                                              # a falange sobe e vem para medial: 5 graus de valgo
                f = O["proximal_phalanx_of_first_finger_of_foot"]; c_ = sum((v.co for v in f.data.vertices), Vector()) / len(f.data.vertices); x0 = abs((f.matrix_world @ c_).x); assert mat.posar("halux_em_artrodese", side=lado) == 2; x1 = abs((f.matrix_world @ c_).x); assert .0005 < abs(x1 - x0) < .008, (lado, x0, x1)
            ims = [o for o in mat.montar(m, side=lado) if o.type == "MESH"]; itens = mat._encaixes()["_montagens"][m]; ns = ns.split(); fora = [o for n, o in O.items() if n not in ns]; V = [ims[0].matrix_world @ v.co for v in list(ims[0].data.vertices)[::31]]
            d = [min(abs(dist(O[n], p)) for p in V) for n in ns]; assert max(d) < 1, (m, lado, d); fp = min(dist(o, p) for o in fora for p in V[::4]); assert fp > .2, (m, lado, fp); q = []
            for o, i in zip(ims[1:], itens[1:]):
                L = int(i["peca"].split("x")[-1]) / 1000; q.append(min(dist(k, o.matrix_world @ Vector((0, 0, -L * u / 20))) for k in fora for u in range(21)) - (1.75 if "3p5" in i["peca"] else 1.35))
            assert min(q) > .4, (m, lado, q); print(f"PASS {m} lado {lado}: placa a {max(d):.2f} mm do osso, a {fp:.1f} mm dos vizinhos; parafusos a {min(q):.1f} mm")
# pelve e acetábulo: placa no osso, longe do fêmur; parafuso não sai do osso depois de entrar, então não passa pela articulação
for lado in "RL":
    atlas.load_region("02_membro_inferior", side=lado, layers=["L1"], catalog_root=raiz)
    for m in ('placa_na_sinfise', 'placa_de_6_furos_na_sinfise', 'placa_na_borda_pelvica', 'placa_na_coluna_anterior', 'placa_suprapectinea_flexivel_no_acetabulo', 'placa_suprapectinea_no_acetabulo', 'placa_infrapectinea_no_acetabulo', 'placa_sacroiliaca_anterior', 'placa_na_parede_posterior', 'placa_mola_na_parede_posterior', 'placa_mola_de_2_furos_na_parede_posterior', 'placa_de_rebordo_posterior', 'placa_larga_de_rebordo_posterior', 'placa_da_parede_posterior_sobre_mola'):
        H, FE = (next(o for o in bpy.data.objects if o.name == f"bone.{n}.{lado}") for n in ("hip_bone", "femur")); ims = [o for o in mat.montar(m, side=lado) if o.type == "MESH"]; itens = mat._encaixes()["_montagens"][m]; meio = "sinfise" in m
        V = [ims[0].matrix_world @ v.co for v in list(ims[0].data.vertices)[::31]]; V = [p for p in V if not meio or abs(p.x) < .070]; d = min(abs(dist(H, p)) for p in V); fp = min(dist(FE, p) for p in V[::4]); assert d < 1 and fp > 2, (m, lado, d, fp); q, n_ = [], 0
        for o, i in zip(ims[1:], itens[1:]):
            if i["peca"].startswith("placa"): continue
            L = int(i["peca"].split("x")[-1]); X = [o.matrix_world @ Vector((0, 0, -u / 1000)) for u in range(0, L + 1)]; q.append(min(dist(FE, p) for p in X) - 1.75)
            if i["osso"] != "hip_bone" or (meio and abs(X[0].x) > .08238): continue
            s = [dist(H, p) for p in X]; k = next(j for j, v in enumerate(s) if v < -.5); assert max(s[k:]) < 0, (m, lado, i["peca"], s); n_ += 1
        assert min(q) > .8, (m, lado, q); print(f"PASS {m} lado {lado}: placa a {d:.2f} mm do osso; {n_} parafusos dentro do osso do quadril; rosca a {min(q):.1f} mm do fêmur")

# hastes: corpo dentro do osso certo, nos dois lados; só os primeiros milímetros, junto à entrada, podem sair
for reg, lado, lista in [(r, l, x) for r, x in (("02_membro_inferior", (("haste_femoral_trocanterica_no_femur", "femur", 30), ("haste_femoral_em_modo_reconstrucao", "femur", 30), ("haste_femoral_piriforme_no_femur", "femur", 30), ("haste_cefalomedular_longa_no_femur", "femur", 30), ("haste_retrograda_no_femur", "femur", 15), ("haste_retrograda_curta_no_femur", "femur", 15), ("haste_na_tibia", "tibia", 45), ("haste_de_artrodese_no_tornozelo", "tibia", 75), ("haste_na_fibula", "fibula", 8))), ("01_membro_superior", (("haste_umeral_curta_no_umero", "humerus", 12), ("haste_umeral_longa_no_umero", "humerus", 12), ("haste_na_ulna", "ulna", 8)))) for l in "RL"]:
    atlas.load_region(reg, side=lado, layers=["L1"], catalog_root=raiz)
    for m, n, entra in lista:
        o = next(x for x in bpy.data.objects if x.name == f"bone.{n}.{lado}"); ims = [x for x in mat.montar(m, side=lado) if x.type == "MESH"]; h = ims[0]; t = h.matrix_world.translation
        P = [h.matrix_world @ v.co for v in list(h.data.vertices)[::23]]; P = [p for p in P if (p - t).length * 1000 > entra]; f = max(dist(o, p) for p in P); assert f < 0, (m, lado, f); print(f"PASS {m} lado {lado}: {len(P)} pontos da haste dentro do osso, o mais raso a {-f:.1f} mm")

# fixadores: pinos dentro do osso e quadro fora dele, nos dois lados (a pelve usa o lado oposto do contexto e fica no teste de geometria)
for reg, lado, lista in [(r, l, x) for r, x in (("02_membro_inferior", (("fixador_uniplanar_na_tibia", "tibia"), ("fixador_modular_na_tibia", "tibia"), ("fixador_com_pinca_multipino_na_tibia", "tibia"), ("fixador_no_femur", "femur"), ("fixador_de_joelho_em_ponte", "femur tibia"), ("fixador_de_tornozelo_em_delta", "tibia calcaneus first_metatarsal"))), ("01_membro_superior", (("fixador_de_punho_em_ponte", "radius second_metacarpal"),))) for l in "RL"]:
    atlas.load_region(reg, side=lado, layers=["L1"], catalog_root=raiz)
    for m, ns in lista:
        oss = [next(x for x in bpy.data.objects if x.name == f"bone.{n}.{lado}") for n in ns.split()]; ims = [x for x in mat.montar(m, side=lado) if x.type == "MESH"]; pin = [x for x in ims if "pino_schanz" in x.name or "pino_transf" in x.name]; fora = [x for x in ims if "garra" in x.name or "barra" in x.name or "pinca" in x.name]
        dp = [min(dist(o, x.matrix_world @ v.co) for o in oss for v in list(x.data.vertices)[::7]) for x in pin]; assert pin and max(dp) < -1, (m, lado, dp)
        df = min(dist(o, x.matrix_world @ v.co) for o in oss for x in fora for v in list(x.data.vertices)[::40]); assert df > 14, (m, lado, df); print(f"PASS {m} lado {lado}: {len(pin)} pinos no osso, quadro a {df:.0f} mm dele")

# passos com instrumental: fio e fresa dentro do osso, cabo e braço fora dele, nos dois lados
for l in "RL":
    atlas.load_region("02_membro_inferior", side=l, layers=["L1"], catalog_root=raiz)
    for m, n in (("cefalomedular_passo_2_fresar_canal", "femur"), ("tibia_passo_2_fio_e_fresa", "tibia")):
        o = next(x for x in bpy.data.objects if x.name == f"bone.{n}.{l}"); ims = mat.montar(m, side=l); fre = next(x for x in ims if "fresa" in x.name); V = [fre.matrix_world @ v.co for v in fre.data.vertices]; V = V[::max(1, len(V) // 4000)]; zt = max((o.matrix_world @ v.co).z for v in o.data.vertices) - .05
        dd = max(dist(o, p) for p in V if p.z < zt); assert dd < -1, (m, l, dd); a_ = min(v.z for v in V); mat.avancar([fre], fre_av := 120.0); assert min((fre.matrix_world @ v.co).z for v in fre.data.vertices) > a_ + .05; print(f"PASS {m} lado {l}: fresa no osso, a {-dd:.1f} mm ou mais da superfície, e recua ao animar")
    for m, n in (("cefalomedular_passo_5_lamina", "femur"), ("cefalomedular_passo_6_bloqueio_distal", "femur"), ("tibia_passo_3_bloqueio_proximal", "tibia"), ("tibia_passo_4_martelo_fenestrado", "tibia")):
        o = next(x for x in bpy.data.objects if x.name == f"bone.{n}.{l}"); ims = mat.montar(m, side=l); assert not any("parafuso_distal" in x.name for x in ims)
        df = min(dist(o, x.matrix_world @ v.co) for x in ims if "guia" in x.name and "fio" not in x.name or "braco" in x.name for v in list(x.data.vertices)[::25] if (x.matrix_world @ v.co - o.matrix_world @ o.data.vertices[0].co).length > 0 and "composito" in x.data.materials[0].name); assert df > 15, (m, l, df); print(f"PASS {m} lado {l}: guia a {df:.0f} mm do osso")

# posições cirúrgicas: os vizinhos se movem, o osso operado não, e o instrumental deixa de cruzar a patela
for l in "RL":
    atlas.load_region("02_membro_inferior", side=l, layers=["L1"], catalog_root=raiz); ob = lambda n: next(x for x in bpy.data.objects if x.name == f"bone.{n}.{l}")
    ims = [x for x in mat.montar("tibia_passo_1_iniciador", side=l) if x.type == "MESH"]; t0 = ob("tibia").matrix_world.copy(); V = [x.matrix_world @ v.co for x in ims for v in list(x.data.vertices)[::9]]; antes = min(dist(ob("patella"), p) for p in V)
    n = mat.posar("joelho_fletido", side=l); dd = [min(dist(ob(k), p) for p in V) for k in ("femur", "patella")]; assert n == 2 and ob("tibia").matrix_world == t0 and antes < 0 < min(dd), (l, n, antes, dd); print(f"PASS joelho fletido lado {l}: iniciador a {dd[0]:.1f} mm do fêmur e a {dd[1]:.1f} da patela (em extensão cruzava {-antes:.1f} mm)")
assert {g["ossos"][0] for g in mat._encaixes()["_poses"]["quadril_em_aducao"]} == {"hip_bone"}

# pinças: abrem em torno do pino e fecham na espessura do osso, nos dois lados
for l in "RL":
    atlas.load_region("01_membro_superior", side=l, layers=["L1"], catalog_root=raiz); u = next(x for x in bpy.data.objects if x.name == f"bone.ulna.{l}")
    for m in ("ulna_passo_1_reduzir_com_pontas", "ulna_passo_2_segurar_a_placa"):
        ims = [x for x in mat.montar(m, side=l) if x.get("parte") in ("braco_a", "braco_b")]; dd = [min(dist(u, x.matrix_world @ v.co) for v in list(x.data.vertices)[::3]) for x in ims]; assert len(ims) == 4 and -1 < min(dd) and max(dd) < 6.5, (m, l, dd); print(f"PASS {m} lado {l}: braços a {' / '.join(f'{d:.1f}' for d in dd)} mm da ulna")

# lote 16: úmero afastado para o Fukuda e dupla ação, nos dois lados
for l in "RL":
    atlas.load_region("01_membro_superior", side=l, layers=["L1"], catalog_root=raiz); ob = lambda n: next(x for x in bpy.data.objects if x.name == f"bone.{n}.{l}")
    V = [x.matrix_world @ v.co for x in mat.montar("ombro_fukuda_na_glenoide", side=l) if x.type == "MESH" for v in list(x.data.vertices)[::7]]; antes = min(dist(ob("humerus"), p) for p in V); s0 = ob("scapula").matrix_world.copy(); mat.posar("umero_afastado", side=l)
    dd = [min(dist(ob(k), p) for p in V) for k in ("humerus", "scapula")]; assert ob("scapula").matrix_world == s0 and antes < 0 < min(dd), (l, antes, dd); print(f"PASS umero_afastado lado {l}: Fukuda a {dd[0]:.1f} mm do úmero e a {dd[1]:.1f} da escápula (sem a posição cruzava {-antes:.1f} mm)")
    obs = {x["parte"]: x for x in mat.carregar("goiva_dupla_acao_23", side=l)}; pt = lambda p, k: obs[p].matrix_world @ Vector((k * .007, 0, .024)); ini = {k: x.matrix_world.copy() for k, x in obs.items()}; mat.abrir_pinca(list(obs.values()), 16); bpy.context.view_layer.update()
    df = max((pt("mandibula_" + k, e) - pt("cabo_" + k, e)).length for k, e in (("a", 1), ("b", -1))); mat.abrir_pinca(list(obs.values()), -16); bpy.context.view_layer.update(); volta = max((obs[k].matrix_world.translation - ini[k].translation).length for k in ini); assert df < 1e-5 and volta < 1e-6, (l, df, volta); print(f"PASS goiva de dupla ação lado {l}: cabos e mandíbulas seguem presos nos pinos ao abrir")

# lote 17: fixadores especiais nos dois lados, com fios e pinos dentro do osso certo e o resto do quadro longe
for reg, n_, cenas in (("02_membro_inferior", "tibia", ("ilizarov_na_tibia", "ilizarov_tensionar_fio", "hexapode_na_tibia")), ("01_membro_superior", "fifth_metacarpal", ("minifixador_no_quinto_metacarpo",)), ("01_membro_superior", "proximal_phalanx_of_second_finger_of_hand", ("minifixador_na_falange_proximal",))):
    for l in "RL":
        atlas.load_region(reg, side=l, layers=["L1"], catalog_root=raiz); o = next(x for x in bpy.data.objects if x.name == f"bone.{n_}.{l}")
        for m in cenas:
            ims = [x for x in mat.montar(m, side=l) if x.type == "MESH"]; furam = lambda x: x.name.startswith(("fio_", "pino_")); eixo = lambda x: (lambda z: [x.matrix_world @ Vector((0, 0, min(z) + (max(z) - min(z)) * k / 80)) for k in range(81)])([v.co.z for v in x.data.vertices]); per = [min(dist(o, p) for p in eixo(x)) for x in ims if furam(x)]; resto = min(dist(o, x.matrix_world @ v.co) for x in ims if not furam(x) for v in list(x.data.vertices)[::9])
            assert resto > 15 and max(per) < -1, (m, l, resto, per)                # todo fio e todo pino passa por dentro do osso
            if "hexapode" in m:                                                  # cada haste termina no centro das duas juntas
                J = [x.matrix_world.translation for x in ims if x.get("parte") == "garfo"]; H = [x for x in ims if x.get("parte") == "haste"]; assert len(J) == 12 and len(H) == 6, (len(J), len(H)); df = max(min((h.matrix_world @ Vector((0, 0, .145)) - j).length for j in J) for h in H); assert df < 2e-5, df
            print(f"PASS {m} lado {l}: {len(ims)} malhas, quadro a {resto:.1f} mm do osso")
            for x in ims: bpy.data.objects.remove(x)

# lote 18: artroplastia de quadril nos dois lados: corte do colo, fresagem e haste dentro do osso
def _medir(o):
    dg = bpy.context.evaluated_depsgraph_get(); e = o.evaluated_get(dg); return [o.matrix_world @ v.co for v in e.data.vertices]
for l in "RL":
    g = -1 if l == "L" else 1
    for m in ("quadril_artro_nao_cimentada", "quadril_artro_cimentada", "quadril_artro_cunha"):
        atlas.load_region("02_membro_inferior", side=l, layers=["L1"], catalog_root=raiz); ims = [x for x in mat.montar(m, side=l) if x.type == "MESH"]; hb = next(x for x in bpy.data.objects if x.name == f"bone.hip_bone.{l}"); n0 = len(hb.data.vertices); mat.preparar_quadril(m, side=l); D = json.load(open(R + "/catalogo/encaixes.json", encoding="utf-8"))["_artroplastia"]; C = Vector([x * .001 for x in D["centro_mm"]]); C.x *= g
        P_ = _medir(hb); r = min((p - C).length for p in P_) * 1000; alvo = D[m]["fresa"]["raio_mm"]; eixo = Vector(D[m]["fresa"]["eixo"]); eixo.x *= g; fundo = [abs((p - C).length * 1000 - alvo) for p in P_ if (p - C).normalized().dot(eixo) > .5]; assert abs(r - alvo) < .2 and sum(x < .2 for x in fundo) > 200, (m, l, r, alvo)
        if "corte" in D[m]:
            F_ = [x for x in bpy.data.objects if x.name.startswith(f"bone.femur.{l}.") and "parte" in x and not x.hide_render]; topo = min((p - C).length for o in F_ for p in _medir(o)) * 1000; assert topo > 20, (m, l, topo)   # a cabeça saiu
        else: topo = 99
        for x in ims: assert x.get("material_side", l) and (x.matrix_world.to_translation().x * g < .2)
        print(f"PASS {m} lado {l}: acetábulo fresado a {r:.1f} mm; fêmur a {topo:.0f} mm do centro")
        for x in [x for x in bpy.data.objects if x.type == "MESH"]: bpy.data.objects.remove(x)

# lote 19: artroplastia de joelho nos dois lados: nenhum osso sobra dentro das peças e os cortes ficam na altura certa
for l in "RL":
    g = -1 if l == "L" else 1; D = json.load(open(R + "/catalogo/encaixes.json", encoding="utf-8"))["_artroplastia"]
    for m in ("joelho_artro_cr", "joelho_artro_ps", "joelho_artro_unicompartimental", "joelho_artro_passo_4_em_1"):
        atlas.load_region("02_membro_inferior", side=l, layers=["L1"], catalog_root=raiz); ims = [x for x in mat.montar(m, side=l) if x.type == "MESH"]; ob = lambda n: next(x for x in bpy.data.objects if x.name == f"bone.{n}.{l}"); p0 = ob("patella").matrix_world.translation.copy(); os_ = mat.preparar_joelho(m, side=l); bpy.context.view_layer.update(); dg = bpy.context.evaluated_depsgraph_get()
        alvo = {"femur": ("componente_femoral", "uni_componente", "guia_4_em_1"), "tibia": ("bandeja", "uni_bandeja")}; pior = {}
        for n, pre in alvo.items():
            im = [x for x in ims if x.name.startswith(pre)]
            if not im or n not in os_: continue
            for b in os_[n]:                                                     # vértices do osso cortado, medidos contra a peça: nenhum fica dentro
                P_ = [b.matrix_world @ v.co for v in b.evaluated_get(dg).data.vertices]; pior[n] = min([pior.get(n, 9)] + [dist(x, p) for x in im for p in P_])
        assert pior and min(pior.values()) > -.25, (m, l, pior)
        if "patela_mm" in D[m]: d_ = (ob("patella").matrix_world.translation - p0) * 1000; v_ = D[m]["patela_mm"]; assert abs(d_.x - g * v_[0]) + abs(d_.y - v_[1]) < .01, (m, l, d_)
        assert all(abs(x.matrix_world.translation.x) < .1 for x in ims); print(f"PASS {m} lado {l}: osso cortado livre das peças ({', '.join(f'{k} {v:.2f} mm' for k, v in pior.items())})")
        for x in [x for x in bpy.data.objects if x.type == "MESH"]: bpy.data.objects.remove(x)

# ossos com canal: troca só na cena, fresagem e corte, nos dois lados
def vol(o):
    import bmesh
    b = bmesh.new(); b.from_object(o, bpy.context.evaluated_depsgraph_get()); b.transform(o.matrix_world); v = abs(b.calc_volume(signed=True)); b.free(); return v * 1e6
for reg, lado, lista in [(r, l, x) for r, x in (("02_membro_inferior", (("femur", "haste_cefalomedular_longa_no_femur"), ("tibia", "haste_na_tibia"))), ("01_membro_superior", (("humerus", "haste_umeral_longa_no_umero"),))) for l in "RL"]:
    atlas.load_region(reg, side=lado, layers=["L1"], catalog_root=raiz)
    for n, m in lista:
        o = next(x for x in bpy.data.objects if x.name == f"bone.{n}.{lado}"); ps = mat.osso_com_canal(n, side=lado); c = next(x for x in ps if x["parte"] == "cortical"); assert o.hide_render and len(ps) == 2
        bb = lambda q: [f(getattr(q.matrix_world @ Vector(v), e) for v in q.bound_box) for e in "xyz" for f in (min, max)]; df = max(abs(a - b) for a, b in zip(bb(o), bb(c))) * 1000; assert df < .1, (n, lado, df)
        v0 = [vol(x) for x in ps]; T = mat._encaixes()["_trajetos"][m]; mat.fresar(ps, m, side=lado); bpy.context.view_layer.update(); v1 = [vol(x) for x in ps]; mat.abrir(ps, [[(-1 if lado == "L" else 1) * p[0], *p[1:]] for p in T[3:]]); bpy.context.view_layer.update(); v2 = [vol(x) for x in ps]
        assert all(a > b > c_ > 0 for a, b, c_ in zip(v0, v1, v2)) and .2 < sum(v2) / sum(v1) < .8, (n, lado, v0, v1, v2); print(f"PASS osso com canal {n} lado {lado}: cortical {v0[0]:.0f} cm3, esponjoso {v0[1]:.0f}; fresado {v1[0]:.0f} e {v1[1]:.0f}; aberto {v2[0]:.0f} e {v2[1]:.0f}")

# corte da tíbia e abertura da cunha: dobradiça lateral íntegra, parte distal parada, nos dois lados
for l in "RL":
    atlas.load_region("02_membro_inferior", side=l, layers=["L1"], catalog_root=raiz); fe = next(x for x in bpy.data.objects if x.name == f"bone.femur.{l}"); f0 = fe.matrix_world.copy()
    ps = mat.osso_com_canal("tibia", side=l); v0 = [vol(x) for x in ps]; mat.serrar("osteotomia_medial_da_tibia", side=l); v1 = [vol(x) for x in ps]; assert all(0 < a - b < 6 for a, b in zip(v0, v1)), (l, v0, v1)
    obs, viz, G = mat.abrir_cunha("osteotomia_medial_da_tibia", 10.0, side=l); c, H, d, a, n = mat._corte("osteotomia_medial_da_tibia", l); mov, par, lat = 0, 0, 0
    for o in obs:
        for b_, k_ in zip(o.data.shape_keys.key_blocks["Basis"].data, o.data.shape_keys.key_blocks["cunha"].data):
            r = o.matrix_world @ b_.co - H; dz = ((o.matrix_world @ k_.co) - (o.matrix_world @ b_.co)).length * 1000; x, h = r.dot(d) * 1000, r.dot(n) * 1000
            if h < -8: par = max(par, dz)
            if x > c["profundidade_mm"] - 6 and .3 < h < 2: mov = max(mov, dz)
            if x < 0 and abs(h) < 1: lat = max(lat, dz)
    assert par < 1e-3 and 7 < mov < 11 and lat < 2.5 and len(viz) == 2 and fe.matrix_world != f0, (l, par, mov, lat, len(viz)); print(f"PASS corte e cunha da tíbia lado {l}: abre {mov:.1f} mm na entrada com 10 graus; dobradiça se move {lat:.1f} mm; distal parada")
    # a placa moldada na cunha aberta encosta nos dois fragmentos sem entrar
    bpy.context.view_layer.update(); dg = bpy.context.evaluated_depsgraph_get(); co = next(x for x in obs if x["parte"] == "cortical"); me = bpy.data.meshes.new_from_object(co.evaluated_get(dg), depsgraph=dg); ab = bpy.data.objects.new("aberta", me); ab.matrix_world = co.matrix_world; bpy.context.scene.collection.objects.link(ab); pl = mat.montar("osteotomia_da_tibia_com_cunha_aberta", side=l)[0]; bpy.context.view_layer.update()
    L_ = [(r.dot(n) * 1000, dist(ab, p)) for p in (pl.matrix_world @ v.co for v in list(pl.data.vertices)[::5]) for r in (p - H,)]; cima, baixo = min(k for h, k in L_ if h > 12), min(k for h, k in L_ if h < -3); assert -.4 < cima < 1 and -.4 < baixo < 1, (l, cima, baixo); print(f"PASS placa na cunha aberta lado {l}: a {cima:.2f} mm do fragmento proximal e {baixo:.2f} do distal"); bpy.data.objects.remove(ab)

# função original do atlas apontando para a nossa biblioteca
for pid in mat.listar():
    obs = atlas.load_implant(pid, cache_dir=R + "/modelos/hi")
    d, _ = caixa(obs); assert .004 < max(d) < (1.01 if "fio_guia_oliva" in pid else .62 if pid in ("grampo_pelvico_em_c", "pistola_de_cimento") else .51 if "fio_gigli" in pid else .49 if "fresa_flexivel" in pid else .46), (pid, d)
print(f"PASS atlas.load_implant original carregou {len(mat.listar())} peças em metros")
