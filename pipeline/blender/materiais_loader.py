"""Ponte entre o ATLAS-MATERIAL-CIRURGICO e o open-ortho-atlas (Blender 4.2 LTS).

Não altera o atlas. Uso dentro do Blender:
    import atlas_loader as atlas, materiais_loader as mat
    atlas.load_region("01_membro_superior", layers=["L1"])
    mat.montar("osteossintese_umero_proximal")            # placa + parafusos já posicionados
    mat.carregar("afastador_hohmann_18", location=(0, -.1, 0))
"""
import json, os, sys
import bpy
from mathutils import Matrix, Vector
_AQUI = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [_AQUI, os.path.join(_AQUI, "..")]
from materiais_pbr import aplicar_microdetalhe
RAIZ = os.path.abspath(os.path.join(_AQUI, "..", ".."))
LATERALIZADAS = {"gaiola_antiprotrusao_50", "manto_cimento_haste_37", "cabo_de_raspa", "guia_insercao_tibial", "braco_mira_tibial", "braco_mira_130", "haste_femoral_trocanterica_10x380", "haste_femoral_piriforme_10x380", "haste_femoral_retrograda_10x340", "haste_femoral_retrograda_curta_10x200", "haste_cefalomedular_longa_10x380", "haste_tibial_10x315", "haste_umeral_curta_8x150", "haste_umeral_longa_8x255", "haste_fibula_3p0x145", "haste_ulna_3p6x230", "haste_artrodese_tornozelo_10x200",
                 "placa_borda_pelvica_12f", "placa_coluna_anterior_14f", "placa_suprapectinea_flexivel_12f", "placa_suprapectinea_16f", "placa_infrapectinea_14f", "placa_sacroiliaca_anterior_5f", "placa_pelvica_curva_r88_7f", "placa_pelvica_curva_r88_7f_sobre_mola",
                 "placa_reta_bloqueada_3p5_7f_ulna", "placa_mola_2f", "placa_mola_3f", "placa_rebordo_posterior_estreita_2f", "placa_rebordo_posterior_larga_2f",
                 "placa_umero_proximal_3f", "placa_volar_radio_5x3", "placa_volar_radio_4x3", "placa_volar_radio_longa_4x8", "placa_dorsal_radio_L_3x4", "placa_dorsal_radio_reta_6f", "placa_dorsal_radio_T_3x3",
                 "placa_clavicula_superior_6f", "placa_clavicula_superior_7f", "placa_clavicula_superior_8f", "placa_clavicula_lateral_5f", "placa_clavicula_lateral_3f", "placa_gancho_clavicula_12", "placa_gancho_clavicula_15", "placa_gancho_clavicula_18",
                 "placa_escapula_borda_lateral_10f", "placa_escapula_borda_medial_9f", "placa_escapula_acromio_6f", "placa_escapula_glenoide_4f", "placa_tuberculo_maior",
                 *(f"placa_umero_distal_{p}_{n}f" for p in ("medial", "posterolateral") for n in (3, 5, 7)), "placa_umero_distal_posterolateral_apoio_5f", "placa_umero_distal_extra_articular_7f", "placa_olecrano_3f", "placa_olecrano_5f",
                 "placa_femur_distal_lateral_5f", "placa_femur_distal_lateral_9f", "placa_femur_distal_medial_4f", "placa_osteotomia_femur_medial", "placa_osteotomia_tibia_padrao", "placa_osteotomia_tibia_cunha10", "placa_osteotomia_tibia_pequena", "placa_patela_malha_13f", "placa_patela_borda_lateral_6f",
                 "placa_tibia_proximal_lateral_3p5_6f", "placa_tibia_proximal_lateral_4p5_6f", "placa_tibia_proximal_medial_3p5_6f", "placa_tibia_posteromedial_4f", "placa_tibia_proximal_posterior_4f", "placa_oito_12", "placa_oito_16",
                 "placa_tibia_distal_anterolateral_7f", "placa_tibia_distal_medial_6f", "placa_tibia_distal_posterior_T_3f", "placa_fibula_distal_lateral_5f", "placa_fibula_distal_posterolateral_6f", "placa_gancho_maleolo_lateral_4f", "placa_gancho_maleolo_medial_3f", "placa_calcaneo_perimetral_13f", "placa_calcaneo_seio_tarso_8f", "placa_talus_colo_4f", "placa_navicular_8f", "placa_cuboide_6f", "placa_lisfranc_tmt1_6f", "placa_lisfranc_tmt2_6f", "placa_artrodese_mtf1_8f", "placa_hallux_osteotomia_4f",
                 "placa_femur_proximal_6f", "placa_femur_proximal_gancho_6f", "placa_coronoide", "placa_cabeca_radio_colo_2f", "placa_cabeca_radio_borda_3f",
                 *(f"placa_metacarpo_{p}" for p in ("reta_2p0_4f", "reta_2p0_6f", "colo_2p0", "rotacao_2p0", "grade_2p0_8f", "base_polegar_2p0")),
                 *(f"placa_falange_{p}_1p5" + (f"_{n}f" if n else "") for p, n in (("reta", 4), ("reta", 6), ("T", 0), ("T_pequena", 0), ("Y", 0), ("Z", 0), ("condilar", 0), ("gancho", 0)))}   # têm desenho direito/esquerdo: a malha é espelhada
LATERALIZADAS |= set("""componente_femoral_cr_3 componente_femoral_cr_5 componente_femoral_cr_7 componente_femoral_ps_3 componente_femoral_ps_5 componente_femoral_ps_7 componente_femoral_constrito_5 componente_femoral_dobradica_5
                 bandeja_tibial_fixa_67 bandeja_tibial_fixa_71 bandeja_tibial_fixa_75 bandeja_tibial_rotatoria_71 bandeja_tibial_revisao_71 bandeja_tibial_dobradica_71 inserto_tibial_cr_71x10 inserto_tibial_cr_71x12
                 inserto_tibial_cr_71x14 inserto_tibial_ps_71x10 inserto_tibial_ps_71x12 inserto_tibial_ultracongruente_71x10 inserto_tibial_rotatorio_71x10 inserto_tibial_constrito_71x12 inserto_tibial_dobradica_71x12 botao_patelar_29
                 botao_patelar_32 botao_patelar_35 botao_patelar_38 uni_componente_femoral uni_bandeja_tibial uni_inserto_8 uni_inserto_9 uni_inserto_10
                 troclea_patelofemoral_2 extensao_joelho_14x75 extensao_joelho_14x135 extensao_joelho_12x75 extensao_joelho_12x75_offset_6 cunha_tibial_5 cunha_tibial_10 cunha_femoral_distal_5
                 cunha_femoral_distal_10 cone_tibial_p cone_tibial_m cone_tibial_g cone_femoral_p cone_femoral_m manga_tibial_p manga_tibial_m
                 eixo_dobradica forquilha_dobradica_12 guia_intramedular_femoral guia_corte_distal_femoral medidor_femoral guia_4_em_1_3 guia_4_em_1_5 guia_4_em_1_7
                 guia_caixa_ps_5 guia_corte_tibial guia_extramedular_tibial placa_prova_tibial_71 torre_e_broca_tibial raspa_quilha_tibial espacador_joelho_10 espacador_joelho_12
                 pinca_de_corte_patelar impactor_femoral_joelho impactor_tibial_joelho prova_femoral_5 prova_inserto_tibial_71x10 prova_inserto_tibial_71x12 prova_patelar_32""".split())   # artroplastia de joelho
COLECAO = "Implants_Instruments"          # a mesma coleção usada por atlas.import_implant


def listar():
    return sorted(f[:-4] for f in os.listdir(f"{RAIZ}/modelos/hi") if f.endswith(".glb"))


def _encaixes():
    return json.load(open(f"{RAIZ}/catalogo/encaixes.json", encoding="utf-8"))


def _matriz(mm):
    M = Matrix(mm); M.translation = M.translation * 0.001
    return M


def carregar(pid, matriz=None, location=(0, 0, 0), rotation_deg=(0, 0, 0), side="R", parent_to=None, lod="hi", nome=None, partes=None):
    """Carrega uma peça em metros, preservando partes, materiais e `atlas_id`. Devolve a lista de objetos."""
    from math import radians
    from mathutils import Euler
    glb = f"{RAIZ}/modelos/{lod}/{pid}.glb"
    if not os.path.exists(glb):
        raise FileNotFoundError(f"Peça desconhecida: {pid}. Disponíveis: {listar()}")
    col = bpy.data.collections.get(COLECAO)
    if col is None:
        col = bpy.data.collections.new(COLECAO); bpy.context.scene.collection.children.link(col)
    antes = set(bpy.data.objects)
    bpy.ops.import_scene.gltf(filepath=glb)
    novos = [o for o in bpy.data.objects if o not in antes]
    if partes:                             # só algumas partes do conjunto, ex.: a haste sem a lâmina
        for o in [o for o in novos if o.name.split(".")[1 if "." in o.name else 0] not in partes]: novos.remove(o); bpy.data.objects.remove(o)
    M = matriz or (Matrix.Translation(Vector(location)) @ Euler([radians(a) for a in rotation_deg]).to_matrix().to_4x4())
    if side.upper() == "L":               # espelha a posição; parafusos mantêm a rosca à direita
        Sy = Matrix.Scale(-1, 4, (0, 1, 0)); M = Matrix.Scale(-1, 4, (1, 0, 0)) @ M @ Sy
        if pid in LATERALIZADAS:
            for o in novos:
                o.data.transform(Sy); o.data.flip_normals()
    pai = bpy.data.objects.get(parent_to) if parent_to else None
    for o in novos:
        for c in list(o.users_collection): c.objects.unlink(o)
        col.objects.link(o); o.matrix_world = M @ o.matrix_world
        if nome: o.name = nome; o["atlas_id"] = f"implant.{nome}"
        if pai: w = o.matrix_world.copy(); o.parent = pai; o.matrix_world = w
        for m in (o.data.materials if o.type == "MESH" else []): aplicar_microdetalhe(m)
    bpy.context.view_layer.update()
    return novos


def encaixar(pid, side="R", **k):
    """Carrega a peça já na posição anatômica medida no atlas."""
    return carregar(pid, matriz=_matriz(_encaixes()[pid][0]["matriz_mm"]), side=side, **k)


def montar(montagem, side="R", **k):
    out = []
    for n, i in enumerate(_encaixes()["_montagens"][montagem]):
        nome = i["peca"] if n == 0 else f"{i['peca']}.{n:02d}"
        if "trajeto" in i: out += no_trajeto(i["peca"], i["trajeto"], i["avanco_mm"], side=side, nome=nome, **k)
        else:
            novos = carregar(i["peca"], matriz=_matriz(i["matriz_mm"]), side=side, nome=nome, partes=i.get("partes"), **k)
            if "abertura_graus" in i: abrir_pinca(novos, i["abertura_graus"])
            if "deslocar_mm" in i: deslocar(novos, i["deslocar_mm"])
            out += novos
    return out


def _parte(o): return o.name.split(".")[1] if "." in o.name else o.get("parte", "")


def abrir_pinca(objetos, graus):
    """Abre a pinça em torno do pino, a partir da posição fechada. Para animar, chame com abrir_pinca(objs, novo - atual)."""
    from math import radians, sin
    if any((o.get("parte") or _parte(o)) == "mandibula_a" for o in objetos): return _abrir_dupla(objetos, graus)
    for o in objetos:
        p = o.get("parte") or _parte(o); s = {"braco_a": -1, "braco_b": 1}.get(p, 0); dx = {"fuso": -1, "porca": 1}.get(p, 0)
        if s: o.matrix_world = o.matrix_world @ Matrix.Rotation(s * radians(graus) / 2, 4, "Y")
        if dx and "braco_a" in "".join(k.name + str(k.get("parte", "")) for k in objetos): o.matrix_world = o.matrix_world @ Matrix.Translation((dx * .062 * sin(radians(graus) / 2), 0, 0))     # autocentrante: fuso e porca acompanham os braços
    return objetos


def _abrir_dupla(objetos, graus, X=7.0, Z=24.0, Zp=38.0):
    """Dupla ação (goiva e cortador de osso): abre as mandíbulas em torno do pino 1 e leva os cabos junto pelos pinos laterais. Até 20 graus. Mesmas medidas de kit_corte.PQ e P2Z."""
    from math import atan2, cos, hypot, radians, sin, sqrt
    def pos(g): t = radians(g / 2); x, z = X * cos(t) - Z * sin(t), X * sin(t) + Z * cos(t); zp = z + sqrt(hypot(X, Zp - Z) ** 2 - x * x); return t, atan2(x, zp - z), zp
    def local(p, g):
        t, f, zp = pos(g); s = -1 if p.endswith("_a") else 1; G = lambda a, z0, z1: Matrix.Translation((0, 0, z1 * .001)) @ Matrix.Rotation(a, 4, "Y") @ Matrix.Translation((0, 0, -z0 * .001))
        if p in ("mandibula_a", "mandibula_b", "pino_a", "pino_b"): return G(s * t, 0, 0)
        if p in ("cabo_a", "cabo_b"): return G(-s * (pos(0)[1] - f), Zp, zp)
        return G(0, Zp, zp) if p == "pino_2" else Matrix.Identity(4)
    for o in objetos:
        p = o.get("parte") or _parte(o); g = o.get("abertura_graus", 0.0); o.matrix_world = o.matrix_world @ local(p, g).inverted() @ local(p, g + graus); o["abertura_graus"] = g + graus
    return objetos


def deslocar(objetos, partes_mm):
    """Move partes no eixo Z da peça. Ex.: {"sonda": -24} no medidor, {"sapata": 12, "fuso": 12} na Lowman."""
    for o in objetos:
        z = partes_mm.get(o.get("parte") or _parte(o))
        if z: o.matrix_world = o.matrix_world @ Matrix.Translation((0, 0, z * .001))
    return objetos


def no_trajeto(pid, montagem, avanco_mm, side="R", **k):
    """Fio guia ou fresa flexível curvado pelo canal. avanco_mm: quanto a ponta já andou no trajeto da haste de `montagem`. Para animar, chame avancar() a cada quadro."""
    novos = carregar(pid, side="R", **k)
    for o in novos:
        o.data.transform(o.matrix_world); o.matrix_world = Matrix.Identity(4)
        v = [0.0] * (3 * len(o.data.vertices)); o.data.vertices.foreach_get("co", v); o["reta"] = v; o["trajeto"] = montagem; o["lado"] = side.upper()
    return avancar(novos, avanco_mm)


def avancar(objetos, avanco_mm):
    """Leva a ponta do fio ou da fresa até avanco_mm do trajeto."""
    import numpy as np
    from curvar import curvar
    for o in objetos:
        V = np.array(o["reta"]).reshape(-1, 3) * 1000; T = np.array(_encaixes()["_trajetos"][o["trajeto"]])[:, :3] * ((-1, 1, 1) if o["lado"] == "L" else (1, 1, 1))
        o.data.vertices.foreach_set("co", (curvar(V, T, avanco_mm, V[:, 2].max()) / 1000).ravel()); o.data.update()
    return objetos


def cortar(pid, side="R"):
    """Osteotomia na cena: retira do osso a parte que a peça substitui (ex.: cabeça do rádio antes da prótese). Usa o plano gravado no encaixe."""
    e = _encaixes()[pid][0]; F = Matrix.Scale(-1, 4, (1, 0, 0)) if side.upper() == "L" else Matrix.Identity(4)
    osso = next(o for o in bpy.data.objects if o.name == e["osso"][:-1] + side.upper())
    bpy.ops.mesh.primitive_cube_add(size=.04); c = bpy.context.object; c.name = f"corte.{pid}"; c.matrix_world = F @ _matriz(e["matriz_mm"]) @ Matrix.Translation((0, 0, e["corte_z_mm"] / 1000 + .02)); c.hide_render = True; c.display_type = "WIRE"
    b = osso.modifiers.new("osteotomia", "BOOLEAN"); b.operation = "DIFFERENCE"; b.solver = "EXACT"; b.object = c
    return c


def osso_com_canal(osso, side="R"):
    """Troca o osso maciço do atlas pela versão com cortical, esponjoso e canal (femur, tibia ou humerus). Só na cena: o osso do atlas fica oculto."""
    antes = set(bpy.data.objects); bpy.ops.import_scene.gltf(filepath=f"{RAIZ}/ossos/{osso}_canal.glb"); novos = [o for o in bpy.data.objects if o not in antes]; S = side.upper()
    for o in novos:
        if S == "L": F = Matrix.Scale(-1, 4, (1, 0, 0)); o.data.transform(F @ o.matrix_world); o.matrix_world = Matrix.Identity(4); o.data.flip_normals()
        o.name = f"bone.{osso}.{S}.{o['parte']}"; o["atlas_id"] = o.name
        for m in o.data.materials: aplicar_microdetalhe(m)
    a = bpy.data.objects.get(f"bone.{osso}.{S}")
    if a:
        a.hide_render = True; a.hide_viewport = True
        for o in novos: o.parent = a.parent; o.matrix_world = a.matrix_world @ o.matrix_world
    bpy.context.view_layer.update(); return novos


def _retirar(ossos, corte, nome):
    corte.hide_render = True; corte.display_type = "WIRE"
    for o in ossos:
        b = o.modifiers.new(nome, "BOOLEAN"); b.operation = "DIFFERENCE"; b.solver = "EXACT"; b.object = corte
    return corte


def fresar(ossos, montagem, side="R", folga=0.75, ate=1.0):
    """Abre a entrada e fresa o canal no trajeto da haste de uma montagem. folga: mm a mais no raio (0,75 = fresa 1,5 mm maior). ate: fração já fresada, para animar."""
    from math import cos, pi, sin
    T = _encaixes()["_trajetos"][montagem]; n = max(2, round(len(T) * ate)); T = T[:n]; F = -1 if side.upper() == "L" else 1; K = 32; V, L = [], []
    C = [Vector((F * x, y, z)) * .001 for x, y, z, _ in T]; u = (C[1] - C[0]).cross(Vector((0, 1, 0))).normalized()
    for i, c in enumerate(C):
        t = (C[min(i + 1, n - 1)] - C[max(i - 1, 0)]).normalized(); u = (u - t * u.dot(t)).normalized(); w = t.cross(u); r = (T[i][3] + folga) * .001; V += [c + (u * cos(2 * pi * k / K) + w * sin(2 * pi * k / K)) * r for k in range(K)]
        if i: L += [((i - 1) * K + k, (i - 1) * K + (k + 1) % K, i * K + (k + 1) % K, i * K + k) for k in range(K)]
    L += [tuple(range(K - 1, -1, -1)), tuple((n - 1) * K + k for k in range(K))]; me = bpy.data.meshes.new(f"fresa.{montagem}"); me.from_pydata(V, [], L); me.update(); c = bpy.data.objects.new(me.name, me); bpy.context.scene.collection.objects.link(c)
    return _retirar(ossos, c, "fresagem")


def abrir(ossos, trajeto_mm, direcao=(0, -1, 0), lado=.3):
    """Retira a metade do osso voltada para `direcao`. trajeto_mm: um ponto (corte plano) ou vários, de uma ponta à outra (o corte acompanha a curva do osso)."""
    d = Vector(direcao).normalized(); C = [Vector(p[:3]) * .001 for p in (trajeto_mm if hasattr(trajeto_mm[0], "__len__") else [trajeto_mm])]; e = (C[-1] - C[0]).normalized() if len(C) > 1 else Vector((0, 0, -1)); C = [C[0] - e * lado, *C, C[-1] + e * lado]; w = d.cross(e).normalized()
    V = [c + w * a + d * b for c in C for a, b in ((-lado, 0), (lado, 0), (lado, lado), (-lado, lado))]; n = len(C); L = [(4 * i + k, 4 * i + (k + 1) % 4, 4 * i + 4 + (k + 1) % 4, 4 * i + 4 + k) for i in range(n - 1) for k in range(4)] + [(3, 2, 1, 0), tuple(4 * n - 4 + k for k in range(4))]
    me = bpy.data.meshes.new("janela"); me.from_pydata(V, [], L); me.update(); o = bpy.data.objects.new("janela", me); bpy.context.scene.collection.objects.link(o)
    import bmesh
    b = bmesh.new(); b.from_mesh(me); bmesh.ops.recalc_face_normals(b, faces=b.faces); b.to_mesh(me); b.free(); return _retirar(ossos, o, "janela")


def _corte(nome, side):
    """Quadro do corte em metros: dobradiça H, direção d (da dobradiça para a entrada), eixo a (da dobradiça) e normal n (para proximal)."""
    c = _encaixes()["_cortes"][nome]; F = Vector((-1 if side.upper() == "L" else 1, 1, 1)); v = lambda k: Vector(c[k]) * F
    H, d, a = v("dobradica_mm") * .001, v("direcao").normalized(), v("eixo").normalized(); n = d.cross(a).normalized(); n = n if n.z > 0 else -n; return c, H, d, n.cross(d).normalized(), n


def serrar(nome, ate=1.0, side="R", ossos=None):
    """Abre no osso o traço de serra de `_cortes`, só na cena. ate: fração da profundidade, para animar com a lâmina. Devolve os ossos cortados.
    Usa a versão com canal quando existe, para mostrar cortical e esponjoso na face do corte."""
    c, H, d, a, n = _corte(nome, side); S = side.upper(); ossos = ossos or [o for o in bpy.data.objects if o.name.startswith(f"bone.{c['osso']}.{S}.") and "parte" in o] or osso_com_canal(c["osso"], side=side)
    L = c["profundidade_mm"] * .001; x0, x1, h, w = L * (1 - ate), L + .03, c["espessura_mm"] * .0005, .09; V = [H + d * x + a * y + n * z for x in (x0, x1) for y in (-w, w) for z in (-h, h)]
    me = bpy.data.meshes.new(f"serra.{nome}"); me.from_pydata(V, [], [(0, 1, 3, 2), (4, 6, 7, 5), (0, 4, 5, 1), (2, 3, 7, 6), (0, 2, 6, 4), (1, 5, 7, 3)]); import bmesh
    b = bmesh.new(); b.from_mesh(me); bmesh.ops.recalc_face_normals(b, faces=b.faces); b.to_mesh(me); b.free(); k = bpy.data.objects.new(me.name, me); bpy.context.scene.collection.objects.link(k); _retirar(ossos, k, "serra"); bpy.context.view_layer.update(); return ossos


def abrir_cunha(nome, graus, side="R", ossos=None):
    """Abre a cunha depois de `serrar(nome)`: a parte distal fica parada e a proximal gira em torno da dobradiça óssea, com os ossos de `acompanham`. Grava um shape key "cunha" (1 = aberta), pronto para animar.
    Devolve (ossos, vizinhos, matriz): a matriz é o giro completo da parte proximal."""
    from math import radians
    c, H, d, a, n = _corte(nome, side); S = side.upper(); ossos = ossos or [o for o in bpy.data.objects if o.name.startswith(f"bone.{c['osso']}.{S}.") and "parte" in o]; dg = bpy.context.evaluated_depsgraph_get(); t = radians(graus)
    if (Matrix.Rotation(t, 3, a) @ d).dot(n) < 0: t = -t                      # sentido que afasta a parte proximal da distal do lado da entrada
    for o in ossos:
        me = bpy.data.meshes.new_from_object(o.evaluated_get(dg), depsgraph=dg); o.modifiers.clear(); o.data = me; W, Wi = o.matrix_world.copy(), o.matrix_world.inverted(); o.shape_key_add(name="Basis"); k = o.shape_key_add(name="cunha")
        for i, v in enumerate(me.vertices):
            p = W @ v.co; r = p - H; x, h = r.dot(d), r.dot(n); m = max(1e-5, .007 * min(1, -x / .004)) if x < 0 else 1e-5; f = min(1, max(0, .5 + h / (2 * m))); f = f * f * (3 - 2 * f)
            if f: k.data[i].co = Wi @ (H + Matrix.Rotation(t * f, 3, a) @ r)
        k.value = 1.0
    G = Matrix.Translation(H) @ Matrix.Rotation(t, 4, a) @ Matrix.Translation(-H); viz = [o for o in bpy.data.objects if o.name.split(".")[0] == "bone" and len(o.name.split(".")) > 2 and o.name.split(".")[2] == S and o.name.split(".")[1] in c["acompanham"]]
    for o in viz: o.matrix_world = G @ o.matrix_world
    bpy.context.view_layer.update(); return ossos, viz, G


def posar(pose, side="R"):
    """Move os ossos do atlas já carregados na cena (só na cena; o arquivo do atlas não muda). Ex.: posar("punho_em_extensao")."""
    F = Matrix.Scale(-1, 4, (1, 0, 0)) if side.upper() == "L" else Matrix.Identity(4); n = 0
    bpy.context.view_layer.update()
    for g in _encaixes()["_poses"][pose]:
        M = F @ _matriz(g["matriz_mm"]) @ F
        for o in list(bpy.data.objects):
            k = o.name.split(".")
            if len(k) > 2 and k[0] == "bone" and k[2] == side.upper() and any(a == k[1] or (a in ("metacarpal", "phalanx") and a in k[1]) for a in g["ossos"]): o.matrix_world = M @ o.matrix_world; n += 1
    bpy.context.view_layer.update(); return n


# ------------------------------------------------------------------ artroplastia de quadril
def _solido(nome, V, L, material=None):
    import bmesh
    me = bpy.data.meshes.new(nome); me.from_pydata(V, [], L); me.update(); b = bmesh.new(); b.from_mesh(me); bmesh.ops.recalc_face_normals(b, faces=b.faces); b.to_mesh(me); b.free()
    if material:
        from materiais_pbr import material as novo; m = novo(material); aplicar_microdetalhe(m); me.materials.append(m)
    o = bpy.data.objects.new(nome, me); bpy.context.scene.collection.objects.link(o); return o


def _femur(side):
    S = side.upper(); return [o for o in bpy.data.objects if o.name.startswith(f"bone.femur.{S}.") and "parte" in o] or osso_com_canal("femur", side=side)


def cortar_colo(montagem, side="R", ficar="femur"):
    """Osteotomia do colo no plano da haste de `montagem`. ficar: "femur" (sem a cabeça) ou "cabeca" (só o fragmento retirado)."""
    c = _encaixes()["_artroplastia"][montagem]["corte"]; F = Matrix.Scale(-1, 4, (1, 0, 0)) if side.upper() == "L" else Matrix.Identity(4); M = F @ _matriz(c["matriz_mm"]); P = c["contorno_xz_mm"]; n = len(P)
    V = [M @ Vector((x * .001, y, z * .001)) for y in (-.07, .07) for x, z in P]; k = _solido(f"colo.{montagem}", V, [tuple(range(n)), tuple(range(2 * n - 1, n - 1, -1))] + [(i, (i + 1) % n, n + (i + 1) % n, n + i) for i in range(n)]); ossos = _femur(side); _retirar(ossos, k, "colo")
    if ficar == "cabeca":
        for o in ossos: o.modifiers["colo"].operation = "INTERSECT"
    return ossos


def abrir_cavidade(montagem, side="R", ossos=None):
    """Retira do osso o lugar das peças gravadas em `cavidade` (haste, cimento ou cunha), só na cena."""
    novos = []
    for i in _encaixes()["_artroplastia"][montagem]["cavidade"]:
        for o in carregar(i["peca"], matriz=_matriz(i["matriz_mm"]), side=side, lod="web", nome="cavidade." + i["peca"]): novos.append(_retirar(ossos or _femur(side), o, "cavidade." + o.name))
    return novos


def fresar_acetabulo(montagem, side="R", ate=1.0):
    """Fresa o acetábulo com o raio da copa. O fundo mostra osso esponjoso. ate: fração do avanço, para animar."""
    from math import cos, pi, sin
    f = _encaixes()["_artroplastia"][montagem]["fresa"]; s = Vector((-1 if side.upper() == "L" else 1, 1, 1)); e = (Vector(f["eixo"]) * s).normalized(); r = f["raio_mm"] * .001; c = Vector(f["centro_mm"]) * s * .001 - e * .02 * (1 - ate); u = e.orthogonal().normalized(); w = e.cross(u); K, N = 96, 36
    an = [(r * sin(pi / 2 * i / N), r * cos(pi / 2 * i / N)) for i in range(1, N + 1)] + [(r, -.045)]; V = [c + e * r] + [c + (u * cos(2 * pi * k / K) + w * sin(2 * pi * k / K)) * a + e * b for a, b in an for k in range(K)]
    L = [(0, 1 + k, 1 + (k + 1) % K) for k in range(K)] + [(1 + i * K + k, 1 + (i + 1) * K + k, 1 + (i + 1) * K + (k + 1) % K, 1 + i * K + (k + 1) % K) for i in range(len(an) - 1) for k in range(K)] + [tuple(1 + (len(an) - 1) * K + k for k in range(K))]
    o = _solido(f"fresa.{montagem}", V, L, "osso_esponjoso"); ossos = [b for b in bpy.data.objects if b.name == f"bone.hip_bone.{side.upper()}"]; _retirar(ossos, o, "fresa")
    for b in ossos: b.modifiers["fresa"].material_mode = "TRANSFER"
    return ossos


def preparar_quadril(montagem, side="R"):
    """Corte do colo, cavidade da haste e acetábulo fresado de uma vez, conforme a montagem."""
    d = _encaixes()["_artroplastia"][montagem]; r = []
    if "corte" in d: r += cortar_colo(montagem, side); abrir_cavidade(montagem, side)
    if "fresa" in d:
        b = fresar_acetabulo(montagem, side); r += b
        if "corte" not in d and d["cavidade"]: abrir_cavidade(montagem, side, b)
    bpy.context.view_layer.update(); return r


# ------------------------------------------------------------------ artroplastia de joelho
def preparar_joelho(montagem, side="R"):
    """Faz na cena os cortes do fêmur, da tíbia e da patela e abre o lugar de pinos, quilhas e hastes, conforme `montagem`.
    Leva a patela para a frente (`patela_mm`) e flete o fêmur nas montagens de passo que pedem (`pose`).
    Devolve os ossos preparados, por nome."""
    d = _encaixes()["_artroplastia"][montagem]; S = side.upper(); f = -1 if S == "L" else 1; ossos = {}
    def osso(n):
        if n not in ossos:
            p = f"bone.{n}.{S}"; ossos[n] = [o for o in bpy.data.objects if o.name == p] if n == "patella" else [o for o in bpy.data.objects if o.name.startswith(p + ".") and "parte" in o] or osso_com_canal(n, side=side)
        return ossos[n]
    ferramentas = []
    d = dict(d, cortes=[c for c in d["cortes"] if osso(c["osso"])], cavidade=[c for c in d["cavidade"] if osso(c["osso"])])      # sem a patela na cena, segue sem ela
    for i, c in enumerate(d["cortes"]):
        o = _solido(f"corte.{montagem}.{i}", [Vector((f * x, y, z)) * .001 for x, y, z in c["v"]], [tuple(t) for t in c["t"]], "osso_esponjoso" if c["osso"] == "patella" else None); alvo = osso(c["osso"]); ferramentas.append((alvo, _retirar(alvo, o, f"corte.{i}")))
        if c["osso"] == "patella":
            for b in alvo: b.modifiers[f"corte.{i}"].material_mode = "TRANSFER"
    for c in d["cavidade"]:
        alvo = osso(c["osso"])
        for o in carregar(c["peca"], matriz=_matriz(c["matriz_mm"]), side=side, lod="web", nome="cavidade." + c["peca"]):
            if o.type == "MESH": ferramentas.append((alvo, _retirar(alvo, o, "cavidade." + o.name)))
    bpy.context.view_layer.update()
    for alvo, o in ferramentas: w = o.matrix_world.copy(); o.parent = alvo[0]; o.matrix_world = w
    if "patela_mm" in d:
        x, y, z = d["patela_mm"]
        for b in osso("patella"): b.matrix_world = Matrix.Translation(Vector((f * x, y, z)) * .001) @ b.matrix_world
    bpy.context.view_layer.update()
    if "pose" in d: posar(d["pose"], side=side)
    bpy.context.view_layer.update(); return ossos
