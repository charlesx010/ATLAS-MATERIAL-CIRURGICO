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
sys.path.insert(0, _AQUI)
from materiais_pbr import aplicar_microdetalhe
RAIZ = os.path.abspath(os.path.join(_AQUI, "..", ".."))
LATERALIZADAS = {"haste_femoral_trocanterica_10x380", "haste_femoral_piriforme_10x380", "haste_femoral_retrograda_10x340", "haste_femoral_retrograda_curta_10x200", "haste_cefalomedular_longa_10x380", "haste_tibial_10x315", "haste_umeral_curta_8x150", "haste_umeral_longa_8x255", "haste_fibula_3p0x145", "haste_ulna_3p6x230", "haste_artrodese_tornozelo_10x200",
                 "placa_borda_pelvica_12f", "placa_coluna_anterior_14f", "placa_suprapectinea_flexivel_12f", "placa_suprapectinea_16f", "placa_infrapectinea_14f", "placa_sacroiliaca_anterior_5f", "placa_pelvica_curva_r88_7f", "placa_pelvica_curva_r88_7f_sobre_mola",
                 "placa_mola_2f", "placa_mola_3f", "placa_rebordo_posterior_estreita_2f", "placa_rebordo_posterior_larga_2f",
                 "placa_umero_proximal_3f", "placa_volar_radio_5x3", "placa_volar_radio_4x3", "placa_volar_radio_longa_4x8", "placa_dorsal_radio_L_3x4", "placa_dorsal_radio_reta_6f", "placa_dorsal_radio_T_3x3",
                 "placa_clavicula_superior_6f", "placa_clavicula_superior_7f", "placa_clavicula_superior_8f", "placa_clavicula_lateral_5f", "placa_clavicula_lateral_3f", "placa_gancho_clavicula_12", "placa_gancho_clavicula_15", "placa_gancho_clavicula_18",
                 "placa_escapula_borda_lateral_10f", "placa_escapula_borda_medial_9f", "placa_escapula_acromio_6f", "placa_escapula_glenoide_4f", "placa_tuberculo_maior",
                 *(f"placa_umero_distal_{p}_{n}f" for p in ("medial", "posterolateral") for n in (3, 5, 7)), "placa_umero_distal_posterolateral_apoio_5f", "placa_umero_distal_extra_articular_7f", "placa_olecrano_3f", "placa_olecrano_5f",
                 "placa_femur_distal_lateral_5f", "placa_femur_distal_lateral_9f", "placa_femur_distal_medial_4f", "placa_osteotomia_femur_medial", "placa_osteotomia_tibia_padrao", "placa_osteotomia_tibia_pequena", "placa_patela_malha_13f", "placa_patela_borda_lateral_6f",
                 "placa_tibia_proximal_lateral_3p5_6f", "placa_tibia_proximal_lateral_4p5_6f", "placa_tibia_proximal_medial_3p5_6f", "placa_tibia_posteromedial_4f", "placa_tibia_proximal_posterior_4f", "placa_oito_12", "placa_oito_16",
                 "placa_tibia_distal_anterolateral_7f", "placa_tibia_distal_medial_6f", "placa_tibia_distal_posterior_T_3f", "placa_fibula_distal_lateral_5f", "placa_fibula_distal_posterolateral_6f", "placa_gancho_maleolo_lateral_4f", "placa_gancho_maleolo_medial_3f", "placa_calcaneo_perimetral_13f", "placa_calcaneo_seio_tarso_8f", "placa_talus_colo_4f", "placa_navicular_8f", "placa_cuboide_6f", "placa_lisfranc_tmt1_6f", "placa_lisfranc_tmt2_6f", "placa_artrodese_mtf1_8f", "placa_hallux_osteotomia_4f",
                 "placa_femur_proximal_6f", "placa_femur_proximal_gancho_6f", "placa_coronoide", "placa_cabeca_radio_colo_2f", "placa_cabeca_radio_borda_3f",
                 *(f"placa_metacarpo_{p}" for p in ("reta_2p0_4f", "reta_2p0_6f", "colo_2p0", "rotacao_2p0", "grade_2p0_8f", "base_polegar_2p0")),
                 *(f"placa_falange_{p}_1p5" + (f"_{n}f" if n else "") for p, n in (("reta", 4), ("reta", 6), ("T", 0), ("T_pequena", 0), ("Y", 0), ("Z", 0), ("condilar", 0), ("gancho", 0)))}   # têm desenho direito/esquerdo: a malha é espelhada
COLECAO = "Implants_Instruments"          # a mesma coleção usada por atlas.import_implant


def listar():
    return sorted(f[:-4] for f in os.listdir(f"{RAIZ}/modelos/hi") if f.endswith(".glb"))


def _encaixes():
    return json.load(open(f"{RAIZ}/catalogo/encaixes.json", encoding="utf-8"))


def _matriz(mm):
    M = Matrix(mm); M.translation = M.translation * 0.001
    return M


def carregar(pid, matriz=None, location=(0, 0, 0), rotation_deg=(0, 0, 0), side="R", parent_to=None, lod="hi", nome=None):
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
    return [o for n, i in enumerate(_encaixes()["_montagens"][montagem])
            for o in carregar(i["peca"], matriz=_matriz(i["matriz_mm"]), side=side, nome=i["peca"] if n == 0 else f"{i['peca']}.{n:02d}", **k)]


def cortar(pid, side="R"):
    """Osteotomia na cena: retira do osso a parte que a peça substitui (ex.: cabeça do rádio antes da prótese). Usa o plano gravado no encaixe."""
    e = _encaixes()[pid][0]; F = Matrix.Scale(-1, 4, (1, 0, 0)) if side.upper() == "L" else Matrix.Identity(4)
    osso = next(o for o in bpy.data.objects if o.name == e["osso"][:-1] + side.upper())
    bpy.ops.mesh.primitive_cube_add(size=.04); c = bpy.context.object; c.name = f"corte.{pid}"; c.matrix_world = F @ _matriz(e["matriz_mm"]) @ Matrix.Translation((0, 0, e["corte_z_mm"] / 1000 + .02)); c.hide_render = True; c.display_type = "WIRE"
    b = osso.modifiers.new("osteotomia", "BOOLEAN"); b.operation = "DIFFERENCE"; b.solver = "EXACT"; b.object = c
    return c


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
