"""Foto de estúdio de cada peça.  Uso: python estudio.py <id> | <nome_da_foto> --grupo id1,id2,... [--res 1400] [--am 64] [--esc 1]"""
import math, os, sys
import bpy
from mathutils import Vector, Euler
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from materiais_pbr import aplicar_microdetalhe
RAIZ = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))

# (rotação do objeto em graus, direção da câmera, folga)
POSES = {
    "parafuso_cortical_3p5x32": ((0, 62, 20), (-.35, -1, .55), 1.12),
    "parafuso_bloqueado_3p5x32": ((0, 62, 20), (-.35, -1, .55), 1.12),
    "placa_reta_bloqueada_3p5_7f": ((0, 0, 24), (.05, -1, 1.15), 1.10),
    "placa_umero_proximal_3f": ((0, 0, 24), (-.15, -1, 1.25), 1.10),
    "haste_cefalomedular_curta_240": ((0, 0, 0), (.25, -1, .28), 1.10),
    "afastador_hohmann_18": ((0, 0, 24), (-.1, -1, .75), 1.10),
}


def area(loc, alvo, tam, w, cor=(1, 1, 1)):
    l = bpy.data.lights.new("a", "AREA"); l.energy, l.size, l.color = w, tam, cor
    o = bpy.data.objects.new("a", l); bpy.context.scene.collection.objects.link(o)
    o.location = loc; o.rotation_euler = (Vector(alvo) - Vector(loc)).to_track_quat("-Z", "Y").to_euler()
    return o


def preparar(res, am):
    s = bpy.context.scene
    s.render.engine = "CYCLES"; s.cycles.device = "CPU"; s.cycles.samples = am
    s.cycles.use_denoising = True; s.cycles.denoiser = "OPENIMAGEDENOISE"
    s.cycles.max_bounces = 6; s.view_settings.view_transform = "AgX"; s.view_settings.look = "AgX - Medium High Contrast"
    s.render.resolution_x, s.render.resolution_y = res
    s.render.threads_mode, s.render.threads = "FIXED", 2
    w = bpy.data.worlds.new("w"); s.world = w; w.use_nodes = True
    nt = w.node_tree; bg = nt.nodes["Background"]
    # ambiente em gradiente para dar leitura ao metal; câmera vê fundo escuro
    tc, sep, rp = nt.nodes.new("ShaderNodeTexCoord"), nt.nodes.new("ShaderNodeSeparateXYZ"), nt.nodes.new("ShaderNodeValToRGB")
    nt.links.new(tc.outputs["Generated"], sep.inputs[0]); nt.links.new(sep.outputs["Z"], rp.inputs[0])
    rp.color_ramp.elements[0].color = (.012, .016, .022, 1); rp.color_ramp.elements[1].color = (.62, .68, .76, 1)
    nt.links.new(rp.outputs[0], bg.inputs[0]); bg.inputs[1].default_value = .55
    bg2, mix, lp = nt.nodes.new("ShaderNodeBackground"), nt.nodes.new("ShaderNodeMixShader"), nt.nodes.new("ShaderNodeLightPath")
    bg2.inputs[0].default_value = (.010, .016, .024, 1)
    nt.links.new(lp.outputs["Is Camera Ray"], mix.inputs[0]); nt.links.new(bg.outputs[0], mix.inputs[1]); nt.links.new(bg2.outputs[0], mix.inputs[2])
    nt.links.new(mix.outputs[0], nt.nodes["World Output"].inputs[0])


def enquadrar(pts, direcao, folga, lente=85):
    """Câmera que contém todos os pontos, por busca da distância."""
    s = bpy.context.scene
    cam = bpy.data.cameras.new("c"); cam.lens = lente; cam.clip_start = .002
    o = bpy.data.objects.new("c", cam); s.collection.objects.link(o); s.camera = o
    d = Vector(direcao).normalized(); rot = (-d).to_track_quat("-Z", "Y"); o.rotation_euler = rot.to_euler()
    inv = rot.inverted(); loc = [inv @ p for p in pts]
    asp = s.render.resolution_x / s.render.resolution_y
    tx = 18 / lente * (1 if asp >= 1 else asp) / folga; ty = tx / asp if asp >= 1 else 18 / lente / folga
    cx = (min(p.x for p in loc) + max(p.x for p in loc)) / 2; cy = (min(p.y for p in loc) + max(p.y for p in loc)) / 2
    z = 0
    for _ in range(12):
        z = max(max(p.z + abs(p.x - cx) / tx, p.z + abs(p.y - cy) / ty) for p in loc)
        xs = [(p.x - cx) / (z - p.z) for p in loc]; ys = [(p.y - cy) / (z - p.z) for p in loc]
        m = sum(z - p.z for p in loc) / len(loc)
        cx += (max(xs) + min(xs)) / 2 * m; cy += (max(ys) + min(ys)) / 2 * m
    o.location = rot @ Vector((cx, cy, z))
    return o


def main():
    a = sys.argv[1:]; pid = a[0]
    op = lambda k, d: type(d)(a[a.index(k) + 1]) if k in a else d
    bpy.ops.wm.read_factory_settings(use_empty=True)
    res = op("--res", 1400); preparar((res, int(res * .66)), op("--am", 64))
    grupo = op("--grupo", "").split(",") if "--grupo" in a else []
    foco = op("--foco", 0.0) / 1000          # mostra só os últimos N mm, com as pontas alinhadas
    DEITADAS = ("pinca_pontas", "pinca_serr", "pinca_auto", "pinca_verb", "pinca_lane", "pinca_low", "gancho_osso", "perfurador", "cabo_T", "tesoura", "porta_agulha", "pinca_kelly", "pinca_kocher", "pinca_mosq", "pinca_anat", "pinca_dente", "pinca_adson", "afastador_weit", "afastador_gelpi", "goiva", "cortador_osso", "martelo_osseo", "serra_sagital", "cabo_bisturi", "lamina_bisturi", "cabo_gigli"); TOMBADAS = ("afastador_fara", "afastador_lang", "afastador_volk", "afastador_senn", "afastador_fuku"); ABRE = ("pinca", "tesoura", "porta_agulha", "afastador_weit", "afastador_gelpi", "goiva", "cortador_osso"); PLANAS = ("placa", "arruela", "cerclagem", "cabo_cerc", "guia_duplo", "guia_universal"); y = 0
    for i in grupo:                          # peças deitadas lado a lado, cabeças alinhadas à esquerda
        antes = set(bpy.data.objects)
        for k in i.split("+"): bpy.ops.import_scene.gltf(filepath=f"{RAIZ}/modelos/hi/{k}.glb")          # "cabo+lamina": peças que usam o mesmo quadro
        novos = [o for o in bpy.data.objects if o not in antes and o.type == "MESH"]
        grampo, plana = i.startswith("grampo"), i.startswith(PLANAS)
        if "--abrir" in a and i.startswith(ABRE):
            import materiais_loader; materiais_loader.abrir_pinca(novos, op("--abrir", 0.0)); bpy.context.view_layer.update()
        if i.startswith("fio_gigli"):        # enrolado, como vem na embalagem
            for o in novos:
                for v in o.data.vertices: R_ = .050 + .020 * v.co.z + v.co.x; t_ = v.co.z / .058; v.co = (R_ * math.cos(t_), R_ * math.sin(t_) - .05, v.co.y + .0015)
            continue
        if i.startswith(DEITADAS + TOMBADAS):           # plano de abertura na mesa, pontas à direita
            from mathutils import Matrix
            D = Matrix(((0, 0, -1, 0), (-1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 0, 1))) if i.startswith(DEITADAS) else Matrix.Rotation(math.radians(-38), 4, "X") @ Matrix(((-1, 0, 0, 0), (0, 0, 1, 0), (0, 1, 0, 0), (0, 0, 0, 1))); V = [D @ o.matrix_world @ v.co for o in novos for v in o.data.vertices]; x1, ys, zm = max(p.x for p in V), [p.y for p in V], min(p.z for p in V); L_ = max(ys) - min(ys); y -= L_ * .5 if y else 0
            for o in novos: o.rotation_mode = "QUATERNION"; o.matrix_world = Matrix.Translation((-x1, y - (max(ys) + min(ys)) / 2, -zm)) @ D @ o.matrix_world
            y -= L_ * .62 + .004; continue
        larg = max(o.dimensions.z if grampo else o.dimensions.y if plana or i.startswith(("afastador_bennett", "osteotomo", "formao", "rugina_lam", "raspa", "cureta")) else o.dimensions.x for o in novos); y -= larg * (.5 if y else 0)
        for o in novos:
            o.rotation_mode = "XYZ"; o.rotation_euler = (math.radians(90), 0, 0) if grampo else (0, 0, 0) if plana else (0, math.radians(-90), 0)
            o.location = (larg / 2, y, 0) if plana or grampo else (-max(o.dimensions.z for o in novos) if foco else 0, y, larg / 2)
        y -= larg * 1.15
    if "--mesa" in a:                        # peças soltas na mesa: id:rx:ry:rz:x:y;... (graus e mm)
        from mathutils import Matrix
        for it in op("--mesa", "").split(";"):
            i, *v = it.split(":"); v = [float(x) for x in v] + [0] * (5 - len(v)); antes = set(bpy.data.objects); bpy.ops.import_scene.gltf(filepath=f"{RAIZ}/modelos/hi/{i}.glb"); novos = [o for o in bpy.data.objects if o not in antes and o.type == "MESH"]
            M = Euler([math.radians(x) for x in v[:3]]).to_matrix().to_4x4(); z = min((M @ o.matrix_world @ w.co).z for o in novos for w in o.data.vertices)
            for o in novos: o.matrix_world = Matrix.Translation((v[3] / 1000, v[4] / 1000, -z)) @ M @ o.matrix_world
        grupo = ["mesa"]
    if not grupo: bpy.ops.import_scene.gltf(filepath=f"{RAIZ}/modelos/hi/{pid}.glb")
    bpy.context.view_layer.update()
    obs = [o for o in bpy.data.objects if o.type == "MESH"]
    rot, direcao, folga = POSES.get(pid, ((0, 0, 24), (-.1, -1, .8), 1.1))
    if pid.startswith("haste_cefalo"):      # vista montada, deitada para aproveitar o quadro
        rot, direcao = (0, -78, 12), (0, -1, .42)
    if grupo: rot, direcao = (0, 0, 0), (.62 if foco else -.62, -.62, .62)
    if grupo and grupo[0].startswith("placa"): direcao = (-.30, -1, 1.05)
    if "--mesa" in a: direcao = tuple(float(x) for x in op("--dir", "-.25,-1,.95").split(","))
    R = Euler([math.radians(x) for x in rot]).to_matrix().to_4x4()
    for o in obs:
        o.rotation_mode = "XYZ"; o.matrix_world = R @ o.matrix_world
        for m in o.data.materials: aplicar_microdetalhe(m)
    bpy.context.view_layer.update()
    pts = [o.matrix_world @ v.co for o in obs for v in list(o.data.vertices)[::7]]
    if foco:
        mx = max(p.x for p in pts) - op("--recuo", 0.0) / 1000; ys, zs = [p.y for p in pts], [p.z for p in pts]
        pts = [p for p in pts if mx - foco < p.x <= mx] + [Vector((x_, a_, b_)) for x_ in (mx - foco, mx) for a_ in (min(ys), max(ys)) for b_ in (min(zs), max(zs))]
    c = sum(pts, Vector()) / len(pts); T = max((p - c).length for p in pts)
    enquadrar(pts, direcao, folga)
    area(c + Vector((-2.2, -1.2, 3.0)) * T, c, 2.4 * T, 85 * T * T, (1, .97, .92))
    area(c + Vector((2.8, .8, 1.6)) * T, c, 1.2 * T, 55 * T * T, (.82, .9, 1))
    area(c + Vector((0, 3.0, 1.2)) * T, c, 2.0 * T, 26 * T * T)
    zmin = min(p.z for p in pts)
    bpy.ops.mesh.primitive_plane_add(size=60 * T, location=(c.x, c.y, zmin - .004 * T))
    ch = bpy.context.object; m = bpy.data.materials.new("chao"); m.use_nodes = True
    b = m.node_tree.nodes["Principled BSDF"]; b.inputs["Base Color"].default_value = (.012, .030, .038, 1); b.inputs["Roughness"].default_value = .9; b.inputs["Specular IOR Level"].default_value = .1
    ch.data.materials.append(m)
    out = op("--out", f"{RAIZ}/previews/{pid}.png")
    bpy.context.scene.render.filepath = out
    bpy.ops.render.render(write_still=True); print("RENDER", out)


if __name__ == "__main__":
    main()
