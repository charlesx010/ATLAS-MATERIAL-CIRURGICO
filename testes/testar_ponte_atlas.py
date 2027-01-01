"""Integração com o open-ortho-atlas SEM modificá-lo.
Uso: python testes/testar_ponte_atlas.py <clone do open-ortho-atlas> <ossos_membro_superior_descompactado.glb>
Monta uma região mínima (só ossos públicos) porque os .blend mestres ficam no Drive."""
import os, sys, tempfile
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
    antes = next(o for o in bpy.data.objects if o.name == f"bone.third_metacarpal.{lado}").matrix_world.copy(); n = mat.posar("punho_em_extensao", side=lado); o3 = next(o for o in bpy.data.objects if o.name == f"bone.third_metacarpal.{lado}")
    assert n >= 13, n; c3 = sum((v.co for v in o3.data.vertices), Vector()) / len(o3.data.vertices); dy = (o3.matrix_world @ c3 - antes @ c3).y; assert .008 < dy < .025, dy          # a mão vai para dorsal nos dois lados
    for m in ("placa_volar_no_radio", "placas_dorsais_no_radio", "placa_gancho_na_ulna", "artrodese_do_punho"):
        ims = [o for o in mat.montar(m, side=lado) if o.type == "MESH"]; os_ = next(o for o in bpy.data.objects if o.name == ("bone.ulna." if "ulna" in m else "bone.radius.") + lado); im = os_.matrix_world.inverted()
        me = ims[0].data; cn = me.corner_normals; ruim = sum(cn[l].vector.dot(f.normal) < 0 for f in me.polygons for l in f.loop_indices)
        ds = [(im @ (ims[0].matrix_world @ v.co) - os_.closest_point_on_mesh(im @ (ims[0].matrix_world @ v.co))[1]).length for v in list(me.vertices)[::97]]
        assert ruim < .001 * len(cn), (m, lado, ruim, len(cn)); assert min(ds) < .002, (m, lado, min(ds))
        print(f"PASS {m} lado {lado}: placa encosta a {min(ds)*1000:.2f} mm")

# função original do atlas apontando para a nossa biblioteca
for pid in mat.listar():
    obs = atlas.load_implant(pid, cache_dir=R + "/modelos/hi")
    d, _ = caixa(obs); assert .004 < max(d) < .46, (pid, d)
print(f"PASS atlas.load_implant original carregou {len(mat.listar())} peças em metros")
