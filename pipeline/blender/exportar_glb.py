"""build/<q>/<id>/*.npz (mm) -> modelos/<q>/<id>.glb (metros).  Uso: python exportar_glb.py hi|web [id ...]"""
import glob, math, os, sys
import bpy, numpy as np
from mathutils import Vector
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from materiais_pbr import material
RAIZ = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))


def main():
    args = sys.argv[sys.argv.index("--") + 1:] if "--" in sys.argv else sys.argv[1:]
    q = args[0]
    for pid in args[1:] or sorted(os.listdir(f"{RAIZ}/build/{q}")):
        bpy.ops.wm.read_factory_settings(use_empty=True)
        partes = sorted(glob.glob(f"{RAIZ}/build/{q}/{pid}/*.npz"))
        for p in partes:
            d = np.load(p)
            nome = os.path.basename(p)[:-4]
            me = bpy.data.meshes.new(f"{pid}.{nome}")
            me.from_pydata((d["v"] * 0.001).tolist(), [], d["t"].tolist())
            me.materials.append(material(str(d["material"])))
            ob = bpy.data.objects.new(pid if len(partes) == 1 else f"{pid}.{nome}", me)
            bpy.context.scene.collection.objects.link(ob)
            ob["peca_id"], ob["parte"], ob["layer"] = pid, nome, "implants"
            ob["atlas_id"] = f"implant.{pid}" if len(partes) == 1 else f"implant.{pid}.{nome}"
            me.shade_smooth()
            if pid.startswith(("fio_", "pino_")) and "rosqueado" not in pid: liso = True
            else: liso = False
            me.set_sharp_from_angle(angle=math.radians(14 if pid.startswith(("fio_", "pino_")) else 32 if q == "hi" else 38))
            if liso:                                        # cilindro com normal exata: sem brilho ondulado junto à ponta
                cn = [c.vector.copy() for c in me.corner_normals]
                for f in me.polygons:
                    if abs(f.normal.z) < .01:
                        for l in f.loop_indices:
                            v = me.vertices[me.loops[l].vertex_index].co; cn[l] = Vector((v.x, v.y, 0)).normalized()
                me.normals_split_custom_set(cn)
        out = f"{RAIZ}/modelos/{q}/{pid}.glb"
        os.makedirs(os.path.dirname(out), exist_ok=True)
        bpy.ops.export_scene.gltf(filepath=out, export_format="GLB", export_extras=True, export_yup=True, export_apply=True)
        print("OK", q, pid, os.path.getsize(out) // 1024, "KB")


main()
