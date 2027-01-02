"""build/ossos/<osso>/*.npz (mm) -> ossos/<osso>_canal.glb (metros).  Uso: python exportar_ossos.py [osso ...]"""
import glob, math, os, sys
import bpy, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from materiais_pbr import material
RAIZ = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
for n in sys.argv[1:] or ("femur", "tibia", "humerus"):
    bpy.ops.wm.read_factory_settings(use_empty=True)
    for p in sorted(glob.glob(f"{RAIZ}/build/ossos/{n}/*.npz")):
        d = np.load(p); parte = os.path.basename(p)[:-4]; me = bpy.data.meshes.new(f"{n}.{parte}"); me.from_pydata((d["v"] * .001).tolist(), [], d["t"].tolist()); me.materials.append(material(str(d["material"])))
        o = bpy.data.objects.new(f"{n}.{parte}", me); bpy.context.scene.collection.objects.link(o); o["parte"] = parte; me.shade_smooth(); me.set_sharp_from_angle(angle=math.radians(50))
    os.makedirs(f"{RAIZ}/ossos", exist_ok=True); out = f"{RAIZ}/ossos/{n}_canal.glb"
    bpy.ops.export_scene.gltf(filepath=out, export_format="GLB", export_extras=True, export_yup=True); print("OK", out, os.path.getsize(out) // 1024, "KB")
