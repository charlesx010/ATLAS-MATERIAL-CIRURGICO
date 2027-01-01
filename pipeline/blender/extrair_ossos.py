"""Extrai ossos de um GLB do atlas (já sem Meshopt) para .npz em mm.
Uso: python extrair_ossos.py <ossos.glb> <pasta_saida> humerus [femur ...]"""
import os, sys
import bpy, numpy as np
glb, saida, nomes = sys.argv[1], sys.argv[2], sys.argv[3:]
bpy.ops.wm.read_factory_settings(use_empty=True)
bpy.ops.import_scene.gltf(filepath=glb)
os.makedirs(saida, exist_ok=True)
for n in nomes:
    o = bpy.data.objects[f"bone.{n}.R"]; me = o.data; me.calc_loop_triangles()
    np.savez(os.path.join(saida, n + ".npz"), v=np.array([o.matrix_world @ v.co for v in me.vertices]) * 1000,
             t=np.array([t.vertices for t in me.loop_triangles]))
    print("OK", n)
