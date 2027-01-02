"""build/<q>/<id>/*.npz (mm) -> modelos/<q>/<id>.glb (metros).  Uso: python exportar_glb.py hi|web [id ...]"""
import glob, math, os, sys
import json
import bpy, numpy as np
from mathutils import Vector
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from materiais_pbr import material
RAIZ = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))

MOLDADAS = ("placa_sinfise", "placa_borda_pelvica", "placa_coluna_anterior", "placa_suprapectinea", "placa_infrapectinea", "placa_sacroiliaca", "placa_pelvica", "placa_mola", "placa_rebordo", "placa_volar", "placa_dorsal", "placa_ulna", "placa_ponte_punho", "placa_artrodese", "placa_encurtamento", "placa_clavicula", "placa_gancho", "placa_escapula", "placa_tuberculo", "placa_umero_distal", "placa_olecrano", "placa_coronoide", "placa_cabeca_radio", "placa_metacarpo", "placa_falange", "placa_femur_proximal", "placa_estabilizadora", "placa_femur_distal", "placa_osteotomia", "placa_patela", "placa_tibia", "placa_oito", "placa_fibula", "placa_calcaneo", "placa_talus", "placa_navicular", "placa_cuboide", "placa_lisfranc", "placa_hallux")


def normal_do_molde(c, x, y):
    """Normal exata da superfície polinomial de catalogo/moldes.json (ver anatomicas.altura)."""
    u, v, a = np.clip((x - c["x0"]) / c["ex"], -1.15, 1.15), np.clip(y / c["ey"], -1.15, 1.15), c["a"]; hx = hy = np.zeros_like(x)
    for i, linha in enumerate(a):
        for j, k in enumerate(linha):
            hx = hx + (k * i * u ** (i - 1) * v ** j / c["ex"] if i else 0); hy = hy + (k * j * u ** i * v ** (j - 1) / c["ey"] if j else 0)
    n = np.stack([-hx, -hy, np.ones_like(x)], 1); return n / np.linalg.norm(n, axis=1)[:, None]


def alisar_faces(me, c):
    """As faces amplas usam a normal exata do molde; bordas e furos continuam com a normal da malha."""
    V = np.array([v.co for v in me.vertices]) * 1000
    if "eixo" in c:                                                     # volta da curva no plano para (comprimento, lado) da placa
        E = np.array(c["eixo"]); s = np.linspace(E[0, 0], E[-1, 0], 3000); q = np.c_[np.interp(s, E[:, 0], E[:, 1]), np.interp(s, E[:, 0], E[:, 2])]; t = np.gradient(q, s, axis=0); t /= np.linalg.norm(t, axis=1)[:, None]
        k = np.concatenate([np.linalg.norm(v[:, None, :2] - q[None], axis=2).argmin(1) for v in np.array_split(V, len(V) // 400 + 1)]); d = V[:, :2] - q[k]; T = t[k]; L = np.c_[-T[:, 1], T[:, 0]]
        n = normal_do_molde(c, s[k] + (d * T).sum(1), (d * L).sum(1)); N = np.c_[n[:, :1] * T + n[:, 1:2] * L, n[:, 2]]
    else: N = normal_do_molde(c, V[:, 0], V[:, 1])
    T = np.array([p.vertices[:] for p in me.polygons]); F = np.array([p.normal for p in me.polygons])
    co = np.einsum("fk,fjk->fj", F, N[T]); plana = np.abs(co).min(1) > .985
    if "rigido" in c: g = np.sign(c["rigido"][2] - c["rigido"][1]); plana &= ((g * (d * L).sum(1))[T].max(1) < g * c["rigido"][1]) | (s[k][T].min(1) > c["rigido"][0] + 9.5)     # o gancho não segue o molde
    topo = np.zeros(len(V), int); topo[T[plana]] = np.sign(co[plana]).astype(int)
    cn = np.array([k.vector for k in me.corner_normals]).reshape(-1, 3, 3); s = topo[T]; A = V[T]; e = np.linalg.norm(A - np.roll(A, 1, 1), axis=2).max(1); fino = np.linalg.norm(np.cross(A[:, 1] - A[:, 0], A[:, 2] - A[:, 0]), axis=1) / e < .03
    t2 = topo.copy()
    for _ in range(8):                                                  # cadeias de triângulos finíssimos herdam a face lisa vizinha
        u = t2[T[fino]]; m = np.where(u.max(1) + u.min(1) == 0, 0, np.sign(u.sum(1)))[:, None]; t2[T[fino]] = np.where(u == 0, m, u)
    s = np.where(fino[:, None], t2[T], s); usa = (s != 0) & ((co * s > .85) | fino[:, None]); cn[usa] = (N[T] * s[..., None])[usa]
    me.normals_split_custom_set(cn.reshape(-1, 3).tolist())


def main():
    args = sys.argv[sys.argv.index("--") + 1:] if "--" in sys.argv else sys.argv[1:]
    q = args[0]; moldes = json.load(open(f"{RAIZ}/catalogo/moldes.json"))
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
            if pid.startswith(("fio_", "pino_steinmann")) and "rosqueado" not in pid: liso = True
            else: liso = False
            me.set_sharp_from_angle(angle=math.radians(14 if pid.startswith(("fio_", "pino_steinmann")) else 32 if q == "hi" else 38))
            if pid in moldes and "terco" not in pid and "x0" in moldes[pid]: alisar_faces(me, moldes[pid])
            elif pid.startswith(MOLDADAS):                    # normal pesada pela área: sem riscos de luz nas faces amplas
                w = ob.modifiers.new("n", "WEIGHTED_NORMAL"); w.mode = "FACE_AREA_WITH_ANGLE"; w.weight = 100; w.keep_sharp = True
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
