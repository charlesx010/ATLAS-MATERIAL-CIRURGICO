"""Versão do fêmur, da tíbia e do úmero do atlas com cortical, esponjoso e canal medular. Não altera o atlas.
Uso: python ossos.py <pasta com os ossos .npz> [femur tibia humerus]   -> build/ossos/<osso>/*.npz e catalogo/canais.json
A superfície externa é a do atlas. O canal é aproximado: espessura cortical por altura, com base em médias publicadas.
As malhas derivam do atlas: licença CC BY-SA 4.0 (ver ossos/LICENCA.md)."""
import json, os, sys
import numpy as np, trimesh
from scipy.ndimage import distance_transform_edt, gaussian_filter, label
from skimage.measure import marching_cubes
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from encaixar_anatomicas import RAIZ
from encaixar_hastes import fechado
H = .5                                                                                # passo da grade, mm
# esp: (fração da altura a partir de proximal, espessura da cortical em mm); canal: trecho sem osso esponjoso (início, fim)
D = {"femur": dict(esp=[(0, 1.3), (.1, 1.6), (.17, 3.2), (.26, 5.6), (.36, 6.8), (.5, 7.2), (.6, 6.6), (.7, 5.0), (.8, 2.8), (.88, 1.5), (1, 1.2)], canal=(.25, .73)),
     "tibia": dict(esp=[(0, 1.2), (.09, 1.5), (.18, 2.8), (.3, 3.8), (.45, 4.2), (.6, 4.2), (.72, 3.7), (.84, 2.4), (.92, 1.5), (1, 1.2)], canal=(.27, .78)),
     "humerus": dict(esp=[(0, 1.1), (.1, 1.5), (.18, 2.7), (.28, 3.3), (.4, 3.9), (.6, 3.9), (.74, 3.3), (.84, 2.2), (.92, 1.3), (1, 1.1)], canal=(.25, .74))}


def suave(f, z0, pz, campo, nivel, tol):
    v, t, *_ = marching_cubes(campo, nivel, spacing=(H,) * 3); m = trimesh.Trimesh(v + [z0[0], z0[1], z0[2]], t[:, ::-1]); m = max(m.split(only_watertight=False), key=lambda k: abs(k.volume))
    if m.volume < 0: m.invert()
    trimesh.smoothing.filter_taubin(m, iterations=12)
    import manifold3d as mf
    M = mf.Manifold(mf.Mesh(np.asarray(m.vertices, np.float32), np.asarray(m.faces, np.uint32))).simplify(tol); g = M.to_mesh(); return np.asarray(g.vert_properties[:, :3], float), np.asarray(g.tri_verts)


def gerar(pasta, n):
    m = fechado(pasta, n); q = D[n]; lo = m.bounds[0] - 3; N = np.ceil((m.bounds[1] + 3 - lo) / H).astype(int); xs, ys, zs = (lo[i] + H * np.arange(N[i]) for i in range(3))
    gx, gy = np.meshgrid(xs + 1.3e-4, ys + 1.7e-4, indexing="ij"); o = np.c_[gx.ravel(), gy.ravel(), np.full(gx.size, lo[2] - 5)]
    p, r, _ = m.ray.intersects_location(o, np.tile([0, 0, 1.0], (len(o), 1))); dentro = np.zeros(N, np.int16); k = np.clip(np.ceil((p[:, 2] - lo[2]) / H).astype(int), 0, N[2] - 1); np.add.at(dentro, (r // N[1], r % N[1], k), 1); dentro = np.cumsum(dentro, axis=2) % 2 == 1
    d = gaussian_filter(np.where(dentro, distance_transform_edt(dentro) - .5, .5 - distance_transform_edt(~dentro)).astype(np.float32) * H, 1.2)
    f = (m.bounds[1, 2] - zs) / (m.bounds[1, 2] - m.bounds[0, 2]); esp = np.interp(f, *np.array(q["esp"]).T); alt = (m.bounds[1, 2] - m.bounds[0, 2])
    a, b = q["canal"]; fora = np.maximum(np.maximum(a - f, f - b), 0) * alt; e = -.6 + .15 * fora + .004 * fora ** 2            # o canal fecha em ponta arredondada dentro do esponjoso
    interior = d - esp; can = d - esp - e
    vi, ti = suave(m, lo, None, interior, 0, .09); rot, k = label(can > 0); mai = np.argmax(np.bincount(rot.ravel())[1:]) + 1; can = np.where((rot == mai) | (can <= 0), can, -1); esponja = np.minimum(interior - .05, -can)
    partes = []; r_, k = label(esponja > 0); cont = np.bincount(r_.ravel()); 
    for i in np.argsort(-cont[1:])[:2] + 1:                                          # duas metáfises
        if cont[i] * H ** 3 > 400: partes.append(suave(m, lo, None, np.where((r_ == i) | (esponja <= 0), esponja, -.3), 0, .09))
    out = f"{RAIZ}/build/ossos/{n}"; os.makedirs(out, exist_ok=True); V = np.asarray(m.vertices); T = np.asarray(m.faces)
    np.savez_compressed(f"{out}/cortical.npz", v=np.r_[V, vi], t=np.r_[T, ti[:, ::-1] + len(V)], externa=len(T), material="osso_cortical")
    v, t, s = [], [], 0
    for a_, b_ in partes: v.append(a_); t.append(b_ + s); s += len(a_)
    np.savez_compressed(f"{out}/esponjoso.npz", v=np.concatenate(v), t=np.concatenate(t), externa=0, material="osso_esponjoso")
    I = trimesh.Trimesh(vi, ti); oco = (can > 0) & (interior > 0); ed = distance_transform_edt(oco) * H; raio = ed.max(axis=(0, 1)); w = (f > a + .05) & (f < b - .05); i = np.where(w)[0][np.argmin(raio[w])]
    med = dict(istmo_mm=round(2 * float(raio[i]), 1), istmo_fracao=round(float(f[i]), 2), cortical_no_istmo_mm=round(float(esp[i]), 1), canal_z_mm=[round(float(zs[np.argmin(abs(f - x))]), 0) for x in q["canal"]], folga_interna_ate_externa_mm=round(float(trimesh.proximity.signed_distance(m, vi[::7]).min()), 2), triangulos=[len(T) + len(ti), len(np.concatenate(t))], partes_esponjoso=len(partes), fechado=bool(I.is_watertight))
    print(n, med); return med


def main():
    E = f"{RAIZ}/catalogo/canais.json"; e = json.load(open(E)) if os.path.exists(E) else {}
    for n in sys.argv[2:] or D: e[n] = gerar(sys.argv[1], n)
    json.dump(e, open(E, "w"), indent=1, ensure_ascii=False)


if __name__ == "__main__": main()
