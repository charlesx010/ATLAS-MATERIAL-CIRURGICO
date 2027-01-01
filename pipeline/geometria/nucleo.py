"""Núcleo geométrico: roscas helicoidais, revoluções, encaixes e dobras.

Unidade interna: milímetros. Toda peça termina como `Manifold` (malha fechada garantida).
Convenção de eixos (a mesma dos implantes já usados pelo open-ortho-atlas):
  parafusos/hastes  -> eixo longo Z, ponta/distal em -Z
  placas            -> eixo longo X, largura Y, face óssea em Z=0, +Z afasta do osso
"""
from __future__ import annotations
import math
import numpy as np
import manifold3d as m3
from manifold3d import Manifold, CrossSection, Mesh

QUALIDADE = {
    "hi": dict(seg=128, seg_rosca=112, tol=0.01, ang=0.10, refino=0.8),
    "web": dict(seg=32, seg_rosca=24, tol=0.06, ang=0.45, refino=3.0),
}


def de_malha(v, t) -> Manifold:
    me = Mesh(vert_properties=np.asarray(v, np.float32), tri_verts=np.asarray(t, np.uint32))
    me.merge()
    out = Manifold(me)
    if out.status() != m3.Error.NoError or out.is_empty():
        raise ValueError(f"malha inválida: {out.status()}")
    return out


def revolver(perfil_rz, seg=96) -> Manifold:
    """Sólido de revolução em torno de Z a partir de [(r, z), ...] (qualquer sentido)."""
    p = np.asarray(perfil_rz, float)
    x, y = p[:, 0], p[:, 1]
    if np.sum(x * np.roll(y, -1) - np.roll(x, -1) * y) < 0:
        p = p[::-1]
    return CrossSection([p]).revolve(seg)


def prisma(pts, z0, z1, torcao=0.0, divisoes=0) -> Manifold:
    return CrossSection([np.asarray(pts, float)]).extrude(z1 - z0, divisoes, torcao).translate([0, 0, z0])


def rosca(r_crista, r_raiz, passo, z0, z1, perfil, seg=96, entradas=1) -> Manifold:
    """Barra roscada à direita, com arestas que seguem a hélice (sem serrilhado).

    r_crista / r_raiz: número ou função de z. perfil: [(fase 0..1, altura 0..1), ...].
    O chamador apara o resultado com um envelope de revolução.
    """
    fc = r_crista if callable(r_crista) else (lambda z: np.full_like(z, r_crista))
    fr = r_raiz if callable(r_raiz) else (lambda z: np.full_like(z, r_raiz))
    avanco = passo * entradas
    n_p = len(perfil)
    M = n_p * entradas
    voltas = int(math.ceil((z1 - z0) / passo)) + 2 * entradas
    R = voltas * n_p
    fase = np.array([f for f, _ in perfil])
    alt = np.array([a for _, a in perfil])
    verts, idx = [], {}

    def coluna(j, linhas):
        i = np.arange(linhas)
        u = z0 - avanco + (i // n_p + fase[i % n_p]) * passo
        z = u + avanco * j / seg
        r = fr(z) + alt[i % n_p] * (fc(z) - fr(z))
        th = 2 * math.pi * j / seg
        base = sum(len(a) for a in verts)
        verts.append(np.c_[r * math.cos(th), r * math.sin(th), z])
        idx[j] = base

    coluna(0, R + M + 1)
    for j in range(1, seg):
        coluna(j, R + 1)
    tris = []
    i = np.arange(R)
    for j in range(seg):
        a = idx[j] + i
        b = (idx[j + 1] + i) if j + 1 < seg else (idx[0] + M + i)
        tris += [np.c_[a, b, b + 1], np.c_[a, b + 1, a + 1]]
    V = np.vstack(verts)
    baixo = [idx[j] for j in range(seg)] + [idx[0] + k for k in range(M, 0, -1)]
    cima = [idx[j] + R for j in range(seg)] + [idx[0] + R + k for k in range(M, 0, -1)]
    cb, ct = len(V), len(V) + 1
    V = np.vstack([V, [0, 0, V[baixo][:, 2].mean()], [0, 0, V[cima][:, 2].mean()]])
    n = len(baixo)
    tris.append(np.array([[cb, baixo[(k + 1) % n], baixo[k]] for k in range(n)]))
    tris.append(np.array([[ct, cima[k], cima[(k + 1) % n]] for k in range(n)]))
    return de_malha(V, np.vstack(tris))


# Perfis de rosca (fase, altura)
CORTICAL = [(0.0, 0.0), (0.30, 0.0), (0.36, 0.06), (0.66, 0.94), (0.70, 1.0), (0.80, 1.0), (0.84, 0.94), (0.90, 0.06), (0.94, 0.0)]
BLOQUEADA = [(0.0, 0.0), (0.16, 0.0), (0.46, 1.0), (0.62, 1.0), (0.92, 0.0)]


def sextavado(entre_faces, folga=0.0):
    r = (entre_faces + folga) / math.sqrt(3)
    return [(r * math.cos(math.radians(60 * k)), r * math.sin(math.radians(60 * k))) for k in range(6)]


def estrela6(ext, inte, n=120):
    """Encaixe em estrela de seis lóbulos (diâmetros externo e interno)."""
    a = np.linspace(0, 2 * math.pi, n, endpoint=False)
    r = (ext + inte) / 4 + (ext - inte) / 4 * np.cos(6 * a)
    return np.c_[r * np.cos(a), r * np.sin(a)]


def cortador_encaixe(contorno, z_topo, prof, seg=48):
    """Encaixe com fundo cônico de broca."""
    c = np.asarray(contorno)
    rmin = np.hypot(c[:, 0], c[:, 1]).min() * 0.96
    poco = prisma(contorno, z_topo - prof, z_topo + 2)
    fundo = revolver([(0, z_topo - prof - rmin * 0.55), (rmin, z_topo - prof), (rmin, z_topo), (0, z_topo)], seg)
    return poco + fundo



def orientar(m: Manifold, origem, eixo, giro=0.0) -> Manifold:
    """Leva o +Z local para `eixo` e a origem para `origem`."""
    e = np.asarray(eixo, float)
    e /= np.linalg.norm(e)
    ref = np.array([1.0, 0, 0]) if abs(e[0]) < 0.9 else np.array([0, 1.0, 0])
    x = ref - e * (ref @ e)
    x /= np.linalg.norm(x)
    y = np.cross(e, x)
    return m.rotate([0, 0, giro]).transform(np.c_[x, y, e, np.asarray(origem, float)])


def deformar(m: Manifold, f, refino) -> Manifold:
    """Refina e aplica f(V Nx3) -> V."""
    me = m.refine_to_length(refino).to_mesh()
    return de_malha(f(np.asarray(me.vert_properties[:, :3], float)), me.tri_verts)


def suave(x, a, b):
    t = np.clip((x - a) / (b - a), 0, 1)
    return t * t * (3 - 2 * t)


def contorno_suave(meia, passo=0.5):
    """Contorno fechado e simétrico em Y a partir da metade superior [(x, y>0), ...]; pontas arredondadas."""
    from scipy.interpolate import PchipInterpolator
    m = np.asarray(meia, float)
    x = np.linspace(m[0, 0], m[-1, 0], max(8, int((m[-1, 0] - m[0, 0]) / passo)))
    y = PchipInterpolator(m[:, 0], m[:, 1])(x)
    sup = np.c_[x, y]

    def ponta(xc, r, sinal):
        n = max(6, int(math.pi * r / passo))
        a = np.linspace(0, math.pi, n + 2)[1:-1]
        return np.c_[xc + sinal * r * .92 * np.sin(a), r * np.cos(a)]
    dir_ = ponta(m[-1, 0], y[-1], 1)
    esq = ponta(m[0, 0], y[0], -1)[::-1]
    pts = np.vstack([sup, dir_, sup[::-1] * [1, -1], esq])
    return pts[::-1]                                             # anti-horário


def suavizar_contorno(p, sigma, passo=0.5):
    """Reamostra o contorno fechado a passo igual e suaviza (sigma em mm): elimina quinas entre ponta e corpo."""
    from scipy.ndimage import gaussian_filter1d
    c = np.vstack([p, p[:1]]); s = np.r_[0, np.cumsum(np.linalg.norm(np.diff(c, axis=0), axis=1))]
    fino = np.linspace(0, s[-1], int(s[-1] / 0.1), endpoint=False)
    g = np.c_[np.interp(fino, s, c[:, 0]), np.interp(fino, s, c[:, 1])]
    g = gaussian_filter1d(g, sigma / (fino[1] - fino[0]), axis=0, mode="wrap")
    g[:, 0] = np.interp(g[:, 0], [g[:, 0].min(), g[:, 0].max()], [p[:, 0].min(), p[:, 0].max()])   # mantém o comprimento
    return g[::max(1, round(passo / 0.1))]


def almofada(pts, z0, z1, raio_topo, raio_base, n=7) -> Manifold:
    """Chapa com bordas arredondadas: anéis deslocados pela normal do contorno + tampas."""
    p = np.asarray(pts, float)
    tang = np.roll(p, -1, 0) - np.roll(p, 1, 0)
    nrm = np.c_[tang[:, 1], -tang[:, 0]]
    nrm /= np.linalg.norm(nrm, axis=1)[:, None]
    for _ in range(3):                                            # evita cruzamento em cantos
        nrm = nrm + .5 * (np.roll(nrm, 1, 0) + np.roll(nrm, -1, 0))
        nrm /= np.linalg.norm(nrm, axis=1)[:, None]
    aneis = []
    for a in np.linspace(0, math.pi / 2, n):
        aneis.append((raio_base * (1 - math.sin(a)), z0 + raio_base * (1 - math.cos(a))))
    for a in np.linspace(math.pi / 2, 0, n):
        aneis.append((raio_topo * (1 - math.sin(a)), z1 - raio_topo * (1 - math.cos(a))))
    V = np.vstack([np.c_[p - nrm * d, np.full(len(p), z)] for d, z in aneis])
    N, T = len(p), []
    i = np.arange(N)
    for k in range(len(aneis) - 1):
        a, b = k * N + i, k * N + (i + 1) % N
        T += [np.c_[a, b, b + N], np.c_[a, b + N, a + N]]
    for k, inv in ((0, True), (len(aneis) - 1, False)):
        tr = np.asarray(m3.triangulate([p - nrm * aneis[k][0]])) + k * N
        T.append(tr[:, ::-1] if inv else tr)
    return de_malha(V, np.vstack(T))


def lamina_forjada(xs, meia_larg, meia_esp, borda=1.6, n_face=24, n_arco=8) -> Manifold:
    """Peça forjada por seções (malha estruturada, sem manchas de brilho). Larguras e espessuras são meias-medidas em cada x."""
    u = np.linspace(-1, 1, n_face + 1)
    a = np.linspace(math.pi / 2, -math.pi / 2, n_arco + 2)[1:-1]
    ca, sa = np.cos(a) ** (2 / 2.6), np.sign(np.sin(a)) * np.abs(np.sin(a)) ** (2 / 2.6)
    V = []
    for x, w, t in zip(xs, meia_larg, meia_esp):
        r = min(borda, .6 * w)
        y = np.r_[u * (w - r), (w - r) + r * ca, -u * (w - r), -(w - r) - r * ca[::-1]]
        z = np.r_[np.full(len(u), t), t * sa, np.full(len(u), -t), t * sa[::-1]]
        V.append(np.c_[np.full(len(y), x), y, z])
    n, k = len(V[0]), len(V)
    V = np.vstack(V + [[[xs[0], 0, 0], [xs[-1], 0, 0]]])
    i, j = np.arange(n), (np.arange(n) + 1) % n
    T = [np.c_[[i + n * r, j + n * r, j + n * (r + 1)]].T for r in range(k - 1)]
    T += [np.c_[[i + n * r, j + n * (r + 1), i + n * (r + 1)]].T for r in range(k - 1)]
    T += [np.c_[j, i, np.full(n, n * k)], np.c_[i + n * (k - 1), j + n * (k - 1), np.full(n, n * k + 1)]]
    T = np.vstack(T)
    vol = np.einsum("ij,ij->i", V[T[:, 0]], np.cross(V[T[:, 1]], V[T[:, 2]])).sum()
    return de_malha(V, T if vol > 0 else T[:, ::-1])
