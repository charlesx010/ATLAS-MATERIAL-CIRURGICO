"""Escolhe a inclinação dos furos bloqueados: a menor que deixa os parafusos dentro do osso e sem se cruzarem.
Uso: inclinar(malha, [(placa, desenho, encaixe, {furo: (comprimento desejado, diâmetro)})], fixos) -> {placa: {furo: (graus x, graus y, comprimento)}}"""
import math
import numpy as np, trimesh
import anatomicas as an


def _eixo(a, b):
    a, b = math.radians(a), math.radians(b); return [math.sin(a) * math.cos(b), -math.sin(b), math.cos(a) * math.cos(b)]


def inclinar(m, placas, fixos=(), passo=6, lim=24, folga=.7, margem=2.0, voltas=40, minimo=12):
    """fixos: [(ponto da cabeça, direção para fora, comprimento, diâmetro)] de parafusos que não mudam."""
    F = [(np.array(p) - np.linspace(0, L, 80)[:, None] * np.array(d), dia) for p, d, L, dia in fixos]; C = []; nomes = []
    for pid, des, M, furos in placas:
        M = np.array(M); R, o = M[:3, :3], M[:3, 3]; c = an.molde(pid); rig = {len([1 for h in des["furos"] if h[2] != "K"]) + i: i for i in range(2)}
        B = [h for h in des["furos"] if h[2] != "K"]
        for i, (alvo, dia) in furos.items():
            x, y, t, k = B[i][:4]; L_ = []
            for a in range(-lim, lim + 1, passo):
                for b in range(-lim, lim + 1, passo):
                    p, e, _ = an.moldar_furos([([x, y, des["esp"] + (.45 if t in "PO" else -.06) * k], _eixo(a, b), t)], c)[0]; p = o + R @ p; d = R @ np.array(e); d /= np.linalg.norm(d)
                    q = m.ray.intersects_location([p + d * .01], [-d])[0]
                    if len(q) < 2: continue
                    s = np.sort((p - q) @ d); s = s[s > 0]
                    if len(s) < 2: continue
                    L = int(min(alvo, s[1] - 1.6)) // 2 * 2
                    if L < minimo: continue
                    g = float(trimesh.proximity.signed_distance(m, [p - d * (s[0] + (L - s[0]) * u) for u in (.35, .5, .65, .9)]).min())
                    if g < margem: continue
                    L_.append(((a * a + b * b) / 150 + (alvo - L) * .35, p - np.linspace(0, L, 80)[:, None] * d, dia, (a, b, L)))
            if not L_: print("   sem opção:", pid, i); continue
            C.append(sorted(L_, key=lambda z: z[0])); nomes.append((pid, i))
    def dist(u, v): return np.linalg.norm(u[1][:, None] - v[1][None], axis=2).min() - (u[2] + v[2]) / 2
    rng = np.random.default_rng(1); melhor = None
    for _ in range(voltas):
        S = [c[min(len(c) - 1, int(rng.exponential(len(c) / 6)))] for c in C]
        for _ in range(12):
            mudou = False
            for i in rng.permutation(len(C)):
                outros = [S[j] for j in range(len(C)) if j != i] + [(0, p, d) for p, d in F]
                def custo(z): return z[0] + sum(60 + 40 * (folga - q) for q in (dist(z, w) for w in outros) if q < folga)
                j = min(C[i], key=custo) if len(C[i]) < 400 else C[i][0]
                if j is not S[i]: S[i] = j; mudou = True
            if not mudou: break
        t = sum(z[0] for z in S) + sum(60 for i in range(len(S)) for w in S[:i] + [(0, p, d) for p, d in F] if dist(S[i], w) < folga)
        if melhor is None or t < melhor[0]: melhor = (t, S)
        if _ >= 3 and melhor[0] < 60: break
    r = {}
    for (pid, i), z in zip(nomes, melhor[1]): r.setdefault(pid, {})[i] = z[3]
    print("   custo", round(melhor[0], 1)); return r
