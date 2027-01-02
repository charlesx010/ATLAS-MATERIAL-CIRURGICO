"""Curva uma peça flexível (fio guia, fresa flexível) ao longo do trajeto de uma haste. Só numpy: serve à geometria e ao Blender."""
import numpy as np


def quadro_do_trajeto(T, fora, passo=1.0):
    """T: pontos do trajeto, da entrada para a ponta. fora: quanto a linha segue reta para fora da entrada. Devolve s (0 na entrada), pontos e quadros sem torção (colunas u, w, t; t aponta para fora do osso)."""
    T = np.asarray(T, float)[:, :3]; s = np.r_[0, np.cumsum(np.linalg.norm(np.diff(T, axis=0), axis=1))]; S = np.arange(-fora, s[-1] + passo, passo); d0 = T[1] - T[0]; d0 /= np.linalg.norm(d0)
    P = np.stack([np.interp(S, s, T[:, k]) for k in range(3)], 1); f = S < 0; P[f] = T[0] + d0 * S[f][:, None]; n = int(round(16 / passo)); k = np.exp(-.5 * (np.arange(-n, n + 1) * passo / 6) ** 2); k /= k.sum()      # suaviza os cantos do trajeto
    e = P[-1] - P[-2]; X = np.r_[P[0] - (P[1] - P[0]) * np.arange(n, 0, -1)[:, None], P, P[-1] + e * np.arange(1, n + 1)[:, None]]; P = np.stack([np.convolve(X[:, i], k, "valid") for i in range(3)], 1)
    t = -np.gradient(P, axis=0); t /= np.linalg.norm(t, axis=1)[:, None]; u = np.cross([0, 1.0, 0], t[0]); u /= np.linalg.norm(u); U = [u]
    for a in t[1:]: u = U[-1] - a * (U[-1] @ a); U.append(u / np.linalg.norm(u))
    U = np.array(U); return S, P, np.stack([U, np.cross(t, U), t], -1)


def curvar(V, T, avanco, comp):
    """V (n x 3, mm): peça com a ponta em z=0 e o corpo em +Z. avanco: mm da ponta a partir do começo do trajeto."""
    V = np.asarray(V, float); S, P, R = quadro_do_trajeto(T, max(5.0, comp - avanco + 5)); s = np.clip(avanco - V[:, 2], S[0], S[-1]); i = np.clip(((s - S[0]) / (S[1] - S[0])).astype(int), 0, len(S) - 2); f = ((s - S[i]) / (S[1] - S[0]))[:, None]
    c = P[i] * (1 - f) + P[i + 1] * f; u = R[i, :, 0] * (1 - f) + R[i + 1, :, 0] * f; w = R[i, :, 1] * (1 - f) + R[i + 1, :, 1] * f; return c + u * V[:, :1] + w * V[:, 1:2]
