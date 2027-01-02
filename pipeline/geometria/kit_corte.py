"""Lote 16: afastadores e corte. Medidas em mm; fontes em catalogo/gerar_fichas.py.
Afastador de mão: lâmina ou garras para -Z, cabo para +X (sentido da tração), origem no cotovelo; no Farabeuf a origem é o meio do cabo. Bennett: ponta na origem e cabo para +Z.
Autostático, tesoura e pinça: articulação na origem, eixo de giro em Y, pontas para -Z, modelados fechados; braco_a (ponta em +X) e braco_b giram em sentidos opostos.
Pinça de dissecção: união das hastes na origem. Bisturi: cabo e lâmina usam o mesmo quadro, z=0 no ombro e lâmina para -Z.
Osteótomo, formão, cureta, raspa e rugina: gume na origem e corpo em +Z. Serra e lâmina usam o mesmo quadro: dentes em z=0.
Desenho próprio e genérico; nenhuma forma foi copiada de fabricante."""
from __future__ import annotations
import functools, math
import numpy as np
from manifold3d import CrossSection, Manifold
from kit_hastes import cil, fino, suavizar, varrer
from kit_trauma import _braco, _cremalheira, passo_, perfurador, pinca, somar
from nucleo import *
_P = functools.partial
AE, AP = "aco_escovado", "aco"


def caminho(q, pts, raios):
    """Linha quebrada com os cantos em arco. raios: um por canto interno."""
    p = np.asarray(pts, float); out = [p[0]]; h = passo_(q)
    for i, r in enumerate(raios, 1):
        a, b = p[i - 1] - p[i], p[i + 1] - p[i]; la, lb = np.linalg.norm(a), np.linalg.norm(b); a, b = a / la, b / lb; g = math.acos(np.clip(a @ b, -1, 1)); t = min(r / math.tan(g / 2), .48 * la, .48 * lb); r = t * math.tan(g / 2); c = p[i] + (a + b) / np.linalg.norm(a + b) * r / math.sin(g / 2)
        u, v = p[i] + a * t - c, p[i] + b * t - c; w = math.pi - g; n = max(4, int(w * r / h * 1.6), 14 if fino(q) else 5); out += [c + (u * math.sin(w * (1 - k)) + v * math.sin(w * k)) / math.sin(w) for k in np.linspace(0, 1, n)]
    out.append(p[-1]); P_ = [out[0]]
    for a, b in zip(out[:-1], out[1:]): n = max(1, int(np.linalg.norm(b - a) / (2.0 if fino(q) else 9))); P_ += [a + (b - a) * k / n for k in range(1, n + 1)]
    return np.array(P_)


def ao_longo(P, xs, ys):
    """Valor por ponto, pela distância percorrida em mm (negativo conta do fim)."""
    s = np.r_[0, np.cumsum(np.linalg.norm(np.diff(P, axis=0), axis=1))]; return np.interp(s, [x if x >= 0 else s[-1] + x for x in xs], ys)


def garra(q, pts, r0, r1=.25, passo=None):
    """Dente curvo de seção redonda que afina até a ponta."""
    P_ = suavizar(pts, passo or (.5 if fino(q) else 2.2)); s = np.linspace(0, 1, len(P_)); a = np.interp(s, [0, .55, 1], [r0, r0 * .85, r1]); return varrer(q_baixo(q), P_, a, a, 2.0, (0, 1, 0), min(r1 * .9, .6))


def q_baixo(q): return {**q, "seg": 65 if fino(q) else 16}


def aro(q, x, z, rx, rz, w):
    """Argola de dedo no plano XZ."""
    n = q["seg"]; t = CrossSection.circle(1, 24 if fino(q) else 9).scale([w, w * .86]).translate([rx, 0]).revolve(n if fino(q) else 30); return t.scale([1, (rz + w) / (rx + w), 1]).rotate([90, 0, 0]).translate([x, 0, z])


# ------------------------------------------------------------------ afastadores de mão
def farabeuf(q, L=150.0, larg=15.0, d1=27.0, d2=33.0, esp=1.6):
    """Farabeuf: chapa única com uma lâmina em cada ponta, de alturas diferentes, e aba curta virada para fora."""
    x = L / 2 - 3.2; P_ = caminho(q, [[-x - 3.2, 0, -d1], [-x, 0, -d1 + 2.6], [-x, 0, 0], [x, 0, 0], [x, 0, -d2 + 2.6], [x + 3.2, 0, -d2]], [3, 5, 5, 3]); b = ao_longo(P_, [0, 4, 30, 60, -60, -36, -4, -.01], np.array([.38, .46, .5, .44, .44, .5, .46, .38]) * larg)
    return {"afastador": (varrer(q, P_, esp / 2, b, 9.0, (0, 1, 0), .55), AE)}


def langenbeck(q, L=210.0, prof=30.0, larg=7.0):
    """Langenbeck: espátula a 90 graus com ponta curva e cabo fenestrado."""
    P_ = caminho(q, [[-3.0, 0, -prof], [0, 0, -prof + 3.5], [0, 0, 0], [L, 0, 0]], [4, 6]); w = larg / 2; b = ao_longo(P_, [0, 3, prof, prof + 22, prof + 70, prof + 90, -30, -.01], [w * .72, w, w, 3.6, 3.6, 10, 11.5, 8]); a = ao_longo(P_, [0, prof, prof + 25, prof + 70, prof + 95, -.01], [.75, 1.0, 1.9, 1.9, 1.6, 1.6])
    m = varrer(q, P_, a, b, 4.0, (0, 1, 0), .7); j = Manifold.batch_hull([Manifold.cylinder(12, r, r, q["seg"] // 2, True).translate([x, 0, 0]) for x, r in ((L - 82, 3.4), (L - 24, 6.2))]); return {"afastador": (m - j, AE)}


def volkmann(q, n=4, L=220.0, larg=20.0, prof=22.0):
    """Volkmann: garras agudas curvas para o lado da tração e cabo com argola aberta."""
    P_ = caminho(q, [[10, 0, 2.0], [26, 0, 0], [L - 42, 0, 0]], [30]); a = ao_longo(P_, [0, 30, -.01], [1.7, 2.3, 2.6]); m = varrer(q, P_, a, ao_longo(P_, [0, 14, 40, -.01], [5.0 if n > 2 else 4, 3.2, 2.9, 3.4]), 2.6, (0, 1, 0), 1.0); ys = np.linspace(-larg / 2, larg / 2, n) if n > 2 else np.array([-larg / 2, larg / 2])
    for y in ys: m += garra(q, [[14, y * .30, 1.8], [5, y * .80, 1.6], [-.5, y, -3.5], [-2.2, y, -11], [1.5, y, -18], [8.5, y, -prof]], 1.45, .16)
    return {"afastador": (m + aro(q, L - 24.0, 0, 19.0, 14.5, 2.5).rotate([90, 0, 0]), AE)}


def senn(q, L=160.0):
    """Senn-Miller: três garras agudas em uma ponta e lâmina fina em ângulo na outra."""
    P_ = caminho(q, [[-L / 2 + 9, 0, 1.2], [-L / 2 + 22, 0, 0], [L / 2 - 1, 0, 0], [L / 2, 0, -15], [L / 2 - 2.2, 0, -18.5]], [18, 4.5, 3]); b = ao_longo(P_, [0, 14, 45, 75, 105, -34, -18, -4, -.01], [3.6, 2.6, 3.8, 4.1, 3.8, 2.8, 3.6, 3.6, 2.6]); a = ao_longo(P_, [0, 45, 105, -30, -16, -.01], [1.2, 1.1, 1.1, 1.2, .7, .55]); m = varrer(q, P_, a, b, 3.6, (0, 1, 0), .5); x = -L / 2
    for y in (-3.8, 0, 3.8): m += garra(q, [[x + 13, y * .5, 1.1], [x + 6, y * .9, 1.0], [x + 1.4, y, -2.6], [x + .8, y, -8], [x + 4.6, y, -12.5]], 1.0, .13)
    return {"afastador": (m, AE)}


def bennett(q, larg=45.0, L=240.0):
    """Bennett: pá larga e côncava com bico que passa por trás do osso, e cabo chato com a ponta virada."""
    P_ = suavizar([[0, 0, 0], [5.5, 0, 5], [8.5, 0, 16], [7, 0, 40], [3, 0, 74], [1, 0, 110], [0, 0, 160], [1, 0, 214], [7, 0, L - 1.5]], 1.4 if fino(q) else 5); w = larg / 2; s = ao_longo(P_, [0, 1e4], [0, 1e4]); from scipy.interpolate import PchipInterpolator as Pc
    b = Pc([0, 4, 13, 32, 52, 78, 108, 140, 200, 262], [5.0, 6.5, 9.0, w * .86, w, w * .86, 12.5, 10.5, 12.5, 11.5])(np.minimum(s, 262)); a = np.interp(s, [0, 8, 30, 100, 250], [.6, 1.3, 1.35, 1.9, 1.7]); m = varrer(q, P_, a, b, 5.0, (0, 1, 0), .5)
    def concha(V): z = V[:, 2]; V[:, 0] -= .0062 * (45 / larg) * V[:, 1] ** 2 * np.exp(-((z - 50) / 32) ** 2); return V
    return {"afastador": (deformar(m, concha, 1.6 if fino(q) else 6.5), AE)}


def fukuda(q, L=184.0, larg=33.0):
    """Fukuda: placa vazada que apoia atrás da glenoide e deixa a cabeça do úmero entrar na janela de 25 x 40 mm."""
    P_ = caminho(q, [[-3.4, 0, -54], [0, 0, -49], [0, 0, 6], [L - 48, 0, 40]], [5, 16]); w = larg / 2; b = ao_longo(P_, [0, 3, 9, 50, 64, 90, -50, -12, -.01], [9, 13, w, w, 11, 8, 9.5, 11, 9]); m = varrer(q, P_, ao_longo(P_, [0, 8, 55, 75, -.01], [.8, 1.3, 1.5, 2.2, 2.0]), b, 5.0, (0, 1, 0), .7)
    j = Manifold.batch_hull([Manifold.cylinder(12, 12.5, 12.5, q["seg"], True).rotate([0, 90, 0]).translate([0, 0, z]) for z in (-31.5, -16.5)]); return {"afastador": (m - j, AE)}


# ------------------------------------------------------------------ autostáticos
def autostatico(q, L, J, ponta, prof=18.0, agudo=True, R_t=None, alem=24.0):
    """Weitlaner (ponta="garras", 3 x 4) e Gelpi (ponta="esfera"): hastes que não se cruzam; apertar as argolas abre as pontas. Garras descem para -Y, para dentro da ferida."""
    H = L - J; zr = H - 13.0; x1 = 2.6 if ponta == "garras" else 3.0; boca = [[5.6, 0, -12], [7.0, 0, -.45 * J], [5.6, 0, -.76 * J], [x1 + .4, 0, -J + (9 if ponta == "garras" else 3)]]; cabo = [[9.0, 0, 12], [18, 0, .36 * H], [25, 0, .70 * H], [27, 0, zr - 9]]; A = [4.0, 3.2, 2.7, 2.4]; n = q["seg"]
    d = pinca(q, boca, cabo, A, [2.8, 2.7, 2.5, 2.3], [4.0, 3.2, 2.7, 2.5], [2.8, 2.6, 2.4, 2.3], 10.5, (33.5, zr, 9.0, 10.5, 2.2), pino=2.1); a, b = d["braco_a"][0], d["braco_b"][0]
    def pontas(lado, zs):
        m = Manifold()
        if ponta == "garras":
            m += Manifold.batch_hull([Manifold.sphere(2.0, 24 if fino(q) else 10).translate([lado * x1, 0, z]) for z in (min(zs), max(zs))])
            for z in zs: m += garra(q, [[lado * x, y, z] for x, y in ((x1, .3), (x1 + .2, -6), (x1 + .4, -prof * .62), (x1 + 3.2, -prof * .9), (x1 + 8.0, -prof))], 1.25, .14 if agudo else .7)
            return m
        else:
            z = -J; m += garra_z(q, [[x1 + .3, 0, z + 4], [x1, -2, z + .8], [x1 + .2, -9, z], [x1 + 1.2, -prof * .74, z], [x1 + 5.5, -prof, z], [x1 + 12.0, -prof - 1.0, z]], 2.1, .16) + Manifold.sphere(2.6, 32 if fino(q) else 12).translate([x1 + 5.2, -prof + .1, z])
        return m if lado > 0 else m.mirror([1, 0, 0])
    zs = np.linspace(-J, -J + 15, 4); a += pontas(1, zs); b += pontas(-1, (zs[:-1] + zs[1:]) / 2)
    R = .60 * zr + 4; xa = float(np.interp(R * .96, [12, .36 * H, .70 * H, zr], [9.0, 18, 25, 27])); y0 = -(2.5 + .3 + 1.9); arco = _cremalheira(q, R, -xa, xa + alem, y0, 1.9, 4.0).mirror([1, 0, 0]); za = math.sqrt(R * R - xa * xa); a += arco + cil(q, 2.3, y0, 0, .3).rotate([-90, 0, 0]).translate([xa, 0, za])
    g = math.degrees(math.asin(xa / R)); al = Manifold.batch_hull([Manifold.cylinder(1.9, 1.9, 1.9, 24).rotate([90, 0, 0]).translate([0, y0 + 1.9, R + 4.7]), Manifold.cylinder(1.9, .5, .5, 12).rotate([90, 0, 0]).translate([-.9, y0 + 1.9, R + 2.55])]) + Manifold.batch_hull([Manifold.cylinder(1.9, 1.9, 1.9, 24).rotate([90, 0, 0]).translate([x, y0 + 1.9, R + 4.7 + k]) for x, k in ((0, 0), (-9, 7))]) + Manifold.cylinder(-y0, 1.9, 1.9, 24).rotate([90, 0, 0]).translate([0, 0, R + 4.7])
    b += al.rotate([0, -g, 0]); return {"braco_a": (a - d["pino"][0], AE), "braco_b": (b - d["pino"][0], AE), "pino": d["pino"]}


def garra_z(q, pts, r0, r1):
    P_ = suavizar(pts, .6 if fino(q) else 2.4); s = np.linspace(0, 1, len(P_)); a = np.interp(s, [0, .6, .8, 1], [r0, r0 * .85, r0 * .62, r1]); return varrer(q_baixo(q), P_, a, a, 2.0, (0, 0, 1), .15)


# ------------------------------------------------------------------ bisturi e tesouras
def gumear(q, pts, gume, esp, larg):
    """Chapa (x, z) com bisel dos dois lados ao longo do gume: o corpo recua `larg` e cada trecho do gume vira uma cunha."""
    g = np.asarray(gume, float); t = np.gradient(g, axis=0); t /= np.linalg.norm(t, axis=1)[:, None]; n = np.c_[t[:, 1], -t[:, 0]]; c = np.mean(np.asarray(pts, float), 0); n *= np.sign(((c - g) * n).sum(1).mean()); h = g + n * larg; cheia = chapa(pts, esp); e = Manifold.extrude(CrossSection([[(0, 0), (1, 0), (0, 1)]]), 1)
    pc = lambda P3: Manifold.hull_points([tuple(map(float, p)) for p in P3]); cu, fora = [], []
    for a, b, ha, hb in zip(g[:-1], g[1:], h[:-1], h[1:]):
        k = [(x, y, z) for (x, z) in (ha, hb) for y in (-esp / 2, esp / 2)]; cu.append(pc([(a[0], -.012, a[1]), (a[0], .012, a[1]), (b[0], -.012, b[1]), (b[0], .012, b[1]), *k])); fora.append(pc([(x, y, z) for x, z in (ha, hb, a - (ha - a) * .5, b - (hb - b) * .5) for y in (-3, 3)]))
    return (cheia - somar(fora)) + (somar(cu) ^ chapa(pts, esp * 2))


def chapa(pts, esp):
    """Contorno (x, z) -> chapa de espessura esp centrada em y=0."""
    p = [(x, -z) for x, z in pts]; c = CrossSection([p]); c = c if c.area() > 0 else CrossSection([p[::-1]]); return c.extrude(esp).rotate([-90, 0, 0]).translate([0, -esp / 2, 0])


def lamina_bisturi(q, n):
    """Lâminas 10, 11, 15 (cabo 3) e 22 (cabo 4). Comprimento total pela fonte; gume do lado +X."""
    f = fino(q); L, w = {10: (39, 3.5), 11: (40, 3.0), 15: (38, 3.0), 22: (57, 4.6)}[n]; t = 1.0; z0 = -(L - t); k = 1.25 if n == 22 else 1.0; base = [(-w, t - 3.5 * k), (-w + 1.0, t - 1.0), (w * .55, t), (w * .9, t - 1.5)]
    C = lambda p, m=40: np.array(suavizar([[x, 0, z] for x, z in p], .3 if f else 1.4))[:, [0, 2]]
    if n == 11: g = np.array([(w, -16.5), (-w + .1, z0)]); dorso = [(-w, z0 + .9), (-w, -14)]
    elif n == 15: g = C([(w * .62, -22.5), (w * .78, -26.5), (w * .55, -31), (-w * .1, -34.6), (-w * .78, z0)]); dorso = [(-w * .92, z0 + 1.2), (-w * .92, -18)]; base += [(w * .9, -16)]
    else: g = C([(w, -15 * k), (w * 1.06, -22 * k), (w * .86, z0 + 7.5 * k), (w * .15, z0 + 2.0 * k), (-w * .72, z0)]); dorso = [(-w * .96, z0 + 2.2), (-w, -14 * k)]
    m = gumear(q, [*base, *map(tuple, g), *dorso], g, .42, 1.3); m -= Manifold.batch_hull([Manifold.cylinder(4, r, r, 24, True).rotate([90, 0, 0]).translate([0, 0, z]) for z, r in ((-2.4 * k, 1.35 * k), (-12.5 * k, 1.35 * k))]) + Manifold.cylinder(4, 1.9 * k, 1.9 * k, 24, True).rotate([90, 0, 0]).translate([0, 0, -3.6 * k])
    return {"lamina": (m, AP)}


def cabo_bisturi(q, n):
    """Cabo 3 ou 4: barra chata com estrias nos dois lados e encaixe da lâmina."""
    k, L, w, e = {3: (1.0, 124.0, 4.6, 1.5), 4: (1.25, 136.0, 6.0, 1.7)}[n]; P_ = np.array([[0, 0, z] for z in np.linspace(0, L, 110 if fino(q) else 30)]); s = P_[:, 2]; a = np.interp(s, [0, 2, 12, 30, 70, 100, L], [2.6 * k, 3.1 * k, .78 * w, w * .9, w * .72, w * .86, w * .8]); m = varrer(q, P_, a, e, 7.0, (0, 1, 0), .6)
    m -= somar(Manifold.cylinder(30, .42, .42, 4, True).rotate([0, 90, 0]).translate([0, y * (e + .12), z]) for y in (-1, 1) for z in np.arange(17, 42, 1.5)); nariz = Manifold.batch_hull([Manifold.cylinder(1.3 * k, 1.2 * k, 1.2 * k, 24, True).rotate([90, 0, 0]).translate([0, 0, z]) for z in (1.5, -11.8 * k)]); return {"cabo": (m + nariz, AE)}


def tesoura(q, L, Jl, larg, arg=(9.0, 11.5, 2.0), curva=0.0, fina=1.0, cabo_x=6.0):
    """Tesoura de duas folhas sobrepostas. Jl: da articulação à ponta. curva: flecha da ponta em Y."""
    f = fino(q); e = 1.55 * fina; H = L - Jl; rx, rz, w = arg; zr = H - rz - w; xr = -(rx + w + .5); W = larg
    sp = np.array(suavizar([[W * .62, 0, 5], [W * .60, 0, -8], [W * .50, 0, -.5 * Jl], [W * .30, 0, -.85 * Jl], [W * .10, 0, -Jl + .9], [-.2, 0, -Jl]], 1.0 if f else 5))[:, [0, 2]]; ed = [(-.75, -Jl + 1.1), (-W * .12 - .5, -.8 * Jl), (-W * .30, -9), (-W * .5, 5)]; fo = chapa([*map(tuple, sp), *ed], e).translate([0, e / 2 + .02, 0])
    Pz = suavizar([[0, 1.0 * e, 0], [-3.0, .9 * e, 12], [-cabo_x, .35 * e, .45 * zr], [-cabo_x - 1.2, 0, .8 * zr], [xr + rx * .80, 0, zr - rz * .72]], passo_(q)); s = np.linspace(0, 1, len(Pz)); ha = varrer(q, Pz, np.interp(s, [0, .15, .5, 1], [W * .45, 3.0 * fina, 2.2 * fina, 2.1 * fina]), np.interp(s, [0, .2, .5, 1], [e * .9, 1.6 * fina, 1.9 * fina, 1.9 * fina]), 2.8, (0, 1, 0), .6)
    A = fo + ha; lim = Manifold.cube([80, 40, 34]).translate([-40, -40, -14]); A = A - (lim.translate([0, .02, 0]) ^ Manifold.cylinder(60, 1, 1, 4, True).scale([13, 13, 1]).rotate([90, 0, 0]).scale([1, 1, 1])) + aro(q, xr, zr, rx, rz, w)
    if curva:
        cv = lambda V: np.c_[V[:, 0], V[:, 1] + curva * (np.clip(-V[:, 2] - 2, 0, None) / (Jl - 2)) ** 2, V[:, 2]]; B = deformar(A.rotate([0, 0, 180]), cv, 1.4 if f else 7); A = deformar(A, cv, 1.4 if f else 7)
    else: B = A.rotate([0, 0, 180])
    r = 2.3 * fina; p = revolver([(0, -e * 2 - .3), (r * 1.2, -e * 2 - .3), (r * 1.5, -e * 2 + .2), (r * 1.5, -e * 1.9), (r, -e * 1.9), (r, e * 1.9), (r * 1.5, e * 1.9), (r * 1.5, e * 2 - .2), (r * 1.2, e * 2 + .3), (0, e * 2 + .3)], q["seg"] // 2).rotate([90, 0, 0]); fenda = Manifold.cube([r * 4, .9, .7], True).translate([0, -e * 2 - .3, 0]); p -= fenda; fu = Manifold.cylinder(40, r, r, q["seg"] // 2, True).rotate([90, 0, 0])
    return {"braco_a": (A - fu - p, AE), "braco_b": (B - fu - p, AE), "pino": (p, AP)}


# ------------------------------------------------------------------ pinças de partes moles
def sulcos(z0, z1, passo, r, larg=12, x=0.0): return somar(Manifold.cylinder(larg, r, r, 4, True).rotate([90, 0, 0]).translate([x, 0, z]) for z in np.arange(z0, z1, passo))


def dissecacao(q, L, dente=False, adson=False):
    """Pinça anatômica, dente de rato e Adson. Hastes unidas na origem e pontas em -Z; modelada fechada, abre 8 graus em repouso."""
    f = fino(q); P_ = np.array([[x, 0, z] for z in np.linspace(-L, -1.5, 90 if f else 26) for x in [0]], float); s = -P_[:, 2]; u = s / L
    if adson: b = np.interp(s, [0, 8, 30, 62, 82, 92, L], [4.5, 5, 7.0, 7.5, 5.5, 2.2, .75]); a = np.interp(s, [0, 20, 80, 95, L], [1.1, .8, .8, .8, .6]); cx = np.interp(s, [0, 10, 45, 85, 97, L], [1.3, 2.6, 5.5, 3.6, 1.2, .62])
    else: b = np.interp(s, [0, 8, 45, 90, 120, L], [4, 4.6, 5.6, 4.4, 2.6, 1.5]); a = np.interp(s, [0, 20, 100, L], [1.3, .9, .9, .95]); cx = np.interp(s, [0, 10, 55, 105, 128, L], [1.4, 2.6, 5.0, 3.4, 1.35, .97])
    from scipy.ndimage import gaussian_filter1d as g1; cx = g1(cx, 4 if f else 1.3, mode="nearest"); cx = np.maximum(cx, a + .01); P_[:, 0] = cx; A = varrer(q, P_, a, b, 4.5, (0, 1, 0), .45); z = -L
    if adson: A -= sulcos(-62, -38, 2.2, .5, 30, 0).translate([6.45, 0, 0]) if False else Manifold(); est = range(36, 62, 2)
    else: est = range(42, 78, 2)
    A -= somar(Manifold.cylinder(40, .5, .5, 4, True).rotate([90, 0, 0]).translate([float(np.interp(k, s[::-1], (cx + a)[::-1])) + .18, 0, -k]) for k in est)
    B = A.rotate([0, 0, 180])
    if dente:
        t = lambda y, x0, x1: Manifold.batch_hull([Manifold.cube([.5, .7, 1.1], True).translate([x0, y, z + .8]), Manifold.cube([.05, .25, .5], True).translate([x1, y, z + .55])]); h = .42; A = A - somar([Manifold.cube([1.5, .95, 2.2], True).translate([0, 0, z + .7])]) + t(-h * 1.6, .5, -.55) + t(h * 1.6, .5, -.55); B = B - somar(Manifold.cube([1.5, .95, 2.2], True).translate([0, y, z + .7]) for y in (-h * 1.6, h * 1.6)) + t(0, -.5, .55)
    else: su = sulcos(z + 1.0, z + (14 if not adson else 9), .95, .28); A -= su; B -= su
    top = Manifold.batch_hull([Manifold.cube([5.0, 8.6, .6], True).translate([0, 0, -5]), Manifold.cube([3.0, 7.0, .6], True).translate([0, 0, -.32])]); lim = Manifold.cube([30, 30, L + 20]).translate([.01, -15, -L - 10]); A = (A ^ lim) + (top ^ lim); B = (B if dente else B ^ lim.mirror([1, 0, 0])) + (top ^ lim.mirror([1, 0, 0])); return {"braco_a": (A, AE), "braco_b": (B, AE)}


def hemostatica(q, L, Jl, curva=0.0, dente=False, porta=False, k=1.0):
    """Mosquito, Kelly, Kocher e porta-agulha: bocas que fecham em x=0, argolas e cremalheira entre as hastes."""
    H = L - Jl; rx, rz, w = 9.0, 11.5, 2.0 * k ** .5; zr = H - rz - w; xr = -(rx + w + .8); ab = [3.1 * k, 2.9 * k, 2.3 * k, 1.25 * k] if not porta else [3.6, 3.5, 3.1, 2.3]; bb = [2.9 * k, 2.8 * k, 2.3 * k, 1.4 * k] if not porta else [3.3, 3.2, 2.9, 2.1]
    boca = [[3.15 * k if not porta else 3.7, 0, -7.5 * k], [ab[1] + .02, 0, -.35 * Jl], [ab[2] + .02, 0, -.7 * Jl], [ab[3] + .02, 0, -Jl]]; xs = 4.6 * k + 1.6; cabo = [[-3.6 * k, 0, 9 * k], [-xs, 0, .35 * zr], [-xs - .8, 0, .78 * zr], [xr + rx * .5, 0, zr - rz]]; zc = zr - rz - 7; i_ = lambda m: m
    def trava(m): b = Manifold.cube([2 * xs + 1.6 - 2.3 * k, 2.0, 3.6]).translate([-xs - 1.2, .06, zc]); return m + (b - somar(Manifold.cylinder(6, .55, .55, 4, True).translate([x, .06, zc + 1.8]) for x in (1.9, .7, -.5)))
    meia = Manifold.cube([40, 30, Jl + 5]).translate([.02, -15, -Jl - 5]) + Manifold.cube([40, 30, 14 * k]).translate([-40.02, -15, 0]) + Manifold.cube([80, 30, H]).translate([-40, -15, 13.9 * k]) + Manifold.cylinder(30, 6.2 * k, 6.2 * k, q["seg"], True).rotate([90, 0, 0])
    sem = lambda m: m ^ meia; z1 = -Jl + (.62 * Jl if not porta else Jl - 9); su = sulcos(-Jl + .9, z1, 1.15 if not porta else .9, .34 if not porta else .26)
    d = pinca(q, boca, cabo, ab, bb, [3.2 * k, 2.5 * k, 2.2 * k, 2.0 * k], [2.9 * k, 2.4 * k, 2.1 * k, 2.0 * k], 6.2 * k, (xr, zr, rx, rz, w), pino=1.6 * k, extra_a=lambda m: trava(sem(m) - su), extra_b=lambda m: trava(sem(m) - su)); A, B, p = d["braco_a"][0], d["braco_b"][0], d["pino"][0]
    if porta: v = Manifold.cylinder(Jl - 11, .34, .34, 4).translate([0, 0, -Jl + 1.5]); A, B = A - v, B - v
    if dente:
        z = -Jl; t = lambda y, x0, x1: Manifold.batch_hull([Manifold.cube([.9, .9, 1.6], True).translate([x0, y, z + 1.0]), Manifold.cube([.08, .35, .7], True).translate([x1, y, z + .7])]); c = lambda y: Manifold.cube([2.6, 1.15, 2.6], True).translate([0, y, z + .9]); A = A - c(0) + t(-.95, .9, -.8) + t(.95, .9, -.8); B = B - c(-.95) - c(.95) + t(0, -.9, .8)
    if curva: cv = lambda V: np.c_[V[:, 0], V[:, 1] + curva * (np.clip(-V[:, 2] - 10, 0, None) / (Jl - 10)) ** 2, V[:, 2]]; r_ = 1.0 if fino(q) else 7; A, B = deformar(A, cv, r_), deformar(B, cv, r_)
    return {"braco_a": (A, AE), "braco_b": (B, AE), "pino": (p, AP)}


# ------------------------------------------------------------------ osso
def osteotomo(q, larg, L=200.0, formao=False):
    """Stille: lâmina reta, gume de dois biséis (osteótomo) ou de um bisel (formão), cabo facetado e cabeça de impacto."""
    P_ = np.array([[0, 0, z] for z in np.r_[np.linspace(0, 14, 24 if fino(q) else 7), np.linspace(15.5, L, 110 if fino(q) else 24)]]); s = P_[:, 2]; cb = 5.2; a = np.interp(s, [0, 9, 14, 70, 96, 112, L], [.07, 1.25, 1.35, 2.3, 4.2, cb, cb]); b = np.interp(s, [0, 62, 92, 112, L], [larg / 2, larg / 2, max(larg * .36, 5.0), cb, cb])
    if formao: P_[:, 0] = a - np.interp(s, [0, 70, 112], [0, 0, 0]) ; P_[:, 0] = np.where(s < 70, a, a * np.interp(s, [70, 112], [1, 0]))
    m = varrer(q, P_, a, b, 7.0, (0, 1, 0), .06) ^ Manifold.cube([60, 60, L - 9]).translate([-30, -30, 0]); m += revolver([(0, L - 11), (cb + .3, L - 11), (cb + 3.2, L - 7), (cb + 3.2, L - 1.6), (cb + 2, L), (0, L)], q["seg"]); m -= somar(Manifold.cylinder(40, .55, .55, 4, True).rotate([90, 0, k]).translate([x, y, z]) for z in np.arange(122, 172, 2.5) for x, y, k in ((cb + .22, 0, 0), (-cb - .22, 0, 0)))
    return {"lamina": (m, AE)}


def cureta(q, larg, L=170.0):
    """Cureta de Volkmann: colher oval de borda cortante, haste cônica e cabo chato com pega."""
    w = larg / 2; cz = larg * .78; n = 48 if fino(q) else 20; c = Manifold.sphere(1, n).scale([w * .95, w, cz]).translate([0, 0, cz]); c -= Manifold.sphere(1, n).scale([w * .72, w - .38, cz - .42]).translate([w * .18, 0, cz]) + Manifold.cube([w * 3, larg * 2, cz * 4]).translate([w * .22, -larg, -cz]); z1 = 1.72 * cz; rn = min(1.5, .55 * w)
    P_ = suavizar([[-w * .42, 0, z1], [-w * .5, 0, z1 + 6], [0, 0, z1 + 26], [0, 0, 70], [0, 0, L]], passo_(q)); s = P_[:, 2]; h = varrer(q, P_, np.interp(s, [z1, 34, 56, 74, 110, 150, L], [rn, 1.9, 2.3, 2.2, 2.6, 2.4, 2.0]), np.interp(s, [z1, 34, 56, 74, 110, 150, L], [rn, 1.9, 2.4, 4.6, 5.6, 5.2, 4.0]), 3.0, (0, 1, 0), .8)
    return {"cureta": (c + h - somar(Manifold.cylinder(40, .5, .5, 4, True).rotate([90, 0, 0]).translate([x * (float(np.interp(z, [74, 110, 150], [2.2, 2.6, 2.4])) + .18), 0, z]) for x in (-1, 1) for z in np.arange(82, 140, 2.5)), AE)}


PQ, P2Z = (7.0, 24.0), 38.0                                            # pinos laterais e segunda articulação da dupla ação


def _meia(q, c, r, lado, b): return Manifold.cylinder(b, r, r, q["seg"]).rotate([-90, 0, 0]).translate([c[0], 0 if lado > 0 else -b, c[1]])


def dupla_acao(q, L, Jl, tipo):
    """Goiva de Stille-Luer e cortador de Liston em dupla ação: quatro alavancas que não se cruzam e três articulações. Apertar os cabos fecha a boca."""
    H = L - Jl; Pp = lambda P_: suavizar([[x, 0, z] for x, z in P_], passo_(q)); rp, rl, b0 = 2.0, 8.2, 4.6; X, Z = PQ
    Q = Pp([(3.2, -Jl + .5), (6.4, -.72 * Jl), (8.0, -.45 * Jl), (5.4, -.18 * Jl), (0, 0), (5.2, 11), (X, Z)]); s = np.linspace(0, 1, len(Q)); j = varrer(q, Q, np.interp(s, [0, .2, .45, .7, 1], [3.0, 3.6, 3.7, 3.6, 4.0]), np.interp(s, [0, .25, .5, 1], [4.6 if tipo == "goiva" else 3.6, 4.6, b0, b0]), 3.0, (0, 1, 0), 1.2)
    if tipo == "goiva": j = (j + Manifold.batch_hull([Manifold.sphere(1, 40 if fino(q) else 16).scale([4.9, 5.0, 8.5]).translate([1.0, 0, -Jl + 8.6]), Manifold.cube([5, 7.6, 4], True).translate([5.6, 0, -Jl + 20])])) - Manifold.sphere(1, 40 if fino(q) else 16).scale([4.0, 4.25, 7.8]).translate([0, 0, -Jl + 8.7]); j ^= Manifold.cube([40, 40, Jl * .62 + 1]).translate([.02, -20, -Jl - 1]) + Manifold.cube([80, 40, 60]).translate([-40, -20, -Jl * .40])
    else:
        cu = lambda x, y, z, dx, dy, dz: Manifold.cube([dx, dy, dz], True).translate([x, y, z]); j = j ^ Manifold.cube([80, 40, 100]).translate([-40, -20, -.40 * Jl]); j += Manifold.batch_hull([cu(.05, 0, -Jl + 1.2, .05, .12, 1.0), cu(.05, 0, -.44 * Jl, .05, .12, 1), cu(3.4, 0, -Jl + 2.4, 1.2, 2.2, 1.6), cu(9.6, 0, -.44 * Jl, 3.0, 6.0, 2), cu(8.6, 0, -.36 * Jl, 5.5, 7.6, 2)])
    C = Pp([(X, Z), (4.6, 31), (0, P2Z), (7.6, 48), (16, .45 * H), (18.5, .72 * H), (13, H)]); s = np.linspace(0, 1, len(C)); h = varrer(q, C, np.interp(s, [0, .1, .25, .6, 1], [4.0, 3.5, 3.7, 3.9, 3.4]), np.interp(s, [0, .2, .5, .8, 1], [b0, b0, 4.8, 5.6, 4.4]), 3.0, (0, 1, 0), 2.0)
    ml = Pp([(15.4, .55 * H), (9.5, .50 * H), (2.4, .40 * H), (1.0, .34 * H)]); h += varrer(q, ml, .55, np.linspace(3.4, 2.2, len(ml)), 4.0, (0, 1, 0), .4); h -= somar(Manifold.cylinder(40, .6, .6, 4, True).rotate([90, 0, 0]).translate([float(np.interp(z, C[:, 2], C[:, 0])) + float(np.interp(z, C[:, 2], np.interp(s, [0, .1, .25, .6, 1], [4.0, 3.5, 3.7, 3.9, 3.4]))) + .22, 0, z]) for z in np.arange(.55 * H, .92 * H, 3.2))
    t = b0 + 1.2; D = lambda c, r, lado: _meia(q, c, r, lado, t); cheio = lambda c, r, lado: Manifold.cylinder(b0 - .04, r, r, q["seg"]).rotate([-90 * lado, 0, 0]).translate([c[0], .03 * lado, c[1]])
    j = j - D((0, 0), rl + .25, 1) + cheio((0, 0), rl - .2, -1) - D(PQ, 5.2, 1) ; j += cheio(PQ, 4.6, -1); h = h - D(PQ, 5.2, -1) - D((0, P2Z), 7.6, 1); h = h + cheio(PQ, 4.6, 1) + cheio((0, P2Z), 7.0, -1); j -= _meia(q, (0, P2Z), 7.9, 1, 9) + _meia(q, (0, P2Z), 7.9, -1, 9); h -= _meia(q, (0, 0), 8.6, 1, 9) + _meia(q, (0, 0), 8.6, -1, 9)
    def folga(m, c, r, g, sinal):                                       # tira o que passaria do plano médio ao abrir 20 graus
        t = math.tan(math.radians(g)) * 60; cs = [(-60, 0), (.03, 0), (.03 + t, 60 * sinal), (-60, 60 * sinal)]; w = CrossSection([cs if sinal > 0 else cs[::-1]]).extrude(40).rotate([90, 0, 0]).translate([c[0], 20, c[1]]); return m - (w - Manifold.cylinder(50, r, r, q["seg"], True).rotate([90, 0, 0]).translate([c[0], 0, c[1]]))
    j = folga(j, (0, 0), rl - .2, 10.5, 1); h = folga(h, (0, P2Z), 7.0, 17.0, -1)
    pino = lambda c, r: revolver([(0, -b0 - .5), (r * 1.1, -b0 - .5), (r * 1.4, -b0 - .05), (r, -b0 + .3), (r, b0 - .3), (r * 1.4, b0 + .05), (r * 1.1, b0 + .5), (0, b0 + .5)], q["seg"] // 2).rotate([90, 0, 0]).translate([c[0], 0, c[1]]); ps = {"pino_1": pino((0, 0), 2.6), "pino_2": pino((0, P2Z), 2.4), "pino_a": pino(PQ, rp), "pino_b": pino((-X, Z), rp)}; todos = somar(ps.values()); cv = None
    jb, hb = j.rotate([0, 0, 180]), h.rotate([0, 0, 180]); out = {"mandibula_a": j - todos, "mandibula_b": jb - todos, "cabo_a": h - todos, "cabo_b": hb - todos}
    if tipo == "goiva":
        cv = lambda V: np.c_[V[:, 0], V[:, 1] + 7.0 * (np.clip(-V[:, 2] - 11, 0, None) / (Jl - 11)) ** 2, V[:, 2]]
        for k in ("mandibula_a", "mandibula_b"): out[k] = deformar(out[k], cv, 1.0 if fino(q) else 5)
    return {**{k: (v, AE) for k, v in out.items()}, **{k: (v, AP) for k, v in ps.items()}}


def martelo(q, L=225.0):
    """Martelo ósseo maciço: duas faces planas de 40 mm e cabo quadrado estriado. Centro da cabeça na origem, batida em X, cabo em +Z."""
    n = q["seg"]; c = revolver([(0, -26), (18.6, -26), (19.5, -25.6), (20, -24.6), (20, -15), (19.2, -13.6), (15.2, -11), (14.4, -8), (14.4, 8), (15.2, 11), (19.2, 13.6), (20, 15), (20, 24.6), (19.5, 25.6), (18.6, 26), (0, 26)], n).rotate([0, 90, 0]); z1 = L - 20; P_ = np.array([[0, 0, z] for z in np.linspace(8, z1, 120 if fino(q) else 24)]); s = P_[:, 2]; w = np.interp(s, [8, 30, 80, 150, z1], [5.6, 4.7, 4.4, 5.6, 5.4]); h = varrer(q, P_, w, w, 7.0, (0, 1, 0), 1.6)
    h -= somar(Manifold.cylinder(40, .75, .75, 4, True).rotate([90, 0, 0]).translate([x * (float(np.interp(z, s, w)) + .3), 0, z]) for x in (-1, 1) for z in np.arange(104, z1 - 6, 3.2)); return {"martelo": (c + h, AE)}


def raspa(q, L=220.0, larg=20.0):
    """Raspa óssea chata: dentes cruzados em uma face e lima reta na outra."""
    P_ = np.array([[0, 0, z] for z in np.linspace(0, L, 110 if fino(q) else 26)]); s = P_[:, 2]; a = np.interp(s, [0, 80, 100, 130, 200, L], [1.7, 2.1, 2.6, 3.0, 3.2, 2.6]); b = np.interp(s, [0, 5, 78, 98, 125, 190, L], [larg / 2 - 2, larg / 2, larg / 2, 5.2, 6.4, 8.0, 6.6]); m = varrer(q, P_, a, b, 7.0, (0, 1, 0), 1.0); x = lambda z: float(np.interp(z, s, a)); g = 1.6 if fino(q) else 3.4; r = .62 if fino(q) else 1.1
    m -= somar(Manifold.cylinder(60, r, r, 4, True).rotate([90, 0, 0]).translate([-x(z) - .2, 0, z]) for z in np.arange(4, 76, g)); m -= somar(Manifold.cylinder(60, r, r, 4, True).rotate([90 + k, 0, 0]).translate([x(z) + .2, 0, z]) for k in (-32, 32) for z in np.arange(0, 82, g * 1.5) if 3 < z < 77) ^ Manifold.cube([8, 60, 76]).translate([0, -30, 3]); return {"raspa": (m, AE)}


def rugina_lambotte(q, larg, L=210.0):
    """Lambotte: lâmina levemente curva de gume biselado e cabo maciço com apoio para o polegar."""
    P_ = suavizar([[0, 0, 0], [-2.6, 0, 9], [-3.6, 0, 22], [-2, 0, 44], [0, 0, 70], [0, 0, 110], [0, 0, L]], passo_(q) * .9); s = P_[:, 2]; a = np.interp(s, [0, 5, 30, 60, 84, 120, 180, L], [.1, 1.2, 1.9, 2.8, 4.2, 6.4, 7.4, 6.0]); b = np.interp(s, [0, 2, 34, 62, 84, 120, 180, L], [larg / 2 - .7, larg / 2, larg / 2, max(4.0, larg * .3), 5.6, 8.0, 9.2, 7.6]); m = varrer(q, P_, a, b, 3.4, (0, 1, 0), .09)
    m += Manifold.batch_hull([Manifold.sphere(1, 40 if fino(q) else 16).scale([2.2, 6.6, 11]).translate([5.4, 0, 97]), Manifold.cube([3, 8, 20], True).translate([2, 0, 97])]); m -= somar(Manifold.cylinder(40, .55, .55, 4, True).rotate([90, 0, 0]).translate([float(7.75 - ((z - 97) / 11) ** 2 * 1.6), 0, z]) for z in np.arange(90, 105, 2.2)); return {"rugina": (m, AE)}


# ------------------------------------------------------------------ serras
def lamina_serra(q, L=90.0, larg=19.0, esp=1.27):
    """Lâmina sagital: dentes em z=0, largura em Y, encaixe na outra ponta."""
    w = larg / 2; n = 10; p = larg / n; d = [(-w + p * i + (0 if k == 0 else p / 2), 0 if k else 1.5) for i in range(n) for k in (0, 1)] + [(w, 1.5)]; c = [*d, (w, 60), (w * .94, L - 13), (w * .8, L - 6), (w * .55, L - 1), (w * .3, L), (-w * .3, L), (-w * .55, L - 1), (-w * .8, L - 6), (-w * .94, L - 13), (-w, 60)]
    m = CrossSection([c]); m = m if m.area() > 0 else CrossSection([c[::-1]]); f = CrossSection.circle(3.2, 48).translate([0, L - 9]) + somar([Manifold()]).project() if False else CrossSection.circle(3.2, 48).translate([0, L - 9])
    for g in (-50, 0, 50): f += CrossSection.circle(1.3, 24).translate([6.0 * math.sin(math.radians(g)), L - 9 - 6.0 * math.cos(math.radians(g))])
    m = (m - f).extrude(esp).translate([0, 0, -esp / 2]).rotate([90, 0, 90]); return {"lamina": (m, AP)}


def serra_sagital(q):
    """Serra sagital a bateria, em pistola. A lâmina oscila em torno do eixo X, em z=81; punho em +X."""
    n = q["seg"]; d = perfurador(q); dz = 52.0; mov = lambda k: (d[k][0].translate([0, 0, dz]), d[k][1]); cab = cil(q, 12.5, .8, 10, 1.4) + cil(q, 12.5, -10, -.8, 1.4) + cil(q, 3.1, -9, 9, .3) + somar(cil(q, 1.2, -2, 2, .1).translate([0, 0, 0]).translate([6.0 * math.cos(math.radians(a)), 6.0 * math.sin(math.radians(a)), 0]) for a in (-50, 0, 50)); cab = cab.rotate([0, 90, 0]).translate([0, 0, 81.0])
    bot = cil(q, 7.5, 10, 14.5, 1.2).rotate([0, 90, 0]).translate([0, 0, 81]).mirror([1, 0, 0]); pes = Manifold.batch_hull([Manifold.cube([19, 19, 1], True).translate([0, 0, 89.5]), cil(q, 16.5, 99, 101, .5)]) + cil(q, 17, 99.5, 100.5, .2); pes -= Manifold.cube([1.6, 40, 5], True).translate([0, 0, 89]); corpo = d["corpo"][0].translate([0, 0, dz])
    return {"cabecote": (cab + pes - corpo - bot, AE), "botao": (bot, AP), **{k: mov(k) for k in ("corpo", "tampa", "bateria", "gatilho_1", "gatilho_2")}}


def fio_gigli(q, L=500.0):
    """Serra de Gigli: três fios torcidos com um olhal em cada ponta. Reta; curva-se em volta do osso com `curvar`."""
    f = fino(q); n = int(L / (.55 if f else 2.1)); z = np.linspace(7, L - 7, n); qb = {**q, "seg": 16}; passo = 4.2 if f else 9.0; m = Manifold()
    for k in range(3): a = 2 * math.pi * (z / passo + k / 3); m += _fio(np.c_[.40 * np.cos(a), .40 * np.sin(a), z], .36, 8 if f else 5)
    o = lambda z_: CrossSection.circle(.62, 16 if f else 8).translate([2.3, 0]).revolve(48 if f else 20).rotate([90, 0, 0]).scale([1, 1, 1.35]).translate([0, 0, z_]); return {"fio": (m + o(3.9) + o(L - 3.9) + cil(q_baixo(q), 1.25, 6.4, 12, .2) + cil(q_baixo(q), 1.25, L - 12, L - 6.4, .2), AP)}


def _fio(P_, r, k):
    t = np.gradient(P_, axis=0); t /= np.linalg.norm(t, axis=1)[:, None]; u = np.cross(t, [0, 1.0, 0]); u /= np.linalg.norm(u, axis=1)[:, None]; w = np.cross(t, u); a = 2 * math.pi * np.arange(k) / k; V = (P_[:, None] + r * (u[:, None] * np.cos(a)[None, :, None] + w[:, None] * np.sin(a)[None, :, None])).reshape(-1, 3); N = len(P_); V = np.vstack([V, P_[0], P_[-1]]); i = np.arange(k); j = (i + 1) % k; T = []
    for s in range(N - 1): T += [np.c_[i + k * s, j + k * s, j + k * (s + 1)], np.c_[i + k * s, j + k * (s + 1), i + k * (s + 1)]]
    T += [np.c_[np.full(k, N * k), j, i], np.c_[np.full(k, N * k + 1), i + k * (N - 1), j + k * (N - 1)]]; T = np.vstack(T); m = de_malha(V, T); return m if m.volume() > 0 else de_malha(V, T[:, ::-1])


def cabo_gigli(q):
    """Cabo maciço da serra de Gigli: gancho na origem, tração para +Z."""
    P_ = suavizar([[-2.6, 0, 3.4], [-2.2, 0, .6], [0, 0, -.6], [2.3, 0, 1.0], [2.0, 0, 5.0], [0, 0, 9.5], [0, 0, 22], [0, 0, 40]], .5 if fino(q) else 2); s = np.linspace(0, 1, len(P_)); m = varrer(q_baixo(q), P_, np.interp(s, [0, .1, .4, 1], [.7, 1.0, 1.4, 2.6]), np.interp(s, [0, .1, .4, 1], [.7, 1.0, 1.4, 2.6]), 2.0, (0, 1, 0), .5); P2 = np.array([[x, 0, 44] for x in np.linspace(-38, 38, 90 if fino(q) else 24)]); t = np.abs(P2[:, 0]) / 38; w = 5.6 + 1.8 * np.sin(np.clip(t, 0, 1) * math.pi * .9); return {"cabo": (m + varrer(q, P2, w, w, 2.0, (0, 1, 0), 3.0), AE)}


PECAS = {
    "afastador_farabeuf_12": _P(farabeuf, L=120.0, larg=10.0, d1=18.0, d2=23.0, esp=1.3), "afastador_farabeuf_15": farabeuf, "afastador_langenbeck_30x7": langenbeck, "afastador_langenbeck_50x11": _P(langenbeck, L=220.0, prof=50.0, larg=11.0),
    "afastador_volkmann_2": _P(volkmann, n=2, larg=8.0), "afastador_volkmann_4": volkmann, "afastador_senn_miller_16": senn, "afastador_bennett_45": bennett, "afastador_bennett_64": _P(bennett, larg=64.0), "afastador_fukuda": fukuda,
    "afastador_weitlaner_16p5": _P(autostatico, L=165.0, J=62.0, ponta="garras", prof=18.0), "afastador_weitlaner_20": _P(autostatico, L=200.0, J=76.0, ponta="garras", prof=20.0, agudo=False), "afastador_gelpi_17": _P(autostatico, L=170.0, J=66.0, ponta="esfera", prof=24.0),
    "cabo_bisturi_3": _P(cabo_bisturi, n=3), "cabo_bisturi_4": _P(cabo_bisturi, n=4), **{f"lamina_bisturi_{k}": _P(lamina_bisturi, n=k) for k in (10, 11, 15, 22)},
    "tesoura_mayo_reta_17": _P(tesoura, L=170.0, Jl=62.0, larg=12.0), "tesoura_mayo_curva_17": _P(tesoura, L=170.0, Jl=62.0, larg=12.0, curva=9.0), "tesoura_metzenbaum_18": _P(tesoura, L=180.0, Jl=52.0, larg=8.0, curva=7.0, fina=.85, cabo_x=5.2),
    "pinca_anatomica_14p5": _P(dissecacao, L=145.0), "pinca_dente_de_rato_14p5": _P(dissecacao, L=145.0, dente=True), "pinca_adson_12": _P(dissecacao, L=120.0, adson=True), "pinca_adson_dente_12": _P(dissecacao, L=120.0, adson=True, dente=True),
    "pinca_mosquito_curva_12p5": _P(hemostatica, L=125.0, Jl=36.0, curva=6.5, k=.8), "pinca_kelly_curva_14": _P(hemostatica, L=140.0, Jl=45.0, curva=8.0), "pinca_kocher_14": _P(hemostatica, L=140.0, Jl=48.0, dente=True), "porta_agulha_mayo_hegar_18": _P(hemostatica, L=180.0, Jl=40.0, porta=True),
    "osteotomo_10": _P(osteotomo, larg=10.0), "osteotomo_25": _P(osteotomo, larg=25.0), "formao_10": _P(osteotomo, larg=10.0, formao=True), "formao_20": _P(osteotomo, larg=20.0, formao=True), "cureta_4p4": _P(cureta, larg=4.4), "cureta_8p5": _P(cureta, larg=8.5),
    "goiva_dupla_acao_23": _P(dupla_acao, L=230.0, Jl=48.0, tipo="goiva"), "cortador_osso_dupla_acao_18": _P(dupla_acao, L=180.0, Jl=44.0, tipo="corte"), "martelo_osseo_540g": martelo, "raspa_ossea_22": raspa, "rugina_lambotte_10": _P(rugina_lambotte, larg=10.0), "rugina_lambotte_20": _P(rugina_lambotte, larg=20.0),
    "serra_sagital": serra_sagital, "lamina_serra_90x19": lamina_serra, "fio_gigli_50": fio_gigli, "cabo_gigli": cabo_gigli}
ARTICULADAS = [p for p, f in PECAS.items() if getattr(f, "func", f) in (tesoura, hemostatica, autostatico, dissecacao)]
def obter(pid): return PECAS.get(pid)
def ids_lote(): return list(PECAS)
