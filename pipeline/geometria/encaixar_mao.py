"""Molda e monta as placas de metacarpo e falange. Rodar depois de encaixar_cotovelo.py.
Uso: python encaixar_mao.py <pasta com os metacarpos e falanges .npz>"""
import functools, json, os, sys
import numpy as np, trimesh
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import mao
from encaixar_anatomicas import RAIZ, osso, quadro
from encaixar_ombro import encaixe
DEDO = {1: "first", 2: "second", 3: "third", 4: "fourth", 5: "fifth"}
# direção dorsal de cada osso (x medial, y posterior); nas falanges vem do lado achatado da cabeça
DORSO = {"mc1": (-.78, .48, .41), "mc2": (-.18, .95, -.2), "mc3": (0, .95, -.3), "mc4": (.15, .95, -.25), "mc5": (.3, .92, -.2),
         "fp2": (-.21, .9, -.38), "fp3": (.04, .84, -.55), "fp4": (.11, .88, -.47), "fp5": (.10, .91, -.41), "fm2": (-.32, .71, -.63), "fm3": (-.14, .77, -.62)}


def main():
    pasta = sys.argv[1]; E = os.path.join(RAIZ, "catalogo/encaixes.json"); e = json.load(open(E, encoding="utf-8")); F = functools.partial(encaixe, e, mao.PECAS, lisa=True, pares=range(5, 25))
    def por(pid, k, s, funcs, chave=None, lado=0, graus=(4, 2), dy=0.0, **kw):
        """s: distância da ponta proximal do osso até o x = 0 da placa. lado: -1 ou 1 gira a placa para a face lateral do dedo."""
        n = {"mc": "{}_metacarpal", "fp": "proximal_phalanx_of_{}_finger_of_hand", "fm": "middle_phalanx_of_{}_finger_of_hand"}[k[:2]].format(DEDO[int(k[2])]); m = osso(pasta, n); v = m.vertices
        w, V = np.linalg.eigh(np.cov((v - v.mean(0)).T)); a = V[:, 2] * np.sign(-V[2, 2]); t = (v - v.mean(0)) @ a; f = np.array(DORSO[k])
        if lado: f = np.cross(a, f) * lado
        xs = [p[0] for p in mao.D[pid]["pontos"]]; R = quadro(a, f); C = []
        for u in (min(xs), max(xs)):                                    # a placa segue o meio do osso entre as duas pontas dela
            c = v.mean(0) + a * (t.min() + max(s + u, 3.5)); q = m.section(a, c).vertices @ R[:, 1]; C.append(c + R[:, 1] * ((q.max() + q.min()) / 2 - c @ R[:, 1]))
        d = (C[1] - C[0]) / np.linalg.norm(C[1] - C[0]); R = quadro(d, f); c = C[0] + d * (v.mean(0) + a * (t.min() + s + min(xs)) - C[0]) @ a - d * min(xs) + R[:, 1] * dy
        z = (v - c) @ R[:, 2]; o = c + R[:, 2] * (z.max() * .5); F(pid, m, f"bone.{n}.R", R, o, None, graus, funcs, chave, **kw)
    B, C = "bloqueado_2p0", "cortical_1p5"; bi = lambda t, *i: [(j, t, "bi") for j in i]; su = lambda t, *i: [(j, t, "sub") for j in i]
    por("placa_metacarpo_reta_2p0_4f", "mc3", 25, [])
    por("placa_metacarpo_reta_2p0_6f", "mc3", 19, bi(B, 0, 1, 4, 5), "placa_reta_no_metacarpo_3")
    por("placa_metacarpo_colo_2p0", "mc5", 18, bi(B, 0, 1, 2) + su(B, 4, 5, 6), "placa_de_colo_no_metacarpo_5")
    por("placa_metacarpo_rotacao_2p0", "mc4", 13, bi(B, 1, 2, 3) + bi("cortical_2p0", 4), "placa_de_rotacao_no_metacarpo_4")
    por("placa_metacarpo_grade_2p0_8f", "mc2", 24, bi(B, 0, 1, 2, 3, 4, 5, 6, 7), "placa_em_grade_no_metacarpo_2")
    por("placa_metacarpo_base_polegar_2p0", "mc1", 8, su(B, 4, 5, 6) + bi(B, 1, 2, 3), "placa_na_base_do_metacarpo_1")
    por("placa_falange_reta_1p5_4f", "fp4", 13, [])
    por("placa_falange_reta_1p5_6f", "fp4", 9, bi(C, 0, 1, 4, 5), "placa_reta_na_falange")
    por("placa_falange_T_1p5", "fp2", 5.5, bi(C, 4, 5, 6, 1, 2, 3), "placa_em_T_na_falange")
    por("placa_falange_T_pequena_1p5", "fm2", 4.5, bi(C, 0, 1, 2, 3, 4), "placa_em_T_pequena_na_falange_media")
    por("placa_falange_Y_1p5", "fp3", 18, bi(C, 0, 1, 2, 4, 5), "placa_em_Y_na_falange")
    por("placa_falange_Z_1p5", "fp5", 7.5, bi(C, 0, 1, 2, 3, 4, 5), "placa_em_Z_na_falange", dy=-2.2)
    por("placa_falange_condilar_1p5", "fp2", 15.5, bi(C, 0, 1, 2, 4), "placa_condilar_na_falange", lado=-1, livre=(-9, 17.6))
    por("placa_falange_gancho_1p5", "fm3", 3.3, bi(C, 0, 1, 2), "placa_gancho_na_falange", livre=(1.5, 99))
    json.dump(e, open(E, "w", encoding="utf-8"), indent=1, ensure_ascii=False)


if __name__ == "__main__":
    main()
