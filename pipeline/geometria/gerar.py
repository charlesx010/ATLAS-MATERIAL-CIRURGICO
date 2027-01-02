"""Gera as malhas (mm) em build/<qualidade>/<id>/<parte>.npz.  Uso: gerar.py [hi|web] [id ...]"""
import json, os, sys, time
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from nucleo import QUALIDADE
from trauma import PECAS, obter

RAIZ = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))

def main():
    qual = sys.argv[1] if len(sys.argv) > 1 else "hi"
    import anatomicas, cotovelo, especiais, externo, femur, fios, hastes, joelho, kit_corte, kit_hastes, kit_trauma, mao, ombro, parafusos, pe, pelve, placas, quadril_artro, joelho_artro
    alvo = sys.argv[2:]
    if alvo == ["lote_01"]: alvo = parafusos.ids_lote()
    if alvo == ["lote_02"]: alvo = fios.ids_lote()
    if alvo == ["lote_03"]: alvo = placas.ids_lote()
    if alvo == ["lote_04"]: alvo = anatomicas.ids_lote()
    if alvo == ["lote_06"]: alvo = cotovelo.ids_lote()
    if alvo == ["lote_08"]: alvo = femur.ids_lote()
    if alvo == ["lote_09"]: alvo = joelho.ids_lote()
    if alvo == ["lote_10"]: alvo = pe.ids_lote()
    if alvo == ["lote_11"]: alvo = pelve.ids_lote()
    if alvo == ["lote_13"]: alvo = externo.ids_lote()
    if alvo == ["lote_14"]: alvo = kit_hastes.ids_lote()
    if alvo == ["lote_15"]: alvo = kit_trauma.ids_lote()
    if alvo == ["lote_16"]: alvo = kit_corte.ids_lote()
    if alvo == ["lote_17"]: alvo = especiais.ids_lote()
    if alvo == ["lote_18"]: alvo = quadril_artro.ids_lote()
    if alvo == ["lote_19"]: alvo = joelho_artro.ids_lote()
    if alvo == ["lote_12"]: alvo = hastes.ids_lote()
    if alvo == ["lote_07"]: alvo = mao.ids_lote()
    if alvo == ["lote_05"]: alvo = ombro.ids_lote()
    for pid in (alvo or list(dict.fromkeys([*PECAS, *parafusos.ids_lote(), *fios.ids_lote(), *placas.ids_lote(), *anatomicas.ids_lote(), *ombro.ids_lote(), *cotovelo.ids_lote(), *mao.ids_lote(), *femur.ids_lote(), *joelho.ids_lote(), *pe.ids_lote(), *pelve.ids_lote(), *hastes.ids_lote(), *externo.ids_lote(), *kit_hastes.ids_lote(), *kit_trauma.ids_lote(), *kit_corte.ids_lote(), *especiais.ids_lote(), *quadril_artro.ids_lote(), *joelho_artro.ids_lote()]))):
        t = time.time()
        f = obter(pid)
        out = os.path.join(RAIZ, "build", qual, pid)
        os.makedirs(out, exist_ok=True)
        for nome, (m, mat) in f(QUALIDADE[qual]).items():
            maior = max(m.decompose(), key=lambda p: p.volume())
            if maior.volume() < 0.999 * m.volume():
                raise ValueError(f"{pid}/{nome}: pedaços soltos ({len(m.decompose())})")
            maior = maior.simplify(0.002)                       # remove lascas dos cortes booleanos (2 micrômetros)
            if pid in kit_hastes.FLEXIVEIS: maior = maior.refine_to_length(3.0 if qual == "hi" else 10.0)      # precisa de vértices ao longo do comprimento para curvar
            me = maior.to_mesh()
            np.savez_compressed(os.path.join(out, nome + ".npz"), v=me.vert_properties[:, :3], t=me.tri_verts, material=mat)
            b = maior.bounding_box()
            print(f"{qual} {pid}/{nome}: {len(me.tri_verts)} tri, {[round(b[i+3]-b[i],1) for i in range(3)]} mm, vol {maior.volume():.0f} mm3, {time.time()-t:.1f}s", flush=True)
        for k in ("eixos", "info"):
            if hasattr(f, k):
                json.dump(getattr(f, k), open(os.path.join(out, k + ".json"), "w"))

if __name__ == "__main__":
    main()
