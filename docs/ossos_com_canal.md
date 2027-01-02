# Fêmur, tíbia e úmero com canal medular

Arquivos em `ossos/`, licença CC BY-SA 4.0 (`ossos/LICENCA.md`). O atlas não foi alterado.

Cada osso tem duas partes: `cortical` (superfície externa do atlas e superfície interna calculada) e `esponjoso` (duas metáfises). O meio da diáfise fica vazio.

| Osso | Istmo no modelo | Cortical no istmo | Referência publicada |
|---|---|---|---|
| Fêmur | 10,6 mm | 7,2 mm | istmo 10,49 ± 1,52 mm ([PMC4475546](https://pmc.ncbi.nlm.nih.gov/articles/PMC4475546/)); cortical 7,2 medial e 6,5 lateral, em radiografia ([PMC3387394](https://pmc.ncbi.nlm.nih.gov/articles/PMC3387394/)) |
| Tíbia | 10,6 mm | 4,1 mm | canal 13,4 ± 2,3 mm e cortical 5,1 ± 0,9 mm ([PMC8396369](https://pmc.ncbi.nlm.nih.gov/articles/PMC8396369/)) |
| Úmero | 8,9 mm | 3,5 mm | canal 10,85 ± 2,08 mm; cortical somada dos dois lados 8,74 ± 2,00 mm ([PMC11401579](https://pmc.ncbi.nlm.nih.gov/articles/PMC11401579/)) |

A tíbia e o úmero do atlas são mais finos que a média desses estudos; por isso a cortical e o canal ficaram um pouco menores, na mesma proporção. A variação da espessura ao longo do osso e os limites do esponjoso são **aproximados** (`a_confirmar`).

## Uso no Blender
```python
import atlas_loader as atlas, materiais_loader as mat, json
atlas.load_region("02_membro_inferior", layers=["L1"])
osso = mat.osso_com_canal("femur", side="R")                                  # oculta o osso maciço só nesta cena
mat.fresar(osso, "haste_cefalomedular_longa_no_femur", ate=0.5)               # ate: fração já fresada, para animar
trajeto = mat._encaixes()["_trajetos"]["haste_cefalomedular_longa_no_femur"]
mat.abrir(osso, trajeto, direcao=(0, -1, 0))                                  # corta a metade da frente, seguindo a curva do osso
mat.montar("haste_cefalomedular_longa_no_femur")
```
Refazer: `ossos.py <pasta npz>` e depois `exportar_ossos.py`.
