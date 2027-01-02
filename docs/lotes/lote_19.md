# Lote 19: artroplastia de joelho (Fase 7)

**Situação:** em aprovação. Folha de imagens: `previews/folha_lote_19.jpg`.

- 71 peças, em 11 fichas: fêmur CR e PS, bandeja, inserto, patela, unicompartimental, patelofemoral, revisão constrita, dobradiça, cones e mangas, guias de corte, impactores e provas.
- 9 montagens no osso (`joelho_artro_...`): `cr`, `ps`, `ultracongruente`, `rotatoria`, `unicompartimental`, `patelofemoral`, `revisao`, `cones` e `dobradica`.
- 14 passos (`joelho_artro_passo_...`): guia femoral, corte distal, medidor, 4 em 1, guia da caixa, guia tibial, corte tibial, broca tibial, raspa tibial, espaçador, pinça patelar, provas, impactor femoral e impactor tibial.
- Gerar: `gerar.py hi lote_19` e `encaixar_joelho_artro.py <pasta npz>`.

## Na cena
```python
mat.montar("joelho_artro_cr", side="R")
mat.preparar_joelho("joelho_artro_cr", side="R")      # cortes do fêmur, da tíbia e da patela, com o lugar de pinos e quilhas
```
O osso do atlas não muda. Nos passos do fêmur, o joelho fica com 100 graus de flexão. CR, PS e plataforma rotatória usam o mesmo corte; no ultracongruente a tíbia é cortada 1 mm mais baixo.

## Posição
| Medida | Valor no atlas |
|---|---|
| Corte distal do fêmur | 9 mm no côndilo medial e 3,8 mm no lateral |
| Flexão do componente femoral | 4 graus, para a aba seguir a cortical anterior |
| Rotação externa do fêmur | 3 graus sobre a linha dos côndilos posteriores |
| Corte da tíbia | 8 mm no platô lateral e 3,2 mm no medial, perpendicular ao eixo mecânico da tíbia |
| Inclinação posterior da tíbia | 3 graus; 5 na unicompartimental; zero na revisão e na dobradiça |
| Patela | corte de 8,5 mm, restam 14,3 mm de osso |

- Na revisão e na dobradiça, as hastes de 12 x 75 ficam dentro do canal, sem tocar a cortical interna. A da tíbia tem desvio de 6 mm.

## Limites
- O platô medial do atlas desce muito para trás. Por isso a bandeja de 71 ultrapassa o osso em até 4,9 mm no canto posteromedial e cobre 82% do corte. A de 67 ultrapassa 3,3 mm e cobre 75%.
- O atlas não tem cartilagem. A patela avança 2,9 mm e vai 2 mm para medial, só na cena.
- A haste-guia do fêmur entra 215 mm. Mais longa, ela toca a cortical, porque o fêmur do atlas é curvo.
- As cunhas da revisão foram postas em osso íntegro, sem defeito.
- O componente femoral é simétrico, com o sulco 3 mm para lateral. Os sistemas consultados têm fêmur direito e esquerdo.
- Nos passos do fêmur a patela fica fora da cena. No vídeo ela pode ser evertida, se o senhor quiser.
- Ligamentos, menisco e cápsula não aparecem.
- Estão `a_confirmar`, entre outras: larguras e raios do fêmur, contorno e quilha da bandeja, raios do inserto, toda a dobradiça e os blocos de corte.
