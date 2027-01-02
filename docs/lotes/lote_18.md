# Lote 18: artroplastia de quadril (Fase 7)

**Situação:** aprovado em 02/01/2027, com a copa em 45 e 20 graus. Aba da gaiola refeita a pedido, encaixada no ísquio. Folha de imagens: `previews/folha_lote_18.jpg`.

- 89 peças, em 20 famílias: hastes, copas, insertos, cabeças, bipolar, Thompson e Moore, dupla mobilidade, anel, gaiola, cunha, parafusos, cimento e instrumental.
- 11 montagens no osso (`quadril_artro_...`): `nao_cimentada`, `com_colar`, `cimentada`, `bipolar`, `thompson`, `moore`, `dupla_mobilidade`, `revisao`, `anel_de_reforco`, `gaiola` e `cunha`.
- 8 passos (`quadril_artro_passo_...`): retirar a cabeça, fresar, impactar a copa, inserto, raspar, provas, impactar a cabeça e cimentar.
- Gerar: `gerar.py hi lote_18`, `encaixar_quadril.py <pasta npz>` e de novo `gerar.py hi gaiola_antiprotrusao_50 manto_cimento_haste_37`. Com `ajustar`, o programa refaz a busca da posição das hastes.

## Na cena
```python
mat.montar("quadril_artro_nao_cimentada", side="R")
mat.preparar_quadril("quadril_artro_nao_cimentada", side="R")      # corta o colo, abre o canal e fresa o acetábulo
mat.cortar_colo(montagem, side, ficar="cabeca")                    # só a cabeça retirada
mat.fresar_acetabulo(montagem, side, ate=0.5)                      # meio avanço da fresa, para animar
```
O osso do atlas não muda. Os cortes existem só na cena.

## Posição
- O centro da prótese fica no centro da cabeça do fêmur do atlas. Comprimento e desvio do membro não mudam.
- Copa com 45 graus de inclinação e 20 de anteversão, medidos no plano frontal do atlas.
- Copa de 54 mm. Cobertura óssea de 72%; no ponto mais fino, sobra 1,0 mm de osso atrás da fresagem.
- Parafusos da copa só na metade posterior à linha entre a espinha ilíaca anterossuperior e o centro. O comprimento para pelo menos 2 mm antes da saída do osso.
- O giro da haste no canal fica entre 18 e 30 graus, em relação ao eixo transversal do atlas.

| Haste | Giro | Entra na cortical interna |
|---|---|---|
| Não cimentada 11 | 30 graus | não |
| Com colar 11 | 29 graus | não |
| Cimentada 37 | 18 graus | 0,1 mm |
| Revisão 16x170 | 22 graus | 1,9 mm |
| Moore 48 | 19 graus | 0,6 mm |
| Thompson 48 | 19 graus | não |

## Limites
- O canal do fêmur do atlas é estreito. As hastes não cimentadas 14 e 17 entram na cortical e ficam só como peças avulsas.
- Nas hastes de revisão, a cortical é fresada onde a haste toca. A haste de Moore foi encurtada para caber no canal.
- O cimento da haste fica mais fino que 2 mm em parte do canal. Perto da ponta, a haste quase encosta na cortical de um lado.
- A gaiola tem seis parafusos no ílio. A aba do ísquio é uma lâmina sem parafuso, encaixada numa fenda do osso, a 2,6 mm da superfície no ponto mais próximo.
- A cunha foi posta em osso íntegro, sem defeito, e parte dela fica fora do osso.
- O parafuso foi conferido só contra osso. O atlas não tem vaso nem nervo nesta cena.
- Estão `a_confirmar`, entre outras: cone 12/14, ângulo e comprimento da haste cimentada, diâmetros do acetábulo cimentado e da bipolar, anel e gaiola, e instrumental.
