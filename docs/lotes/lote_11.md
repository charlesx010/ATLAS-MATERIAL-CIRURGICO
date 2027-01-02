# Lote 11: pelve e acetábulo (Fase 3)

**Situação:** aprovado em 02/01/2027. Folha de imagens: `previews/folha_lote_11.jpg`.

- 13 placas de aço para cortical 3,5, sem bloqueio: sínfise púbica de 4 e 6 furos; rebordo pélvico de 12; coluna anterior de 14; suprapectínea flexível de 12 e com apoio na lâmina quadrilátera de 16; infrapectínea de 14; sacroilíaca anterior de 5; curva de 7 para a parede posterior; mola de 2 e 3; rebordo posterior estreita e larga.
- Cinco comprimentos novos de cortical 3,5, usados nas montagens: 40, 45, 55, 60 e 70 mm.
- Montagens: `placa_na_sinfise`, `placa_de_6_furos_na_sinfise`, `placa_na_borda_pelvica`, `placa_na_coluna_anterior`, `placa_suprapectinea_flexivel_no_acetabulo`, `placa_suprapectinea_no_acetabulo`, `placa_infrapectinea_no_acetabulo`, `placa_sacroiliaca_anterior`, `placa_na_parede_posterior`, `placa_mola_na_parede_posterior`, `placa_mola_de_2_furos_na_parede_posterior`, `placa_de_rebordo_posterior`, `placa_larga_de_rebordo_posterior` e `parafuso_iliossacral` (canulado 7,3 x 90 do lote 02).
- Montagem pedida na aprovação: `placa_da_parede_posterior_sobre_mola`. A placa da parede posterior é a mesma, dobrada por cima da mola de 3 furos. O primeiro furo da mola fica coberto e sem parafuso.
- Gerar: `encaixar_pelve.py <pasta npz> inclinar` calcula a direção dos parafusos (`pelve.INCL`); `encaixar_pelve.py <pasta npz>` molda e posiciona; `encaixar_pelve.py <pasta npz> iliossacral` refaz só esse parafuso; depois `gerar.py hi lote_11`.

## Posição
- Nenhum parafuso das placas entra na articulação do quadril: a rosca fica a pelo menos 1,0 mm da superfície da cabeça do fêmur e não sai do osso do quadril depois de entrar. Medido nos dois lados.
- A distância entre furos foi medida sobre a placa já dobrada e bate com a fonte.
- O parafuso iliossacral termina no corpo de S1, com pelo menos 2,4 mm de osso em volta da rosca. O vão da articulação sacroilíaca não entra na conta.

## Cenas
- O sacro e o osso do quadril do outro lado vêm da camada de contexto da região do membro inferior do atlas. Em `cena_montagem.py`, passar o arquivo com `--contexto`. A linha média fica a 82,38 mm do centro da cabeça do fêmur.

## Limites
- Os ossos estão inteiros: fratura, diástase e redução precisam ser feitas na cena do vídeo.
- Nas placas de rebordo posterior, os furos 2,7 junto à articulação ficam vazios.
- A placa infrapectínea ficou com 41 mm de altura, contra 50 na fonte, para caber no osso do atlas.
- Não foram feitas: placa infrapectínea grande, furos extras e pinças de redução pélvica, placa transilíaca posterior.
- O trajeto do parafuso iliossacral foi escolhido por cálculo no osso do atlas, não por referência cirúrgica. O Dr. Charles aprovou o trajeto.
