# Lote 12: hastes intramedulares (Fase 5)

**Situação:** aprovado em 02/01/2027. Haste umeral reta mantida. Fêmur, tíbia e úmero com canal autorizados, neste repositório. Folha de imagens: `previews/folha_lote_12.jpg`.

- 11 hastes: femoral trocantérica e piriforme, cefalomedular longa (tipo PFNA), femoral retrógrada longa e curta, tibial, umeral curta e longa, fíbula, ulna e artrodese do tornozelo.
- Complementos: lâmina cefalomedular avulsa de 85, 90 e 95 mm, três tampões e parafusos de bloqueio de 5,0, 4,0 e 3,5 mm e de reconstrução de 6,5 mm, nos comprimentos usados nas montagens.
- 12 montagens: `haste_femoral_trocanterica_no_femur`, `haste_femoral_em_modo_reconstrucao`, `haste_femoral_piriforme_no_femur`, `haste_cefalomedular_longa_no_femur`, `haste_retrograda_no_femur`, `haste_retrograda_curta_no_femur`, `haste_na_tibia`, `haste_de_artrodese_no_tornozelo`, `haste_umeral_curta_no_umero`, `haste_umeral_longa_no_umero`, `haste_na_fibula`, `haste_na_ulna`.
- Gerar: `encaixar_hastes.py <pasta npz>` põe a haste no osso e escolhe os parafusos; depois `gerar.py hi lote_12`.

## Posição
- Cada haste foi centrada no osso por cálculo, só com movimento rígido: a forma do implante não muda.
- Os parafusos seguem o eixo real do furo. Nenhum toca outro parafuso nem osso vizinho, exceto os dois da sindesmose, que entram na tíbia de propósito.
- Na cabeça do fêmur, lâmina e parafusos param de 6 a 11 mm antes da superfície.

## Limites
- O atlas não tem canal medular nem cortical interna. Para mostrar fresagem ou corte do osso, a cena precisa criar o canal.
- No modo reconstrução a mesma haste gira para mirar a cabeça e chega mais perto da superfície do osso na entrada.
- Os ossos estão inteiros: fratura, redução e preparo articular precisam ser feitos na cena.
- A haste umeral cruza o topo da cabeça, como a haste reta da fonte.
- No tornozelo, a haste é reta, sem valgo, e o pé fica na posição do atlas.
- Não foram feitas: haste de artrodese do joelho, telescópica pediátrica, de rádio e outros diâmetros.
- Estão `a_confirmar`: direção dos furos oblíquos, ponta motora da haste anterógrada, posição dos furos de fíbula, ulna e tornozelo, e as medidas distais da cefalomedular longa.
