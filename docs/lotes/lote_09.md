# Lote 09: fêmur distal e joelho (Fase 3)

**Situação:** aprovado em 01/01/2027. Folha de imagens: `previews/folha_lote_09.jpg`.

- 15 placas: lateral de fêmur distal (5 e 9 furos), medial de fêmur distal, osteotomia medial do fêmur, malha e borda lateral de patela, laterais de tíbia proximal 3,5 e 4,5, medial, posteromedial e posterior de tíbia proximal, osteotomia de abertura da tíbia (padrão e pequena), placa em oito de 12 e 16 mm.
- Parafuso canulado 4,5 de rosca total: 16, 24 e 32 mm.
- Montagens: `placa_lateral_no_femur_distal`, `placa_medial_no_femur_distal`, `osteotomia_medial_do_femur`, `placa_oito_no_femur_distal`, `placa_lateral_3p5_no_plato`, `placa_lateral_4p5_no_plato`, `placa_medial_no_plato`, `osteotomia_de_abertura_da_tibia`, `placa_posteromedial_no_plato`, `placa_posterior_no_plato`, `placa_em_malha_na_patela`, `placa_de_borda_na_patela`.
- Gerar: `encaixar_joelho.py <pasta npz> inclinar` calcula a direção dos parafusos (`joelho.INCL`); `encaixar_joelho.py <pasta npz>` molda e posiciona; depois `gerar.py hi lote_09`.

## Posição
- A cabeça das placas é deslocada para trás em relação à haste, como no implante real.
- Os parafusos ficam dentro do osso e não se cruzam. Nas placas da tíbia, placa e parafusos ficam livres da fíbula (menor folga da placa: 1,8 mm, na posterior).
- As placas não têm dobra nos cantos: o raio de curvatura do molde é testado.

## Limites
- Os ossos estão inteiros: fratura, corte e abertura da cunha precisam ser feitos na cena do vídeo.
- A placa em oito está em fêmur adulto, sem fise. O atlas ainda não tem osso de criança.
- Na posteromedial, o quarto furo da cabeça fica vazio: um parafuso nele cruzaria os outros neste osso.
- Placa pequena de osteotomia e lateral de fêmur de 5 furos têm posição gravada, mas não têm montagem com parafusos.
- Não foram feitas: placa lateral de osteotomia do fêmur e versões maiores da malha de patela.
- Folga média de 1,6 a 3,5 mm nas placas de fêmur e tíbia, contando as bordas que passam da face do osso.
- Estão `a_confirmar`: medidas da placa posterior e da borda da patela, espessura das placas de osteotomia da tíbia, da lateral 4,5 e da placa em oito, e larguras.
