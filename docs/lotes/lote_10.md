# Lote 10: tornozelo e pé (Fase 3)

**Situação:** aprovado em 01/01/2027. Folha de imagens: `previews/folha_lote_10.jpg`.

- 16 placas: anterolateral, medial e posterior em T de tíbia distal; lateral e posterolateral de fíbula distal; ganchos de maléolo lateral e medial; perimetral e de seio do tarso do calcâneo; colo do tálus; navicular; cuboide; primeira e segunda tarsometatarsal (Lisfranc); artrodese metatarsofalângica e osteotomia proximal do primeiro metatarso.
- Cinco comprimentos novos de parafuso cortical, usados nas montagens: 2,7 x 12 e 3,5 x 12, 14, 30 e 34 mm.
- Montagens: `placa_anterolateral_na_tibia_distal`, `placa_medial_na_tibia_distal`, `placa_posterior_na_tibia_distal`, `placa_lateral_na_fibula_distal`, `placa_posterolateral_na_fibula_distal`, `placa_gancho_no_maleolo_lateral`, `placa_gancho_no_maleolo_medial`, `placa_perimetral_no_calcaneo`, `placa_do_seio_do_tarso_no_calcaneo`, `placa_no_colo_do_talus`, `placa_no_navicular`, `placa_no_cuboide`, `placa_na_primeira_tarsometatarsal`, `placa_na_segunda_tarsometatarsal`, `artrodese_metatarsofalangica_do_halux`, `osteotomia_proximal_do_primeiro_metatarso`.
- Gerar: `encaixar_pe.py <pasta npz> inclinar` calcula a direção dos parafusos (`pe.INCL`); `encaixar_pe.py <pasta npz>` molda e posiciona; depois `gerar.py hi lote_10`.

## Posição
- Placa e parafusos ficam livres dos ossos vizinhos, medido nos dois lados: placa a pelo menos 0,5 mm e rosca a pelo menos 0,9 mm.
- Parafuso que passaria perto de outro osso é encurtado de 2 em 2 mm.
- Os ganchos entram 1,4 a 1,9 mm na ponta do maléolo.

- Artrodese do hálux: placa dobrada em 8 graus e 5 graus de valgo entre os ossos. Na cena, chamar antes `mat.posar("halux_em_artrodese")`; o arquivo do atlas não muda. Entre os eixos do metatarso e da falange ficam cerca de 19 graus de dorsiflexão.

## Limites
- Os ossos estão inteiros: fratura, corte, cunha e retirada de cartilagem precisam ser feitos na cena do vídeo.
- Na fíbula, parte dos parafusos da haste para antes da segunda cortical, para não encostar na tíbia.
- A placa do tálus tem quatro furos: com cinco, ela tocava o navicular.
- O furo central da placa perimetral do calcâneo fica vazio na montagem.
- Não foram feitas: placas em X e em trevo, placa de navicular plantar medial, parafuso de sindesmose pela placa (a montagem do lote 01 continua disponível).
- Estão `a_confirmar`: placa do seio do tarso, tálus, cuboide, osteotomia do hálux e a maior parte das larguras.
