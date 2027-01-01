# Lote 06: cotovelo (Fase 3)

**Situação:** aprovado em 01/01/2027. Placa medial mantida acima da ponta do epicôndilo; dois furos da placa com apoio ficam vazios. Folha de imagens: `previews/folha_lote_06.jpg`.

- 7 famílias e 16 peças: úmero distal medial (3, 5 e 7 furos), posterolateral (3, 5 e 7 furos, e 5 furos com apoio lateral), extra-articular (7 furos), olécrano (3 e 5 furos), coronoide, cabeça do rádio (colo e borda) e prótese de cabeça do rádio (20, 22 e 24 mm).
- As placas são moldadas aos ossos do atlas. A inclinação dos furos bloqueados foi escolhida por `inclinar.py`, para os parafusos ficarem no osso sem se cruzarem.
- Montagens: `placas_no_umero_distal`, `placa_posterolateral_com_apoio`, `placa_extra_articular_no_umero`, `placa_no_olecrano`, `placa_no_coronoide`, `placa_no_colo_do_radio`, `placa_na_borda_da_cabeca_do_radio`.
- Prótese: `mat.cortar("protese_cabeca_radio_22")` corta o rádio só na cena; `mat.encaixar(...)` põe a prótese.
- Gerar: `encaixar_cotovelo.py`, depois `gerar.py hi lote_06`.

## Limites
- A malha do úmero distal do atlas é simples: o epicôndilo medial é estreito e a tróclea tem pouco detalhe. A placa medial fica em média 1,7 mm do osso e chega a 4,4 mm na curva acima do epicôndilo.
- A placa com apoio fica em média 2,4 mm do osso e chega a 5,8 mm. Dois furos distais dela ficam vazios na montagem, porque os parafusos cruzariam os do apoio.
- Na placa medial, dois parafusos da haste são unicorticais para não cruzar os da placa posterolateral.
- No atlas, a cabeça do rádio mede 23,3 mm. A montagem usa a prótese de 22 mm.
- As garras da placa de coronoide não foram modeladas.
- Os ossos estão inteiros: a fratura precisa ser feita na cena do vídeo.
- Espessuras, larguras e comprimentos sem link estão `a_confirmar`.
