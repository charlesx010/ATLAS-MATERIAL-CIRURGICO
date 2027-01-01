# Lote 04: rádio distal e punho (Fase 3)

**Situação:** aprovado em 01/01/2027, sem o guia de corte, retirado a pedido. Folha de imagens: `previews/folha_lote_04.jpg`.

- 6 famílias: placas volares (3), dorsais (3), pontes de punho (2), ulna distal com ganchos, encurtamento da ulna e artrodese (3). Entraram também os parafusos bloqueados 2,0 e 2,4 mm.
- Volares, dorsais e a de ulna distal são moldadas ao osso do atlas. As outras são rígidas e apoiam no osso.
- Montagens: `placa_volar_no_radio`, `placas_dorsais_no_radio`, `placa_dorsal_T_no_radio`, `placa_gancho_na_ulna`, `placa_ponte_no_punho`, `artrodese_do_punho`, `encurtamento_da_ulna`.

## Limites
- O punho do atlas está cerca de 5 graus fletido. A montagem de artrodese leva a mão a 10 graus de extensão com `mat.posar("punho_em_extensao")`, só na cena. Chame `posar` antes de `montar("artrodese_do_punho")`. O quarto furo do rádio cai na articulação e ficou vazio.
- A placa de artrodese fica até 10 mm afastada na articulação radiocarpal, onde na cirurgia entra enxerto.
- Na dupla dorsal, um furo da placa em L ficou vazio e um parafuso da coluna radial tem 10 mm, para os parafusos não se cruzarem.
- A ulna das montagens está inteira: o corte e o encurtamento precisam ser feitos na cena do vídeo.
- Comprimentos das placas de artrodese, de ulna distal e de encurtamento vieram só de resumo de busca: `a_confirmar`.
