# Lote 07: metacarpo e falange (Fase 3)

**Situação:** aprovado em 01/01/2027. Falange com parafusos corticais de 1,5 mm, sem bloqueio. Folha de imagens: `previews/folha_lote_07.jpg`.

- 14 placas. Metacarpo, 2,0 mm com furos bloqueados: reta (4 e 6 furos), colo, rotação, grade e base do polegar. Falange, 1,5 mm: reta (4 e 6 furos), T, T pequena, Y, Z, condilar e gancho.
- As placas são moldadas aos ossos do atlas: folga média de 0,2 a 0,8 mm.
- Montagens: `placa_reta_no_metacarpo_3`, `placa_de_colo_no_metacarpo_5`, `placa_de_rotacao_no_metacarpo_4`, `placa_em_grade_no_metacarpo_2`, `placa_na_base_do_metacarpo_1`, `placa_reta_na_falange`, `placa_em_T_na_falange`, `placa_em_T_pequena_na_falange_media`, `placa_em_Y_na_falange`, `placa_em_Z_na_falange`, `placa_condilar_na_falange`, `placa_gancho_na_falange`.
- Gerar: `encaixar_mao.py`, depois `gerar.py hi lote_07`.

## Limites
- As montagens valem para a mão na posição original do atlas. Com `punho_em_extensao` é preciso mover a placa junto com a mão.
- A placa T e a condilar usam a mesma falange: mostrar uma de cada vez.
- A inclinação dos furos foi calculada para os parafusos não se cruzarem. Nos furos de 1,5 mm só o parafuso inclina.
- Cada placa é moldada para o osso da montagem. Em outro dedo ela não encosta igual.
- Os ossos estão inteiros: a fratura precisa ser feita na cena do vídeo.
- Espessura do sistema 2,0, espaço entre furos e comprimentos estão `a_confirmar`.
