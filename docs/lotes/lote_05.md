# Lote 05: clavícula e ombro (Fase 3)

**Situação:** aprovado em 01/01/2027. Só o gancho de 18 mm fica montado no osso. Folha de imagens: `previews/folha_lote_05.jpg`.

- 5 famílias e 13 placas: superior de clavícula (6, 7 e 8 furos), anterossuperior com extensão lateral (3 e 5 furos na haste), gancho (12, 15 e 18 mm), escápula (borda lateral, borda medial, acrômio e glenoide) e tubérculo maior.
- Todas são moldadas aos ossos do atlas. Na clavícula e na escápula a placa também acompanha a curva do osso no plano (`eixo` em `catalogo/moldes.json`). O gancho é rígido e não segue o molde.
- Montagens: `placa_superior_na_clavicula`, `placa_lateral_na_clavicula`, `placa_gancho_na_clavicula`, `placa_lateral_na_escapula`, `placa_medial_na_escapula`, `placa_no_acromio`, `placa_na_glenoide`, `placa_no_tuberculo_maior`.
- Gerar: `encaixar_ombro.py`, depois `gerar.py hi lote_05`.

## Limites
- No atlas, com a articulação acromioclavicular reduzida, só o gancho de 18 mm passa livre sob o acrômio. Os de 12 e 15 mm entram no osso e por isso não têm montagem.
- A borda medial da escápula do atlas é mais fina que o menor parafuso (8 mm). As pontas saem até 3,2 mm.
- A placa de glenoide fica até 6,4 mm afastada do osso na concavidade do colo.
- Os ossos estão inteiros: a fratura ou a luxação precisa ser feita na cena do vídeo.
- Comprimentos, larguras e espessuras sem link estão `a_confirmar`. Da placa de tubérculo maior só há trecho de busca; o desenho é próprio.
