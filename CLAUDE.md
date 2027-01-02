# Atlas de Material Cirúrgico Ortopédico

Biblioteca 3D genérica de implantes e instrumentais, compatível com o `open-ortho-atlas`. Plano completo: `GUIA_DO_PROJETO.md`.

## Decisões do Dr. Charles (não mudar sem perguntar)
- Escopo: trauma, artroplastia, coluna, esporte, instrumental e sala. Trauma completo primeiro.
- Desenho genérico realista, sem logotipo. Marca só como "tipo X". Repositório público.
- Uso: vídeo (`hi`) e web (`web`). Impressão 3D está fora do escopo.
- Repositório separado com ponte. Não alterar o open-ortho-atlas sem autorização para cada mudança.
- Piloto aprovado primeiro; depois lotes de 10 a 20 peças, com folha de imagens por lote.
- Piloto aprovado em 01/01/2027. Entrada da haste aceita como está.
- Licença dos modelos: CC BY 4.0.
- Parafusos: cortical e esponjoso em aço; bloqueados em titânio colorido. Três comprimentos por tipo.
- Hohmann: cabo reto e plano, como nas caixas de fragmentos.
- Lote 01 aprovado em 01/01/2027. Bloqueado 2,7 fica azul. Placa de úmero a 8 mm do tubérculo maior.
- Lote 02 aprovado em 01/01/2027. Epifisiólise 6,5 mantida, com medidas a confirmar. Fase 3 começa pelas placas retas gerais.
- Lote 03 aprovado em 01/01/2027. Terço de tubo é moldado na fíbula; placa-ponte do fêmur fica reta.
- Lote 04 aprovado em 01/01/2027, sem guia de corte da ulna (retirado a pedido). Artrodese de punho com placa curva e mão em 10 graus de extensão. Lote 05: clavícula e ombro.
- Lote 05 aprovado em 01/01/2027. Placa-gancho: só a de 18 mm montada no osso. Lote 06: cotovelo.
- Lote 06 aprovado em 01/01/2027. Placa medial de úmero distal fica acima da ponta do epicôndilo; na placa com apoio, dois furos distais ficam vazios. Lote 07: metacarpo e falange.
- Lote 07 aprovado em 01/01/2027. Placas de falange usam cortical de 1,5 mm, sem bloqueio. Lote 08: fêmur proximal.
- Lote 08 aprovado em 01/01/2027. DCS e placa-lâmina de 95 graus ficam retas, como o implante real. Lote 09: fêmur distal e joelho.
- Lote 09 aprovado em 01/01/2027. Placa posteromedial com quatro furos na cabeça, o quarto vazio na montagem. Lote 10: tornozelo e pé.
- Lote 10 aprovado em 01/01/2027. Artrodese do hálux em posição de artrodese: placa dobrada 8 graus, 5 de valgo. Lote 11: pelve e acetábulo.
- Lote 11 aprovado em 02/01/2027. Iliossacral mantido no trajeto com mais osso. Placa mola também montada sob a placa da parede posterior. Lote 12: hastes intramedulares.
- Lote 12 aprovado em 02/01/2027. Haste umeral reta mantida. Criar fêmur, tíbia e úmero com canal medular neste repositório, sem mexer no atlas. Lote 13: fixador externo.
- Lote 13 e ossos com canal aprovados em 02/01/2027. Delta do tornozelo mantém o pino do primeiro metatarso. Lote 14: instrumental de haste e quadril.
- Lote 14 aprovado em 02/01/2027. Guias de inserção em preto fosco. Criar posições cirúrgicas só na cena: quadril em adução e joelho fletido. Lote 15: instrumental geral de trauma.
- Lote 15 aprovado em 02/01/2027. Quadril com 15 graus de adução e 15 de flexão; joelho com 100 de flexão. Placa reta moldada na ulna. Lote 16: afastadores e corte.
- Lote 16 aprovado em 02/01/2027. Úmero afastado 21 mm para o Fukuda, só na cena. Criar o corte no osso só na cena, com abertura da cunha medial da tíbia. Lote 17: fixadores especiais (Ilizarov, hexápode, grampo em C, minifixador).
- Lote 17 aprovado em 02/01/2027. Trajetos de fios e pinos mantidos. Criar a placa de osteotomia que acompanha a cunha de 10 graus. Lote 18: artroplastia de quadril.
- Lote 18 aprovado em 02/01/2027. Copa com 45 graus de inclinação e 20 de anteversão. Gaiola com a aba do ísquio encaixada no osso, sem parafuso. Lote 19: artroplastia de joelho.
- Referências: fontes públicas, inclusive sites de fabricantes e lojas.

## Regras
- Nunca escrever medida de memória como confirmada. Sem link, é `a_confirmar`.
- Não copiar arquivo 3D, foto ou desenho de fabricante ou loja.
- Peça só vira `aprovado` no catálogo com o sim do Dr. Charles.
- Rodar os dois testes antes de cada commit. Abrir as imagens geradas.
- Nenhum dado de paciente entra no repositório.

## Comandos
Dois ambientes Python 3.11: geometria (`requirements-geometria.txt`) e Blender 4.2 (`requirements-blender.txt`).
```bash
python pipeline/geometria/gerar.py hi|web [id ...]      # malhas em build/
python pipeline/blender/exportar_glb.py hi|web [id ...] # GLB em modelos/
python pipeline/blender/estudio.py <id>                 # foto em previews/
python pipeline/geometria/encaixar.py <pasta npz>; python pipeline/geometria/encaixar_fios.py <pasta npz>; python pipeline/geometria/encaixar_placas.py <pasta npz>; python pipeline/geometria/encaixar_anatomicas.py <pasta npz>; python pipeline/geometria/encaixar_ombro.py <pasta npz>; python pipeline/geometria/encaixar_cotovelo.py <pasta npz>; python pipeline/geometria/encaixar_mao.py <pasta npz>; python pipeline/geometria/encaixar_femur.py <pasta npz>; python pipeline/geometria/encaixar_joelho.py <pasta npz>; python pipeline/geometria/encaixar_pe.py <pasta npz>; python pipeline/geometria/encaixar_pelve.py <pasta npz>; python pipeline/geometria/encaixar_hastes.py <pasta npz>; python pipeline/geometria/encaixar_externo.py <pasta npz>; python pipeline/geometria/encaixar_kit.py <pasta npz>; python pipeline/geometria/posicoes.py <pasta npz> --gravar; python pipeline/geometria/encaixar_trauma.py <pasta npz>; python pipeline/geometria/encaixar_corte.py <pasta npz>; python pipeline/geometria/encaixar_cunha.py <pasta npz>; python pipeline/geometria/encaixar_especiais.py <pasta npz>; python pipeline/geometria/encaixar_quadril.py <pasta npz>; python pipeline/geometria/encaixar_joelho_artro.py <pasta npz>   # grava também catalogo/moldes.json; gerar as placas depois
python pipeline/geometria/ossos.py <pasta npz>; python pipeline/blender/exportar_ossos.py   # ossos com canal, CC BY-SA 4.0
python testes/testar_geometria.py
python testes/testar_ponte_atlas.py <open-ortho-atlas> <ossos_superior.glb> [<ossos_inferior.glb>]
python catalogo/gerar_catalogo.py; python catalogo/gerar_fichas.py
```
