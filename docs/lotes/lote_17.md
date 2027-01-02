# Lote 17: fixadores especiais (Fase 5)

**Situação:** aprovado em 02/01/2027, com os trajetos de fios e pinos mantidos. Folha de imagens: `previews/folha_lote_17.jpg`.

- 55 peças, em 13 famílias: anéis e acessórios de Ilizarov, hexápode, grampo pélvico em C e minifixador de mão.
- 6 cenas prontas no osso:
  - `ilizarov_na_tibia`: quatro anéis de 160 mm, oito fios de 1,8 mm e quatro hastes telescópicas no meio.
  - `ilizarov_tensionar_fio`: um anel, fio inteiro de 400 mm, tensionador e chave.
  - `hexapode_na_tibia`: dois anéis de 155 mm, seis hastes e três pinos de Schanz por anel.
  - `grampo_em_c_na_bacia`: pregos de 190 mm no nível da articulação sacroilíaca.
  - `minifixador_no_quinto_metacarpo` (fios de 1,6 mm) e `minifixador_na_falange_proximal` (1,25 mm, indicador).
- Gerar: `gerar.py hi lote_17` e `encaixar_especiais.py <pasta npz>`.

## Como funciona
- Meio anel: o par é a mesma peça girada 180 graus. As pontas em degrau fecham no mesmo plano.
- Cada fio passa em dois furos reais do anel. O programa escolhe os furos e o tipo de parafuso (canulado ou ranhurado) que deixam o fio mais perto do trajeto pedido.
- Haste do hexápode: a parte `haste` corre. `mat.deslocar(objetos, {"haste": mm})` muda o comprimento dentro do curso.
- Haste telescópica do Ilizarov: a parte `haste` também corre.
- Minifixador: um conector prende dois fios e a barra de 3 mm com um só parafuso.

## Limites
- O Ilizarov e o hexápode estão neutros, com a tíbia inteira e alinhada. Correção de deformidade ainda não é animada.
- Fios e pinos foram conferidos só contra osso. O atlas não tem pele, nervo nem vaso nestas cenas; zonas seguras são para conferência.
- No anel distal do Ilizarov, um fio passa a 4,2 mm da fíbula. Nenhum fio atravessa a fíbula.
- Há dois fios com oliva, nos anéis do meio, ambos entrando pela face medial.
- O grampo em C tem 61 cm de largura nesta montagem, com os braços simétricos. A abertura real depende do paciente; no modelo ela é fixa.
- Peças sem montagem: anel de 5/8, arco femoral, postes, dobradiças, placas de conexão, soquetes, barra angulada e conector barra com barra.
- Não foram feitos: cotovelo articulado e fixador monolateral de alongamento.
- Estão `a_confirmar`, entre outras: espessura e furos dos anéis, curso das hastes do hexápode, altura do grampo em C e dimensões dos conectores do minifixador.
