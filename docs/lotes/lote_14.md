# Lote 14: instrumental de haste e quadril (Fase 6)

**Situação:** aprovado em 02/01/2027. Guias em preto fosco mantidos. Folha de imagens: `previews/folha_lote_14.jpg`.

- 34 peças: iniciador curvo, fios guia, fresas flexíveis, conjunto de entrada, guias de inserção cefalomedular e tibial com braço de mira, camisas da lâmina e do bloqueio, insersor da lâmina, martelo fenestrado, guia angulado, fresa tripla, chave e impactor de DHS.
- 14 passos de cirurgia, cada um uma montagem pronta no osso:
  - `cefalomedular_passo_1_abrir_entrada`, `_2_fresar_canal`, `_3_fio_no_colo`, `_4_abrir_cortical`, `_5_lamina`, `_6_bloqueio_distal`
  - `tibia_passo_1_iniciador`, `_2_fio_e_fresa`, `_3_bloqueio_proximal`, `_4_martelo_fenestrado`
  - `dhs_passo_1_guia_angulado`, `_2_fresa_tripla`, `_3_parafuso`, `_4_impactar_placa`
- Gerar: `gerar.py hi lote_14` e `encaixar_kit.py <pasta npz>`.

## Como funciona
- Instrumento que trabalha na ponta tem a ponta em z = 0 e o corpo em +Z. Guia de inserção e parafuso de conexão usam o mesmo quadro da haste.
- Os furos do braço de mira são calculados a partir dos furos da haste. O teste confere que o eixo da camisa atravessa o furo livre.
- Fio com oliva e fresa flexível se curvam no canal. No Blender: `mat.no_trajeto("fresa_flexivel_11p0", "haste_na_tibia", 190)` e, para animar, `mat.avancar(objetos, avanco_mm)` a cada quadro.

## Limites
- **Quadril em posição neutra:** o cabo de inserção cefalomedular fica a 1,7 mm do ilíaco, e a camisa de entrada e o mandril chegam a cruzá-lo. No paciente o membro fica em adução. Por isso os passos mostram só o fêmur; para mostrar a bacia é preciso aduzir o fêmur na cena.
- **Joelho em extensão:** a entrada da haste tibial exige o joelho fletido. Os passos mostram só tíbia e fíbula.
- O braço de mira cefalomedular só bloqueia a haste curta. Na longa o bloqueio distal é à mão livre.
- O passo 2 (fresar) usa o trajeto da haste longa; os demais passos do fêmur usam a curta.
- O braço fica a 42 mm do osso. O atlas entra sem pele, então a distância às partes moles precisa ser vista no vídeo.
- Comprimentos dos instrumentos e dimensões dos guias estão `a_confirmar`.
- Não foram feitos: medidores de comprimento, guia de bloqueio distal à mão livre, instrumental de haste retrógrada, úmero, fíbula e ulna.
