# Lote 16: afastadores e corte (Fase 6)

**Situação:** aprovado em 02/01/2027, com a posição `umero_afastado`. Folha de imagens: `previews/folha_lote_16.jpg`.

- 46 peças, em 25 famílias: afastadores de mão e autostáticos, bisturi, tesouras, pinças de partes moles, porta-agulha, osteótomos, formões, curetas, goiva, cortador de osso, martelo, raspa, ruginas, serra sagital e serra de Gigli.
- 9 cenas prontas no osso:
  - `tibia_osteotomia_passo_1_expor`, `_2_serra`, `_3_osteotomo`
  - `femur_via_lateral_com_bennett`, `femur_serra_de_gigli`
  - `crista_iliaca_passo_1_osteotomo`, `_2_cureta`
  - `quinto_raio_cortador_de_osso`, `ombro_fukuda_na_glenoide`
- Uma posição nova, só na cena: `umero_afastado`. O braço sai 21 mm para lateral e posterior, para o Fukuda caber entre a cabeça e a glenoide.
- Gerar: `gerar.py hi lote_16` e `encaixar_corte.py <pasta npz>`.

## Como funciona
- Afastador de mão: origem no cotovelo entre lâmina e cabo; lâmina para -Z, cabo para +X. Farabeuf: origem no meio do cabo. Bennett: ponta na origem.
- Tesoura, pinça, porta-agulha, Weitlaner e Gelpi: modelados fechados. Para abrir: `mat.abrir_pinca(objetos, graus)`, até 20 graus.
- Goiva e cortador de osso: dupla ação de verdade. A mesma função move as quatro alavancas presas nos pinos, até 20 graus.
- Bisturi: cabo e lâmina usam a mesma matriz; basta carregar os dois juntos. Cabo 3 com lâminas 10, 11 e 15; cabo 4 com a 22.
- Serra sagital e lâmina também usam a mesma matriz. Os dentes ficam em z = 0.
- Serra de Gigli: o fio é reto e se curva no trajeto `gigli_no_femur`.

## Corte na tíbia, só na cena
- `mat.serrar("osteotomia_medial_da_tibia", ate=1.0)` abre o traço de 1,3 mm. `ate` de 0 a 1 acompanha o avanço da lâmina. Usa a tíbia com canal, com cortical e esponjoso na face cortada.
- `mat.abrir_cunha("osteotomia_medial_da_tibia", 10)` gira a parte proximal, o fêmur e a patela em torno da dobradiça lateral. A parte distal fica parada. O osso ganha o shape key `cunha` (0 fechada, 1 aberta), pronto para animar.
- `osteotomia_da_tibia_com_cunha_aberta`: placa padrão dobrada sobre a cunha de 10 graus, com oito parafusos. Cada um fica inteiro no seu fragmento. Gerar com `encaixar_cunha.py <pasta npz>`, depois de `encaixar_corte.py`.

## Limites
- O corte existe só na tíbia. No fêmur, na crista ilíaca e no quinto raio o instrumental aparece na posição de trabalho, com o osso inteiro.
- Na tíbia, a serra e o osteótomo param a 11,8 mm da cortical lateral. Ponto de entrada e inclinação são para conferência.
- O atlas não tem pele nem músculo nestas cenas. Farabeuf, Langenbeck, Volkmann, Senn-Miller, Weitlaner e Gelpi não têm montagem, e goiva também não.
- O fio de Gigli passa a 0,2 mm do osso e as duas trações ficam abertas em 124 graus.
- Cortador de osso com lâminas retas; a fonte descreve bocas em ângulo.
- Medidas `a_confirmar`: lâmina 10, cabos de bisturi, largura dos Farabeuf, Langenbeck maior, Volkmann de 2 garras, entre outras. A lista completa está nas fichas.
