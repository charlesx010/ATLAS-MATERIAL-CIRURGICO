# Lote 13: fixador externo (Fase 5)

**Situação:** aprovado em 02/01/2027, com os ossos com canal. Pino do primeiro metatarso mantido no delta. Folha de imagens: `previews/folha_lote_13.jpg`.

- Pinos de Schanz de 3, 4, 5 e 6 mm e híbrido 3/5; pino transfixante de calcâneo; barras de carbono de 5, 8 e 11 mm e semicircular; conectores pino-barra e barra-barra em três tamanhos; pinça multipino.
- 9 montagens: `fixador_uniplanar_na_tibia`, `fixador_modular_na_tibia`, `fixador_com_pinca_multipino_na_tibia`, `fixador_no_femur`, `fixador_de_joelho_em_ponte`, `fixador_de_tornozelo_em_delta`, `fixador_pelvico_supra_acetabular`, `fixador_pelvico_na_crista`, `fixador_de_punho_em_ponte`.
- Junto com este lote: fêmur, tíbia e úmero com canal medular (`docs/ossos_com_canal.md`).
- Gerar: `gerar.py hi lote_13` e `encaixar_externo.py <pasta npz>`.

## Como funciona
- Cada conector são duas garras no mesmo parafuso. Elas giram livres, então servem em qualquer ângulo, como na vida real.
- A barra é posicionada por cálculo até ficar na distância exata das garras de todos os pinos. O teste confere que cada garra prende de fato um pino ou uma barra.
- Nas barras com quatro pinos, os pinos ficam no mesmo plano, como com o guia. Por isso passam até 3,3 mm fora do centro do osso.

## Limites
- O atlas não entra com pele nem músculo nesta montagem. A distância do quadro à pele precisa ser conferida no vídeo.
- Os ossos estão inteiros e alinhados, sem redução a fazer.
- As zonas seguras seguem a fonte pela face do osso, mas não foram conferidas contra nervos e vasos do atlas.
- A barra semicircular existe como peça, sem montagem.
- Não foram feitos: circular tipo Ilizarov, hexápode, grampo em C, minifixador de mão, cotovelo articulado e alongamento.
- Estão `a_confirmar`: rosca dos pinos, comprimentos de 3 e 4 mm e dimensões externas dos conectores.
