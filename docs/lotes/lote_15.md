# Lote 15: instrumental geral de trauma (Fase 6)

**Situação:** aprovado em 02/01/2027, com as duas posições cirúrgicas. Folha de imagens: `previews/folha_lote_15.jpg`.

- 43 peças: brocas, machos, escareadores, guias de broca, medidores, chaves, cabos, limitadores de torque, perfurador, pinças de redução, gancho, empurrador com esfera, rugina e entortador.
- 10 passos de cirurgia, cada um uma montagem pronta no osso:
  - `ulna_passo_1_reduzir_com_pontas`, `_2_segurar_a_placa`, `_3_brocar_com_guia_universal`, `_4_medir`, `_5_parafuso_cortical`, `_6_brocar_para_bloqueado`, `_7_parafuso_bloqueado`
  - `femur_passo_1_segurar_com_lane`, `_2_brocar_para_bloqueado`, `_3_parafuso_bloqueado`
- Montagem final: `placa_reta_na_ulna`, com a placa moldada no osso a pedido do Dr. Charles (`placa_reta_bloqueada_3p5_7f_ulna`). A placa reta original continua disponível.
- Duas posições cirúrgicas: `quadril_em_aducao` e `joelho_fletido`.
- Gerar: `gerar.py hi lote_15`, `posicoes.py <pasta npz> --gravar` e `encaixar_trauma.py <pasta npz>`.

## Como funciona
- Broca, macho, escareador e guia têm a ponta em z = 0. Chave tem z = 0 na face de contato com o parafuso.
- Pinça é modelada fechada, com o pino na origem. Nas montagens ela já abre na espessura do osso. Para animar: `mat.abrir_pinca(objetos, graus)`.
- Medidor e Lowman têm partes que correm: `mat.deslocar(objetos, {"sonda": -14})`.
- Posição cirúrgica: `mat.posar("joelho_fletido", side="R")` depois de carregar os ossos. Só a cena muda; o arquivo do atlas não.

## Posições cirúrgicas
- **Quadril:** 15 graus de adução e 15 de flexão. O fêmur fica parado e a bacia se move. O instrumental passa a 10,5 mm ou mais do ilíaco; em posição neutra ele o cruzava.
- **Joelho:** 100 graus de flexão. A tíbia fica parada; fêmur e patela se movem. O instrumental deixa de cruzar a patela, com folga mínima de cerca de 1,3 mm.

## Limites
- A placa da ulna é dobrada, torcida e girada para a face mais plana. A face de apoio fica em média a 0,4 mm do osso e no máximo a 1,2 mm; reta, ficava a 0,8 e 2,5 mm.
- Ossos sem traço de fratura. Os passos mostram a técnica, não a redução.
- A ponta das pinças entra até 0,4 mm na ulna; os dentes da Lane entram até 1,3 mm no fêmur.
- Verbrugge e Lowman não têm montagem no osso. O gancho da Verbrugge é pequeno para o fêmur, e as bocas não têm a curvatura para baixo que a fonte descreve.
- Comprimentos da autocentrante, Lowman, chaves, guias, medidores, cabos e perfurador estão `a_confirmar`. A lista completa está nas fichas.
