# Guia do projeto: Atlas de Material Cirúrgico Ortopédico

Objetivo: ter pronta uma biblioteca 3D de implantes e instrumentais que encaixe no `open-ortho-atlas`, para montar vídeos de cirurgia sem modelar nada na hora.

## 1. Onde estamos

| Item | Situação |
|---|---|
| Base técnica (gerar, exportar, fotografar, encaixar, testar) | Pronta |
| Catálogo | 324 famílias listadas, cada uma com fase |
| Peças-piloto | Aprovadas; Hohmann refeito a seu pedido |
| Lote 01 (parafusos e arruelas) | Aprovado |
| Lote 02 (fios, cerclagem, hastes elásticas, grampos, botão) | Aprovado. Fase 2 fechada |
| Lote 03 (placas retas gerais) | Aprovado. Terço de tubo moldado na fíbula, a seu pedido |
| Lote 04 (rádio distal e punho) | Aprovado, 6 famílias e 13 placas. Guia de corte retirado a seu pedido |
| Lote 05 (clavícula e ombro) | Aprovado, 5 famílias e 13 placas |
| Lote 06 (cotovelo) | Aprovado, 7 famílias e 16 peças |
| Lote 07 (metacarpo e falange) | Aprovado, 14 placas |
| Lote 08 (fêmur proximal) | Aprovado, 12 placas e 9 montagens |
| Lote 09 (fêmur distal e joelho) | Aprovado, 15 placas e 12 montagens |
| Lote 10 (tornozelo e pé) | Aprovado, 16 placas e 16 montagens |
| Lote 11 (pelve e acetábulo) | Aprovado, 13 placas e 15 montagens |
| Lote 12 (hastes intramedulares) | Aprovado, 11 hastes e 12 montagens |
| Ossos com canal medular | Fêmur, tíbia e úmero aprovados |
| Lote 13 (fixador externo) | Aprovado, 9 montagens |
| Lote 14 (instrumental de haste e quadril) | Aprovado, 34 peças e 14 passos de cirurgia |
| Posições cirúrgicas | Quadril em adução e joelho fletido, aprovadas |
| Lote 15 (instrumental geral de trauma) | Aprovado, 43 peças e 10 passos de cirurgia |
| Lote 16 (afastadores e corte) | Aprovado, 46 peças e 9 cenas no osso |
| Corte ósseo na cena | Feito na tíbia: traço da serra e cunha medial que abre, com placa moldada nela |
| Lote 17 (fixadores especiais) | Aprovado, 55 peças e 6 cenas no osso |
| Lote 18 (artroplastia de quadril) | Aprovado, 89 peças, 11 montagens e 8 passos no osso |
| Lote 19 (artroplastia de joelho) | Em aprovação, 71 peças, 9 montagens e 14 passos no osso |
| Montagens no osso | Placa de úmero proximal com 12 parafusos, a 8 mm do topo do tubérculo maior; haste cefalomedular no fêmur, toda dentro do osso |
| Próximo passo | Aprovação do lote 19 e escolha do lote 20 |

Peças-piloto: parafuso cortical 3,5, parafuso bloqueado 3,5, placa reta bloqueada 3,5 de 7 furos, placa de úmero proximal (tipo PHILOS), haste cefalomedular curta (tipo PFNA) e afastador de Hohmann.

## 2. Decisões suas que valem para tudo

- **Escopo:** trauma, artroplastia, coluna, esporte, instrumental e sala. Trauma completo primeiro.
- **Aparência:** genérica e realista. Marca só como "tipo X", sem logotipo.
- **Uso:** vídeo (versão `hi`) e web (versão `web`). Sem impressão 3D.
- **Atlas original:** repositório separado. Nada muda no `open-ortho-atlas` sem sua autorização para cada mudança.
- **Aprovação:** piloto primeiro; depois lotes de 10 a 20 peças, com uma folha de imagens por lote.
- **Referências:** só fontes públicas, inclusive fabricantes e lojas.

## 3. Fases

| Fase | Conteúdo | Famílias | Termina quando |
|---|---|---:|---|
| 0 | Base técnica, catálogo, agentes e skills | – | Concluída |
| 1 | Piloto de 6 peças | 6* | Concluída |
| 2 | Parafusos, fios e cerclagem | 31 | Todos os diâmetros entram nas placas e hastes certas |
| 3 | Placas retas e do membro superior | 28 | Cada placa assenta no osso do atlas |
| 4 | Placas da pelve e do membro inferior | 29 | Idem |
| 5 | Hastes intramedulares | 12 | Haste dentro do canal, bloqueios alinhados aos furos |
| 6 | Fixadores externos e instrumental | 91 | Peças móveis articulam (pinças, conectores) |
| 7 | Artroplastia | 40 | Componentes alinhados e com movimento |
| 8 | Coluna | 32 | Parafusos dentro dos pedículos |
| 9 | Artroscopia e esporte | 30 | Âncoras e túneis na posição correta |
| 10 | Sala, motores e caixas | 29 | Mesa completa montada |
| 11 | Visualizador web e vídeo | – | Peça abre no celular; cena de teste renderizada |
| 12 | Receitas de cirurgia | – | Uma cirurgia completa, passo a passo, aprovada por você |

\* As 6 do piloto já estão contadas nas fases 2 a 6. Somas: trauma 116, instrumental 75, artroplastia 40, coluna 32, esporte 30, sala 29.

Uma **família** pode ter dezenas de tamanhos. Exemplo: "parafuso cortical 3,5" gera todos os comprimentos pelo mesmo código.

As fases 11 e 12 podem ser antecipadas em pequena escala: o piloto já permite testar o vídeo de osteossíntese do úmero proximal.

### Depois do trauma: receitas de cirurgia
Uma receita é um roteiro que o computador executa: região do atlas, peças, ordem, posição e movimento. As primeiras podem seguir os temas da sua fila do TEOT. Sugestões que usam o piloto: fratura do úmero proximal e fratura transtrocantérica.

## 4. Como cada lote é feito

| Passo | Agente | Entrega |
|---|---|---|
| 1. Planejar | `coordenador-de-lote` | Lista de 10 a 20 peças |
| 2. Medir | `pesquisador-de-medidas` | Ficha com medida, link e situação |
| 3. Modelar | `modelador-de-geometria` | Peça nas versões `hi` e `web` |
| 4. Dar acabamento | `artista-de-materiais` | Aço, titânio, PEEK, polietileno |
| 5. Encaixar | `integrador-do-atlas` | Posição no osso, medida em mm |
| 6. Conferir a clínica | `revisor-clinico` | Erros de uso, lado e trajeto |
| 7. Testar | `controle-de-qualidade` | Testes e imagens conferidas |
| 8. Conferir direitos | `guardiao-de-licencas` | Nada copiado, sem logotipo |
| 9. **Aprovar** | **Você** | Sim, ou lista de correções |

Dois agentes entram na parte final: `desenvolvedor-web` (Fase 11) e `diretor-de-video` (Fases 11 e 12).

Para começar um lote, basta escrever: *"Aprovado. Use o coordenador-de-lote para iniciar a Fase 2."*

## 5. Critérios para aceitar uma peça

1. Malha fechada, sem partes soltas, em escala real.
2. Medida com link. Sem link, aparece como `a_confirmar`.
3. Abre no carregador original do atlas, sem alterá-lo.
4. Encaixe medido: folga da placa, ponta do parafuso e lado direito e esquerdo.
5. Imagem de estúdio aberta e conferida.
6. Sem logotipo, foto ou arquivo 3D de terceiros.
7. Seu sim registrado no catálogo.

## 6. Skills e conectores

**Skills instaladas no projeto (14)**
- Blender (8): modelagem rígida, materiais, iluminação, enquadramento, animação, renderização, exportação e conferência. Foram escritas para versões mais novas; no Blender 4.2 os scripts abrem, mas só o de conferência foi executado.
- CadQuery (2): ficam de reserva. O gerador próprio deu malhas mais limpas no piloto.
- Próprias (4): `padrao-implante`, `encaixe-no-atlas`, `revisao-clinica` e `receita-de-cirurgia`.

**Skills recusadas:** `flowful-ai/cad-skill` (licença não comercial), `text-to-cad` (exige servidor pesado) e a coleção Blender de `arjun988` (repete as adotadas).

**Conectores**
- Google Drive: leitura do atlas. Recusa arquivos acima de 10 MB.
- Busca na web: medidas e referências.
- HyperFrames e Canva: opcionais, para legendas, vinhetas e capas.

## 7. Limites conhecidos

- **Medidas:** 489 têm fonte, 395 estão `a_confirmar` e 188 são decisões de desenho. Cada ficha diz se o documento foi aberto ou se a fonte veio de trecho de busca.
- **Atlas completo:** os testes usaram os ossos públicos do atlas. O arquivo principal do Blender ainda não foi testado, por passar do limite do Drive.
- **Um só esqueleto:** o encaixe vale para os ossos do atlas, não para qualquer paciente.
- **Conferência de malha:** a placa reta ainda tem 20 triângulos sobrepostos microscópicos, sem efeito visível esperado. O verificador da skill do Blender pode acusar "z-fighting".
- **Licença dos modelos:** CC BY 4.0. Imagens com osso seguem também a CC BY-SA 4.0 do atlas.
- **Uso:** material didático. Não serve para fabricação nem planejamento cirúrgico.

## 8. Pendências que dependem de você

1. Aprovar o lote 19 (artroplastia de joelho) e escolher o lote 20.

## 9. Estrutura do repositório

| Pasta | Conteúdo |
|---|---|
| `catalogo/` | Lista mestre, fichas de medidas e encaixes |
| `pipeline/geometria/` | Geradores das peças |
| `pipeline/blender/` | Materiais, exportação, fotos e ponte com o atlas |
| `modelos/hi`, `modelos/web` | Arquivos prontos (GLB) |
| `previews/` | Imagens para aprovação |
| `testes/` | Conferências automáticas |
| `.claude/agents`, `.claude/skills` | Agentes e skills |

Comandos técnicos: veja `CLAUDE.md`.
