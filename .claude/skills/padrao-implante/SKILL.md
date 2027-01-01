---
name: padrao-implante
description: Padrão técnico para criar qualquer implante ou instrumental desta biblioteca. Use ao criar ou alterar geradores em pipeline/geometria, nomear peças ou definir detalhe.
---

# Padrão de implante

## Eixos e escala
- Gerador em milímetros; GLB em metros. Mesma convenção dos implantes que o atlas já usa.
- Parafuso, pino e haste: eixo longo em Z, ponta em -Z. Parafuso: topo da cabeça em z=0, comprimento nominal total.
- Placa: eixo longo X, largura Y, face óssea no lado -Z.
- Conjunto: todas as partes no mesmo referencial, sem objetos-pai, porque `atlas.import_implant` reposiciona cada objeto.

## Nomes
`familia_tamanho` em minúsculas, sem acento, ponto decimal vira `p`: `parafuso_cortical_3p5x32`. Nome comercial nunca entra no id.
Parte de conjunto: `<id>.<parte>`. `atlas_id` = `implant.<id>`.

## Detalhe
| | hi | web |
|---|---|---|
| uso | close em vídeo | site, celular |
| triângulos | até 150 mil | até 30 mil |
| rosca | real, seguindo a hélice | real, simplificada |

## O que dá realismo
Borda arredondada (0,3 a 1 mm), rosca real no furo e na cabeça, escareado, encaixe da chave com fundo cônico, canal autorrosqueante, alívio na face óssea. Objeto sem borda arredondada parece plástico.

## Ordem de construção de placa
1. `almofada` (contorno plano com bordas) 2. `deformar` (anatomia) 3. furos por último, no referencial curvo, para não deformar a rosca.

## Lateralidade
Peça com lado direito e esquerdo entra em `LATERALIZADAS` no `materiais_loader.py`. Parafuso nunca é espelhado: a rosca é sempre à direita.

## Comandos
```bash
python pipeline/geometria/gerar.py hi <id>
python pipeline/blender/exportar_glb.py hi <id>
python pipeline/blender/estudio.py <id>
```
