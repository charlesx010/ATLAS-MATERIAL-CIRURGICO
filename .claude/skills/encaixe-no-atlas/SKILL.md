---
name: encaixe-no-atlas
description: Como medir e gravar a posição anatômica de uma peça nos ossos do open-ortho-atlas. Use ao posicionar implantes, criar montagens ou escolher comprimento de parafuso.
---

# Encaixe no atlas

Eixos do atlas (lado R): -X lateral, -Y anterior, +Z proximal, metros. Origem: centro do ombro, do quadril ou L5-S1, conforme a região.

1. Os GLB do site usam Meshopt. Descompacte: `npx @gltf-transform/cli@4 dequantize L1_bones.glb ossos.glb`.
2. Leia os ossos pelo Blender, não pelo trimesh: o trimesh ignora a quantização e devolve medidas erradas. `pipeline/blender/extrair_ossos.py` faz isso.
3. Monte o referencial da peça no osso e meça por raios. Ajuste o contorno da peça, depois a posição.
4. Comprimento do parafuso usa a PRIMEIRA saída do osso. Usar a última esconde perfuração da cortical em sulcos.
5. Grave a matriz 4x4 em mm em `catalogo/encaixes.json` (lado R). O lado L é calculado pela ponte.

Aceite: penetração zero; haste a 3 mm ou mais da superfície do osso em todo o trajeto; folga média até 1,5 mm em placa anatômica; ponta a pelo menos 4 mm da superfície articular; diáfise bicortical com até 3 mm de sobra; eixos de parafusos 3,5 separados por 3,6 mm ou mais; altura da placa conforme a referência clínica da região, medida no osso.
Os ossos do atlas são de um único indivíduo e têm malha simples: encaixe serve para vídeo e ensino, não para planejamento.
