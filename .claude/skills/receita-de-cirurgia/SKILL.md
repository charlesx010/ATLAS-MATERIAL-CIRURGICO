---
name: receita-de-cirurgia
description: Monta a receita de cenas de uma cirurgia em vídeo usando o open-ortho-atlas e esta biblioteca. Use ao preparar vídeo de técnica cirúrgica.
---

# Receita de cirurgia

Base: receitas de `pipeline/video_recipes/` do open-ortho-atlas (`region_id`, `side`, `style`, `shots`). Acrescente em cada cena:

```json
"materiais": [
  {"montagem": "osteossintese_umero_proximal"},
  {"peca": "afastador_hohmann_18", "location": [-0.05, -0.08, -0.03], "rotation_deg": [0, 40, 0]}
]
```

Sequência padrão: lesão; posição e acesso; exposição com afastadores; redução com pinça; fixação provisória com fio; implante; parafusos na ordem certa; resultado em raio X; cuidados.
Consulte `controle_temas_teot` no Drive para tema, formato e duração vigentes.
O campo `materiais` ainda não é lido pelo `render_video_pack.py` do atlas; o renderizador que o interpreta é entrega da fase 11.
Crédito obrigatório do atlas anatômico na descrição do vídeo.
