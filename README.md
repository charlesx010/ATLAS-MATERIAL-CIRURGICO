# Atlas de Material Cirúrgico Ortopédico

Biblioteca 3D de implantes e instrumentais ortopédicos, genérica e realista, feita para encaixar no [open-ortho-atlas](https://github.com/charlesx010/open-ortho-atlas).

**Situação:** piloto e lote 01 aprovados; lote 02 (fios, cerclagem, hastes elásticas, grampos e botão) aguardando aprovação. Catálogo com 322 famílias planejadas.

![Placa de úmero proximal montada no osso do atlas](previews/montagem_umero_proximal.png)

- [Guia do projeto](GUIA_DO_PROJETO.md): fases, agentes, skills e critérios
- [Catálogo mestre](catalogo/catalogo_mestre.csv)
- [Créditos](docs/CREDITOS.md)
- Licença dos modelos: [CC BY 4.0](LICENSE)

```python
import atlas_loader as atlas, materiais_loader as mat
atlas.load_region("01_membro_superior", layers=["L1"])
mat.montar("osteossintese_umero_proximal")
```

> Modelos didáticos. Não usar para fabricação, planejamento cirúrgico ou implante.
