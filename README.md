# Atlas de Material Cirúrgico Ortopédico

Biblioteca 3D de implantes e instrumentais ortopédicos, genérica e realista, feita para encaixar no [open-ortho-atlas](https://github.com/charlesx010/open-ortho-atlas).

**Situação:** Fases 1 e 2 e lotes 03 a 11 aprovados; lote 12 (hastes intramedulares) aprovado; lote 13 (fixador externo) aprovado; lote 14 (instrumental de haste e quadril) aprovado; lote 15 (instrumental geral de trauma) aprovado; lote 16 (afastadores e corte) aprovado; lote 17 (fixadores especiais) aprovado; lote 18 (artroplastia de quadril) aprovado; lote 19 (artroplastia de joelho) em aprovação. Catálogo com 324 famílias planejadas.

![Placa de úmero proximal montada no osso do atlas](previews/montagem_umero_proximal.png)

- [Guia do projeto](GUIA_DO_PROJETO.md): fases, agentes, skills e critérios
- [Catálogo mestre](catalogo/catalogo_mestre.csv)
- [Créditos](docs/CREDITOS.md)
- Licença dos modelos: [CC BY 4.0](LICENSE). Exceção: a pasta `ossos/` deriva do atlas e segue [CC BY-SA 4.0](ossos/LICENCA.md)

```python
import atlas_loader as atlas, materiais_loader as mat
atlas.load_region("01_membro_superior", layers=["L1"])
mat.montar("osteossintese_umero_proximal")
```

> Modelos didáticos. Não usar para fabricação, planejamento cirúrgico ou implante.
