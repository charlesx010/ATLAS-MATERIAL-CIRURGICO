"""Fichas técnicas das peças-piloto. C = confirmada (com fonte), A = a confirmar, D = decisão de desenho."""
import json, os
R = os.path.dirname(os.path.abspath(__file__))
S = {"C": "confirmada", "A": "a_confirmar", "D": "decisao_de_desenho"}
LCP = "https://rch.org.au/uploadedFiles/Main/Content/ortho/LCP_Small_Fragment.pdf"
F = {
 "parafuso_cortical_3p5x32": ("Parafuso cortical 3,5 x 32 mm", "parafuso_cortical_3p5_mm", [6, 6, 32], [
   ("diâmetro externo", "3,5 mm", "A", "ISO 5835 (HA 3,5); falta o link"), ("núcleo", "2,4 mm", "C", "https://www.wheelessonline.com/bones/cortex-screw-3-5-mm/"),
   ("passo", "1,25 mm", "C", "https://www.medicalexpo.com/prod/medimetal/product-69306-759353.html"), ("cabeça", "6,0 mm", "C", "https://eustore.movora.com/3-5mm-cortical-screw-self-tap-hex56mm-11995 (outras fontes: 5,0 e 5,9)"),
   ("sextavado", "2,5 mm", "C", "https://www.wheelessonline.com/bones/cortex-screw-3-5-mm/"), ("altura da cabeça", "2,6 mm", "A", None)]),
 "parafuso_bloqueado_3p5x32": ("Parafuso bloqueado 3,5 x 32 mm", "parafuso_bloqueado_3p5_mm", [4.9, 4.9, 32], [
   ("rosca da cabeça", "dupla entrada, avanço 0,8 mm", "C", "https://core.ac.uk/download/161954838.pdf"), ("núcleo", "2,9 mm", "A", None), ("diâmetro da cabeça", "5,0 mm", "A", None),
   ("passo da haste", "0,8 mm", "A", None), ("encaixe", "estrela T15", "A", None), ("conicidade da cabeça", "10 graus por lado", "A", None)]),
 "placa_reta_bloqueada_3p5_7f": ("Placa reta bloqueada 3,5 mm, 7 furos", "placa_reta_bloqueada_3p5_mm", [98, 11, 3.3], [
   ("largura", "11 mm", "C", LCP), ("comprimento com 7 furos", "98 mm", "A", "uma placa metafisária de 7 furos tem 99 mm"), ("espaço entre furos", "13 mm", "A", "confirmado só para DCP 3,5"), ("espessura", "3,3 mm", "A", None),
   ("lado roscado do furo combinado", "voltado ao meio da placa", "C", "https://rch.org.au/uploadedFiles/Main/Content/ortho/LCP_Large_Fragment.pdf")]),
 "placa_umero_proximal_3f": ("Placa bloqueada de úmero proximal, 3 furos (tipo PHILOS)", "placa_bloqueada_de_umero_proximal", [90.2, 20.0, 8.7], [
   ("comprimento", "90 mm (3 furos); 114 mm (5 furos)", "C", "https://faculty.washington.edu/alexbert/Shoulder/Surgery/SynthesHumerusLCP.pdf"),
   ("furos proximais", "9 bloqueados, seções A-E", "C", "https://faculty.washington.edu/alexbert/Shoulder/Surgery/SynthesPhilos.pdf"), ("furos de sutura", "10", "C", "https://faculty.washington.edu/alexbert/Shoulder/Surgery/SynthesPhilos.pdf"),
   ("espessura", "3,2 mm na diáfise", "A", "3,2 mm é de placa concorrente (Stryker Pangea)"), ("largura", "20 mm na cabeça, 12 mm na diáfise", "A", None), ("ângulos dos parafusos proximais", "ajustados ao úmero do atlas", "D", None), ("contorno", "ajustado ao úmero do atlas", "D", None)]),
 "haste_cefalomedular_curta_240": ("Haste cefalomedular curta 240 mm com lâmina helicoidal (tipo PFNA)", "haste_cefalomedular_curta", None, [
   ("diâmetro proximal", "17 mm", "C", "https://link.springer.com/doi/10.1186/1749-799X-8-35"), ("ângulo mediolateral", "6 graus", "C", "https://link.springer.com/doi/10.1186/1749-799X-8-35"),
   ("comprimento", "240 mm", "C", "https://rch.org.au/uploadedFiles/Main/Content/ortho/PFNA-Proximal_Femoral_Nailing-A_System.pdf"), ("ângulo cervicodiafisário", "130 graus", "C", "https://www.aofoundation.org/approved/approvedsolutionsfolder/2004/proximal-femur-nail-antirotation-pfna"),
   ("parafuso distal", "5,0 mm", "C", "https://www.aofoundation.org/approved/approvedsolutionsfolder/2008/pfna-asian-size"), ("diâmetro da lâmina", "10,3 mm", "A", "10,3 mm é da PFNA-II; falta a da versão padrão"),
   ("diâmetro distal", "10 mm", "D", None), ("comprimento da lâmina", "90 mm, medido no fêmur do atlas", "D", None), ("distância do topo à lâmina", "36 mm, ajustada ao trocânter do atlas", "A", None), ("posição dos furos distais", "26 mm e fenda 13,5-18 mm da ponta", "A", None)]),
 "afastador_hohmann_18": ("Afastador de Hohmann 18 mm", "afastador_de_hohmann", None, [
   ("largura da lâmina", "18 mm", "C", "https://unicat.msf.org/cat/product/14214"), ("comprimento", "240 mm ao longo da curva", "C", "https://unicat.msf.org/cat/product/14214"), ("curvaturas", "lâmina, colo e ponta", "A", None), ("espessura", "1,1 a 4,6 mm", "A", None)]),
}
os.makedirs(R + "/fichas", exist_ok=True)
for i, (n, fam, cx, ms) in F.items():
    d = dict(id=i, nome_pt=n, familia_catalogo=fam, status="piloto_em_aprovacao", aviso="Modelo didático genérico. Não usar para fabricação, planejamento ou implante.",
             medidas=[dict(medida=a, valor=b, status=S[c], **({"fonte": f, "leitura": "trecho de busca; documento original não aberto"} if f and c == "C" else {"observacao": f} if f else {})) for a, b, c, f in ms])
    if cx: d["caixa_mm"] = cx
    json.dump(d, open(f"{R}/fichas/{i}.json", "w", encoding="utf-8"), ensure_ascii=False, indent=1)
ms = [m for v in F.values() for m in v[3]]; print(len(ms), {k: sum(m[2] == k for m in ms) for k in S})
