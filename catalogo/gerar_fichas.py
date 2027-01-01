"""Fichas técnicas das peças-piloto. C = confirmada (com fonte), A = a confirmar, D = decisão de desenho."""
import json, os
R = os.path.dirname(os.path.abspath(__file__))
# documentos abertos e lidos nesta fase (os demais links vieram de trecho de busca)
ABERTAS = ("rch.org.au", "faculty.washington.edu", "wheelessonline.com", "unicat.msf.org", "acumed.net")
S = {"C": "confirmada", "A": "a_confirmar", "D": "decisao_de_desenho"}
LCP = "https://rch.org.au/uploadedFiles/Main/Content/ortho/LCP_Small_Fragment.pdf"
F = {
 "parafuso_cortical_3p5x32": ("Parafuso cortical 3,5 x 32 mm", "parafuso_cortical_3p5_mm", [6, 6, 32], [
   ("diâmetro externo", "3,5 mm", "A", "ISO 5835 (HA 3,5); falta o link"), ("núcleo", "2,4 mm", "C", "https://www.wheelessonline.com/bones/cortex-screw-3-5-mm/"),
   ("passo", "1,25 mm", "C", "https://www.medicalexpo.com/prod/medimetal/product-69306-759353.html"), ("cabeça", "6,0 mm", "C", "https://eustore.movora.com/3-5mm-cortical-screw-self-tap-hex56mm-11995 (outras fontes: 5,0 e 5,9)"),
   ("sextavado", "2,5 mm", "C", "https://www.wheelessonline.com/bones/cortex-screw-3-5-mm/"), ("altura da cabeça", "2,6 mm", "A", None)]),
 "parafuso_bloqueado_3p5x32": ("Parafuso bloqueado 3,5 x 32 mm", "parafuso_bloqueado_3p5_mm", [4.9, 4.9, 32], [
   ("rosca da cabeça", "dupla entrada, avanço 0,8 mm", "C", "https://core.ac.uk/download/161954838.pdf"), ("núcleo", "2,9 mm", "A", None), ("diâmetro da cabeça", "5,0 mm", "A", None),
   ("passo da haste", "0,8 mm", "A", None), ("encaixe", "estrela (StarDrive); tamanho T15 a confirmar", "C", LCP), ("conicidade da cabeça", "10 graus por lado", "A", None)]),
 "placa_reta_bloqueada_3p5_7f": ("Placa reta bloqueada 3,5 mm, 7 furos", "placa_reta_bloqueada_3p5_mm", [98, 11, 3.3], [
   ("largura", "11 mm", "C", LCP), ("comprimento com 7 furos", "98 mm", "C", LCP), ("espaço entre furos", "13 mm", "C", LCP), ("espessura", "3,3 mm", "A", None),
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
   ("largura da lâmina", "18 mm", "C", "https://unicat.msf.org/cat/product/14214"), ("comprimento", "240 mm ao longo da curva", "C", "https://unicat.msf.org/cat/product/14214"), ("cabo", "reto e plano, com furo", "D", "pedido do Dr. Charles: padrão das caixas de fragmentos"), ("curvatura da lâmina", "suave, 11 a 46 graus até a ponta", "A", None), ("espessura", "3,6 mm no cabo", "A", None)]),
 "afastador_hohmann_8": ("Afastador de Hohmann 8 x 160 mm (pequenos fragmentos)", "afastador_de_hohmann", None, [
   ("largura", "8 mm", "C", "https://accessgudid.nlm.nih.gov/devices/10886982202512"), ("comprimento", "160 mm ao longo da curva", "C", "https://accessgudid.nlm.nih.gov/devices/10886982202512"), ("ponta", "curta e estreita", "C", "https://accessgudid.nlm.nih.gov/devices/10886982202512"), ("espessura", "2,8 mm", "A", None)]),
}
os.makedirs(R + "/fichas", exist_ok=True)
for i, (n, fam, cx, ms) in F.items():
    d = dict(id=i, nome_pt=n, familia_catalogo=fam, status="aprovado" if i != "afastador_hohmann_18" and i != "afastador_hohmann_8" else "em_aprovacao", aviso="Modelo didático genérico. Não usar para fabricação, planejamento ou implante.",
             medidas=[dict(medida=a, valor=b, status=S[c], **({"fonte": f, "leitura": "documento aberto e conferido" if any(k in f for k in ABERTAS) else "trecho de busca"} if f and c == "C" else {"observacao": f} if f else {})) for a, b, c, f in ms])
    if cx: d["caixa_mm"] = cx
    json.dump(d, open(f"{R}/fichas/{i}.json", "w", encoding="utf-8"), ensure_ascii=False, indent=1)
# ---- lote 01: uma ficha por tipo de parafuso (vale para todos os comprimentos)
CAN = "https://rch.org.au/uploadedFiles/Main/Content/ortho/Cannulated_Screws_3_0-4_0-4_5-6_5-7_3mm_Flyer.pdf"
LCG = "https://rch.org.au/uploadedFiles/Main/Content/ortho/LCP_Large_Fragment.pdf"
WHE, W65 = "https://www.wheelessonline.com/bones/screws/", "https://www.wheelessonline.com/bones/cancellous-bone-screws-4-5-and-6-5/"
M65 = "https://www.medicalexpo.com/prod/medimetal/product-69306-1061202.html"
ACU = "https://www.acumed.net/wp-content/uploads/2018/05/Acumed-Brochure-EN-Acutrak-2-SPF00-12-A.pdf"
AOC = "https://aocare.in/product/cortex-screws-%s/"
c = lambda n, v, f: (n, v, "C", f)
a = lambda n, v, o=None: (n, v, "A", o)
L1 = {
 "cortical_1p5": ("Parafuso cortical 1,5 mm", "parafuso_cortical_1p5_mm", [c(n, v, "https://shop.smartvetimplants.com/Implants/Screws/AO-Cortical/15-mm/AO-Cortical-15-mm-self-tapping-screw") for n, v in (("núcleo", "1,0 mm"), ("cabeça", "3,0 mm"), ("sextavado", "1,5 mm"), ("passo", "0,5 mm"))]),
 "cortical_2p0": ("Parafuso cortical 2,0 mm", "parafuso_cortical_2p0_mm", [c(n, v, "https://orthocare.in/product/cortex-screws-2-0mm/") for n, v in (("núcleo", "1,3 mm"), ("cabeça", "4,0 mm"), ("sextavado", "1,5 mm"))] + [a("passo", "0,6 mm")]),
 "cortical_2p4": ("Parafuso cortical 2,4 mm", "parafuso_cortical_2p4_mm", [a("núcleo", "1,7 mm"), a("cabeça", "4,0 mm"), a("sextavado", "2,0 mm"), a("passo", "0,8 mm")]),
 "cortical_2p7": ("Parafuso cortical 2,7 mm", "parafuso_cortical_2p7_mm", [c(n, v, AOC % "2-7mm") for n, v in (("núcleo", "1,9 mm"), ("cabeça", "5,0 mm"), ("sextavado", "2,5 mm"))] + [a("passo", "1,0 mm", "uma fonte fraca cita 1,25 mm")]),
 "cortical_4p5": ("Parafuso cortical 4,5 mm", "parafuso_cortical_4p5_mm", [c("núcleo", "3,0 mm", WHE), c("cabeça", "8,0 mm", AOC % "4-5mm"), c("sextavado", "3,5 mm", AOC % "4-5mm"), a("passo", "1,75 mm")]),
 "esponjoso_4p0_rp": ("Parafuso esponjoso 4,0 mm, rosca parcial", "parafuso_esponjoso_4p0_mm", [c("passo", "1,75 mm", "https://image-ppubs.uspto.gov/dirsearch-public/print/downloadPdf/5968047"), a("núcleo", "1,9 mm"), a("cabeça", "6,0 mm"), a("haste", "2,35 mm"), a("comprimento da rosca", "um terço, entre 5 e 16 mm")]),
 "esponjoso_4p0_rt": ("Parafuso esponjoso 4,0 mm, rosca total", "parafuso_esponjoso_4p0_mm", [c("passo", "1,75 mm", "https://image-ppubs.uspto.gov/dirsearch-public/print/downloadPdf/5968047"), a("núcleo", "1,9 mm"), a("cabeça", "6,0 mm")]),
 **{f"esponjoso_6p5_{k}": (f"Parafuso esponjoso 6,5 mm, {t}", "parafuso_esponjoso_6p5_mm", [c("núcleo", "3,0 mm", W65), c("haste", "4,5 mm", W65), c("cabeça", "8,0 mm", M65), c("passo", "2,75 mm", M65), c("sextavado", "3,5 mm", M65), c("rosca", t, LCG)]) for k, t in (("r16", "rosca 16 mm"), ("r32", "rosca 32 mm"), ("rt", "rosca total"))},
 "maleolar_4p5": ("Parafuso maleolar 4,5 mm", "parafuso_maleolar_4p5_mm", [c("núcleo", "3,0 mm", WHE), c("desenho", "haste lisa, rosca parcial de perfil cortical, ponta trefina", "https://www.wheelessonline.com/bones/malleolar-screw/"), c("cabeça", "8,0 mm", "https://www.tradeindia.com/products/malleolar-screws-c849661.html"), a("haste", "3,0 mm"), a("passo", "1,75 mm"), a("comprimento da rosca", "metade do parafuso")]),
 "bloqueado_2p7": ("Parafuso bloqueado 2,7 mm", "parafuso_bloqueado_2p4_2p7_mm", [a("núcleo", "2,1 mm"), a("cabeça", "3,5 mm"), a("passo", "0,8 mm")]),
 "bloqueado_5p0": ("Parafuso bloqueado 5,0 mm", "parafuso_bloqueado_5p0_mm", [c("núcleo", "4,4 mm", LCG), c("encaixe", "estrela T25", LCG), a("cabeça", "6,6 mm"), a("passo", "1,0 mm")]),
 "periprotetico_5p0": ("Parafuso bloqueado periprotético 5,0 mm", "parafuso_bloqueado_periprotetico", [a("ponta", "romba, sem canal de corte"), a("núcleo", "4,4 mm", "igual ao bloqueado 5,0")]),
 "canulado_4p0": ("Parafuso canulado 4,0 mm", "parafuso_canulado_3p0_3p5_4p0_mm", [c("haste", "2,6 mm", CAN), c("sextavado", "2,5 mm", CAN), c("fio guia", "1,25 mm", CAN), a("cabeça", "6,0 mm"), a("passo", "1,5 mm")]),
 "canulado_4p5": ("Parafuso canulado 4,5 mm", "parafuso_canulado_4p5_mm", [c("haste", "3,1 mm", CAN), c("sextavado", "3,5 mm", CAN), c("fio guia", "1,6 mm", CAN), a("cabeça", "6,5 mm"), a("passo", "1,6 mm")]),
 **{f"canulado_7p3_{k}": (f"Parafuso canulado 7,3 mm, {t}", "parafuso_canulado_6p5_7p0_7p3_mm", [c("haste", "4,8 mm", CAN), c("sextavado", "4,0 mm", CAN), c("fio guia", "2,8 mm", CAN), a("cabeça", "8,0 mm"), a("passo", "2,75 mm"), a("núcleo da rosca", "4,5 mm")]) for k, t in (("r16", "rosca 16 mm"), ("r32", "rosca 32 mm"))},
 "sem_cabeca_mini": ("Parafuso de compressão sem cabeça, mini", "parafuso_de_compressao_sem_cabeca", [c("ponta e cauda", "3,5 e 3,6 mm", ACU), c("fio guia", "1,14 mm (0,045 pol)", ACU), c("rosca", "passo continuamente variável", ACU), a("núcleo", "2,2 mm"), a("sextavado", "2,0 mm")]),
 "sem_cabeca_padrao": ("Parafuso de compressão sem cabeça, padrão", "parafuso_de_compressao_sem_cabeca", [c("ponta e cauda", "4,0 e 4,1 mm", ACU), c("fio guia", "1,37 mm (0,054 pol)", ACU), a("núcleo", "2,6 mm"), a("sextavado", "2,0 mm")]),
 "bloqueio_haste_5p0": ("Parafuso de bloqueio para haste 5,0 mm", "parafuso_de_bloqueio_para_haste", [a("núcleo", "4,3 mm"), a("cabeça", "7,6 mm"), a("encaixe", "estrela T25"), a("passo", "1,75 mm")]),
 "arruelas": ("Arruelas lisas 7, 10 e 13 mm e espiculada 13,5 mm", "arruela_lisa_e_espiculada", [c("externo x interno", "7,0 x 3,6; 10,0 x 4,6; 13,0 x 6,6 mm", CAN), a("espessura", "1,0 a 1,5 mm"), a("espiculada", "13,5 mm, 10 espículas")]),
}
import glob
pecas = [os.path.basename(p)[:-4] for p in glob.glob(R + "/../modelos/hi/*.glb")]
for i, (n, fam, ms) in L1.items():
    d = dict(id=i, lote=1, nome_pt=n, familia_catalogo=fam, status="em_aprovacao", aviso="Modelo didático genérico. Não usar para fabricação, planejamento ou implante.",
             pecas=sorted(p for p in pecas if p.startswith("arruela_" if i == "arruelas" else f"parafuso_{i}x")),
             medidas=[dict(medida=m, valor=v, status=S[k], **({"fonte": f, "leitura": "documento aberto e conferido" if any(x in f for x in ABERTAS) else "trecho de busca"} if k == "C" else {"observacao": f} if f else {})) for m, v, k, f in ms])
    json.dump(d, open(f"{R}/fichas/{i}.json", "w", encoding="utf-8"), ensure_ascii=False, indent=1)
ms = [m for v in F.values() for m in v[3]] + [m for v in L1.values() for m in v[2]]; print(len(ms), {k: sum(m[2] == k for m in ms) for k in S})
