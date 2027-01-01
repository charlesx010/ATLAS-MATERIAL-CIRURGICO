"""Fichas técnicas das peças-piloto. C = confirmada (com fonte), A = a confirmar, D = decisão de desenho."""
import json, os
R = os.path.dirname(os.path.abspath(__file__))
# documentos abertos e lidos nesta fase (os demais links vieram de trecho de busca)
ABERTAS = ("rch.org.au", "faculty.washington.edu", "wheelessonline.com", "unicat.msf.org", "acumed.net", "lcp-distal-ulna-plate-20", "2009/lcp-wrist-fusion-plate", "2009/lcp-superior-anterior-clavicle-35", "2010/35-mm-lcp-superior-clavicle", "Evolve-Proline-operative-technique", "ALPSHandFractureSurgTech1", "VAX_ST_59")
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
    d = dict(id=i, nome_pt=n, familia_catalogo=fam, status="aprovado", aviso="Modelo didático genérico. Não usar para fabricação, planejamento ou implante.",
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
# ---- lote 02: fios, cerclagem, hastes elásticas, grampos, botão e dois parafusos
AOT = "https://www.aofoundation.org/approved/approvedsolutionsfolder/2004/elastic-nail-in-titanium-ten-and-steel-sten"
CAB, MSK, MSS = "https://www.rch.org.au/uploadedFiles/Main/Content/ortho/Orthopeadic_Cable_System.pdf", "https://unicat.msf.org/cat/product/14337", "https://unicat.msf.org/cat/product/14135"
DYN, XP = "https://www.arthrex.com/resources/LS1-00071-EN/dynanite-product-technique-and-highlights", "https://www.arthrex.com/resources/LT1-00082-EN/syndesmosis-tightrope-xp-implant-system"
ABS, ZIP = "https://arthrex.com/es/recursos/DOC1-001278-en-US/tightrope-ii-attachable-button-system-abs", "https://www.zimmerbiomet.com/anz/medical-professionals/foot-and-ankle/product/ziptight-fixation-system.html"
OLI = "https://revmedconnect.com/device/medicalplastic-srl/102107/28033201841765"
VAF = "https://www.jnjmedtech.com/system/files/pdf/Inventory%20Control%20Form%20-%20Variable%20Angle%20LCP%C2%AE%20Medial%20Column%20Fusion%20Plating%20System%20%283.5%20mm%29.pdf"
k = lambda n, v, o: (n, v, "D", o)
L2 = {
 "angulo_variavel_3p5": ("Parafuso bloqueado de ângulo variável 3,5 mm", "parafuso_bloqueado_de_angulo_variavel", "parafuso_angulo_variavel", [c("diâmetro e comprimentos", "3,5 mm; série de 12 a 50 mm", VAF), c("encaixe", "estrela T15", VAF), a("núcleo", "2,9 mm"), a("cabeça", "5,0 mm, esférica e roscada"), a("passo", "0,8 mm"), k("cor", "magenta", "para diferenciar do bloqueado de ângulo fixo")]),
 "epifisiolise_6p5": ("Parafuso canulado de epifisiólise 6,5 mm", "parafuso_pino_pediatrico_de_epifisiolise", "parafuso_epifisiolise", [a("rosca", "16 e 32 mm"), a("haste", "4,5 mm"), a("fio guia", "2,8 mm"), a("cabeça", "8,0 mm"), a("sextavado", "5,0 mm"), a("passo", "2,5 mm")]),
 "fio_kirschner": ("Fio de Kirschner 1,0, 1,6, 2,0 e 2,5 mm", "fio_de_kirschner", "fio_kirschner", [c("fio 2,5", "230 mm, ponta trocarte", MSK), a("fios 1,0, 1,6 e 2,0", "150 mm"), a("ângulo da ponta", "cerca de 17 graus por face")]),
 "fio_guia_rosqueado": ("Fio guia rosqueado 1,25, 1,6 e 2,8 mm", "fio_guia_rosqueado", "fio_guia", [c("diâmetros", "1,25, 1,6 e 2,8 mm", CAN), a("comprimentos", "150 e 300 mm"), a("rosca da ponta", "8, 10 e 16 mm")]),
 "fio_oliva": ("Fio com oliva 1,8 x 400 mm", "fio_com_oliva", "fio_oliva", [c("diâmetro e comprimento", "1,8 x 400 mm", OLI), a("oliva", "4,5 mm"), a("posição da oliva", "170 mm da ponta")]),
 "pino_steinmann": ("Pino de Steinmann 3, 4 e 5 mm", "pino_de_steinmann", "pino_steinmann", [c("pino 4,0", "210 mm, ponta trocarte", MSS), a("pinos 3,0 e 5,0", "230 e 200 mm")]),
 "haste_elastica": ("Haste elástica de titânio 2,0, 3,0 e 4,0 mm", "haste_elastica_ten", "haste_elastica", [c("diâmetros", "1,5 a 4,0 mm, de 0,5 em 0,5", AOT), c("comprimento", "440 mm (a de 1,5 tem 300 mm)", AOT), a("ponta", "curva de 32 graus, achatada")]),
 "cerclagem": ("Fio de cerclagem 1,25 mm em laço", "fio_de_cerclagem", "cerclagem", [a("diâmetro", "1,25 mm"), k("laço", "32 mm internos, 5 voltas de torção", "exemplo; muda por parâmetro")]),
 "cabo_cerclagem": ("Cabo de cerclagem 1,7 mm com trava", "cabo_de_cerclagem_com_trava", "cabo_cerclagem", [c("diâmetro", "1,7 mm (existe também 1,0)", CAB), c("trama", "8 feixes de 7 fios em volta de um central de 19", CAB), c("material do cabo", "liga de cromo-cobalto", CAB), a("trava", "9,5 x 5,3 x 3,6 mm"), k("laço", "34 mm internos", "exemplo; muda por parâmetro")]),
 "grampo": ("Grampo de osteossíntese: nitinol 15 x 12 e 20 x 20, aço 18 x 15", "grampo_de_osteossintese", "grampo", [c("ponte x perna", "15 x 12, 18 x 15 e 20 x 20 mm (série em nitinol)", DYN), a("seção", "1,5 x 1,9 a 1,8 x 2,2 mm", "uma linha pequena cita 1,5 x 1,2 mm"), a("convergência das pernas", "7 graus por perna no nitinol")]),
 "botao_sindesmose": ("Botão de sindesmose com fio", "botao_de_sindesmose_com_fio", "botao", [c("desenho", "botão medial oblongo e lateral redondo", XP), c("altura", "15 mm acima da articulação", XP), c("botão redondo", "6,35 mm em um sistema; modelo com 6,5", ZIP), c("botão oblongo", "3,4 x 13 mm em sistema para LCA", ABS), a("espessura", "1,5 mm"), a("cordão", "0,84 mm"), k("vão", "56 mm", "medido na tíbia e na fíbula do atlas")]),
 "banda_tensao_patela": ("Banda de tensão da patela montada", "banda_de_tensao_montada", "banda_tensao", [a("fios de Kirschner", "1,6 mm"), a("cerclagem", "1,25 mm em oito"), k("caminho dos fios", "14 mm entre fios, cerclagem rente ao osso", "medido na patela do atlas")]),
}
import glob
pecas = [os.path.basename(p)[:-4] for p in glob.glob(R + "/../modelos/hi/*.glb")]
for i, (n, fam, ms) in L1.items():
    d = dict(id=i, lote=1, nome_pt=n, familia_catalogo=fam, status="aprovado", aviso="Modelo didático genérico. Não usar para fabricação, planejamento ou implante.",
             pecas=sorted(p for p in pecas if p.startswith("arruela_" if i == "arruelas" else f"parafuso_{i}x")),
             medidas=[dict(medida=m, valor=v, status=S[k], **({"fonte": f, "leitura": "documento aberto e conferido" if any(x in f for x in ABERTAS) else "trecho de busca"} if k == "C" else {"observacao": f} if f else {})) for m, v, k, f in ms])
    json.dump(d, open(f"{R}/fichas/{i}.json", "w", encoding="utf-8"), ensure_ascii=False, indent=1)
# ---- lote 03: placas retas gerais
LCS = LCP
TUB, REC, DC35 = "https://www.wheelessonline.com/orthopaedics/one-third-tubular-plates/", "https://www.wheelessonline.com/bones/humerus/reconstruction-plates-3-5-mm/", "https://www.wheelessonline.com/bones/humerus/dynamic-compression-plates-dcp-3-5-mm/"
LC45, LC35, MIN = "https://www.wheelessonline.com/orthopaedics/lc-dcp-4-5-mm-in-pure-titanium/", DC35, "https://www.arthrex.com/foot-ankle/mini-fragment-system-20-24-27"
L3 = {
 "terco_tubo": ("Placa um terço de tubo 3,5 mm", "placa_um_terco_de_tubo", "placa_terco_tubo", [c("espessura e largura", "1 e 9 mm", TUB), c("série convencional", "2 a 12 furos, 25 a 145 mm (12 mm por furo)", TUB), c("bloqueada com 7 furos", "81 mm, com colar", LCS), a("raio da curva", "5,5 mm por fora")]),
 "dcp_3p5": ("Placa de compressão dinâmica (DCP) 3,5 mm", "placa_dcp_3p5_mm", "placa_dcp_3p5", [c("largura e espessura", "10 e 3,0 mm", DC35), c("espaço entre furos", "12 mm; 16 mm no centro", DC35), c("comprimento", "73 mm com 6 furos e 97 mm com 8 (série de 2 a 12 furos, 25 a 145 mm)", DC35)]),
 "baixo_contato_3p5": ("Placa de baixo contato 3,5 mm", "placa_de_baixo_contato_3p5_mm", "placa_baixo_contato", [c("largura e espessura", "11 e 4,0 mm", LC35), c("espaço entre furos", "13 mm", LC35), c("comprimento com 8 furos", "103 mm (série de 4 a 12 furos, 51 a 155 mm)", LC35)]),
 "reconstrucao_3p5": ("Placa de reconstrução 3,5 mm, reta e curva", "placa_de_reconstrucao_3p5_mm", "placa_reconstrucao", [c("largura e espessura", "10 e 2,8 mm", REC), c("espaço entre furos", "12 mm na reta", REC), c("curva bloqueada com 10 furos", "129 mm", LCS), a("raio da curva", "98 mm"), a("entalhe", "2 mm de cada lado")]),
 "bloqueada_4p5_estreita": ("Placa reta bloqueada 4,5 mm estreita", "placa_reta_bloqueada_4p5_mm_estreita", "placa_bloqueada_4p5_estreita", [c("comprimento com 8 furos", "152 mm", LCG), c("espaço entre furos", "18 mm", LCG), c("largura e espessura", "13,5 e 4,6 mm, lidas na placa de baixo contato equivalente", LC45)]),
 "bloqueada_4p5_larga": ("Placa reta bloqueada 4,5 mm larga", "placa_reta_bloqueada_4p5_mm_larga", "placa_bloqueada_4p5_larga", [c("comprimentos", "188 mm com 10 furos; 260 mm com 14", LCG), c("espaço entre furos", "18 mm, alternados", LC45), c("largura e espessura", "17,5 e 6 mm, lidas na placa de baixo contato equivalente", LC45), a("desvio lateral dos furos", "2,6 mm")]),
 "onda_4p5": ("Placa em onda 4,5 mm, 12 furos", "placa_onda_e_placa_ponte", "placa_onda", [c("comprimento antes de dobrar", "224 mm", LCG), a("altura da onda", "8 mm"), k("placa-ponte", "montagem com a placa larga de 14 furos no fêmur", "parafusos só nas pontas")]),
 "mini": ("Placas de minifragmentos 1,5 e 2,0 mm", "placa_de_minifragmentos_1p5_2p0_mm", "placa_mini", [c("espessura da 2,0", "1,2 mm", MIN), a("espessura da 1,5", "0,8 mm"), a("espaço entre furos", "5,0 e 6,5 mm"), a("largura", "4,3 e 5,5 mm"), a("pino da condilar", "1,9 x 13 mm")]),
}
# ---- lote 04: rádio distal e punho
RAD, SPN = "https://www.rch.org.au/uploadedFiles/Main/Content/ortho/LCP_Distal_Radius_System_2_4_Flyer.pdf", "https://www.acumed.net/wp-content/uploads/2023/09/Acumed-Surgical-Technique-EN-Acu-Loc-2-Wrist-Spanning-Plate-HNW10-05-J.pdf"
AOU, AOF, USO = "https://www.aofoundation.org/approved/approvedsolutionsfolder/2009/lcp-distal-ulna-plate-20", "https://www.aofoundation.org/approved/ApprovedSolutionsFolder/2009/lcp-wrist-fusion-plate", "https://doi.org/10.1055/s-0034-1375965"
BUS = "valor visto só em resumo de busca; falta abrir o documento"
mold = k("contorno", "moldado ao osso do atlas", "ajuste por cálculo, sem penetrar")
L4 = {
 "volar_radio": ("Placa volar de rádio distal: 5 e 4 furos na cabeça, curta e longa", "placa_volar_de_radio_distal", "placa_volar_radio", [c("furos", "cabeça com 4 ou 5; haste com 3, 5, 8, 10 ou 12", RAD), c("parafusos", "2,4 e 2,7 mm", RAD), a("largura da cabeça", "25 mm com 5 furos; 20 mm com 4"), a("comprimento", "49 mm curta; 92 mm longa"), a("espessura", "2,0 mm"), mold]),
 "dorsal_radio": ("Placas dorsais de rádio distal: L, T e reta (coluna radial)", "placa_dorsal_de_radio_distal", "placa_dorsal_radio", [c("furos", "L com 3 na cabeça e 4 na haste; T com 3 e 3; reta com 6", RAD), c("uso", "duas placas pequenas, técnica dorsal dupla", RAD), a("espessura", "1,5 mm"), a("largura", "5,8 mm"), a("espaço entre furos da haste", "8 mm"), mold]),
 "ponte_punho": ("Placa-ponte de punho 171 e 188 mm", "placa_ponte_de_punho", "placa_ponte_punho", [c("comprimentos", "171 e 188 mm", SPN), c("posição", "100 mm no rádio; 71 ou 88 mm além da borda", SPN), c("dobra", "6 graus, dorsal", SPN), c("parafusos", "2,7 mm no metacarpo e 3,5 mm no rádio", SPN), c("furos extras", "grupo de três no rádio distal", SPN), a("espessura", "3,2 mm"), a("largura", "7,6 a 10,8 mm")]),
 "ulna_distal": ("Placa de ulna distal com ganchos", "placa_de_ulna_distal", "placa_ulna_distal", [c("espessura", "1,3 mm", AOU), c("desenho", "ganchos pontiagudos para o estiloide; bloqueados 2,0 na cabeça", AOU), a("comprimento e largura", "46 x 5 mm", BUS), a("furos", "3 distais e 4 combinados na haste", BUS), mold]),
 "encurtamento_ulna": ("Placa de encurtamento da ulna", "placa_de_encurtamento_da_ulna", "placa_encurtamento", [c("sistema", "placa bloqueada própria, 6 furos", USO), a("comprimento e largura", "62 x 9 mm, 6 furos", BUS), a("espessura", "3,0 mm"), a("parafusos", "2,7 mm")]),
 "artrodese_punho": ("Placa de artrodese de punho: padrão, curta e reta", "placa_de_artrodese_de_punho", "placa_artrodese_punho", [c("modelos", "curva padrão, curva curta e reta", AOF), c("parafusos", "2,7 mm no metacarpo e 3,5 mm no rádio", AOF), a("comprimentos", "117,5 mm padrão e reta; 94 mm curta", BUS), a("espessura", "3,5 mm"), k("contorno", "curvas moldadas ao punho do atlas em 10 graus de extensão", "a reta continua plana"), a("largura", "7,4 a 10,6 mm")]),
 "bloqueado_2p0": ("Parafuso bloqueado 2,0 mm", "parafuso_bloqueado_2p0_mm", "parafuso_bloqueado_2p0", [a("núcleo", "1,5 mm"), a("cabeça", "2,75 mm"), a("passo", "0,5 mm")]),
 "bloqueado_2p4": ("Parafuso bloqueado 2,4 mm", "parafuso_bloqueado_2p4_2p7_mm", "parafuso_bloqueado_2p4", [c("comprimentos", "6 a 30 mm", RAD), a("núcleo", "1,8 mm"), a("cabeça", "3,5 mm"), a("passo", "0,6 mm"), k("cor", "dourado", "para diferenciar do 2,7, azul")]),
}
# ---- lote 05: clavícula e ombro
CSA, CSU = "https://www.aofoundation.org/approved/approvedsolutionsfolder/2009/lcp-superior-anterior-clavicle-35", "https://www.aofoundation.org/approved/approvedsolutionsfolder/2010/35-mm-lcp-superior-clavicle"
GAN, GAC, ESC = "https://www.rch.org.au/uploadedFiles/Main/Content/ortho/LCP_Clavicle_Hook_Plate.pdf", "https://www.acumed.net/wp-content/uploads/2021/07/Acumed-EN-Clavicle-Hook-Plating-System-Surgical-Technique-SHD10-10-A.pdf", "https://www.acumed.net/wp-content/uploads/2017/12/Scapula-Plating-System-Brochure.pdf"
L5 = {
 "clavicula_superior": ("Placa superior de clavícula: 6, 7 e 8 furos", "placa_superior_de_clavicula", "placa_clavicula_superior", [c("furos", "6, 7 ou 8, direita e esquerda", CSU), c("parafusos", "3,5 mm", CSU), c("desenho", "curva lateral, entalhes entre furos e furo para fio de Kirschner", CSU), a("comprimento", "85, 98 e 111 mm"), a("largura e espessura", "10,8 e 3,3 mm"), mold]),
 "clavicula_lateral": ("Placa anterossuperior de clavícula com extensão lateral: 3 e 5 furos", "placa_anterossuperior_de_clavicula_com_extensao_lateral", "placa_clavicula_lateral", [c("furos da haste", "3 a 8 com extensão lateral", CSA), c("parafusos", "bloqueados 2,7 na extensão e 3,5 na haste", CSA), a("furos da extensão", "6"), a("largura da extensão", "16,3 mm"), a("espessura", "3,0 mm"), mold]),
 "clavicula_gancho": ("Placa-gancho de clavícula: ganchos de 12, 15 e 18 mm", "placa_gancho_de_clavicula", "placa_gancho_clavicula", [c("altura do gancho", "12, 15 e 18 mm", GAN), c("furos", "4 a 7, direita e esquerda; modelo com 5", GAN), c("comprimento com 5 furos", "69 mm em outro sistema", GAC), c("largura e espessura", "11,2 e 3,4 mm em outro sistema", GAC), a("avanço do gancho sob o acrômio", "18 mm"), a("diâmetro do gancho", "3,8 mm"), mold]),
 "escapula": ("Placas de escápula: borda lateral, borda medial, acrômio e glenoide", "placa_de_escapula_e_glenoide", "placa_escapula", [c("furos", "borda lateral 10; borda medial 9 ou 13; acrômio 6 ou 7; glenoide 4", ESC), c("parafusos", "3,5 mm recomendados; 2,7 e 4,0 opcionais", ESC), k("parafusos no modelo", "2,7 mm", "a borda da escápula do atlas é fina"), a("espessura", "2,4 mm"), a("largura", "8,8 mm"), a("espaço entre furos", "9,0 mm na lateral; 9,5 mm na medial"), mold]),
 "tuberculo_maior": ("Placa curta de tubérculo maior", "placa_de_tuberculo_maior", "placa_tuberculo", [a("existência", "placa de apoio para tubérculo maior, parafusos 4,0 proximais e 3,5 distais", BUS), k("desenho", "5 furos na cabeça, 2 na haste e 6 de sutura", "desenho próprio"), a("comprimento e largura", "54 x 27 mm"), a("espessura", "2,4 mm"), mold]),
}
# ---- lote 06: cotovelo
UMD, ELB, RHP, EVO = "https://www.rch.org.au/uploadedFiles/Main/Content/ortho/LCP_Distal_Humerus_Plates_Flyer.pdf", "https://www.acumed.net/wp-content/uploads/2023/09/Acumed-Surgical-Technique-EN-Elbow-Plating-System-ELB00-05-P.pdf", "https://www.rch.org.au/uploadedFiles/Main/Content/ortho/2_4_Radial_Head_Plate.pdf", "https://www.stryker.com/content/dam/stryker/trauma-and-extremeties/products/evolve-radial-head-systems/downloads/Evolve-Proline-operative-technique.pdf"
L6 = {
 "umero_distal_medial": ("Placa medial de úmero distal: 3, 5 e 7 furos", "placa_medial_de_umero_distal", "placa_umero_distal_medial", [c("furos", "3, 5 e 7 na haste, direita e esquerda", UMD), c("parafusos", "bloqueados 2,7 distais, até 60 mm, e 3,5 na haste", UMD), a("comprimento", "64, 90 e 116 mm"), a("espessura", "2,8 mm"), a("largura", "10,4 mm na haste"), mold]),
 "umero_distal_posterolateral": ("Placa posterolateral de úmero distal: 3, 5 e 7 furos, e com apoio lateral", "placa_posterolateral_de_umero_distal", "placa_umero_distal_posterolateral", [c("furos", "3, 5 e 7 na haste, com e sem apoio", UMD), c("parafusos", "bloqueados 2,7 distais e 3,5 na haste", UMD), c("comprimento com 5 furos", "78 mm em outro sistema; modelo com 95", ELB), a("furos distais", "5; com apoio, mais 2 na aba"), a("espessura", "2,6 mm"), mold]),
 "umero_distal_extra_articular": ("Placa extra-articular de úmero distal: 7 furos", "placa_extra_articular_de_umero_distal", "placa_umero_distal_extra", [a("furos", "7 na haste e 4 distais"), a("parafusos", "3,5 mm; dois 2,7 distais"), a("comprimento", "122 mm"), a("espessura e largura", "3,6 e 11,2 mm"), mold]),
 "olecrano": ("Placa de olécrano: 3 e 5 furos", "placa_de_olecrano", "placa_olecrano", [c("comprimentos", "65 mm com 3 furos; 90 mm com 5", ELB), c("desenho", "direita e esquerda, furos para fio de Kirschner", ELB), a("parafusos", "bloqueados 2,7 proximais e 3,5 na haste"), a("espessura", "2,6 mm"), mold]),
 "coronoide": ("Placa de coronoide", "placa_de_coronoide", "placa_coronoide", [c("desenho", "apoio anteromedial, furo desviado para o tubérculo sublime, direita e esquerda", ELB), a("furos", "5"), a("parafusos", "bloqueados 2,4 mm"), a("espessura", "1,6 mm"), a("comprimento e largura", "27 x 19 mm"), mold]),
 "placa_cabeca_radio": ("Placas de cabeça do rádio: colo com 2 furos e borda com 3", "placa_de_cabeca_e_colo_do_radio", "placa_cabeca_radio", [c("modelos", "colo e borda, haste com 2, 3 ou 4 furos combinados", RHP), c("parafusos", "bloqueados 2,4 mm", RHP), c("posição", "zona segura de 105 graus", RHP), a("furos da cabeça", "3 no colo e 5 na borda"), a("espessura", "1,6 mm"), a("largura da cabeça", "16 mm"), mold]),
 "protese_cabeca_radio": ("Prótese de cabeça do rádio modular: 20, 22 e 24 mm", "protese_de_cabeca_do_radio", "protese_cabeca_radio", [c("diâmetros da cabeça", "18 a 28 mm; modelos 20, 22 e 24", EVO), c("haste", "4,5 a 9,5 mm; modelo 6,5", EVO), a("altura da cabeça", "9,0 a 10,0 mm"), a("colar", "2 mm"), a("profundidade da concavidade", "1,7 mm"), k("tamanho na montagem", "22 mm", "a cabeça do rádio do atlas mede 23,3 mm")]),
}
# ---- lote 07: metacarpo e falange
ALP, VXH = "https://www.zimmerbiomet.com/content/dam/zb-corporate/en/education-resources/surgical-techniques/specialties/trauma/alps-hand-facture-system/ALPSHandFractureSurgTech1.pdf", "https://www.stryker.com/content/dam/stryker/trauma-and-extremeties/products/variaxhand/resources/VAX_ST_59.pdf"
L7 = {
 "metacarpo": ("Placas de metacarpo 2,0 mm: reta (4 e 6 furos), colo, rotação, grade e base do polegar", "placas_de_metacarpo_e_falange", "placa_metacarpo", [c("tipos", "T, grade (3D), rotação e quinto metacarpo", VXH), c("fenda da placa de rotação", "fenda horizontal para corrigir a rotação antes de travar", VXH), a("parafusos", "bloqueados 2,0 mm; cortical 2,0 na fenda"), a("espessura", "1,3 mm"), a("espaço entre furos", "6,5 mm; 6,8 na grade"), a("largura", "5,5 mm"), a("comprimentos", "25 a 38 mm"), mold]),
 "falange": ("Placas de falange 1,5 mm: reta (4 e 6 furos), T, T pequena, Y, Z, condilar e gancho", "placas_de_metacarpo_e_falange", "placa_falange", [c("espessura", "1,1 mm", ALP), c("largura da reta", "4,3 mm", ALP), c("parafusos", "1,5 mm, de 8 a 24 mm; modelo de 7 a 15", ALP), c("tipos reta, T, Y e T pequena", "a T pequena é para a falange média", ALP), c("tipo Z", "placa em Z", VXH), a("espaço entre furos", "5,0 mm; 4,6 na Z"), a("comprimentos", "17 a 29 mm; no manual a placa é maior e se corta"), a("pino da condilar", "1,4 x 7 mm"), a("ganchos", "duas pontas de 0,8 mm"), mold]),
}
L23 = {**{i: (2, "aprovado", *v) for i, v in L2.items()}, **{i: (3, "aprovado", *v) for i, v in L3.items()}, **{i: (4, "aprovado", *v) for i, v in L4.items()}, **{i: (5, "aprovado", *v) for i, v in L5.items()}, **{i: (6, "aprovado", *v) for i, v in L6.items()}, **{i: (7, "em_aprovacao", *v) for i, v in L7.items()}}
for i, (lote, st, n, fam, pre, ms) in L23.items():
    d = dict(id=i, lote=lote, nome_pt=n, familia_catalogo=fam, status=st, aviso="Modelo didático genérico. Não usar para fabricação, planejamento ou implante.", pecas=sorted(p for p in pecas if p.startswith(pre)),
             medidas=[dict(medida=m, valor=v, status=S[s], **({"fonte": f, "leitura": "documento aberto e conferido" if any(x in f for x in ABERTAS) else "trecho de busca"} if s == "C" else {"observacao": f} if f else {})) for m, v, s, f in ms])
    json.dump(d, open(f"{R}/fichas/{i}.json", "w", encoding="utf-8"), ensure_ascii=False, indent=1)
ms = [m for v in L23.values() for m in v[5]] + [m for v in F.values() for m in v[3]] + [m for v in L1.values() for m in v[2]]; print(len(ms), {k: sum(m[2] == k for m in ms) for k in S})
