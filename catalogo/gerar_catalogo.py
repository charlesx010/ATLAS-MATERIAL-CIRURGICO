"""Fonte do catálogo mestre. Edite as linhas e rode: python catalogo/gerar_catalogo.py
Linha: Nome | inglês | região | variantes | materiais | complexidade (A simples, B média, C alta)"""
import csv, os, re, unicodedata
BLOCOS = [
("trauma", "parafusos", 2, """
Parafuso cortical 1,5 mm|1.5 mm cortical screw|mão e pé|6-24 mm|aço, titânio|A
Parafuso cortical 2,0 mm|2.0 mm cortical screw|mão e pé|6-38 mm|aço, titânio|A
Parafuso cortical 2,4 mm|2.4 mm cortical screw|punho, mão|6-40 mm|aço, titânio|A
Parafuso cortical 2,7 mm|2.7 mm cortical screw|punho, pé, tornozelo|10-60 mm|aço, titânio|A
Parafuso cortical 3,5 mm|3.5 mm cortical screw|geral|10-110 mm|aço, titânio|A
Parafuso cortical 4,5 mm|4.5 mm cortical screw|fêmur, tíbia, úmero|14-140 mm|aço, titânio|A
Parafuso esponjoso 4,0 mm|4.0 mm cancellous screw|metáfises pequenas|10-60 mm, rosca parcial e total|aço, titânio|A
Parafuso esponjoso 6,5 mm|6.5 mm cancellous screw|metáfises grandes, pelve|30-120 mm, rosca 16, 32 e total|aço, titânio|A
Parafuso maleolar 4,5 mm|4.5 mm malleolar screw|tornozelo|25-70 mm|aço|A
Parafuso bloqueado 2,0 mm|2.0 mm locking screw|ulna distal, mão|6-30 mm|aço, titânio|A
Parafuso bloqueado 2,4/2,7 mm|2.4/2.7 mm locking screw|punho, pé|8-60 mm|aço, titânio|A
Parafuso bloqueado 3,5 mm|3.5 mm locking screw|geral|10-95 mm|aço, titânio|A
Parafuso bloqueado 5,0 mm|5.0 mm locking screw|fêmur, tíbia|14-120 mm|aço, titânio|A
Parafuso bloqueado de ângulo variável|variable-angle locking screw|periarticular|2,4 / 2,7 / 3,5 / 5,0 mm|aço, titânio|B
Parafuso bloqueado periprotético|periprosthetic locking screw|fêmur|8-18 mm, ponta romba|aço, titânio|A
Parafuso canulado 3,0/3,5/4,0 mm|small cannulated screw|escafoide, maléolo, pé|10-70 mm|aço, titânio|A
Parafuso canulado 4,5 mm|4.5 mm cannulated screw|tornozelo, tálus|20-80 mm|aço, titânio|A
Parafuso canulado 6,5/7,0/7,3 mm|large cannulated screw|colo do fêmur, sacroilíaca|40-150 mm, rosca 16, 32 e total|aço, titânio|A
Parafuso de compressão sem cabeça|headless compression screw|escafoide, falanges, cabeça do rádio|2,0-7,5 mm|titânio|B
Parafuso de bloqueio para haste|interlocking bolt|fêmur, tíbia, úmero|4,0 / 5,0 / 6,0 mm|titânio|A
Arruela lisa e espiculada|plain and spiked washer|geral|7 / 13 / 16 mm|aço, titânio|A
Parafuso-pino pediátrico de epifisiólise|SCFE screw|quadril pediátrico|rosca 16 e 32 mm|aço, titânio|A
"""),
("trauma", "fios_e_cerclagem", 2, """
Fio de Kirschner|Kirschner wire|geral|0,8-3,0 mm; 150 e 310 mm; liso e rosqueado|aço|A
Fio guia rosqueado|threaded guide wire|geral|1,1-3,2 mm|aço|A
Fio com oliva|olive wire|fixador circular|1,5 e 1,8 mm|aço|A
Pino de Steinmann|Steinmann pin|tração, fêmur|3,0-5,0 mm|aço|A
Fio de cerclagem|cerclage wire|patela, olécrano, fêmur|0,8-1,5 mm|aço|B
Cabo de cerclagem com trava|cerclage cable with crimp|fêmur periprotético|1,0 e 1,7 mm|cromo-cobalto, aço|B
Banda de tensão montada|tension band construct|patela, olécrano|K + cerclagem em oito|aço|B
Botão de sindesmose com fio|suture button for syndesmosis|tornozelo|1 e 2 botões|titânio, polietileno|B
Haste elástica (TEN)|elastic stable intramedullary nail|pediatria|1,5-4,0 mm|titânio|A
Grampo de osteossíntese|bone staple|pé, joelho pediátrico|8-25 mm, inclui nitinol|aço, nitinol|A
"""),
("trauma", "placas_retas", 3, """
Placa de minifragmentos 1,5/2,0 mm|mini-fragment plate|mão, pé|reta, T, L, Y, condilar|aço, titânio|B
Placa um terço de tubo|one-third tubular plate|fíbula, ulna|3-12 furos, convencional e bloqueada|aço, titânio|A
Placa DCP 3,5 mm|3.5 mm dynamic compression plate|antebraço|4-12 furos|aço|A
Placa de baixo contato 3,5 mm|3.5 mm limited-contact plate|antebraço, clavícula|4-14 furos|aço, titânio|B
Placa reta bloqueada 3,5 mm|3.5 mm locking compression plate|antebraço, úmero|4-16 furos|aço, titânio|B
Placa reta bloqueada 4,5 mm estreita|narrow 4.5 mm locking plate|tíbia, úmero|4-16 furos|aço, titânio|B
Placa reta bloqueada 4,5 mm larga|broad 4.5 mm locking plate|fêmur|6-18 furos|aço, titânio|B
Placa de reconstrução 3,5 mm|3.5 mm reconstruction plate|pelve, clavícula|4-20 furos, reta e curva|aço, titânio|B
Placa-onda e placa-ponte|wave and bridge plate|fêmur|configurações de montagem|aço|B
"""),
("trauma", "placas_membro_superior", 3, """
Placa superior de clavícula|superior clavicle plate|clavícula|6-8 furos, D/E|aço, titânio|B
Placa anterossuperior de clavícula com extensão lateral|lateral clavicle plate|clavícula|3-8 furos, D/E|aço, titânio|B
Placa gancho de clavícula|clavicle hook plate|acromioclavicular|ganchos 12-18 mm, D/E|aço, titânio|B
Placa de escápula e glenoide|scapula plate|escápula|borda lateral, espinha|aço, titânio|B
Placa bloqueada de úmero proximal|proximal humerus locking plate|úmero proximal|3 e 5 furos, longa|aço, titânio|C
Placa de tubérculo maior|greater tuberosity plate|úmero proximal|curta|titânio|B
Placa extra-articular de úmero distal|extra-articular distal humerus plate|úmero distal|4-10 furos, D/E|aço, titânio|B
Placa medial de úmero distal|medial distal humerus plate|úmero distal|3-9 furos|aço, titânio|B
Placa posterolateral de úmero distal|posterolateral distal humerus plate|úmero distal|3-9 furos, com apoio lateral|aço, titânio|B
Placa de olécrano|olecranon plate|ulna proximal|2-12 furos, D/E|aço, titânio|B
Placa de coronoide|coronoid plate|ulna proximal|D/E|titânio|B
Placa de cabeça e colo do rádio|radial head and neck plate|rádio proximal|T, L, borda|aço, titânio|B
Placa volar de rádio distal|volar distal radius plate|rádio distal|estreita, larga, longa, D/E|titânio, aço|C
Placa dorsal de rádio distal|dorsal distal radius plate|rádio distal|L, T, coluna radial|titânio, aço|B
Placa ponte de punho|wrist spanning plate|punho|180 mm|aço, titânio|B
Placa de ulna distal|distal ulna hook plate|ulna distal|gancho|titânio, aço|B
Placa de encurtamento da ulna|ulnar shortening plate|ulna|6 e 8 furos|aço, titânio|B
Placa de artrodese de punho|wrist fusion plate|punho|curva curta, padrão, reta|aço, titânio|B
Placas de metacarpo e falange|metacarpal and phalangeal plates|mão|reta, T, Y, lateral|titânio, aço|B
"""),
("trauma", "placas_pelve_membro_inferior", 4, """
Placa de sínfise púbica|symphyseal plate|pelve|4-6 furos|aço|B
Placa pré-curvada de pelve e acetábulo|pelvic brim plate|acetábulo|infrapectínea, suprapectínea|aço|C
Placa mola de parede posterior|spring plate|acetábulo|2-3 furos|aço|A
Placa anterior de sacroilíaca|anterior sacroiliac plate|articulação sacroilíaca|5 furos|aço|B
Parafuso deslizante do quadril (DHS)|sliding hip screw|fêmur proximal|130-150 graus, 2-12 furos|aço|B
Placa estabilizadora trocantérica|trochanter stabilising plate|fêmur proximal|acoplável ao DHS|aço|B
Parafuso condilar dinâmico (DCS)|dynamic condylar screw|fêmur proximal e distal|95 graus, 5-22 furos|aço|B
Placa-lâmina angulada|angled blade plate|fêmur|95, 110, 130 graus|aço|B
Sistema de colo femoral com placa curta|femoral neck system|colo do fêmur|1 e 2 furos|titânio|B
Placa bloqueada de fêmur proximal|proximal femur locking plate|fêmur proximal|4-16 furos, com gancho|aço, titânio|B
Placa bloqueada lateral de fêmur distal|lateral distal femur locking plate|fêmur distal|5-15 furos, D/E|aço, titânio|C
Placa medial de fêmur distal|medial distal femur plate|fêmur distal|D/E|aço, titânio|B
Placa de osteotomia femoral distal|distal femoral osteotomy plate|fêmur distal|medial e lateral|aço, titânio|B
Placa de patela|patella plate|patela|estrela, periférica|titânio|B
Placa lateral de platô tibial 3,5 mm|3.5 mm lateral proximal tibia plate|tíbia proximal|4-16 furos, D/E|aço, titânio|C
Placa lateral de tíbia proximal 4,5/5,0 mm|large fragment proximal tibia plate|tíbia proximal|5-13 furos, D/E|aço, titânio|C
Placa posteromedial e medial de platô|medial and posteromedial tibia plate|tíbia proximal|T, L|aço, titânio|B
Placa posterior de platô|posterior tibial plateau plate|tíbia proximal|T, L invertido|aço, titânio|B
Placa de osteotomia tibial de abertura|opening wedge HTO plate|tíbia proximal|padrão e pequena|titânio|B
Placa anterolateral de tíbia distal|anterolateral distal tibia plate|tíbia distal|5-21 furos, D/E|aço, titânio|B
Placa medial de tíbia distal|medial distal tibia plate|tíbia distal|4-14 furos, D/E|aço, titânio|B
Placa posterior de tíbia distal|posterior distal tibia plate|maléolo posterior|T, L|aço, titânio|B
Placa anatômica de fíbula distal|distal fibula locking plate|maléolo lateral|3-15 furos, D/E|aço, titânio|B
Placa gancho de maléolo|malleolar hook plate|tornozelo|medial, lateral|aço, titânio|B
Placa de calcâneo|calcaneal plate|calcâneo|perimetral, seio do tarso|aço, titânio|B
Placa de tálus e navicular|talar and navicular plate|tarso|mini|titânio, aço|B
Placa de Lisfranc e coluna medial|Lisfranc and medial column plate|médio pé|2-6 furos|titânio, aço|B
Placa de hálux valgo e artrodese MTF|MTP fusion and bunion plate|antepé|0-10 graus, D/E|titânio, aço|B
Placa de crescimento guiado (oito)|guided growth plate|joelho pediátrico|12 e 16 mm|titânio|A
Placa de osteotomia pediátrica de quadril|paediatric hip plate|quadril pediátrico|100-150 graus|aço|B
"""),
("trauma", "hastes", 5, """
Haste cefalomedular curta|short cephalomedullary nail|fêmur proximal|170-240 mm; lâmina, 1 ou 2 parafusos|titânio|C
Haste cefalomedular longa|long cephalomedullary nail|fêmur|300-480 mm, D/E|titânio|C
Haste femoral anterógrada|antegrade femoral nail|fêmur|piriforme e trocantérica, 9-15 mm|titânio, aço|C
Haste femoral retrógrada|retrograde femoral nail|fêmur distal|160-440 mm|titânio|C
Haste tibial|tibial nail|tíbia|8-13 mm, 240-420 mm, inclui suprapatelar|titânio, aço|C
Haste umeral|humeral nail|úmero|curta proximal e longa|titânio|C
Haste de antebraço|forearm nail|rádio, ulna|3-5 mm|titânio, aço|B
Haste de fíbula|fibular nail|fíbula|3,0-3,6 mm|titânio|B
Haste retrógrada de tornozelo|hindfoot fusion nail|tornozelo e retropé|150-300 mm|titânio|C
Haste de artrodese do joelho|knee arthrodesis nail|joelho|longa e modular|titânio|B
Haste telescópica pediátrica|telescopic nail|osteogênese imperfeita|3,2-6,4 mm|aço|B
Tampão de haste|nail end cap|geral|0-20 mm|titânio|A
"""),
("trauma", "fixadores_externos", 6, """
Pino de Schanz|Schanz pin|geral|2,5-6,0 mm, com e sem HA|aço, titânio|A
Barra de fixador|external fixator rod|geral|4, 8 e 11 mm; 60-500 mm|fibra de carbono, aço|A
Conector pino-barra|pin-to-rod clamp|geral|pequeno, médio, grande|aço, alumínio|B
Conector barra-barra|rod-to-rod clamp|geral|pequeno, médio, grande|aço, alumínio|B
Conector multipino|multi-pin clamp|geral|4 e 6 posições|aço, alumínio|B
Montagem de joelho em ponte|knee-spanning frame|joelho|anterior|montagem|B
Montagem de tornozelo em delta|ankle delta frame|tornozelo|com pino de calcâneo|montagem|B
Montagem de tíbia uniplanar|uniplanar tibia frame|tíbia|4 pinos, 2 barras|montagem|B
Montagem pélvica supra-acetabular|supra-acetabular pelvic frame|pelve|crista e supra-acetabular|montagem|B
Grampo pélvico em C|pelvic C-clamp|pelve|urgência|aço|B
Fixador de punho|wrist external fixator|punho|articulado e em ponte|alumínio, carbono|B
Fixador articulado de cotovelo|hinged elbow fixator|cotovelo|D/E|alumínio, carbono|C
Fixador circular tipo Ilizarov|Ilizarov circular fixator|tíbia, fêmur, pé|anéis 80-240 mm|aço, carbono|C
Hexápode|hexapod circular fixator|tíbia, fêmur|6 hastes telescópicas|alumínio, carbono|C
Fixador monolateral de alongamento|monolateral lengthening fixator|fêmur, tíbia|trilho|alumínio|C
Minifixador de mão|mini external fixator|mão|falange, metacarpo|aço, titânio|B
"""),
("instrumental", "corte_e_dissecao", 6, """
Cabo de bisturi e lâminas|scalpel handle and blades|geral|cabos 3, 4, 7; lâminas 10, 11, 15, 20|aço|A
Tesoura de Mayo|Mayo scissors|geral|reta e curva|aço|B
Tesoura de Metzenbaum|Metzenbaum scissors|geral|14-23 cm|aço|B
Tesoura de tenotomia|tenotomy scissors|mão|11 cm|aço|B
Pinça anatômica e dente de rato|dissecting forceps|geral|12-25 cm|aço|A
Pinça de Adson|Adson forceps|geral|com e sem dente|aço|A
Pinça hemostática Kelly, Crile e mosquito|haemostatic forceps|geral|reta e curva|aço|B
Pinça de Kocher|Kocher forceps|geral|reta e curva|aço|B
Porta-agulha|needle holder|geral|Mayo-Hegar, Mathieu|aço|B
Fio de sutura com agulha|suture and needle|geral|agulhas 1/2, 3/8, reta|aço, polímero|B
Pinça Backhaus|towel clamp|geral|9 e 13 cm|aço|A
Bisturi elétrico e placa|electrosurgical pencil|geral|caneta, bipolar|polímero, aço|B
"""),
("instrumental", "afastadores", 6, """
Afastador de Hohmann|Hohmann retractor|geral|6-70 mm; ponta curta, longa, romba|aço|A
Afastador de Bennett|Bennett retractor|fêmur|45-70 mm|aço|A
Afastador de Farabeuf|Farabeuf retractor|geral|par 12-18 cm|aço|A
Afastador de Langenbeck|Langenbeck retractor|geral|diversas lâminas|aço|A
Afastador de Volkmann|rake retractor|geral|2-6 garras|aço|A
Afastador de Senn-Miller|Senn retractor|mão|16 cm|aço|A
Afastador de Gelpi|Gelpi retractor|geral|10-20 cm|aço|B
Afastador de Weitlaner|Weitlaner retractor|geral|10-24 cm|aço|B
Afastador de Beckmann|Beckmann-Adson retractor|coluna|articulado|aço|B
Afastador de Charnley|Charnley retractor|quadril|arco e correntes|aço|B
Afastador de Fukuda|Fukuda retractor|ombro|anel|aço|B
Afastador deltoide de Browne|deltoid retractor|ombro|curvo|aço|A
Afastadores acetabulares (kit)|acetabular retractors|quadril|cobra, duplo angulado, com fibra óptica|aço|B
Afastador de PCL e patela|PCL and patellar retractor|joelho|garfo e curvo|aço|A
"""),
("instrumental", "osso_e_reducao", 6, """
Pinça de redução com pontas (Weber)|pointed reduction forceps|geral|13-25 cm|aço|B
Pinça de Verbrugge|Verbrugge bone-holding forceps|diáfises|17-28 cm|aço|B
Pinça de Lane|Lane bone-holding forceps|diáfises|22-45 cm|aço|B
Pinça de Lowman|Lowman bone clamp|diáfises|12-20 cm|aço|B
Pinça de redução serrilhada com cremalheira|serrated reduction forceps|diáfises pequenas|14-20 cm|aço|B
Pinça colinear|collinear reduction clamp|pelve, fêmur|com ponteiras|aço|C
Pinça de Jungbluth e Farabeuf pélvica|pelvic reduction clamp|pelve|3,5 e 4,5 mm|aço|C
Pinça periarticular grande|large periarticular clamp|platô, fêmur distal|com esferas|aço|B
Gancho de osso|bone hook|geral|pequeno e grande|aço|A
Empurrador com esfera|ball spike pusher|pelve, geral|30 cm|aço|A
Joystick com cabo em T|Schanz T-handle|geral|4-6 mm|aço|A
Osteótomo e formão|osteotome and chisel|geral|4-40 mm, reto e curvo|aço|A
Cureta|curette|geral|000 a 6|aço|A
Rugina e elevador de periósteo|periosteal elevator|geral|Cobb, Key, Langenbeck, Freer|aço|A
Goiva (pinça saca-bocado)|rongeur|geral|Luer, Stille, dupla ação|aço|C
Cortador de osso Liston|bone cutter|geral|14-27 cm|aço|B
Martelo ortopédico|mallet|geral|200-900 g|aço, polímero|A
Raspa óssea|bone rasp|geral|plana, Putti|aço|A
Impactor|bone tamp|geral|reto, curvo|aço|A
Distrator femoral grande|large femoral distractor|fêmur, tíbia|com pinos|aço|C
Distrator laminar|lamina spreader|geral|com e sem dentes|aço|B
"""),
("instrumental", "perfuracao_e_fixacao", 6, """
Broca helicoidal|twist drill bit|geral|1,1-4,5 mm; calibrada e longa|aço|A
Broca canulada|cannulated drill bit|geral|2,7-5,0 mm|aço|A
Guia duplo de broca|double drill guide|geral|1,5/2,0; 2,7/3,5; 3,2/4,5|aço|A
Guia universal com mola|universal drill guide|geral|3,5 e 4,5 mm|aço|B
Guia de broca bloqueada|threaded drill guide|geral|1,8; 2,8; 4,3 mm|aço|A
Medidor de profundidade|depth gauge|geral|pequeno e grande|aço|B
Macho|tap|geral|1,5-6,5 mm|aço|A
Chave hexagonal|hexagonal screwdriver|geral|1,5; 2,5; 3,5 mm|aço, polímero|A
Chave estrelada|star driver|geral|T4-T40|aço, polímero|A
Limitador de torque|torque limiter|geral|0,8; 1,5; 4,0 Nm|aço, polímero|B
Escareador|countersink|geral|3,5; 4,5; 6,5 mm|aço|A
Extrator de parafuso|screw removal set|geral|cônico, trefina|aço|B
Entortador de placas|plate bender|geral|barras, prensa, alicate|aço|B
Alicate de cortar fio|wire cutter|geral|pequeno, grande|aço|B
Torcedor de fio|wire twister|geral|alicate e manual|aço|B
Tensionador de cabo|cable tensioner|fêmur|com trava|aço|C
Tensionador articulado de placa|articulated tension device|diáfises|4,5 mm|aço|C
"""),
("instrumental", "kits_de_haste_e_quadril", 6, """
Iniciador curvo|curved awl|fêmur, tíbia|canulado|aço|A
Fio guia com oliva para haste|ball-tip reaming rod|fêmur, tíbia|2,5-3,0 mm x 950 mm|aço|A
Fresa flexível|flexible reamer|fêmur, tíbia|8-18 mm|aço, nitinol|C
Fresa proximal trocantérica|trochanteric reamer|fêmur|15-17 mm|aço|B
Guia de inserção cefalomedular|cephalomedullary aiming arm|fêmur proximal|125, 130, 135 graus|alumínio, carbono, peek|C
Guia de inserção tibial e femoral|nail insertion handle|tíbia, fêmur|com braço proximal|alumínio, carbono|C
Camisas e trocarte|protection sleeves and trocar|geral|conjunto triplo|aço|B
Guia angulado de DHS|DHS angle guide|fêmur proximal|130-150 graus|aço|B
Fresa tripla de DHS|DHS triple reamer|fêmur proximal|regulável|aço|B
Impactor de lâmina helicoidal|helical blade impactor|fêmur proximal|com trava|aço|B
Martelo deslizante|slide hammer|geral|extração de haste|aço|B
"""),
("artroplastia", "quadril", 7, """
Haste femoral não cimentada|cementless femoral stem|quadril|cônica, metafisária, colo padrão e lateralizado|titânio poroso|C
Haste femoral cimentada|cemented femoral stem|quadril|polida cônica, com colar|aço, cromo-cobalto|B
Haste femoral de revisão|revision femoral stem|quadril|modular estriada, longa|titânio|C
Cabeça femoral|femoral head|quadril|22-40 mm; colo -4 a +12|cromo-cobalto, cerâmica|A
Componente acetabular não cimentado|cementless acetabular cup|quadril|42-70 mm, hemisférico multifuros|titânio poroso|C
Inserto acetabular|acetabular liner|quadril|polietileno, cerâmica, com rebordo|polietileno, cerâmica|B
Acetábulo cimentado|cemented cup|quadril|40-60 mm|polietileno|B
Cabeça bipolar|bipolar head|quadril|38-58 mm|cromo-cobalto, polietileno|B
Prótese unipolar|unipolar hemiarthroplasty|quadril|Thompson, Moore|aço, cromo-cobalto|B
Dupla mobilidade|dual mobility cup|quadril|44-64 mm|cromo-cobalto, polietileno|B
Anel de reforço e gaiola|reinforcement ring and cage|quadril|Müller, Burch-Schneider|titânio|C
Cunha acetabular porosa|porous acetabular augment|quadril|10-20 mm|titânio poroso|B
Parafuso acetabular|acetabular screw|quadril|6,5 mm, 15-60 mm|titânio|A
Restritor de cimento|cement restrictor|quadril|8-20 mm|polietileno|A
"""),
("artroplastia", "joelho", 7, """
Componente femoral de ATJ|TKA femoral component|joelho|CR, PS; tamanhos 1-10, D/E|cromo-cobalto|C
Bandeja tibial|tibial baseplate|joelho|fixa, rotatória|titânio, cromo-cobalto|B
Inserto tibial|tibial insert|joelho|CR, PS, ultracongruente, 9-20 mm|polietileno|C
Botão patelar|patellar button|joelho|26-41 mm|polietileno|A
Prótese unicompartimental|unicompartmental knee|joelho|medial, lateral|cromo-cobalto, polietileno|C
Prótese patelofemoral|patellofemoral arthroplasty|joelho|D/E|cromo-cobalto, polietileno|C
Joelho de revisão constrito|constrained revision knee|joelho|CCK, hastes, cunhas|cromo-cobalto, titânio|C
Joelho em dobradiça|hinged knee|joelho|rotatório|cromo-cobalto|C
Cones e mangas metafisárias|metaphyseal cones and sleeves|joelho|femoral, tibial|titânio poroso|B
Guias de corte de ATJ (kit)|TKA cutting guides|joelho|femoral 4 em 1, tibial, intramedular|aço|C
"""),
("artroplastia", "ombro_cotovelo_outros", 7, """
Prótese anatômica de ombro|anatomic shoulder arthroplasty|ombro|haste, cabeça, glenoide|titânio, cromo-cobalto, polietileno|C
Prótese reversa de ombro|reverse shoulder arthroplasty|ombro|glenosfera 36-42, metaglene, bandeja, inserto|titânio, cromo-cobalto, polietileno|C
Hemiartroplastia de ombro para fratura|fracture shoulder hemiarthroplasty|ombro|com aletas|titânio, cromo-cobalto|C
Prótese total de cotovelo|total elbow arthroplasty|cotovelo|articulada|titânio, cromo-cobalto, polietileno|C
Prótese de cabeça do rádio|radial head prosthesis|cotovelo|monopolar, bipolar|cromo-cobalto, titânio|B
Prótese de tornozelo|total ankle arthroplasty|tornozelo|3 componentes|cromo-cobalto, polietileno|C
Prótese de silicone MCF|silicone MCP implant|mão|00-9|silicone|B
Endoprótese tumoral modular|modular tumour endoprosthesis|fêmur, tíbia, úmero|segmentos|titânio, cromo-cobalto|C
Espaçador de cimento com antibiótico|antibiotic cement spacer|quadril, joelho, ombro|estático, articulado|cimento|B
Esferas de cimento|cement beads|geral|7 mm em fio|cimento, aço|A
"""),
("artroplastia", "instrumental_de_artroplastia", 7, """
Fresa acetabular|acetabular reamer|quadril|36-70 mm|aço|C
Raspa femoral|femoral broach|quadril|tamanhos 0-12|aço|C
Impactor de acetábulo|cup impactor|quadril|reto, curvo|aço, polímero|B
Extrator de cabeça femoral|corkscrew head extractor|quadril|com cabo em T|aço|B
Misturador e pistola de cimento|cement mixer and gun|geral|a vácuo|polímero, aço|C
Provas de componentes|trial components|geral|coloridas por tamanho|polímero|B
"""),
("coluna", "implantes_de_coluna", 8, """
Parafuso pedicular poliaxial|polyaxial pedicle screw|toracolombar|4,5-8,5 mm x 25-60 mm|titânio|C
Parafuso pedicular monoaxial|monoaxial pedicle screw|toracolombar|4,5-7,5 mm|titânio|B
Parafuso de redução (abas longas)|reduction screw|lombar|5,5-7,5 mm|titânio|C
Parafuso pedicular fenestrado|fenestrated screw|osteoporose|com cimento|titânio|C
Tampa de bloqueio|set screw|toracolombar|T25-T27|titânio|A
Barra longitudinal|spinal rod|toracolombar|5,5 e 6,0 mm; reta, curva|titânio, cromo-cobalto|A
Conector transversal|cross-link|toracolombar|28-80 mm|titânio|B
Gancho laminar e pedicular|laminar and pedicle hook|torácica|diversos|titânio|B
Gaiola PLIF e TLIF|PLIF and TLIF cage|lombar|8-14 mm, reta e banana|peek, titânio poroso|B
Gaiola ALIF|ALIF cage|L5-S1|com parafusos integrados|peek, titânio|B
Gaiola lateral LLIF|lateral cage|lombar|18-26 mm|peek, titânio poroso|B
Gaiola cervical|cervical cage|cervical|5-9 mm, com e sem placa|peek, titânio|B
Placa cervical anterior|anterior cervical plate|cervical|1-4 níveis|titânio|B
Parafuso de massa lateral|lateral mass screw|cervical|3,5-4,0 mm|titânio|B
Parafuso de odontoide|odontoid screw|C2|3,5-4,5 mm|titânio|A
Placa e parafuso occipital|occipital plate|occipitocervical|T e Y|titânio|B
Prótese de disco cervical|cervical disc arthroplasty|cervical|5-7 mm|cromo-cobalto, polietileno|C
Cesta de corpectomia (mesh e expansível)|corpectomy cage|toracolombar, cervical|12-26 mm|titânio|C
Espaçador interespinhoso|interspinous device|lombar|8-16 mm|titânio, peek|B
Balão de cifoplastia e cânula|kyphoplasty balloon and cannula|toracolombar|10-20 mm|aço, polímero|B
"""),
("coluna", "instrumental_de_coluna", 8, """
Pinça de Kerrison|Kerrison rongeur|coluna|1-5 mm, 40 e 90 graus|aço|C
Pinça de disco (pituitária)|pituitary rongeur|disco|2-6 mm, reta e angulada|aço|C
Sonda de pedículo|pedicle probe|toracolombar|reta e curva|aço|A
Palpador de pedículo|ball-tip feeler|toracolombar|flexível|aço|A
Afastador de raiz|nerve root retractor|lombar|6-10 mm|aço|A
Dissector de Penfield|Penfield dissector|coluna|1-5|aço|A
Halter de Mayfield|Mayfield head clamp|cervical|3 pinos|alumínio, aço|C
Afastador tubular|tubular retractor|lombar|14-26 mm|alumínio|B
Afastador de Caspar cervical|Caspar cervical retractor|cervical|lâminas 35-75 mm|titânio, aço|C
Dobrador de barra|rod bender|toracolombar|francês, in situ|aço|C
Chave de parafuso poliaxial e contratorque|polyaxial driver and counter-torque|toracolombar|conjunto|aço, polímero|B
Halo craniano|halo ring and vest|cervical|4-8 pinos|carbono, titânio|C
"""),
("esporte", "implantes_de_esporte", 9, """
Parafuso de interferência|interference screw|joelho, ombro|6-12 mm x 20-35 mm|titânio, peek, biocompósito|B
Botão cortical de suspensão|cortical suspensory button|LCA|alça 15-60 mm, fixa e ajustável|titânio, polímero|B
Parafuso transverso|cross-pin|LCA femoral|4-6 mm|titânio, polímero|A
Poste e arruela|post and washer|tíbia|4,5 e 6,5 mm|titânio, aço|A
Âncora rosqueada|threaded suture anchor|ombro, tornozelo|2,0-6,5 mm|titânio, peek, biocompósito|B
Âncora sem nó|knotless anchor|manguito rotador|3,5-5,5 mm|peek, biocompósito|B
Âncora só de sutura|all-suture anchor|lábio|1,4-2,9 mm|polímero|B
Dispositivo de sutura meniscal|all-inside meniscal device|menisco|reto, curvo|peek, polímero|C
Parafuso de Latarjet|Latarjet screw|ombro|3,5-4,5 mm com arruela|titânio, aço|A
Botão acromioclavicular|AC joint button system|ombro|simples, duplo|titânio, polímero|B
Parafuso de tenodese|tenodesis screw|bíceps|5,5-8 mm|peek, biocompósito|B
Enxerto de LCA preparado|prepared ACL graft|joelho|flexores, patelar, quadríceps|tecido|B
"""),
("esporte", "instrumental_de_artroscopia", 9, """
Óptica de artroscopia|arthroscope|geral|4,0 e 2,7 mm; 30 e 70 graus|aço, vidro|B
Câmera e cabo de luz|camera head and light cable|geral|4K|alumínio, polímero|B
Camisa e trocarte rombo|sheath and obturator|geral|4,5-5,8 mm|aço|B
Lâmina de shaver|shaver blade|geral|3,5-5,5 mm, lâmina e fresa|aço, polímero|B
Peça de mão do shaver|shaver handpiece|geral|motorizada|alumínio|B
Ponteira de radiofrequência|radiofrequency wand|geral|30-90 graus|polímero, aço|B
Palpador (probe)|arthroscopic probe|geral|gancho 4 mm|aço|A
Pinça basket|basket punch|menisco|reta, 15 graus, 90 graus|aço|C
Pinça de apreensão|arthroscopic grasper|geral|3,4 mm|aço|C
Guia tibial de LCA|tibial ACL guide|joelho|45-65 graus|aço|C
Guia femoral de LCA|femoral offset guide|joelho|5-8 mm|aço|B
Broca coroa e fresa de túnel|tunnel reamer|joelho|6-12 mm|aço|B
Extrator de tendão (stripper)|tendon stripper|flexores|aberto, fechado|aço|B
Mesa de preparo de enxerto|graft preparation board|joelho|com tensor|alumínio|B
Cânula de artroscopia|arthroscopic cannula|ombro|5,5-8,5 mm|polímero|A
Passador de sutura|suture passer|ombro|anterógrado, retrógrado|aço|C
Empurrador de nó|knot pusher|ombro|20 cm|aço|A
Bomba e equipo|arthroscopy pump|geral|torre|polímero|B
"""),
("sala", "motores_e_equipamentos", 10, """
Perfurador ortopédico|orthopaedic drill|geral|pistola a bateria, mandril e engate rápido|alumínio, aço|C
Serra sagital e lâminas|sagittal saw and blades|geral|lâminas 13-25 mm|alumínio, aço|C
Serra recíproca|reciprocating saw|geral|lâmina 70 mm|alumínio, aço|C
Serra de Gigli|Gigli saw|geral|com cabos|aço|B
Motor de alta rotação e brocas|high-speed burr|coluna|3-6 mm, diamantada|alumínio, aço|C
Passador de fio a motor|wire driver|geral|0,7-4,0 mm|alumínio|B
Aspirador e ponteira|suction tip|geral|Frazier, Yankauer, Poole|aço, polímero|A
Lavagem pulsátil|pulse lavage|geral|descartável|polímero|B
Garrote pneumático|pneumatic tourniquet|membros|manguito e console|tecido, polímero|B
Intensificador de imagem (arco em C)|C-arm|geral|grande e mini|polímero, aço|C
Mesa cirúrgica radiotransparente|radiolucent operating table|geral|plana, cadeira de praia|carbono, aço|C
Mesa de tração ortopédica|fracture traction table|quadril, fêmur|bota e poste|carbono, aço|C
Posicionadores|positioning aids|geral|coxins, suporte de perna, triângulo|polímero|B
Foco cirúrgico|surgical light|sala|LED duplo|alumínio, vidro|B
Mesa de Mayo e mesa auxiliar|Mayo stand|sala|regulável|aço|A
Torre de vídeo|video tower|sala|monitor e fontes|polímero|B
Campos e paramentos|surgical drapes and gowns|sala|campo fenestrado, avental, luva|tecido|C
"""),
("sala", "caixas_e_consumiveis", 10, """
Caixa de pequenos fragmentos|small fragment set|geral|bandeja completa|aço, polímero|C
Caixa de grandes fragmentos|large fragment set|geral|bandeja completa|aço, polímero|C
Caixa de minifragmentos|mini fragment set|geral|bandeja completa|aço, polímero|C
Caixa de instrumental básico|basic orthopaedic tray|geral|bandeja completa|aço|C
Cuba rim e cúpula|kidney dish and bowl|sala|250-1000 ml|aço|A
Compressa e gaze|sponges and gauze|sala|10x10, 45x50|tecido|B
Dreno de sucção|suction drain|geral|3,2-6,4 mm|polímero|B
Cimento ósseo|bone cement|geral|dose 40 g, fases de cura|cimento|B
Enxerto e substituto ósseo|bone graft substitute|geral|grânulo, bloco, cunha|cerâmica|B
Gesso e tala|cast and splint|membros|gessado, sintético|gesso, polímero|B
Órteses e imobilizadores|orthoses|membros|colar, tipoia, robofoot, joelheira|polímero, tecido|B
Tração esquelética|skeletal traction|fêmur|estribo, peso, férula de Braun|aço|B
"""),
]
def slug(s):
    s = unicodedata.normalize("NFKD", s).encode("ascii", "ignore").decode().lower().replace(",", "p")
    return re.sub(r"[^a-z0-9]+", "_", s).strip("_")
def familias(status):
    """Famílias com ficha nesse status; o sim do Dr. Charles muda a ficha em gerar_fichas.py."""
    import glob, json
    f = [json.load(open(p, encoding="utf-8")) for p in glob.glob(os.path.join(os.path.dirname(os.path.abspath(__file__)), "fichas", "*.json"))]
    return {x["familia_catalogo"] for x in f if x["status"] == status}
def main():
    linhas, EM, APROVADO = [], familias("em_aprovacao"), familias("aprovado")
    for area, fam, fase, txt in BLOCOS:
        for l in txt.strip().splitlines():
            n, en, reg, var, mat, cx = [x.strip() for x in l.split("|")]
            i = slug(n); linhas.append([i, n, en, area, fam, reg, var, mat, cx, fase, "em_aprovacao" if i in EM else "aprovado" if i in APROVADO else "planejado"])
    with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "catalogo_mestre.csv"), "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f, delimiter=";"); w.writerow("id nome_pt nome_en area familia regiao variantes materiais complexidade fase status".split()); w.writerows(linhas)
    from collections import Counter
    print(len(linhas), dict(Counter(l[3] for l in linhas)), dict(Counter(l[9] for l in linhas)), sum(l[-1] != "planejado" for l in linhas))
main()
