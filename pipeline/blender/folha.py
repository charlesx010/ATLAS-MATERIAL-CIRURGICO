"""Folha de imagens para aprovação. Uso: folha.py <saida.jpg> "<titulo>" <imagem.png>="<legenda>" ..."""
import sys
from PIL import Image, ImageDraw, ImageFont, ImageOps
saida, titulo, itens = sys.argv[1], sys.argv[2], [a.split("=", 1) for a in sys.argv[3:] if "=" in a]
fonte = lambda t: ImageFont.truetype("/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf", t)
W, H, M, L, C = 760, 505, 24, 46, 3
lin = -(-len(itens) // C)
F = Image.new("RGB", (C * W + (C + 1) * M, 90 + lin * (H + L + M) + 50), "#0d1820"); d = ImageDraw.Draw(F)
d.text((M, 26), titulo, font=fonte(36), fill="white")
for k, (arq, leg) in enumerate(itens):
    x, y = M + (k % C) * (W + M), 90 + (k // C) * (H + L + M)
    im = ImageOps.pad(Image.open(arq).convert("RGB"), (W, H), color="#0d1820")
    F.paste(im, (x, y)); d.text((x, y + H + 8), f"{k + 1}. {leg}", font=fonte(23), fill="#dfe8ec")
d.text((M, F.height - 38), "Modelos didáticos genéricos, CC BY 4.0." + ("" if "--sem-osso" in sys.argv else " Ossos: Z-Anatomy e Live Anatomy Atlas (CC BY-SA 4.0), BodyParts3D (CC BY 4.0)."), font=fonte(17), fill="#8fa3ad")
F.save(saida, quality=90)
