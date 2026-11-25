# -*- coding: utf-8 -*-
"""QR code para o repositório do KaMcEs, com a logo no centro (8 x 8 cm).

Uso: python p07_qrcode.py [logo.png]   (padrão: dados/poster/kamces_logo.png)
Sem logo, desenha um selo com o nome "KaMcEs". Depois de salvar, confere se o
código continua legível com o OpenCV.
"""
import sys
import numpy as np, cv2
from comum_poster import *
from matplotlib.patches import Rectangle, FancyBboxPatch

URL = "https://github.com/labbces/KmerAncestry"

# correção de erro H (até ~30% do código pode ficar coberto pela logo)
p = cv2.QRCodeEncoder.Params()
p.correction_level = cv2.QRCodeEncoder_CORRECT_LEVEL_H
p.mode = cv2.QRCodeEncoder_MODE_BYTE
m = cv2.QRCodeEncoder.create(p).encode(URL)
dark = m < 128
rows, cols = np.where(dark)
dark = dark[rows.min():rows.max() + 1, cols.min():cols.max() + 1]   # strip encoder border
n = dark.shape[0]
Q = 4                                     # quiet zone (modules)
logo = sys.argv[1] if len(sys.argv) > 1 else (LOGO if LOGO.exists() else None)
B = 13                                    # centre badge: 13 x 13 modules (~12% of area)

SIZE_CM = 8
fig = plt.figure(figsize=(SIZE_CM / 2.54, SIZE_CM / 2.54))
ax = fig.add_axes([0, 0, 1, 1]); ax.set_xlim(0, n + 2 * Q); ax.set_ylim(n + 2 * Q, 0); ax.axis("off")
ax.add_patch(Rectangle((0, 0), n + 2 * Q, n + 2 * Q, fc="white", lw=0))
c0 = (n - B) // 2
for r in range(n):
    for c in range(n):
        if dark[r, c] and not (c0 <= r < c0 + B and c0 <= c < c0 + B):
            ax.add_patch(Rectangle((Q + c - 0.02, Q + r - 0.02), 1.04, 1.04, fc=NAVY, lw=0))

bx, by = Q + c0 + 0.5, Q + c0 + 0.5
ax.add_patch(FancyBboxPatch((bx, by), B - 1, B - 1, boxstyle="round,pad=0,rounding_size=1.4",
                            fc="white", ec=ORANGE, lw=2.2))
if logo:
    img = plt.imread(logo)
    h, w = img.shape[:2]
    box = B - 1 - 0.9                      # inner area of the badge, in modules
    sh, sw = (box, box * w / h) if h >= w else (box * h / w, box)
    cx, cy = bx + (B - 1) / 2, by + (B - 1) / 2
    ax.imshow(img, extent=(cx - sw / 2, cx + sw / 2, cy + sh / 2, cy - sh / 2), zorder=5,
              interpolation="lanczos")
else:
    ax.text(bx + (B - 1) / 2, by + (B - 1) / 2 - 0.6, "KaMcEs", ha="center", va="center",
            fontsize=11.5, weight="bold", color=NAVY)
    ax.plot([bx + 2.2, bx + B - 3.2], [by + (B - 1) / 2 + 1.2] * 2, color=ORANGE, lw=2.2,
            solid_capstyle="round")
    ax.text(bx + (B - 1) / 2, by + (B - 1) / 2 + 2.4, "GitHub", ha="center", va="center",
            fontsize=7.5, color=NAVY)

save(fig, "qr_kamces", dpi=600)

# confere a leitura em vários tamanhos, girado e borrado
img = cv2.imread(str(SAIDA / "qr_kamces.png"))
det = cv2.QRCodeDetector()
falhas = 0
for escala, ang in ((1.0, 0), (0.25, 0), (0.12, 0), (0.2, 7), (0.2, -12)):
    if escala == 1.0:                   # imagem original, sem mexer
        r = img
    else:                               # reduzida, girada e levemente borrada
        M = cv2.getRotationMatrix2D((img.shape[1] / 2, img.shape[0] / 2), ang, 0.9)
        r = cv2.warpAffine(img, M, (img.shape[1], img.shape[0]), borderValue=(255, 255, 255))
        r = cv2.GaussianBlur(cv2.resize(r, None, fx=escala, fy=escala, interpolation=cv2.INTER_AREA), (3, 3), 0)
    ok = det.detectAndDecode(r)[0] == URL
    falhas += not ok
    print(f"  leitura (escala {escala}, giro {ang}°): {'ok' if ok else 'FALHOU'}")
if falhas:
    sys.exit("O QR code não leu em todos os testes: diminua B (o selo central).")
