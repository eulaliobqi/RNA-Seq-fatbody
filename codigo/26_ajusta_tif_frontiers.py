#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
26 - Ajusta os .tif ao que o Frontiers exige: RGB (nao RGBA), 300 dpi e
largura maxima de 180 mm (1 coluna = 85 mm, 2 colunas = 180 mm).

Reamostra com LANCZOS so quando a figura passa de 180 mm; as menores ficam
como estao, porque aumentar nao acrescenta informacao.
"""
import sys
if hasattr(sys.stdout, "reconfigure"):   # console Windows em cp1252
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
import os, glob
from PIL import Image

FIG = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                   "figuras_en")
DPI, MAX_MM = 300, 180
MAX_PX = int(MAX_MM / 25.4 * DPI)

for f in sorted(glob.glob(os.path.join(FIG, "*.tif"))):
    im = Image.open(f)
    antes = (im.size, im.mode)
    if im.mode != "RGB":
        fundo = Image.new("RGB", im.size, "white")
        fundo.paste(im, mask=im.split()[-1] if im.mode in ("RGBA", "LA") else None)
        im = fundo
    if im.size[0] > MAX_PX:
        h = round(im.size[1] * MAX_PX / im.size[0])
        im = im.resize((MAX_PX, h), Image.LANCZOS)
    im.save(f, dpi=(DPI, DPI), compression="tiff_lzw")
    mm = im.size[0] / DPI * 25.4
    marca = "ajustado" if (antes[0] != im.size or antes[1] != im.mode) else "ok"
    print(f"  {os.path.basename(f):44s} {mm:5.1f} mm  {im.mode}  [{marca}]")
