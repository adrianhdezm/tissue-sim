"""Side-by-side images of the paper's figures and the case study's.

usage: python3 compare.py PAPER.pdf SUPPLEMENT.pdf FIGURES_DIR OUT_DIR

PAPER.pdf and SUPPLEMENT.pdf are the published article and its Supplemental Material (Phys. Rev. Lett. 132, 248401, CC BY 4.0; not in
the repository), FIGURES_DIR the case study's figures/ (written by analyze.py). Each
output puts the paper's figure, cropped from its page, left of ours. Needs pdftoppm and
Pillow.
"""
import os
import subprocess
import sys
import tempfile

from PIL import Image, ImageDraw, ImageFont

PDFS = {"main": sys.argv[1], "supp": sys.argv[2]}
FIGS, OUT = sys.argv[3:5]
os.makedirs(OUT, exist_ok=True)

# name: (pdf, page, crop box as fractions of the page (left, top, right, bottom), ours)
PAIRS = {
    "fig2-paper-vs-sim": ("main", 3, (0.10, 0.05, 0.92, 0.225), ["fig2-ising.png"]),
    "fig3-paper-vs-sim": ("main", 5, (0.10, 0.05, 0.92, 0.245), ["fig3cd.png"]),
    "fig3b-paper-vs-sim": ("main", 5, (0.10, 0.05, 0.36, 0.245), ["fig3b-aggregate.png"]),
    "fig4-paper-vs-sim": ("main", 5, (0.10, 0.60, 0.92, 0.79), ["fig4.png"]),
    "figS2-paper-vs-sim": ("supp", 6, (0.10, 0.10, 0.90, 0.29), ["figS2b-sweep.png"]),
}



def font(size):
    for path in ("/usr/share/fonts/truetype/dejavu/DejaVuSans-Bold.ttf",):
        if os.path.exists(path):
            return ImageFont.truetype(path, size)
    return ImageFont.load_default()


def stack(images):
    w = max(i.width for i in images)
    h = sum(i.height for i in images)
    out = Image.new("RGB", (w, h), "white")
    y = 0
    for i in images:
        out.paste(i, (0, y))
        y += i.height
    return out


with tempfile.TemporaryDirectory() as tmp:
    for name, (doc, page, box, ours) in PAIRS.items():
        paths = [os.path.join(FIGS, f) for f in ours]
        paths = [p for p in paths if os.path.exists(p)]
        if not paths:
            continue
        prefix = os.path.join(tmp, f"{doc}{page}")
        if not os.path.exists(prefix + ".png"):
            subprocess.run(["pdftoppm", "-r", "200", "-f", str(page), "-l", str(page), "-png",
                            "-singlefile", PDFS[doc], prefix], check=True)
        pg = Image.open(prefix + ".png").convert("RGB")
        W, H = pg.size
        left = pg.crop((int(box[0] * W), int(box[1] * H), int(box[2] * W), int(box[3] * H)))
        right = stack([Image.open(p).convert("RGB") for p in paths])
        h = 900
        left = left.resize((int(left.width * h / left.height), h), Image.LANCZOS)
        right = right.resize((int(right.width * h / right.height), h), Image.LANCZOS)
        head = 70
        canvas = Image.new("RGB", (left.width + right.width + 40, h + head), "white")
        canvas.paste(left, (0, head))
        canvas.paste(right, (left.width + 40, head))
        d = ImageDraw.Draw(canvas)
        d.line([(left.width + 20, head), (left.width + 20, h + head)], fill=(180, 180, 180),
               width=3)
        f = font(40)
        d.text((20, 15), "Belousov et al. (2024)", fill="black", font=f)
        d.text((left.width + 60, 15), "TissueSim", fill="black", font=f)
        canvas.save(os.path.join(OUT, name + ".png"), optimize=True)
        print(name)
