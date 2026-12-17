"""Side-by-side images of the paper's figures and the case study's.

usage: python3 compare.py PAPER.pdf FIGURES_DIR OUT_DIR

PAPER.pdf is the published article (PLoS Comput. Biol. 11, e1004280, CC BY 4.0; not in
the repository), FIGURES_DIR the case study's figures/ (written by analyze.py). Each
output puts the paper's figure, cropped from its page, left of ours. Needs pdftoppm and
Pillow.
"""
import os
import subprocess
import sys
import tempfile

from PIL import Image, ImageDraw, ImageFont

PDF, FIGS, OUT = sys.argv[1:4]
os.makedirs(OUT, exist_ok=True)

# name: (page, crop box as fractions of the page (left, top, right, bottom), our figures)
PAIRS = {
    "fig3-paper-vs-sim": (6, (0.06, 0.09, 0.82, 0.555), ["fig3-cells.png"]),
    "fig4-paper-vs-sim": (7, (0.06, 0.09, 0.95, 0.445), ["fig4b-morphospace.png"]),
    "fig4-5-paper-vs-sim": (8, (0.06, 0.09, 0.77, 0.77), ["fig4-5-sweep.png"]),
    "fig6-paper-vs-sim": (9, (0.32, 0.09, 0.73, 0.485), ["fig6-chemotaxis-cells.png"]),
    "fig7-paper-vs-sim": (10, (0.32, 0.09, 0.78, 0.37), ["fig7-protrusions.png"]),
    "fig8-paper-vs-sim": (11, (0.06, 0.09, 0.80, 0.555), ["fig8-chemotaxis.png"]),
    "fig9-paper-vs-sim": (12, (0.06, 0.09, 0.82, 0.70), ["fig9-collective.png",
                                                       "fig9c-snapshots.png"]),
    "fig10-paper-vs-sim": (13, (0.32, 0.50, 0.72, 0.80), ["fig10-skin.png"]),
    "fig11-paper-vs-sim": (14, (0.06, 0.09, 0.80, 0.82), ["fig11-tissue.png",
                                                        "fig11d-tissue-snapshots.png"]),
    "fig12-paper-vs-sim": (15, (0.06, 0.57, 0.86, 0.80), ["fig12-performance.png"]),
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
    for name, (page, box, ours) in PAIRS.items():
        paths = [os.path.join(FIGS, f) for f in ours]
        paths = [p for p in paths if os.path.exists(p)]
        if not paths:
            continue
        prefix = os.path.join(tmp, f"p{page}")
        if not os.path.exists(prefix + ".png"):
            subprocess.run(["pdftoppm", "-r", "200", "-f", str(page), "-l", str(page), "-png",
                            "-singlefile", PDF, prefix], check=True)
        pg = Image.open(prefix + ".png").convert("RGB")
        W, H = pg.size
        left = pg.crop((int(box[0] * W), int(box[1] * H), int(box[2] * W), int(box[3] * H)))
        right = stack([Image.open(p).convert("RGB") for p in paths])
        h = 1400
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
        d.text((20, 15), "Niculescu et al. (2015)", fill="black", font=f)
        d.text((left.width + 60, 15), "TissueSim", fill="black", font=f)
        canvas.save(os.path.join(OUT, name + ".png"), optimize=True)
        print(name)
