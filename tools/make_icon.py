#!/usr/bin/env python3
"""Draw the app icon (a peptide chain over a histogram) and build assets/AppIcon.icns.

    python3 tools/make_icon.py        # needs Pillow; the .icns step needs macOS (iconutil)
"""
import os
import subprocess
import sys
import tempfile

from PIL import Image, ImageDraw, ImageFilter

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "..", "assets")
S = 2048                                    # draw large, shrink for smooth edges


def draw():
    img = Image.new("RGBA", (S, S), (0, 0, 0, 0))
    # background: rounded square with a vertical gradient (macOS icon grid leaves a margin)
    m, r = int(S * 0.06), int(S * 0.2)
    grad = Image.new("RGBA", (S, S))
    gd = ImageDraw.Draw(grad)
    top, bot = (38, 92, 160), (18, 36, 82)
    for y in range(S):
        t = y / (S - 1)
        gd.line([(0, y), (S, y)], fill=tuple(int(top[i] + (bot[i] - top[i]) * t) for i in range(3)) + (255,))
    mask = Image.new("L", (S, S), 0)
    ImageDraw.Draw(mask).rounded_rectangle([m, m, S - m, S - m], radius=r, fill=255)
    img.paste(grad, (0, 0), mask)

    d = ImageDraw.Draw(img)
    # histogram bars (skewed like a peptide-length distribution), bottom half
    base, left, right = int(S * 0.83), int(S * 0.19), int(S * 0.81)
    heights = [0.12, 0.34, 0.50, 0.41, 0.30, 0.20, 0.12, 0.06]
    w = (right - left) / len(heights)
    cols = [(120, 190, 235), (130, 200, 240), (255, 196, 94), (255, 178, 70),
            (130, 200, 240), (120, 190, 235), (110, 178, 228), (100, 168, 220)]
    for i, h in enumerate(heights):
        x0 = left + i * w + w * 0.07
        d.rounded_rectangle([x0, base - h * S * 0.62, x0 + w * 0.86, base],
                            radius=int(w * 0.12), fill=cols[i] + (255,))
    d.line([(left - 20, base + 8), (right + 20, base + 8)], fill=(235, 242, 252, 255), width=int(S * 0.012))

    # peptide chain: beads joined by bonds, zig-zag across the top
    pts = [(0.22, 0.30), (0.355, 0.20), (0.49, 0.30), (0.625, 0.20), (0.76, 0.30)]
    pts = [(x * S, y * S) for x, y in pts]
    d.line(pts, fill=(235, 242, 252, 255), width=int(S * 0.028), joint="curve")
    rad = S * 0.062
    for i, (x, y) in enumerate(pts):
        fill = (255, 196, 94, 255) if i % 2 == 0 else (240, 246, 255, 255)
        d.ellipse([x - rad, y - rad, x + rad, y + rad], fill=fill, outline=(18, 36, 82, 255), width=int(S * 0.012))

    # soft shadow under the whole shape for depth
    shadow = Image.new("RGBA", (S, S), (0, 0, 0, 0))
    ImageDraw.Draw(shadow).rounded_rectangle([m, m + 22, S - m, S - m + 22], radius=r, fill=(0, 0, 0, 90))
    shadow = shadow.filter(ImageFilter.GaussianBlur(26))
    out = Image.alpha_composite(shadow, img)
    return out.resize((1024, 1024), Image.LANCZOS)


def main():
    os.makedirs(OUT, exist_ok=True)
    icon = draw()
    png = os.path.join(OUT, "icon_1024.png")
    icon.save(png)
    print("Wrote", os.path.normpath(png))
    if sys.platform != "darwin":
        return
    with tempfile.TemporaryDirectory() as tmp:
        iconset = os.path.join(tmp, "AppIcon.iconset")
        os.makedirs(iconset)
        for size in (16, 32, 128, 256, 512):
            icon.resize((size, size), Image.LANCZOS).save(os.path.join(iconset, f"icon_{size}x{size}.png"))
            icon.resize((size * 2, size * 2), Image.LANCZOS).save(os.path.join(iconset, f"icon_{size}x{size}@2x.png"))
        icns = os.path.join(OUT, "AppIcon.icns")
        subprocess.run(["iconutil", "-c", "icns", iconset, "-o", icns], check=True)
        print("Wrote", os.path.normpath(icns))


if __name__ == "__main__":
    main()
