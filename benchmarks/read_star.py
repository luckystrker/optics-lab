"""Reproduce selected measurements from the pinned CC BY 4.0 PDF, Figure 3e.

Optional script requiring PyMuPDF. Does not download or redistribute the PDF.
"""

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import pymupdf

from opticslab.validation import REFERENCE

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("pdf", type=Path)
    path = parser.parse_args().pdf
    star = json.loads(REFERENCE.read_bytes())["star"]
    if hashlib.sha256(path.read_bytes()).hexdigest() != star["sha256"]:
        raise ValueError("Expected the pinned PDF of Frye-Arndt et al.")
    doc = pymupdf.open(path)
    tiles = {i["xref"]: i for i in doc[6].get_image_info(xrefs=True)}

    def colors(n):
        im = pymupdf.Pixmap(doc, n)
        assert tiles[n]["transform"][3] < 0
        # The PDF maps the first image row to the bottom of the rectangle.
        return (
            np.frombuffer(im.samples, np.uint8)
            .reshape(im.height, im.width, 3)[::-1]
            .astype(float)
        )

    palette = colors(292)[:, 30, :]
    images = {n: colors(n) for n in (282, 283, 293, 294)}

    def sample(frequency, distance):
        x = 371.457 + 78.214 * distance
        y = 288.463 - 1.15395 * (frequency - 20)
        n = (282 if y > 264.23 else 293) + int(x >= 371.04)
        x0, y0, x1, y1 = tiles[n]["bbox"]
        height, width, _ = images[n].shape
        col = int((x - x0) / (x1 - x0) * width)
        row = int((y - y0) / (y1 - y0) * height)
        assert 0 <= col < width and 0 <= row < height
        rgb = images[n][row, col]
        k = np.argmin(((rgb - palette) ** 2).sum(axis=1))
        return 1 - (k + 0.5) / len(palette)

    out = []
    for frequency in range(40, 66, 5):
        sides = np.array(
            [[sample(frequency, side * j / 100) for j in range(61)] for side in (-1, 1)]
        )
        out.append(
            dict(
                cycles_per_mm=frequency,
                mean_contrast=sides.mean(axis=0).round(2).tolist(),
            )
        )
    print(
        json.dumps(
            dict(
                citation="Frye-Arndt et al., Optics Express 34 (2026), doi:10.1364/OE.582238, Figure 3e",
                url=star["url"],
                sha256=star["sha256"],
                rights="CC BY 4.0, https://creativecommons.org/licenses/by/4.0/ . Digitized selected profiles from the full-aperture map, averaged both sides and rounded to 0.01. Shared instrument, no raw sensor data.",
                step_mm=0.01,
                profiles=out,
            ),
            separators=(",", ":"),
        )
    )
