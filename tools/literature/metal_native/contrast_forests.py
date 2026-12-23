"""Read approximate cohort contrasts from P107 Supplementary Figures 54 and 55.

Source: https://pmc-oa-opendata.s3.amazonaws.com/PMC13649558.1/41588_2026_2713_MOESM1_ESM.pdf
Use the original PDF with pypdf 6.12.0 and Pillow 12.1.1. Coordinates are
zero-based pixel centers in the *embedded* RGB images, x increasing to the
right and y increasing downwards. The horizontal axis is the combined
e43+e44 log effect minus the e33 log effect, exactly as plotted. The captions
refer to the TOPMed reference allele. No allele reorientation is performed.

Sample labels, axis direction, plot IDs and marker mappings were inspected
on the printed pages and checked against the GRCh38 positions in Table 2
(doi:10.1038/s41588-026-02713-9). Pinning decoded RGB hashes binds those
transcriptions to these panels. The cohort estimates use only squares and
intervals. The printed pooled diamonds provide independent visual checks.

Assume symmetric, normal 95% confidence intervals. On a one-sided arrow
use just the opposite radius. Both borders of CLU/Bonn are touched without
arrows. Its visible half-width gives a lower bound on the SE if truncated.
Check the pooled result excluding that row as well. No unseen endpoint is
imputed. Each horizontal pixel represents 1 / pixels_per_unit log units.
Keep full precision for comparisons, but report these as digitizations only.
"""
from hashlib import sha256
from pathlib import Path
from statistics import NormalDist, linear_regression
from typing import NamedTuple

from pypdf import PdfReader


PDF_SHA256 = "7f5086b82c8cb3562c88ddb192b4336a59cc010fdabadbefc7bd790be8bc88a7"
COHORTS = ("ADSP", "Bonn", "EADB", "EADI", "FG", "GERAD", "GRACE", "UKB")
Z95 = NormalDist().inv_cdf(.975)
BLACK = (0, 0, 0)
# Plot x extent, inferred from the leftmost interval and right-hand border.
MIN_X, MAX_X = 230, 985


class Panel(NamedTuple):
    image: str
    marker: str
    locus: str
    coord: str
    cohorts: tuple[str, ...]
    ticks: tuple[int, ...]
    pixel_sha256: str


PANELS = {
    46: (
        Panel("Image27.png", "rs12726330", "SLC50A1", "chr1:155135691:G:A", COHORTS[1:],
              (572, 590, 609, 628, 647), "5d35ec70f66e12a14b696c7afbf4764529bcad00b0b9d7d28d227567b5077b68"),
        Panel("Image28.png", "rs7805419", "TMEM106B", "chr7:12242825:T:C", COHORTS,
              (369, 465, 560, 655, 751), "b7e38a27d479380a0cc6f8ecdc75ac7aac6616a963a6daf04bd367b8f6a309a4"),
        Panel("Image29.png", "rs187023552", "NPAS3", "chr14:33428905:G:C", ("EADB", "FG"),
              (823, 864, 904, 945, 985), "6cadc174b2e47ac45c3a4fa05aa5af2a0d38b824fcb3b9fcf224c6a2d3d7732a"),
    ),
    47: (
        Panel("Image32.png", "rs6733839", "BIN1", "chr2:127135234:C:T", COHORTS,
              (478, 577, 675, 773, 871), "4c27d62b10c9b882cd6f8b8b2635d10bc3e71c4e3604ce5640ae2e0c13e09679"),
        Panel("Image33.png", "rs17208902", "HLA-DRA-1", "chr6:32411770:C:T", COHORTS,
              (260, 336, 411, 487, 563), "fef45ab80acff72e82ed6923a5ddfe944bbebca597c0e1f3dd174688e7cdd936"),
        Panel("Image34.png", "rs867230", "CLU", "chr8:27610986:C:A", COHORTS,
              (436, 538, 640, 743, 845), "eb3bee0983621595ff99300ad2959000af0efd260ef27101c1913d1cb2073c7e"),
        Panel("Image35.png", "rs10131116", "DDHD1", "chr14:53394351:T:C", COHORTS,
              (682, 758, 833, 909, 985), "2699d76e17a786f1408aeaa0e75285959c06dd56e71b89334170539a80a9b5e9"),
    ),
}


def _require(condition, message):
    if not condition:
        raise ValueError(message)


def _axis(pixels, panel):
    # The first panel suppresses the -0.1 label but has all five tick marks.
    ticks = tuple(x for x in range(MIN_X, MAX_X + 1)
                  if all(pixels[x, y] == BLACK for y in range(286, 292)))
    _require(ticks == panel.ticks, f"{panel.locus}: check axis ticks")
    _require(pixels[ticks[2], 114] == (211, 211, 211), f"{panel.locus}: check zero line")
    scale, zero = linear_regression((-.2, -.1, 0, .1, .2), ticks)
    _require(scale > 0 and all(abs(zero + scale * (i - 2) / 10 - x) <= .6
                               for i, x in enumerate(ticks)), f"{panel.locus}: check linear axis")
    return zero, scale


def _spans(pixels, start, stop):
    for y in range(start, stop):
        xs = [x for x in range(MIN_X, MAX_X + 1) if pixels[x, y] == BLACK]
        # Ignore the thin upper and lower portions of the point squares.
        if len(xs) > 20:
            _require(xs[-1] - xs[0] + 1 == len(xs), f"Non-contiguous bar at row {y}")
            yield y, xs[0], xs[-1]


def _side(left, right):
    return "both" if left and right else "left" if left else "right" if right else "none"


def _measure(pixels, y, left, right):
    square = [x for x in range(left, right + 1)
              if all(pixels[x, j] == BLACK for j in range(y - 3, y + 4))]
    _require(len(square) in (7, 8, 16) and square[-1] - square[0] + 1 == len(square),
             f"Ambiguous point at row {y}")
    center = (square[0] + square[-1]) / 2
    # Require wings above *and* below the visible end of the horizontal bar.
    def arrow(edge, inward):
        return all(any(pixels[edge + inward * i, y + j] == BLACK for i in range(1, 6))
                   for j in (-2, -1, 1, 2))

    side = _side(arrow(left, 1), arrow(right, -1))
    boundary = _side(left == MIN_X, right == MAX_X)
    if side == "none":
        _require(abs(center - (left + right) / 2) <= .5, f"Asymmetric bar at row {y}")
        radius = (right - left) / 2
        status = "visible_lower_bound" if boundary == "both" else "visible_span"
    else:
        _require(side != "both" and boundary != "both", f"Both endpoints obscured at row {y}")
        radius = right - center if side == "left" else center - left
        _require(radius > (right - left) / 2, f"Check arrow orientation at row {y}")
        status = "opposite_radius"
    return center, radius, side, boundary, status


def extract(pdf: Path) -> list[dict]:
    """Return one record per plotted cohort, retaining the measured geometry."""
    _require(sha256(pdf.read_bytes()).hexdigest() == PDF_SHA256, "P107 supplement checksum mismatch")
    reader = PdfReader(pdf)
    records = []
    for page, panels in PANELS.items():
        images = {image.name: image.image for image in reader.pages[page - 1].images}
        _require(set(images) == {p.image for p in panels}, f"Unexpected raster set on page {page}")
        for p in panels:
            im = images[p.image]
            _require(im.size == (1000, 350) and im.mode == "RGB"
                     and sha256(im.tobytes()).hexdigest() == p.pixel_sha256,
                     f"{p.image}: verify the PDF and reader versions")
            pixels = im.load()
            zero, scale = _axis(pixels, p)
            # Bottom grey divider separates the study rows from the printed diamond.
            divider = {2: 223, 7: 258, 8: 260}[len(p.cohorts)]
            bars = list(_spans(pixels, 65, divider))
            _require(len(bars) == len(p.cohorts), f"{p.locus}: cohort count differs")
            _, a, b = max(_spans(pixels, divider + 1, 284), key=lambda span: span[2] - span[1])
            for cohort, (y, left, right) in zip(p.cohorts, bars, strict=True):
                x, radius, side, boundary, status = _measure(pixels, y, left, right)
                records.append(dict(marker=p.marker, cohort=cohort, effect=(x - zero) / scale,
                                    se=radius / (scale * Z95), clipped=side != "none", side=side,
                                    boundary=boundary, se_status=status, figure=54 if page == 46 else 55,
                                    locus=p.locus, coord=p.coord, y=y, x=x, left=left, right=right,
                                    axis_zero=zero, pixels_per_unit=scale, ticks=list(p.ticks),
                                    diamond_x=(a + b) / 2, diamond_effect=((a + b) / 2 - zero) / scale,
                                    image=p.image, pixel_sha256=p.pixel_sha256))
    _require([(r["locus"], r["cohort"], r["side"]) for r in records if r["clipped"]]
             == [("SLC50A1", "Bonn", "left"), ("SLC50A1", "GERAD", "right")], "Unexpected arrows")
    _require([(r["locus"], r["cohort"]) for r in records if r["boundary"] == "both"]
             == [("CLU", "Bonn")], "Unexpected double boundary")
    return records
