# SPDX-License-Identifier: GPL-3.0-or-later
"""Check native batch calibration with published intercepts, pinned fits and a synthetic large panel."""

import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import subprocess
import sys
from urllib.error import URLError

import check_panels
import check_papers


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def require(ok, message):
    if not ok:
        raise ValueError(message)


def large_panel(cmd, root):
    """Exact line with 1,100 strong markers and four external intercepts from R001."""
    root.mkdir()
    model, panel, tests = (root / s for s in ("models.tsv", "panel.tsv", "tests.tsv"))
    n = 1_100_000
    external = dict(Iceland=.97, UK=1.01, Denmark=1.01, Norway=1.02)
    model.write_bytes((check_panels.MODEL + "\n"
                       "demo as-estimated fit 2000000 200 30 paired\n"
                       + "".join(f"{k} as-estimated {v} NA NA NA 1\n" for k, v in external.items()))
                      .replace(" ", "\t").encode())
    with panel.open("w", encoding="ascii", newline="") as f:
        f.write(check_panels.PANEL.replace(" ", "\t") + "\n")
        xx = xy = 0
        for i in range(n):
            strong = i % 1000 == 999
            ld = 1024 if strong else 2 + i % 92
            x = (i % 31) - 15
            # Deliberately change the scale in the held-out tail. The full fit must use both sets.
            y = x * (6 if strong else 5)
            xx += x*x
            xy += x*y
            f.write(f"demo\tv{i}\t{1.125+ld/32}\t{ld}\t{1+i%13}\t400000\t{x/128}\t{y/512}\n")
    scale = xy/(4*xx)
    tests.write_bytes((check_panels.TARGET + " EA\n"
                       "demo left -2 .5 NA G\ndemo right 1 .125 NA C\ndemo zero 0 1 NA T\n"
                       + "".join(f"{k} a NA NA 4 A\n" for k in external)).replace(" ", "\t").encode())
    dest = root / "result"
    subprocess.run([*cmd, "--models", model, "--panel", panel, "--input", tests, "--out", dest], check=True)

    def read(name):
        with (dest / name).open(encoding="utf-8", newline="") as f:
            return list(csv.DictReader(f, delimiter="\t"))

    def check(row, **expected):
        for k, v in expected.items():
            require(math.isclose(float(row[k]), v, rel_tol=1e-9, abs_tol=0),
                    f"{row['ANALYSIS']} expected {k}={v}, got {row[k]}")

    models = read("models.tsv")
    require([r["ANALYSIS"] for r in models] == ["demo", *external], "Missing or reordered model")
    check(models[0], INTERCEPT=1.125, H2=.15625, PANEL_ROWS=n, STEP1_ROWS=n-1100,
          SCALE=scale, SUM_XY=xy/65536, SUM_XX=xx/16384, BLOCKS=200)
    for row in models[1:]:
        check(row, APPLIED=external[row["ANALYSIS"]])
    obs = read("adjusted.tsv")
    require([r["EA"] for r in obs] == list("GCTAAAA") and all(r["Status"] == "OK" for r in obs),
            "Unexpected allele or skipped test")
    for row, marker, b, se in zip(obs[:3], ["left", "right", "zero"], [-2, 1, 0], [.5, .125, 1], strict=True):
        require(row["ANALYSIS"] == "demo" and row["MARKER"] == marker, "Panel target identity")
        chi = (b/se)**2/1.125
        check(row, ADJUSTED_BETA=b*scale, ADJUSTED_SE=se*scale*math.sqrt(1.125),
              ADJUSTED_CHI2=chi, P=math.erfc(math.sqrt(chi/2)))
    for row, (k, factor) in zip(obs[3:], external.items(), strict=True):
        require(row["ANALYSIS"] == k and row["MARKER"] == "a", "External target identity")
        check(row, ADJUSTED_CHI2=4/factor, P=math.erfc(math.sqrt(2/factor)))
    return dict(n=n, step1=n-1100, blocks=200, intercept=1.125, h2=.15625, paired_scale=scale,
                external=external, targets=len(obs), inputs={p.name: sha(p) for p in (tests, model, panel)},
                outputs={name: sha(dest / name) for name in ("models.tsv", "adjusted.tsv")})


def verify(args):
    root = args.out.resolve()
    root.mkdir(parents=True, exist_ok=False)
    jar = args.jar.resolve()
    jar_hash = sha(jar)
    cmd = [args.java, "-Xmx1500m", "-jar", jar, "ldsc-tools", "calibrate"]
    panels = check_panels.validate(cmd, root / "panels")
    papers = check_papers.validate(cmd, root / "papers")
    scale_test = large_panel(cmd, root / "scale_test")
    require(sha(jar) == jar_hash, "Executable changed during verification")
    report = dict(jar_sha256=jar_hash, verifier_sha256=sha(Path(__file__)),
                  source_sha256=sha(Path(check_papers.__file__)), control_sha256=sha(Path(check_panels.__file__)),
                  books=check_papers.BOOKS, papers=papers, panels=panels, scale_test=scale_test)
    with (root / "comparison.json").open("x", encoding="utf-8") as f:
        json.dump(report, f, ensure_ascii=False, indent=2, allow_nan=False, sort_keys=True)
        f.write("\n")
    print(f"Checked {panels['models']} control models, {papers['targets']} workbook-based tests and {scale_test['n']} simulated rows.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--java", default="java")
    parser.add_argument("--jar", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    try:
        verify(parser.parse_args())
    except (FileNotFoundError, TimeoutError, URLError) as exc:
        print(f"SKIP3. Restore Java, JAR, test fixtures and workbook access. Retry in a fresh directory. {exc}",
              file=sys.stderr)
        sys.exit(3)
    except (ValueError, OSError, KeyError, IndexError, subprocess.SubprocessError) as exc:
        print(f"FAIL2. Check table versions and the failed comparison. Retry in a fresh directory. {exc}",
              file=sys.stderr)
        sys.exit(2)
