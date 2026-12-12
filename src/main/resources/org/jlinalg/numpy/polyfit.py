"""Run the real unweighted degree-one numpy.polyfit and report its full diagnostics."""
import csv
import gzip
import json
from pathlib import Path
import sys
import warnings


def fail(message, code):
    Path("problem.txt").write_text(message, encoding="utf-8")
    return code


def main(path, version):
    try:
        import numpy as np
    except (ImportError, OSError) as error:
        return fail(f"Cannot import numpy=={version}. Install it in the selected interpreter. {error}", 3)
    if np.__version__ != version:
        return fail(f"Requested numpy=={version}, found {np.__version__}. Supply the matching interpreter", 3)

    groups = {}
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", encoding="utf-8", newline="") as source:
        rows = csv.reader(source, delimiter="\t", quoting=csv.QUOTE_NONE)
        if next(rows, None) != ["series", "x", "y"]:
            return fail("Expected tab-separated header series, x, y", 2)
        for number, row in enumerate(rows, 2):
            if len(row) != 3 or not row[0].strip():
                return fail(f"Invalid series or field count at line {number}", 2)
            try:
                point = (float(row[1]), float(row[2]))
            except ValueError:
                return fail(f"Invalid number in series {row[0]} at line {number}", 2)
            groups.setdefault(row[0], []).append(point)
    if not groups:
        return fail("Supply at least one row of observations", 2)

    with open("fits.tsv", "w", encoding="utf-8", newline="") as output, open(
            "warnings.txt", "w", encoding="utf-8") as notices:
        writer = csv.writer(output, delimiter="\t", lineterminator="\n")
        writer.writerow(["series","n","slope","intercept","rank","singular_1","singular_2","rcond","residual_ss"])
        for series, points in groups.items():
            x, y = np.asarray(points, dtype=np.float64).T
            if not np.isfinite(x).all():
                return fail(f"Series {series}: nonfinite x prevents the least-squares fit", 2)
            with warnings.catch_warnings(record=True) as observed:
                warnings.simplefilter("always")
                try:
                    coef, residual, rank, singular, cutoff = np.polyfit(x, y, 1, full=True)
                except (ArithmeticError, ValueError, SystemError, np.linalg.LinAlgError) as error:
                    return fail(f"Series {series}: original NumPy fit failed ({error}). Check the predictor scale", 2)
            for note in observed:
                print(f"{note.category.__name__} for {series}. {note.message}", file=notices)
            if rank < 2:
                print(f"RankWarning for {series}. Inspect the predictor range before interpreting its slope.", file=notices)
            elif singular[1] <= np.sqrt(np.finfo(float).eps) * singular[0]:
                print(f"Ill-conditioned fit for {series}. Inspect the range and units of x before interpreting coefficients.", file=notices)
            if not np.isfinite(coef).all():
                print(f"Nonfinite coefficients for {series}. Inspect nonfinite y and input scales.", file=notices)
            writer.writerow([series,len(x),coef[0],coef[1],rank,singular[0],singular[1] if len(singular)>1 else "",
                             cutoff,residual[0] if len(residual) else ""])
    libraries = {name: sorted(np.__config__.get_info(name).get("libraries", []))
                 for name in ("lapack_opt_info","lapack_ilp64_opt_info","openblas64__info","openblas_info")}
    Path("runtime.json").write_text(json.dumps(dict(numpy=version, python=sys.version.split()[0],
            lapack_libraries={key:value for key,value in libraries.items() if value}), indent=2) + "\n", encoding="utf-8")
    return 0


if __name__ == "__main__":
    try:
        sys.exit(main(Path(sys.argv[1]), sys.argv[2]))
    except (OSError, UnicodeError, csv.Error) as error:
        sys.exit(fail(f"Cannot read or write NumPy analysis files: {error}", 2))
