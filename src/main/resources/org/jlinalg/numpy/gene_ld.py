"""Original NumPy 1.23.5 calculation of diploid allele frequency and signed genotype LD."""
import csv
import gzip
import json
import math
from pathlib import Path
import sys
import warnings


def table(path):
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt", encoding="utf-8", newline="") as stream:
        yield from csv.reader(stream, delimiter="\t")


def dosage(token, line):
    token = token.strip()
    if token.lower() in {"", ".", "na", "nan"}:
        return math.nan
    try:
        value = float(token)
    except ValueError:
        raise ValueError(f"Invalid dosage at genotype line {line}") from None
    if not math.isfinite(value) or not 0 <= value <= 2:
        raise ValueError(f"Expected a diploid dosage in [0,2] at genotype line {line}")
    return value


def select_samples(path):
    it = table(path)
    if next(it, None) != ["id"]:
        raise ValueError("Expected an LD sample file headed id")
    ids = set()
    for line, fields in enumerate(it, 2):
        if len(fields) != 1 or not fields[0].strip() or fields[0] in ids:
            raise ValueError(f"Invalid or duplicate LD sample at line {line}")
        ids.add(fields[0])
    if not ids:
        raise ValueError("The LD sample list is empty")
    return ids


def read_genotypes(np, path, selection):
    it = table(path)
    header = next(it, [])
    if len(header) < 2 or header[0] != "id" or any(not x.strip() for x in header) or len(set(header)) != len(header):
        raise ValueError("Supply id followed by distinct nonempty variant names")
    n = sum(1 for _ in it)
    if not n:
        raise ValueError("Supply at least one genotype row")
    x = np.empty((n, len(header)-1), dtype=np.float64)
    mask = np.ones(n, dtype=bool)
    ids = set()
    it = table(path)
    if next(it, None) != header:
        raise ValueError("Genotype header changed during reading")
    rows = 0
    for i, fields in enumerate(it):
        if i >= n or len(fields) != len(header) or not fields[0].strip() or fields[0] in ids:
            raise ValueError(f"Unexpected width, blank or duplicate sample at genotype line {i+2}")
        ids.add(fields[0])
        mask[i] = selection is None or fields[0] in selection
        x[i] = [dosage(t, i+2) for t in fields[1:]]
        rows += 1
    if n != rows or (selection is not None and not selection.issubset(ids)):
        raise ValueError("Check the genotype row count and LD sample IDs")
    return header[1:], x, mask


def run(np, args):
    matrix, version, missing, identity, subset = args
    selection = select_samples(subset) if subset else None
    names, x, mask = read_genotypes(np, matrix, selection)
    n, m = x.shape
    y = x if subset == "" else x[mask]
    n_ld = y.shape[0]
    called = np.count_nonzero(~np.isnan(x), axis=0)
    ld_called = np.count_nonzero(~np.isnan(y), axis=0)
    if missing == "error" and np.any(called != n):
        raise ValueError("Missing diploid dosage with --missing error")
    with warnings.catch_warnings(), np.errstate(invalid="ignore", divide="ignore"):
        warnings.simplefilter("ignore", RuntimeWarning)
        mean = np.nanmean if missing == "mean" else np.mean
        af = mean(x, axis=0) / 2
        maf = np.minimum(af, 1-af)
        xlo, xhi = np.nanmin(x, axis=0), np.nanmax(x, axis=0)
        ylo, yhi = np.nanmin(y, axis=0), np.nanmax(y, axis=0)
        eligible = (ld_called > 0) & ((missing == "mean") | (ld_called == n_ld)) & (n_ld >= 2)
        variable = eligible & (ylo < yhi)
        fill = eligible & (identity == "true") & (xlo < xhi) & (ylo == yhi) & ((ylo == 0) | (ylo == 2))
        if missing == "mean" and np.any(ld_called != n_ld):
            y = np.where(np.isnan(y), np.nanmean(y, axis=0), y)
        ld = np.full((m,m), np.nan)
        # An exactly symmetric export allows the downstream COAST-SS reader to check both axes.
        if np.any(variable):
            r = np.atleast_2d(np.corrcoef(y[:,variable], rowvar=False))
            r = np.tril(r) + np.tril(r,-1).T
            indices = np.flatnonzero(variable)
            finite_diagonal = np.flatnonzero(np.isfinite(np.diag(r)))
            r[finite_diagonal,finite_diagonal] = 1.
            ld[np.ix_(indices,indices)] = r
        valid = np.isfinite(np.diag(ld)) | fill
        ld[np.ix_(fill,valid)] = 0.
        ld[np.ix_(valid,fill)] = 0.
        ix = np.flatnonzero(fill)
        ld[ix,ix] = 1.
    with open("frequencies.tsv","w",encoding="utf8",newline="") as a, open("ld.tsv","w",encoding="utf8",newline="") as b:
        freq = csv.writer(a, delimiter="\t", lineterminator="\n")
        corr = csv.writer(b, delimiter="\t", lineterminator="\n")
        freq.writerow(["id","n_called","counted_af","maf","ld_n_called","identity_completed"])
        corr.writerow(["id",*names])
        for j, name in enumerate(names):
            freq.writerow([name,called[j],af[j],maf[j],ld_called[j],str(bool(fill[j])).lower()])
            corr.writerow([name,*ld[j]])
    notes = []
    if (called < n).any():
        notes.append(f"Missing diploid dosage in {(called < n).sum()} variant(s). Check n_called and the recorded {missing} policy.")
    if (~valid).any():
        notes.append(f"Undefined signed LD for {(~valid).sum()} variant(s). Inspect missing calls and dosage variance.")
    if fill.any():
        notes.append(f"Identity completion applied to {fill.sum()} variant(s). Inspect identity_completed before interpreting LD.")
    Path("warnings.txt").write_text("".join(t+"\n" for t in notes), encoding="utf8")
    runtime = dict(numpy=np.__version__, python=sys.version.split()[0], samples=n, variants=m, ld_samples=n_ld,
                   missing_policy=missing, identity_completed=int(fill.sum()), undefined_ld=int((~valid).sum()))
    Path("runtime.json").write_text(json.dumps(runtime,indent=2)+"\n", encoding="utf8")


if __name__ == "__main__":
    try:
        import numpy as np
        if np.__version__ != sys.argv[2]:
            raise ImportError(f"Requested NumPy {sys.argv[2]}, found {np.__version__}")
    except (ImportError, OSError) as err:
        Path("problem.txt").write_text(f"{err}. Supply a Python interpreter with the requested NumPy release",encoding="utf8")
        sys.exit(3)
    try:
        run(np, sys.argv[1:])
    except (OSError, ValueError, csv.Error) as err:
        Path("problem.txt").write_text(str(err),encoding="utf8")
        sys.exit(2)
