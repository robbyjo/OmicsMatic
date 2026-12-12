"""Reconstruct P007's observational age-conversion curves from the archived Charvet model."""
import argparse
import csv
import hashlib
import io
import json
import subprocess
import zipfile
from pathlib import Path

import numpy as np
from scipy.interpolate import PchipInterpolator
from sklearn.isotonic import IsotonicRegression


# The public Charvet script maps species to these colour labels before fitting its R model.
SPECIES = {
    "Human": ("Homo", "sapiens", "darkred"),
    "Chimpanzee": ("Pan", "troglodytes", "cornflowerblue"),
    "Bonobo": ("Pan", "paniscus", "lightsteelblue3"),
    "Gorilla": ("Gorilla", "gorilla", "black"),
    "Orangutan": ("Pongo", "pygmaeus", "darkorange"),
}

R_EXPORT = """
a <- commandArgs(trailingOnly=TRUE)
e <- new.env()
invisible(load(a[1], envir=e))
source <- read.delim(a[2], check.names=FALSE)
frame <- data.frame(observed=e$Model_y1[,1], event=e$Model_Event[,1], label=e$Col)
stopifnot(nrow(source)==nrow(frame), identical(is.na(source[[1]]),is.na(frame$observed)),
          max(abs(source[[1]]-frame$observed),na.rm=TRUE)<1e-10,
          max(abs(source[[2]]-frame$event))<1e-12, all(source[[3]]==frame$label))
model <- e$lm_heterocrhonies
dd <- predict(model)
modelrows <- as.integer(names(dd))
stopifnot(identical(modelrows,which(!is.na(frame$observed))),max(abs(dd-fitted(model)))<1e-10)
result <- data.frame(event=frame$event[modelrows], label=frame$label[modelrows], dd=unname(dd))
options(digits=17)
write.table(result, a[3], quote=FALSE, sep="\t", row.names=FALSE)
table17 <- as.data.frame(readxl::read_excel(a[4],skip=2))
age <- suppressWarnings(as.numeric(table17[["Age"]]))
corrected <- suppressWarnings(as.numeric(table17[["Age adjusted by Charvet et al.  (2023)"]]))
stopifnot(length(age)==nrow(table17),length(corrected)==nrow(table17))
# Preserve repeated plotted sample rows; no individual identifier is required for validation.
write.table(data.frame(species=table17$Species, age=age, human_age=corrected),a[5],
            quote=FALSE,sep="\t",row.names=FALSE)
"""


def rows(path):
    with path.open(newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def digest(path):
    with path.open("rb") as f:
        result = hashlib.sha256()
        for part in iter(lambda: f.read(4 << 20), b""):
            result.update(part)
    return result.hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--references", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--rscript", default="Rscript")
    parser.add_argument("--grid", choices=("common","pairwise"), default="common",
                        help="Published common intersection or sensitivity restricted to each human–ape pair.")
    args = parser.parse_args()
    ref, out = args.references, args.out
    out.mkdir(parents=True, exist_ok=False)
    event_path, ages_path = out / "events.tsv", out / "deposited-ages.tsv"
    subprocess.run([args.rscript, "--vanilla", "-e", R_EXPORT, str(ref / "Charvet-mortality-workspace.RData"),
                    str(ref / "Charvet-corresponding-ages.tsv"), str(event_path),
                    str(ref / "P007-Supplementary-Table-17.xlsx"), str(ages_path)], check=True)
    events = rows(event_path)
    with zipfile.ZipFile(ref / "AnAge-dataset.zip") as z:
        if b"AnAge Build 15" not in z.read("release.html"):
            raise ValueError("Expected AnAge build 15.")
        with z.open("anage_data.txt") as f:
            anage = {(r["Genus"], r["Species"]): r for r in csv.DictReader(io.TextIOWrapper(f), delimiter="\t")}
    funcs, bounds, units = {}, {}, {}
    for sp, (genus, species, label) in SPECIES.items():
        gestation = float(anage[(genus, species)]["Gestation/Incubation (days)"])
        subset = [r for r in events if r["label"] == label]
        x = np.array([float(r["event"]) for r in subset])
        y = (10 ** np.array([float(r["dd"]) for r in subset]) - gestation) / 365.0
        if len(x) < 2 or not np.isfinite(y).all():
            raise ValueError("Insufficient or invalid event-model observations for " + sp)
        unique = np.unique(x)
        # Repeated Model_Event values map to the original isotonic fit's single estimate.
        ir = IsotonicRegression(increasing=True).fit(x, y)
        funcs[sp] = PchipInterpolator(unique, ir.predict(unique), extrapolate=False)
        bounds[sp] = (float(unique[0]), float(unique[-1]))
        units[sp] = dict(events=len(x), unique_events=len(unique), gestation_days=gestation,
                         observed_event_range=list(bounds[sp]))
    grid = np.linspace(max(v[0] for v in bounds.values()), min(v[1] for v in bounds.values()), 2000)
    if grid[0] >= grid[-1]:
        raise ValueError("No common developmental-event range.")
    shared_range = [float(grid[0]), float(grid[-1])]
    with (out / "points.tsv").open("w", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(["series", "x", "y"])
        for sp in SPECIES:
            if args.grid == "pairwise":
                grid = np.linspace(max(bounds["Human"][0], bounds[sp][0]),
                                   min(bounds["Human"][1], bounds[sp][1]), 2000)
            human = funcs["Human"](grid)
            ape = funcs[sp](grid)
            if not np.isfinite(ape).all():
                raise ValueError("Unobserved grid values in " + sp)
            units[sp].update(model_event_range=[float(grid[0]), float(grid[-1])],
                             human_age_range=[float(human.min()), float(human.max())],
                             species_age_range=[float(ape.min()), float(ape.max())])
            for x, y in zip(human, ape):
                w.writerow([sp, repr(float(x)), repr(float(y))])
    meta = dict(grid_policy=args.grid, original_grid_points=2000, common_model_event_range=shared_range,
                archived_event_species_rows=len(events), reference_raw_event_rows=5157,
                species=units, source_table_rows=len(rows(ages_path)), points_sha256=digest(out / "points.tsv"),
                event_predictions_sha256=digest(event_path), original_table_ages_sha256=digest(ages_path))
    (out / "prepared.json").write_text(json.dumps(meta, indent=2) + "\n")


if __name__ == "__main__":
    main()
