"""Check the installed paper-era scientific modules and call the original IntOGen Click CLI."""
import csv
import hashlib
import importlib.metadata
import importlib.util
import json
from pathlib import Path
import random
import sys


def sha(path):
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024*1024), b""):
            h.update(block)
    return h.hexdigest()


def refine(folder, details):
    """Run the release refinement, retaining the first grid optimum when its guard fails."""
    import numpy as np
    from intogen_combination import grid_optimizer as go
    from intogen_combination.config import METHODS
    from intogen_combination.evaluation.enrichment import Evaluation_Enrichment

    def rows(name):
        with (folder / name).open(encoding="utf8", newline="") as stream:
            return list(csv.DictReader(stream, delimiter="\t"))

    grid, = rows("grid.tsv")
    rejected = {r["METHOD"] for r in rows("method-qc.tsv") if r["EXCLUDED"] == "true"}
    ranking = {}
    for vote in rows("ballots.tsv"):
        ranking.setdefault(vote["METHOD"], {})[vote["SYMBOL"]] = int(vote["RANK"])
    for method in METHODS:
        if method in rejected or method not in ranking:
            ranking[method] = {}
    evaluator = Evaluation_Enrichment(1.0)

    def objective(w):
        return -go.calculate_objective_function(ranking, evaluator, dict(zip(METHODS, w)))

    start = np.array([float(grid[m]) for m in METHODS])
    initial = objective(start)
    if not np.isclose(initial, float(grid["Objective_Function"]), atol=1e-12, rtol=0):
        raise ValueError("The release and Java grid objectives disagree. Check the census and ballots.")
    # v2023 does not pass the rejected set to optimize_with_seed. It uses it at acceptance.
    result = go.optimize_with_seed(objective, start)
    if not np.isfinite(result.fun) or not np.isfinite(result.x).all():
        raise ValueError("Nonfinite SciPy refinement")
    valid = go.satisfy_constraints(result.x, low_quality=rejected)
    use = result.fun <= initial and valid
    selected = result.x if use else start
    with (folder / "weights.tsv").open("x", encoding="utf8", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow([*METHODS, "Objective_Function"])
        writer.writerow([*selected, result.fun if use else initial])
    details.update(grid_objective=float(initial), candidate_objective=float(result.fun),
                   passed_release_constraints=bool(valid), selected="refinement" if use else "grid")


def main():
    mode, source, manifest, runtime, seed, *args = sys.argv[1:]
    if mode == "ballots":
        sys.path.insert(0,str(Path(source) / "combination"))
    spec = importlib.util.find_spec("intogen_combination")
    if spec is None or spec.origin is None:
        raise ModuleNotFoundError("intogen_combination is required in the selected Python environment")
    root = Path(spec.origin).resolve().parent
    for name, expected in json.loads(Path(manifest).read_text()).items():
        path = root / name
        if not path.is_file():
            raise FileNotFoundError(f"Missing installed IntOGen source: {name}")
        if sha(path)!=expected:
            raise ValueError(f"Installed source differs from release v2023: {name}")
    if mode == "ballots":
        from intogen_combination import parser
        from intogen_combination.config import METHODS
        directory, count, *methods = args
        files = dict(zip(methods[::2],methods[1::2]))
        ranking, pvals = parser.parse(number_top=int(count),strict=True,**files)
        with (Path(directory)/"ballots.tsv").open("w",newline="") as f:
            writer = csv.writer(f,delimiter="\t",lineterminator="\n")
            writer.writerow(["METHOD","SYMBOL","RANK"])
            for method, votes in ranking.items():
                writer.writerows((method,gene,rank) for gene,rank in votes.items())
        with (Path(directory)/"pvalues.tsv").open("w",newline="") as f:
            writer = csv.writer(f,delimiter="\t",lineterminator="\n")
            writer.writerow(["SYMBOL"]+["PVALUE_"+m for m in METHODS]+["QVALUE_"+m for m in METHODS])
            for gene,values in pvals.items():
                writer.writerow([gene]+[values.get(m,("", ""))[i] for i in (0,1) for m in METHODS])
        details = dict(python=sys.version,verified_source_files=len(json.loads(Path(manifest).read_text())),
                       pandas=importlib.metadata.version("pandas"),number_top=int(count),
                       source_gene_rows=len(pvals),source_method_ballots=sum(map(len,ranking.values())))
        Path(runtime).write_text(json.dumps(details,indent=2)+"\n")
        return
    from intogen_combination import main as original
    from intogen_combination import schulze_strongest_path_cython
    import numpy as np
    version = {pkg: importlib.metadata.version(pkg) for pkg in ["numpy","pandas","scipy","statsmodels","configobj","click"]}
    if seed != "-":
        random.seed(int(seed))
        np.random.seed(int(seed))
    details = dict(python=sys.version, dependency_versions=version,
                   schulze_binary_sha256=sha(Path(schulze_strongest_path_cython.__file__)),
                   verified_source_files=len(json.loads(Path(manifest).read_text())))
    if mode == "refine":
        details["seed"] = int(seed)
        refine(Path(args[0]), details)
        Path(runtime).write_text(json.dumps(details, indent=2)+"\n")
        return
    Path(runtime).write_text(json.dumps(details,indent=2)+"\n")
    original.cli.main(args=args,prog_name="intogen-combine",standalone_mode=False)


if __name__=="__main__":
    try:
        main()
    except (FileNotFoundError,ImportError,importlib.metadata.PackageNotFoundError) as exc:
        print("SKIP3. Restore the v2023 runtime or the listed reference.",exc,file=sys.stderr)
        sys.exit(3)
