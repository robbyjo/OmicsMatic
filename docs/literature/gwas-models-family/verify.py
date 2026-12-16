# Run after check-h2gene.R and check-epixcan.R in distinct working directories.
import argparse, csv, hashlib, json, math, subprocess
from pathlib import Path

def read(path):
    with path.open(encoding="utf-8") as source:
        return list(csv.DictReader(source, delimiter="\t"))

def check(jar, java, her, epi, report):
    def run(folder, args):
        dest = folder / report.stem
        subprocess.run([java, "-jar", jar, *args, "--out", dest, "--no-log", "--no-config"],
                       cwd=folder, check=True)
        return dest

    h = run(her, ["h2gene", "partition", "--ld", "ld.tsv", "--genes", "genes.tsv",
                  "--variants", "variants.tsv", "--draws", "draws.tsv"])
    e = run(epi, ["epixcan", "train", "--samples", "samples.tsv", "--priors", "priors.tsv",
                  "--start", "2000000", "--end", "2000000", "--max-weight", "4.69",
                  "--lambdas", "1,.5,.25,.12,.08,.04,.02,.01,.005,.001"])
    results = {}

    def compare(name, reference, tested, keys, columns, tolerance):
        expected = read(reference)
        actual = read(tested)
        assert len(expected) == len(actual) > 0
        maxima = {}
        for left, right in zip(expected, actual):
            for key in keys:
                assert left[key] == right[key], (key, left, right)
            for col, field in columns.items():
                err = abs(float(left[col]) - float(right[field]))
                assert math.isfinite(err) and err <= tolerance, (name, col, err, left, right)
                maxima[col] = max(maxima.get(col, 0), err)
        results[name] = dict(rows=len(expected), max_absolute_error=maxima, absolute_tolerance=tolerance)

    compare("h2gene_draws", her/"expected.tsv", h/"samples.tsv", ["draw","gene"],
            {"hsq":"hsq", "ncausal":"ncausal"}, 1e-12)
    compare("h2gene_summary", her/"stats.tsv", h/"genes.tsv", ["gene"],
            {"mean":"H2GENE_ALL_MEAN", "sd":"H2GENE_ALL_SD", "causes":"H2GENE_Ncausal_MEAN"}, 1e-12)
    for table, cols in (("weights",["penalty_factor","weight"]), ("cv",["lambda","mse","se"]),
                        ("model",["lambda","intercept"]), ("predictions",["held_out","fitted"])):
        compare("epixcan_"+table, epi/(table+".tsv"), e/(table+".tsv"),
                ["variant"] if table=="weights" else [], {k:k for k in cols}, 1e-6)
    assert float(read(e/"model.tsv")[0]["lambda"]) == float(read(epi/"model.tsv")[0]["lambda"])
    with jar.open("rb") as f:
        sha = hashlib.file_digest(f,"sha256").hexdigest()
    report.write_text(json.dumps(dict(jar_sha256=sha, results=results),indent=2)+"\n",encoding="utf-8")

if __name__=="__main__":
    args = argparse.ArgumentParser()
    for key in ("jar","java","her","epi","report"):
        args.add_argument("--"+key, required=True, type=Path)
    check(**{k:v.resolve() for k,v in vars(args.parse_args()).items()})
