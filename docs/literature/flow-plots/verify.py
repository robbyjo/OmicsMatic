"""Offline numerical comparison of flow-plots with R layouts and pinned plot tables."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import subprocess
import sys
import tempfile
from xml.etree import ElementTree as ET

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import alluvial_data
import chord_data
import circos_data


def sources():
    pmc = alluvial_data.PMC + "PMC11631754.1/"
    return {
        **alluvial_data.P086, **alluvial_data.P165,
        "41588_2024_2019_MOESM4_ESM.xlsx": (pmc + "41588_2024_2019_MOESM4_ESM.xlsx",
            "8461899b50e85766188f0d98cb983558b0f0715d20b253900caf516684361b6e"),
        "41588_2024_2019_MOESM7_ESM.xlsx": (pmc + "41588_2024_2019_MOESM7_ESM.xlsx",
            "c0f1969403882e0567486b6a4fe8524134d194d39e4ae5dad321a7a57272d380"),
        "Figure5D.R": ("https://raw.githubusercontent.com/boxiangliulab/AIDA_phase1_sQTL/"
            "81c54ad947c843d78255ba8ac623f79a6863df43/Figures/Figure5/Figure5D.R",
            "e596a3334cd96763c5b41e492733902e5e72926500b3d359bdaf512daba368f9"),
        "circos-src.tar": ("https://deb.debian.org/debian/pool/main/c/circos/circos_0.69.9+dfsg.orig.tar.xz",
            "a4203ffd2659188fb65f977764f3ece9868f7e304a2696fe4eb1f7c3f8dde07e"),
    }


def require(ok, detail):
    if not ok:
        raise ValueError(detail)


def digest(p):
    with p.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def write(p, names, rows):
    with p.open("x", encoding="utf8", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(names.split())
        w.writerows(rows)


def read(p):
    with p.open(encoding="utf8") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def fixtures(d):
    edges = [("A", "X"), ("A", "Y"), ("B", "X"), ("A", "Z"), ("B", "Y"), ("B", "Z"), ("C", "X")]
    write(d/"weighted.tsv", "id source target weight",
          [(f"w{i}", a, b, i) for i, (a, b) in enumerate(edges, 1)])
    # Diagnostic spans, not cytogenetic lengths. Keep coordinates unchanged.
    ends = {}
    for r in read(d/"pairs.tsv"):
        for side, field in enumerate(("source", "target"), 1):
            key = r[field]
            ends[key] = max(ends.get(key, 0), int(r[f"end{side}"]))
    write(d/"bounds.tsv", "sector start end", [(key, 0, end) for key, end in ends.items()])


def check_geometry(tag, actual, expected, labels, numbers, angles):
    require(len(actual) == len(expected) > 0, (tag, len(actual), len(expected)))
    worst = 0.0
    for row, ref in zip(actual, expected):
        for key in labels:
            require(row[key] == ref[key], (tag, key, row, ref))
        for key in numbers:
            require(float(row[key]) == float(ref[key]), (tag, key, row, ref))
        for key in angles:
            diff = abs(math.remainder(float(row[key]) - float(ref[key]), 360))
            require(diff < 1e-9, (tag, key, diff, row, ref))
            worst = max(diff, worst)
    return dict(rows=len(actual), max_degree_error=worst)


def sectors(d, path, tag):
    return check_geometry(tag, read(path/"sectors.tsv"), read(d/(tag+"_sectors.ref")),
                          ["sector"], ["start", "end"], ["angle_start", "angle_end"])


def compare_chord(d, name, run):
    modes = {}
    for mode in ("default", "asis", "weight"):
        tag = name+"_"+mode
        path = run("chord", tag, d/(name+".tsv"), "--sort", mode)
        reference = read(d/(tag+".ref"))
        actual = read(path/"links.tsv")
        require(len(actual) == len(reference) > 0, tag)
        for a, b in zip(actual, reference):
            require((a["id"], a["source"], a["target"]) == (b["id"], b["rn"], b["cn"]), tag)
            for field, key in zip(("weight","o1","o2","end1","end2"), ("value1","o1","o2","x1","x2")):
                require(float(a[field]) == float(b[key]), (tag, field, a, b))
            for k in ("1","2"):
                require(float(a["start"+k]) == float(b["x"+k]) - float(b["value1"]), tag)
        modes[mode] = dict(links=len(actual), sectors=sectors(d, path, tag))
    return modes


def compare_links(d, name, run):
    path = (run(name, name, d/"circos.txt", "--sectors", d/"karyotype.txt", "--tracks", d/"values.txt")
            if name == "circos" else run("links", name, d/"pairs.tsv", "--sectors", d/"bounds.tsv"))
    fields = ["start1", "end1", "start2", "end2"]
    result = dict(sectors=sectors(d, path, name),
                  links=check_geometry(name, read(path/"links.tsv"), read(d/(name+".ref")),
                                       ["id", "source", "target"], fields, ["angle_"+k for k in fields]))
    if name == "circos":
        result["bins"] = check_geometry(name, read(path/"tracks.tsv"), read(d/"values.ref"),
                                        ["track", "sector"], ["start", "end", "value", "max"],
                                        ["angle_start", "angle_end"])
    return result


def compare_alluvial(d, name, summary, run):
    """Check the prepared table margins and both layers of each ggalluvial plot."""
    import hashlib
    import math

    stages = summary['stages']
    source = d / (name + '.tsv')
    require(hashlib.sha256(source.read_bytes()).hexdigest() == summary['tsv_sha256'],
            f'{name} prepared input changed')
    paths = read(source)
    require(len(paths) == summary['rows'] and len(stages) == 2, f'{name} input dimensions')
    margins = {(stage, label): weight for stage in stages
               for label, weight in summary['stage_totals'][stage].items()}
    total = summary['total_weight']
    require(all(sum(summary['stage_totals'][s].values()) == total for s in stages),
            f'{name} inconsistent stage totals')
    # The prepared tables contain integer weights. Every position is integral or
    # a half-integer. Only proportions need a tolerance for R TSV serialization.
    numeric = ('x', 'deposit', 'weight', 'ymin', 'y', 'ymax', 'prop')
    modes = {}
    for mode in ('alphabetical', 'input'):
        tag = name + '_' + mode
        directory = run('alluvial', tag, source, '--stages', ','.join(stages), '--order', mode)
        evidence = {}
        for table in ('strata', 'lodes'):
            expected = read(d / f'{tag}_{table}.ref')
            actual = read(directory / f'{table}.tsv')
            is_path = table == 'lodes'
            n = len(stages) * len(paths) if is_path else len(margins)
            require(len(expected) == len(actual) == n > 0, f'{tag} {table} row count')
            numbers = numeric + (('alluvium',) if is_path else ())
            strings = ('stage', 'stratum') + (('id', 'fill') if is_path else ())
            fields = set(numbers + strings)
            errors = dict.fromkeys(numbers, 0.0)
            observed = {}
            for i, (a, r) in enumerate(zip(actual, expected)):
                where = f'{tag} {table} row {i+1}'
                require(set(a) == set(r) == fields, f'{where} output schema')
                for field in strings:
                    require(a[field] == r[field], f'{where} {field}: {a[field]!r} vs {r[field]!r}')
                for field in numbers:
                    error = abs(float(a[field]) - float(r[field]))
                    tolerance = 1e-12 if field == 'prop' else 0
                    require(math.isfinite(error) and error <= tolerance,
                            f'{where} {field}: {a[field]} vs {r[field]}')
                    errors[field] = max(errors[field], error)
                stage = a['stage']
                key = stage, a['stratum']
                weight = float(a['weight'])
                require(float(a['ymax']) - float(a['ymin']) == weight and
                        float(a['y']) == float(a['ymin']) + weight / 2 and
                        abs(float(a['prop']) - weight / total) <= 1e-12,
                        f'{where} geometry or proportion')
                if is_path:
                    axis, row = divmod(i, len(paths))
                    path = paths[row]
                    require(stage == stages[axis] and int(a['x']) == axis + 1 and
                            int(a['alluvium']) == row + 1 and a['id'] == path['id'] and
                            a['stratum'] == path[stage] and weight == float(path['weight']),
                            f'{where} source path')
                observed[key] = observed.get(key, 0) + weight
            require(observed == margins, f'{tag} {table} category totals')
            evidence[table] = dict(rows=n, exact_text_fields=list(strings),
                                   max_absolute_errors=errors, prop_tolerance=1e-12)
        modes[mode] = evidence
    return dict(source=summary, comparisons=modes)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("source","jar","out"):
        parser.add_argument("--"+arg, type=Path, required=True)
    parser.add_argument("--java", default="java")
    parser.add_argument("--rscript", default="Rscript")
    args = parser.parse_args()
    source, jar = args.source.resolve(), args.jar.resolve()
    files = {}
    for name, (url, sha) in sources().items():
        path = source/name
        require(digest(path) == sha, f"Restore original {name} from {url}")
        files[name] = dict(url=url, bytes=path.stat().st_size, sha256=sha)
    plots = {}
    results = dict(jar_sha256=digest(jar), inputs=files, plots=plots)
    with tempfile.TemporaryDirectory() as directory:
        d = Path(directory)
        def run(mode, tag, path, *flags):
            dest = d/("plot_"+tag)
            subprocess.run([args.java, "-jar", jar, "flow-plots", mode, "--input", path,
                            *flags, "--out", dest, "--no-config", "--no-log"], cwd=d, check=True, timeout=90)
            svg = dest/"plot.svg"
            require(ET.parse(svg).getroot().tag == "{http://www.w3.org/2000/svg}svg", tag)
            require(json.loads((dest/"analysis-status.json").read_bytes())["exit_code"] == 0, tag)
            plots[tag] = digest(svg)
            return dest

        a = alluvial_data.prepare(source, d/"P086.tsv")
        b = alluvial_data.prepare_p165(source, d/"P165.tsv")
        chords = chord_data.prepare(source, d/"chords.tsv")
        pairs = chord_data.prepare_p073(source, d/"pairs.tsv")
        circos = circos_data.prepare(source, d)
        fixtures(d)
        subprocess.run([args.rscript, "--vanilla", HERE/"reference.R"], check=True, cwd=d, timeout=240)
        results["reference_runtime"] = (d/"runtime.txt").read_text().splitlines()
        results["P086"] = compare_alluvial(d, "P086", a, run)
        results["P165"] = compare_alluvial(d, "P165", b, run)
        results["chords"] = dict(source=chords, comparisons=compare_chord(d, "chords", run))
        results["weighted"] = compare_chord(d, "weighted", run)
        results["pairs"] = dict(source=pairs, comparisons=compare_links(d, "pairs", run))
        results["circos"] = dict(source=circos, comparisons=compare_links(d, "circos", run),
                                 scope="Native plot input and geometry check against R. Perl Circos execution skipped.")
    require(digest(jar) == results["jar_sha256"], "JAR changed")
    report = json.dumps(results, allow_nan=False, ensure_ascii=False, indent=2)
    with args.out.open("x", encoding="utf8") as f:
        f.write(report+"\n")


if __name__ == "__main__":
    try:
        main()
    except FileNotFoundError as exc:
        print("SKIP3. Restore the missing file or install the required runtime.", exc, file=sys.stderr)
        sys.exit(3)
