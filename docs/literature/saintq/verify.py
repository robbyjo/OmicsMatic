"""Compare the pinned original release, its own example output, and P029 score selection."""
import argparse
import csv
import hashlib
import json
import os
from pathlib import Path
import subprocess
import tarfile
import openpyxl


def require(ok, detail):
    if not ok:
        raise ValueError(detail)


def sha(p):
    with p.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def read(p):
    with p.open(encoding="utf8", newline="") as stream:
        return list(csv.reader(stream, delimiter="\t"))


def keyed(lines):
    require(lines[0] == ["Bait", "Prey", "#Rep", "#Pep", "#Frag", "AvgP", "BFDR"], "score schema")
    result = {tuple(row[:2]): row[2:] for row in lines[1:]}
    require(len(lines) == 2461 and len(result) == 2460, "unexpected score count")
    return result


def main():
    parser = argparse.ArgumentParser()
    for name in ("java", "jar", "source", "work", "receipt"):
        parser.add_argument("--" + name, type=Path, required=True)
    a = parser.parse_args()
    base = a.work.resolve()
    base.mkdir()
    tar = a.source / "saintq.tgz"
    book = a.source / "p029.xlsx"
    require(sha(tar) == "4740a4efc63e25abeef991147b19f0f09c0241ce6491981dd5323bed24b4871d", "release SHA256")
    require(sha(book) == "63441aee238ba5b10553de2d17b6c164d14c10a1d64eeec48bf527314d869b03", "P029 SHA256")
    program = "saintq.exe" if os.name == "nt" else "saintq"
    params = "param_MSPLIT_frag_level"
    matrix = "MSPLIT_frag_level.tsv"
    scores = "scores_list__MSPLIT_frag_level.tsv__.tsv"
    example = "examples/msplit/fragment_intensity_analysis/"
    with tarfile.open(tar) as z:
        members = {m.name.split("/", 1)[1]: m for m in z if m.isfile() and "/" in m.name}
        for rel, name in [("binaries/" + program, program), (example + params, params),
                          (example + matrix, matrix), (example + scores, "bundled.tsv")]:
            (base / name).write_bytes(z.extractfile(members[rel]).read())
    binary = base / program
    require(sha(binary) == ("b49ab00f2740fe7e765aca43ad83790e5fc052a8c838a89595ccf59d1539ee95"
                            if os.name == "nt" else
                            "1c760ce90d57ce970af62867136c1d5ae8610314d174cc68ba7b0e98cf9b7ab8"), "binary SHA256")
    binary.chmod(0o700)
    subprocess.run([binary, params], cwd=base, check=True, timeout=900, stdout=subprocess.DEVNULL)

    def run(name, expected, *args):
        target = base / name
        result = subprocess.run([a.java.resolve(), "-jar", a.jar.resolve(), "saintq", *args, "--out", target,
                                 "--no-config", "--no-log"], cwd=base, timeout=960, capture_output=True)
        require(result.returncode == expected, (name, result.stderr[-900:]))
        require(json.loads((target / "analysis-status.json").read_bytes())["exit_code"] == expected, name)
        if expected:
            require(not list(target.glob("*.tsv")), "partial tables")
            require(("SKIP3" if expected == 3 else "FAIL2") in (target / "WARNINGS.md").read_text(), name)
        return target

    wrapped = run("wrapped", 0, "score", "--matrix", base / matrix, "--executable", binary)
    require(sha(wrapped / "scores.tsv") == sha(base / scores), "wrapper differs from direct execution")
    observed = keyed(read(base / scores))
    stored = keyed(read(base / "bundled.tsv"))
    require(observed.keys() == stored.keys() and all(observed[k][:3] == stored[k][:3] for k in stored),
            "bundled example keys or counts differ")
    gaps = {}
    for j, label in [(3, "AvgP"), (4, "BFDR")]:
        delta = [abs(float(observed[k][j]) - float(stored[k][j])) for k in stored]
        gaps[label] = dict(changed=sum(d > 0 for d in delta), maximum_absolute=round(max(delta), 8))
    chosen = {k for k in observed if float(observed[k][4]) < .0025}
    historical = {k for k in stored if float(stored[k][4]) < .0025}
    require(read(wrapped / "selected.tsv")[1:] == [list(k) + v for k, v in observed.items() if k in chosen],
            "selected rows differ from direct scoring")
    workbook = openpyxl.load_workbook(book, read_only=True, data_only=True)
    try:
        scores_tab = list(workbook.worksheets[1].values)
        other = [line[0] for line in list(workbook.worksheets[2].values)[3:]]
    finally:
        workbook.close()
    require(scores_tab[6] == ("Protein", "#Pep", "#Frag", "AvgP", "BFDR"), "P029 schema")
    rows = [["PDR3", str(r[0]), str(r[3]), str(r[4])] for r in scores_tab[7:]]
    published = base / "journal.tsv"
    with published.open("w", encoding="utf8", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t")
        writer.writerow(["Bait", "Prey", "AvgP", "BFDR"])
        writer.writerows(rows)
    selected = run("published", 0, "select", "--scores", published)
    expected = [r for r in rows if float(r[-1]) < .0025]
    ties = sum(float(r[-1]) == .0025 for r in rows)
    require((len(rows), len(expected), ties) == (2866, 194, 2), "P029 boundary")
    require(read(selected / "selected.tsv")[1:] == expected, "published selection differs")
    run("missing", 3, "score", "--matrix", base / matrix, "--executable", base / "absent")
    bad = base / "invalid.tsv"
    bad.write_text("\t\t\tC\tT\n\t\t\tc\tb\nProtein\tPeptide\tFragment\ta\tz\nx\ty\tz\t1\tNaN\n")
    run("invalid", 2, "score", "--matrix", bad, "--executable", binary)
    receipt = dict(jar_sha256=sha(a.jar), release_sha256=sha(tar), binary_sha256=sha(binary),
                   direct_equals_wrapped=True, direct_scores_sha256=sha(base / scores), pairs=len(observed),
                   direct_selected=len(chosen), bundled_selected=len(historical),
                   selected_symmetric_difference=len(chosen ^ historical), score_differences=gaps,
                   changed_rows=sum(observed[k] != stored[k] for k in stored),
                   p029_sha256=sha(book), published_scores=len(rows), published_selected=len(expected),
                   strict_boundary_excluded=ties, downstream_rows=len(other),
                   downstream_exact_label_overlap=len(set(other) & {r[1] for r in expected}),
                   missing=3, invalid=2)
    with a.receipt.open("x", encoding="utf8") as dest:
        json.dump(receipt, dest, indent=2)
        dest.write("\n")


if __name__ == "__main__":
    main()
