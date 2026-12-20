#!/usr/bin/env python3
"""Compare public MaxQuant designs and table exports. Never launch vendor software."""
import argparse
import csv
import hashlib
import json
import ntpath
from pathlib import Path
import struct
import subprocess
import sys
from tempfile import TemporaryDirectory
import urllib.request
from xml.etree import ElementTree as ET
import zlib


PINS = Path(__file__).resolve().with_name("inputs.json")
FILES = json.loads(PINS.read_text(encoding="utf8"))["files"]


def check(condition, text):
    if not condition:
        raise ValueError(text)


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def restore(name, info):
    headers = {"Accept-Encoding": "identity"}
    size = info["bytes"]
    if "member" in info:
        start = info["offset"]
        size = 30 + len(info["member"].encode()) + info["compressed"]
        headers["Range"] = f"bytes={start}-{start + size - 1}"
    req = urllib.request.Request(info["url"], headers=headers)
    with urllib.request.urlopen(req, timeout=90) as response:
        if "member" in info:
            wanted = f"bytes {start}-{start + size - 1}/{info['total']}"
            check(response.status == 206 and response.headers.get("Content-Range") == wanted,
                  f"Restore the original {name} locally. Byte ranges unavailable.")
        block = response.read(size+1)
    check(len(block) == size, f"Size mismatch for {name}")
    if "member" in info:
        length, extra = struct.unpack_from("<HH", block, 26)
        check(block.startswith(b"PK\x03\x04") and extra == 0 and struct.unpack_from("<H", block, 8)[0] == 8
              and block[30:30+length] == info["member"].encode(), f"Wrong member for {name}")
        block = zlib.decompress(block[30+length:], -15)
    check(len(block) == info["bytes"] and hashlib.sha256(block).hexdigest() == info["sha256"],
          f"Restore original unmodified file {name}")
    return block


def read(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def execute(args, xml, target, flags, code=0):
    command = [args.java, "-jar", args.jar, "reporter-quant", "mqpar", "--mqpar", xml,
               "--out", target, "--no-config", "--no-log", *flags]
    r = subprocess.run(command, cwd=target.parent, timeout=90, stdout=subprocess.PIPE,
                       stderr=subprocess.STDOUT, encoding="utf8", errors="replace")
    check(r.returncode == code, f"{xml.name} exit {r.returncode}. {r.stdout[-650:]}")
    status = json.loads((target / "analysis-status.json").read_text(encoding="utf8"))
    check(status["exit_code"] == code, "Unexpected status")
    if code:
        check("SKIP3" in r.stdout and not (target / "runs.tsv").exists(), "Missing runtime did not skip")
    else:
        check("OFFLINE" in r.stdout and not (target / "job").exists(), "Expected offline status")


def values(doc, key):
    return [v.text or "" for v in doc.findall(key + "/*")]


def inspect(xml, folder, summary):
    root = ET.parse(xml).getroot()
    names = [ntpath.basename(p) for p in values(root, "filePaths")]
    runs = read(folder / "runs.tsv")
    arrays = [names, values(root, "experiments"), values(root, "fractions"), values(root, "paramGroupIndices"),
              [v.lower() for v in values(root, "ptms")], values(root, "referenceChannel")]
    check([list(x.values()) for x in runs] == [list(x) for x in zip(*arrays, strict=True)], "Run or fraction mismatch")
    settings = {row["key"]: row["value"] for row in read(folder / "settings.tsv")}
    check(len(settings) >= 9 and all(root.findtext(k) == v for k, v in settings.items()), "XML settings mismatch")
    groups = read(folder / "groups.tsv")
    libs = 0
    for i, (group, row) in enumerate(zip(root.find("parameterGroups"), groups, strict=True)):
        check([str(i), group.findtext("lcmsRunType"), group.findtext("lfqMode"),
               group.findtext("lfqMinRatioCount"), group.findtext("multiplicity"),
               str(len(group.findall("isobaricLabels/*"))),
               *[";".join(values(group, k)) for k in ("enzymes", "variableModifications", "fixedModifications")]]
              == list(row.values()), "Group mismatch")
        libs += len(values(group, "diaPeptidePaths"))
    report = dict(version=settings["maxQuantVersion"], runs=len(names), groups=len(groups),
                  databases=len(root.findall("fastaFiles/*")), libraries=libs)
    if summary is not None:
        ref = read(summary)
        by_name = {r["Raw file"]: {k.lower(): v for k, v in r.items()} for r in ref}
        check(len(by_name) == len(ref) == len(names)+1 and "Total" in by_name, "Check summary membership")
        actual = read(folder / "qc.tsv")
        check([a["raw_file"] for a in actual] == [ntpath.splitext(n)[0] for n in names], "QC row identity")
        for field, col in (("ms", "ms"), ("msms", "ms/ms"), ("msms_id", "ms/ms identified")):
            observed = [int(a[field]) for a in actual]
            check(observed == [int(by_name[a["raw_file"]][col]) for a in actual]
                  and sum(observed) == int(by_name["Total"][col]), "Count mismatch in " + field)
            report[field] = sum(observed)
    return report


def serial(node):
    return (node.tag, node.attrib, (node.text or "").strip(), [serial(child) for child in node])


def relocate(args, xml, folder):
    # Path controls contain no instrument or reference data. They cannot support a search.
    folder.mkdir()
    flags = ["--action", "prepare"]
    root = ET.parse(xml).getroot()
    count = 0

    def stage(node, parent):
        path = parent / ntpath.basename(node.text)
        node.text = str(path.resolve())
        file = path / "analysis.tdf" if path.suffix.lower() == ".d" else path
        file.parent.mkdir(parents=True, exist_ok=True)
        with file.open("xb") as handle:
            handle.write(("Path check only " + file.relative_to(folder).as_posix()).encode())

    for kind, query in [("raw", "filePaths/string"), ("fasta", "fastaFiles/*/fastaFilePath")]:
        flags += ["--" + kind + "-dir", folder / kind]
        for node in root.findall(query):
            stage(node, folder / kind)
            count += 1
    for i, group in enumerate(root.find("parameterGroups")):
        for key in ("diaPeptidePaths", "diaEvidencePaths", "diaMsmsPaths"):
            for j, node in enumerate(group.findall(key + "/string"), 1):
                stage(node, folder / "library" / f"group-{i}" / f"library-{j}")
                count += 1
    if (folder / "library").exists():
        flags += ["--library-dir", folder / "library"]
    target = folder / "prepared"
    for key, name in (("fixedCombinedFolder", "combined"), ("fixedSearchFolder", "search")):
        if root.find(key) is not None:
            root.find(key).text = str(target / name)
    execute(args, xml, target, flags)
    check(serial(ET.parse(target / "mqpar.xml").getroot()) == serial(root), "Unexpected XML change")
    committed = read(target / "inputs.tsv")
    check(len(committed) == count and len({r["input"] for r in committed}) == count, "File manifest mismatch")
    for record in committed:
        check(digest(folder / record["input"]) == record["sha256"], "Input digest mismatch")
    return count


def main():
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    for key in ("java", "jar", "report", "inputs"):
        parser.add_argument("--" + key, type=lambda s: Path(s).resolve(), required=True)
    parser.add_argument("--fetch", action="store_true", help="Retrieve missing controls at pinned URLs")
    args = parser.parse_args()
    try:
        check(not args.report.exists(), "Choose a new report path")
        if args.fetch:
            args.inputs.mkdir(parents=True, exist_ok=True)
        for name, info in FILES.items():
            path = args.inputs / name
            if args.fetch and not path.exists():
                data = restore(name, info)
                with path.open("xb") as dest:
                    dest.write(data)
            check(path.stat().st_size == info["bytes"] and digest(path) == info["sha256"], "Check " + name)
        results = {}
        with TemporaryDirectory() as tmp:
            base = Path(tmp).resolve()
            for name in sorted(FILES):
                if not name.endswith(".xml"):
                    continue
                prefix = name.removesuffix("mqpar.xml")
                case = prefix.rstrip("-").removesuffix(".xml") or "P144"
                flags = []
                summary = None
                for key in ("parameters", "summary"):
                    companion = prefix + key + ".txt"
                    if companion in FILES:
                        path = args.inputs / companion
                        flags += ["--" + key, path]
                        if key == "summary":
                            summary = path
                xml = args.inputs / name
                dest = base / case
                execute(args, xml, dest, flags)
                results[case] = inspect(xml, dest, summary)
                results[case]["relocated"] = relocate(args, xml, base / (case+"-files"))
                check(digest(xml) == FILES[name]["sha256"], "Original XML changed")
                print(case, results[case], flush=True)
            for action in ("dry-run", "run"):
                execute(args, args.inputs / "mqpar.xml", base / action, ["--action", action], 3)
        check(len(results) == 12 and sum(r["runs"] for r in results.values()) == 148
              and sum(r["runs"] for r in results.values() if "msms" in r) == 67
              and sum(r["libraries"] for r in results.values()) == 4
              and results["P144"]["msms_id"] == 336851, "Coverage changed")
        report = dict(status="PASS", jar_sha256=digest(args.jar), inputs_sha256=digest(PINS), designs=results,
                      maxquant_execution="SKIPPED", maxdia_execution="SKIPPED",
                      scope="Offline design and summary reconciliation. Relocation used synthetic files only.")
        with args.report.open("x", encoding="utf8") as out:
            json.dump(report, out, indent=2, sort_keys=True)
            out.write("\n")
        print("PASS. 12 designs and 67 summary rows verified. Licensed search skipped.")
        return 0
    except FileNotFoundError as error:
        print("SKIP3. Supply the missing public controls or enable --fetch, and check Java.", error, file=sys.stderr)
        return 3
    except (OSError, ValueError, KeyError, zlib.error, subprocess.TimeoutExpired, ET.ParseError) as error:
        print("FAIL2. Check original bytes, versions, local paths and export tables.", error, file=sys.stderr)
        return 2


if __name__ == "__main__":
    sys.exit(main())
