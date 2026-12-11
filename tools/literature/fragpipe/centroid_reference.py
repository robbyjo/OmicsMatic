"""Compare the original FragPipe 24 CheckCentroid worker with the OmicsMatic adapter.

Requires the original FragPipe 24 directory, Java 17+, and a local copy of the
pinned HUPO-PSI mzML example. No search engine or network access is used.
"""
import argparse
import base64
import hashlib
import json
import os
from pathlib import Path
import struct
import subprocess
import xml.etree.ElementTree as ET

EXAMPLE_URL = ("https://raw.githubusercontent.com/HUPO-PSI/mzML/"
               "47c499dad822c63e86c0c2d030ccfffa9f6c28f5/examples/tiny.pwiz.1.1.mzML")
WORKER = "org.nesvilab.fragpipe.util.CheckCentroid"


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def control(path, masses, intensities, flag):
    pairs = b"".join(struct.pack(">ff", mass, abundance) for mass, abundance in zip(masses, intensities, strict=True))
    root = ET.Element("mzXML", xmlns="http://sashimi.sourceforge.net/schema_revision/mzXML_3.2")
    run = ET.SubElement(root, "msRun", scanCount="1", startTime="PT1S", endTime="PT1S")
    attrs = dict(num="1", msLevel="1", peaksCount=str(len(masses)), polarity="+", retentionTime="PT1S")
    if flag is not None:
        attrs["centroided"] = "1" if flag else "0"
    scan = ET.SubElement(run, "scan", **attrs)
    ET.SubElement(scan, "peaks", precision="32", byteOrder="network", contentType="m/z-int",
                  compressionType="none", compressedLen="0").text = base64.b64encode(pairs).decode()
    path.write_bytes(ET.tostring(root, encoding="utf-8", xml_declaration=True))


def reference_case(java, root, src, work, jar, expectation):
    wrapper = root / "lib/fragpipe-24.0.jar"
    reader = root / "tools/batmass-io-1.36.5.jar"
    command = [java, "-cp", os.pathsep.join(map(str, (wrapper, reader))), WORKER, str(src), "1"]
    result = subprocess.run(command, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=120)
    log = result.stdout.decode(errors="replace")
    if result.returncode == 0 and "Done in " in log:
        direct = "upstream_pass"
    elif result.returncode == 1 and " has non-centroid scans." in log:
        direct = "profile_detected"
    else:
        raise ValueError(f"Unclassified direct run for {src.name}: {result.returncode} {log[-800:]}")
    record = dict(input=src.name, bytes=src.stat().st_size, input_sha256=digest(src),
                  original_exit=result.returncode, original_status=direct)
    if direct != expectation:
        raise ValueError(f"{src.name}: independent expectation {expectation}, observed {direct}")
    if jar is not None:
        dest = work / ("packaged-" + src.name)
        adapter = subprocess.run([java, "-jar", str(jar), "fragpipe", "check-centroid-original", "--input",
                                  str(src), "--fragpipe-dir", str(root), "--threads", "1", "--out", str(dest),
                                  "--no-config", "--no-log"],
                                 stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=150)
        if adapter.returncode != 0:
            raise ValueError(f"Adapter {src.name}: {adapter.returncode} {adapter.stdout[-900:]!r}")
        header, row = (dest / "centroid.tsv").read_text().splitlines()
        table = dict(zip(header.split("\t"), row.split("\t"), strict=True))
        assert table["status"] == direct and int(table["original_exit"]) == result.returncode
        assert table["scan_elements"] != "0"
        assert (dest / "WARNINGS.md").exists() == (direct == "profile_detected")
        record.update(adapter_exit=adapter.returncode, **table)
    return record


def boundary_checks(java, root, work, jar):
    examples = {
        "unsupported.raw": b"test fixture for an unsupported format\n",
        "empty.mzML": b'<mzML><run><spectrumList count="0"/></run></mzML>',
        "zero.mzXML": b'<mzXML><msRun scanCount="1"><scan num="1" peaksCount="0"/></msRun></mzXML>',
        "wrong-root.mzXML": b'<mzML><run/></mzML>',
    }
    rows = []
    for name, content in examples.items():
        source = work / name
        source.write_bytes(content)
        dest = work / ("rejected-" + name)
        p = subprocess.run([java, "-jar", str(jar), "fragpipe", "check-centroid-original",
                            "--fragpipe-dir", str(root), "--input", str(source), "--out", str(dest)],
                           stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=90)
        assert p.returncode == 2 and (dest / "WARNINGS.md").is_file() and not (dest / "centroid.tsv").exists()
        rows.append(dict(input=name, status="invalid_input", adapter_exit=p.returncode,
                         input_sha256=digest(source)))
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--java", default="java")
    parser.add_argument("--fragpipe-dir", required=True, type=Path)
    parser.add_argument("--example", required=True, type=Path)
    parser.add_argument("--jar", type=Path)
    parser.add_argument("--out", required=True, type=Path)
    args = parser.parse_args()
    root, work, example = (p.resolve() for p in (args.fragpipe_dir, args.out, args.example))
    work.mkdir(parents=True, exist_ok=False)
    if digest(example) != "711ac14b666f14817c208bd4d39b738e96ac827574c4639d8f8f6eebbfde9c83":
        raise ValueError("Supply the exact HUPO-PSI example at " + EXAMPLE_URL)
    records = [reference_case(args.java, root, example, work, args.jar, "upstream_pass")]
    # The already-centroided and profile flags take precedence over the opposite spacing evidence.
    # With no flag, the original code uses the upper median positive m/z gap after low intensity removal.
    cases = [
        ("flag-centroid", [100, 100.001, 100.002], [100]*3, True, "upstream_pass"),
        ("flag-profile", [100, 102, 104], [100]*3, False, "profile_detected"),
        ("spacing-coarse", [100, 102, 104], [100]*3, None, "upstream_pass"),
        ("spacing-dense", [100, 100.001, 100.002], [100]*3, None, "profile_detected"),
        ("remove-low", [100, 100.001, 100.002, 101], [10, 0, 0.00001, 2], None, "upstream_pass"),
        ("single", [100], [1], None, "upstream_pass"),
    ]
    for name, positions, intensities, flag, expect in cases:
        source = work / (name + ".mzXML")
        control(source, positions, intensities, flag)
        records.append(reference_case(args.java, root, source, work, args.jar, expect))
    receipt = dict(source=EXAMPLE_URL, java=subprocess.check_output([args.java, "-version"], stderr=subprocess.STDOUT).decode().splitlines()[0],
                   wrapper_sha256=digest(root / "lib/fragpipe-24.0.jar"), reader_sha256=digest(root / "tools/batmass-io-1.36.5.jar"),
                   jar_sha256=digest(args.jar) if args.jar else None, cases=records)
    if args.jar:
        receipt["invalid_input_checks"] = boundary_checks(args.java, root, work, args.jar)
    (work / "centroid.json").write_text(json.dumps(receipt, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
