#!/usr/bin/env python3
"""Whole original cemba_data1.6.8 read-splitting controls; no native claims.

Loads the complete unmodified original module with real pinned dependencies.
Public FASTQ files remain whole. Synthetic edge cases are separate software
controls, not altered biological inputs or paper analyses.
"""
import argparse
import gzip
import importlib.metadata
import importlib.util
import itertools
import json
import os
from pathlib import Path
import shutil
import sys
import traceback

import yap168_prepare_comparison as setup


def record(name, sequence, quality=None, plus="+"):
    return ("@" + name + "\n" + sequence + "\n" + plus + "\n" +
            ("I" * len(sequence) if quality is None else quality) + "\n").encode("ascii")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--binding", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    root = None
    try:
        candidate = args.out.absolute()
        candidate.mkdir()
        root = candidate
        binding = json.loads(args.binding.read_text())
        ready = json.loads(args.binding.with_name("COMPLETED.json").read_text())
        if ready["binding_pin"] != setup.pin(args.binding):
            raise ValueError("Original setup binding changed")
        profile = json.loads((setup.RESOURCE / "PROFILES.json").read_text())
        if setup.pin(setup.RESOURCE / "PROFILES.json") != binding["profiles_pin"]:
            raise ValueError("Comparison profile changed")
        if sys.version_info[:3] != tuple(map(int, profile["python_comparison"].split("."))) or Path(sys.executable) != Path(binding["python"]):
            raise setup.Unavailable("Run with the exact completed isolated CPython3.8 environment")
        versions = {w["package"]: importlib.metadata.version(w["package"]) for w in profile["comparison_wheels"]}
        if any(versions[w["package"]] != w["version"] for w in profile["comparison_wheels"]):
            raise ValueError("Actual comparison dependency versions differ")
        source = Path(binding["source"])
        public = Path(binding["public_package"])
        public_profile = json.loads((setup.RESOURCE.parent / "bismark/PROFILES.json").read_text())["packages"]["bowtie2-2.4.1"]
        setup.verify_payload(source, profile["source"])
        setup.verify_payload(public, public_profile)
        module_path = source / profile["selected_module"]
        if setup.pin(module_path)["sha256"] != profile["original_module_sha256"]:
            raise ValueError("Complete original module changed")
        sys.dont_write_bytecode = True
        spec = importlib.util.spec_from_file_location("original_complete_cemba168_m3c", module_path)
        original = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(original)
        if Path(original.split_fastq_reads.__code__.co_filename) != module_path:
            raise ValueError("Actual complete original function was not loaded")
        inputs = root / "inputs"
        outputs = root / "expected"
        inputs.mkdir()
        outputs.mkdir()
        corpus = inputs / "complete-synthetic-boundaries.fq"
        lengths = [1, 2, 3, 4, 5, 6, 7, 10, 29, 30, 31, 39, 40, 41, 79, 80, 81, 99, 100, 109, 110, 111, 200]
        corpus.write_bytes(b"".join(record("synthetic-%03d" % i, ("ACGTN" * 40)[:length],
                                        "".join(chr(33 + (i + k) % 90) for k in range(length)))
                                    for i, length in enumerate(lengths)))
        cases = []

        def case(name, path, trim, left, right, middle, compress=False, software_only=True, whole_reads=None):
            target = outputs / (name + (".fq.gz" if compress else ".fq"))
            row = {"id": name, "input": path.relative_to(root).as_posix(),
                   "parameters": {"trim_b": trim, "size_l": left, "size_r": right, "size_m": middle},
                   "gzip_output": compress, "synthetic_software_control": software_only,
                   "whole_original_input_reads": whole_reads}
            try:
                original.split_fastq_reads(str(path), str(target), trim_b=trim,
                                           size_l=left, size_r=right, size_m=middle)
                # Decode every output byte, including gzip checksum/EOF.
                opener = gzip.open if compress else open
                with opener(target, "rb") as stream:
                    content = stream.read()
                row.update(status="ORIGINAL_COMPLETE", output=target.relative_to(root).as_posix(),
                           output_pin=setup.pin(target), decoded_output_bytes=len(content))
            except Exception as failure:
                row.update(status="ORIGINAL_FAILURE", exception_type=type(failure).__name__,
                           cause=str(failure), retained_partial_output=target.relative_to(root).as_posix())
            cases.append(row)

        minimum, maximum = -(2 ** 63), 2 ** 63 - 1
        for i, (trim, left, right, middle) in enumerate(itertools.product(
                [0, 1, 5, -1, minimum, maximum],
                [-4, -1, 0, 1, 2, 4, 40, minimum, maximum],
                [-4, -1, 0, 1, 2, 4, 40, minimum, maximum],
                [-4, 0, 1, 3, 30, minimum, maximum])):
            case("grid-%04d" % i, corpus, trim, left, right, middle)

        formats = {
            "header-comments": record("name comment \t", "ACGTACGT"),
            "empty-name": record("", "ACGTACGT"),
            "empty-sequence": record("empty-sequence", ""),
            "empty-input": b"",
            "crlf": record("crlf", "ACGTACGT").replace(b"\n", b"\r\n"),
            "no-final-newline": record("no-eol", "ACGTACGT")[:-1],
            "plus-same-name": record("name", "ACGTACGT", plus="+name"),
            "plus-different-name": record("name", "ACGTACGT", plus="+other"),
            "quality-spaces": record("quality-space", "ACGTACGT", quality=" " * 8),
            "quality-controls": record("quality-control", "ACGTACGT", quality="\t" * 8),
            "sequence-symbols": record("sequence-symbols", "ACgtN.U?"),
            "header-nul": record("name\0tail", "ACGTACGT"),
            "utf8-header": "@nameα\nACGTACGT\n+\nIIIIIIII\n".encode(),
            "truncated-last": record("whole", "ACGTACGT") + b"@incomplete\nAC\n+\n",
            "bad-quality-length": b"@bad\nACGTACGT\n+\nIII\n",
        }
        for name, content in formats.items():
            path = inputs / (name + ".fq")
            path.write_bytes(content)
            case("format-" + name, path, 0, 2, 2, 1)
        compressed = gzip.compress(record("gzip", "ACGTACGT"))
        gzip_formats = {"normal": compressed, "concatenated": compressed + compressed,
                        "trailing-garbage": compressed + b"deliberate-invalid-trailing-data",
                        "missing-trailer": compressed[:-5]}
        damaged = bytearray(compressed)
        damaged[-8] ^= 1
        gzip_formats["bad-crc"] = bytes(damaged)
        for name, content in gzip_formats.items():
            path = inputs / ("gzip-" + name + ".fq.gz")
            path.write_bytes(content)
            case("gzip-" + name, path, 0, 2, 2, 1, compress=True)

        public_inputs = {}
        for mate in (1, 2):
            original_path = public / ("example/reads/reads_%d.fq" % mate)
            copied = inputs / ("whole-original-mate%d.fq" % mate)
            shutil.copyfile(original_path, copied)
            if setup.pin(copied) != setup.pin(original_path):
                raise ValueError("Whole original public FASTQ changed")
            import dnaio
            with dnaio.open(str(original_path)) as stream:
                count = sum(1 for _ in stream)
            if count != 10000:
                raise ValueError("Complete original public FASTQ must have all10000 reads")
            public_inputs[str(mate)] = setup.pin(copied)
            for label, parameters in [("function-defaults", (0, 40, 40, 30)),
                                       ("deposited-config", (5, 40, 40, 30)),
                                       ("asymmetric", (3, 31, 47, 10))]:
                case("whole-public-%d-" % mate + label, copied, *parameters,
                     compress=True, software_only=False, whole_reads=count)
                if cases[-1]["status"] != "ORIGINAL_COMPLETE":
                    raise ValueError("Whole original public positive control failed: " + cases[-1]["id"])
        setup.verify_payload(source, profile["source"])
        setup.verify_payload(public, public_profile)
        setup.write(root / "CASES.json", cases)
        setup.write(root / "COMPLETED.json", {"status": "ORIGINAL_COMPLETE_YAP168_SPLIT_CONTROLS",
                    "profile": profile["profile"], "complete_original_module": str(module_path),
                    "original_module_pin": setup.pin(module_path), "versions": versions,
                    "python": sys.version, "python_executable": sys.executable,
                    "cases": len(cases), "source_successes": sum(row["status"] == "ORIGINAL_COMPLETE" for row in cases),
                    "source_failures": sum(row["status"] == "ORIGINAL_FAILURE" for row in cases),
                    "whole_public_fastq_pins": public_inputs, "whole_public_reads_per_mate": 10000,
                    "input_subset_or_original_source_patch": False,
                    "native_engine_qualified": False, "whole_YAP_pipeline_qualified": False})
        print(json.dumps({"cases": len(cases), "successes": sum(row["status"] == "ORIGINAL_COMPLETE" for row in cases),
                          "failures": sum(row["status"] == "ORIGINAL_FAILURE" for row in cases)}))
        return 0
    except Exception as failure:
        code = 3 if isinstance(failure, (setup.Unavailable, ImportError, FileNotFoundError, PermissionError)) else 2
        if root is not None:
            setup.write(root / "FAILURE.json", {"status": "SKIP3" if code == 3 else "FAIL2", "cause": str(failure)})
            (root / "failure.stacktrace").write_text(traceback.format_exc())
        print(("SKIP3 - SOURCE COMPARISONS SKIPPED: " if code == 3 else "FAIL2 - NO COMPLETE CONTROLS: ") + str(failure), file=sys.stderr)
        return code


if __name__ == "__main__":
    sys.exit(main())
