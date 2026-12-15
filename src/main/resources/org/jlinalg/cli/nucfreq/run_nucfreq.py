# SPDX-License-Identifier: GPL-3.0-or-later
"""Run the original NucPlot.py without modifying the upstream script."""
import hashlib
import importlib
import json
import os
from pathlib import Path
import runpy
import shutil
import sys
import traceback
import warnings
import zipfile

SOURCE = "d88a6f187f538766445f14395f482f8cfe7a2a6bf4d16848f52f01ea84820dad"


def unavailable(message):
    print("SKIP3.", message, file=sys.stderr)
    raise SystemExit(3)


def link_input(source, local):
    try:
        local.symlink_to(source)
    except OSError:
        os.link(source, local)


def select_bam(config):
    path = Path(config["input"])
    if "index" not in config:
        return path
    index = Path(config["index"])
    if index.suffix.lower() not in (".bai", ".csi"):
        raise ValueError("Use a .bai or .csi filename for an explicitly selected BAM index")
    # Give the unmodified program an index it can discover by the standard adjacency rule.
    alias = Path("selected.bam")
    try:
        link_input(path, alias)
    except OSError:
        unavailable("Cannot link the BAM in the temporary workspace. Place its index beside the input BAM and omit --index.")
    target = Path(str(alias) + index.suffix.lower())
    try:
        link_input(index, target)
    except OSError:
        shutil.copyfile(index, target)
    return alias.resolve() if not alias.is_symlink() else alias.absolute()


def main():
    config = json.loads(Path(sys.argv[1]).read_text(encoding="utf-8"))
    os.environ["MPLCONFIGDIR"] = str(Path("mpl-cache").absolute())
    os.environ["MPLBACKEND"] = "Agg"
    modules = {}
    for name in ("numpy", "pandas", "pysam", "matplotlib", "seaborn"):
        try:
            modules[name] = importlib.import_module(name)
        except (ImportError, OSError) as exc:
            unavailable(f"Install {name} and its dependencies in the selected Python environment, then retry. {exc}")
    with zipfile.ZipFile("NucFreq-original.zip") as archive:
        original = archive.read("NucPlot.py")
    if hashlib.sha256(original).hexdigest() != SOURCE:
        raise ValueError("Unexpected NucPlot.py checksum. Reinstall the packaged OmicsMatic CLI.")
    script = Path("NucPlot.py").absolute()
    script.write_bytes(original)
    bam = select_bam(config)
    with modules["pysam"].AlignmentFile(str(bam), "rb") as alignments:
        if not alignments.is_bam:
            raise ValueError("The original NucFreq workflow requires a coordinate-sorted BAM")
        if not alignments.has_index():
            unavailable("Supply a coordinate-sorted BAM with a readable matching BAI/CSI, or select it with --index.")
    figure = "nucfreq." + config["format"]
    argv = [str(script), str(bam), figure, "--obed", "discordant.bed", *config["arguments"]]
    sys.argv = argv
    with warnings.catch_warnings(record=True) as captured:
        warnings.simplefilter("default")
        runpy.run_path(str(script), run_name="__main__")
    messages = list(dict.fromkeys(f"{item.category.__name__}: {item.message}" for item in captured))
    for message in messages:
        print(message, file=sys.stderr)
    record = {
        "source_sha256": SOURCE,
        "source_commit": "f90aa6d31fdff09d3f9334ecd8b2535becfa9a63",
        "python": sys.version.split()[0],
        "packages": {name: str(module.__version__) for name, module in modules.items()},
        "arguments": config["arguments"],
        "figure": figure,
        "warnings": messages,
    }
    Path("runtime.json").write_text(json.dumps(record, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    try:
        main()
    except Exception as error:
        traceback.print_exc()
        print("Original NucFreq failed.", type(error).__name__, str(error), file=sys.stderr)
        sys.exit(2)
