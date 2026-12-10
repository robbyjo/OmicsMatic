"""Run three saved P078 seeds with reconstructed pedigree definitions."""
import argparse
import hashlib
import json
import subprocess
from pathlib import Path

from inheritance_inputs import design

MAP = "e5cf4af7f914f9d675c3e3c5d7648775aefd456710dcab826195148ee7aadae1"
INTERFERENCE = "825648443c400c89103295dc0a29804c969164c54e2570a3084403bb778ca1a1"
SEEDS = {"parent": 3075670188, "av5": 1933301268, "sib": 3038461378}
FOUNDERS = {"parent": 300, "av5": 700, "sib": 200}
DEFINITIONS = {
    "parent": ["def par 100 3", "1 0 1", "2 1 1", "3 1 1"],
    "av5": ["def av5 100 7", *design("collE")[3]],
    "sib": ["def sib 100 2", "1 0 1", "2 1 2"],
}


def digest(path):
    with path.open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--exe", type=Path, required=True)
    p.add_argument("--version", choices=["1.1.16", "1.4"], required=True)
    p.add_argument("--map", type=Path, required=True)
    p.add_argument("--interference", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    args = p.parse_args()
    if digest(args.map) != MAP or digest(args.interference) != INTERFERENCE:
        raise ValueError("The Bhérer map or Campbell parameters differ from the pinned source")
    folder = args.out.resolve()
    folder.mkdir()
    result = {}
    for name, seed in SEEDS.items():
        definition = folder / (name + ".def")
        definition.write_text("\n".join(DEFINITIONS[name])+"\n", encoding="ascii")
        cmd = [str(args.exe.resolve()), "-d", str(definition), "-m", str(args.map.resolve()),
               "-o", str(folder / name), "--intf", str(args.interference.resolve()), "--seed", str(seed)]
        run = subprocess.run(cmd, cwd=folder, capture_output=True, text=True)
        log = run.stdout + run.stderr
        (folder / (name + ".screen")).write_text(log, encoding="utf8")
        if run.returncode or ("v" + args.version + " ") not in log or str(seed) not in log:
            raise RuntimeError(f"{name} failed the run, seed or release check")
        if (str(FOUNDERS[name])+" founders") not in log:
            raise ValueError(f"Founder count disagrees with the notebook for {name}")
        segments = folder / (name + ".seg")
        with segments.open() as handle:
            count = sum(1 for _ in handle)
        result[name] = {"seed":seed, "founders":FOUNDERS[name], "raw_rows":count,
                        "def_sha256":digest(definition), "seg_sha256":digest(segments)}
    print(json.dumps({"paper":"P078", "upstream_version":args.version, "executable_sha256":digest(args.exe),
                      "genetic_map_sha256":MAP, "campbell_parameters_sha256":INTERFERENCE,
                      "pedigrees":"Reconstructed from printed sample IDs, generation depths and founder counts",
                      "simulations":result}, indent=2))


if __name__ == "__main__":
    main()
