"""Run the original ColabFold programs on canonical human study proteins."""
import hashlib
import json
import math
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile


class Missing(Exception):
    pass


def digest(path):
    result = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            result.update(block)
    return result.hexdigest()


def require(path, description):
    if not path.is_file():
        raise Missing(f"Missing {description}: {path}. Restore the file and repeat the command.")
    return path


def identify(chains, target, release):
    names = target.split("-")
    if target not in ("JAG1", "NOTCH2", "APOB", "JAG1-NOTCH2") or len(chains) != len(names):
        raise ValueError("Expected canonical JAG1, NOTCH2, APOB or the ordered JAG1-NOTCH2 complex.")
    result = []
    for chain, name in zip(chains, names):
        record = release["targets"][name]
        sequence = record["sequence"]
        first = sequence.find(chain)
        if not chain or first == -1:
            raise ValueError(f"The {name} query must be an unmodified contiguous segment of {record['accession']}.")
        places = [m.start() + 1 for m in re.finditer("(?=" + re.escape(chain) + ")", sequence)]
        result.append({"protein": name, "accession": record["accession"],
                       "sequence_version": record["sequence_version"], "length": len(chain),
                       "possible_starts_1based": places})
    return result


def read_msa(path):
    rows, sequence = [], []
    lengths = None
    active = False
    for line in path.read_text(encoding="utf-8").splitlines():
        if not line.strip():
            continue
        if line.startswith("#"):
            if active or lengths is not None:
                raise ValueError("Unexpected A3M metadata after the initial header.")
            numbers, counts = line[1:].split("\t")
            lengths = [int(x) for x in numbers.split(",")]
            if min(lengths) <= 0 or [int(x) for x in counts.split(",")] != [1] * len(lengths):
                raise ValueError("Expected one copy per native study chain.")
        elif line.startswith(">"):
            if active:
                rows.append("".join(sequence))
            sequence = []
            active = True
        elif active:
            sequence.append(line.strip())
        else:
            raise ValueError("The A3M needs a FASTA header before its query sequence.")
    if active:
        rows.append("".join(sequence))
    if not rows or not re.fullmatch("[A-Z]+", rows[0]):
        raise ValueError("The first A3M row must contain the complete ungapped canonical query.")
    query = rows[0]
    if lengths is None:
        lengths = [len(query)]
    if sum(lengths) != len(query):
        raise ValueError("The original A3M chain lengths do not match the query.")
    for row in rows[1:]:
        if not re.fullmatch("[A-Za-z-]+", row) or len(re.sub("[a-z]", "", row)) != len(query):
            raise ValueError("A3M alignment row has incorrect alphabet or width after removing insertions.")
    chains = []
    start = 0
    for size in lengths:
        chains.append(query[start:start + size])
        start += size
    return chains, len(rows)


RESIDUES = dict(zip("ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL".split(),
                    "ARNDCQEGHILKMFPSTWYV"))


def read_pdb(path):
    chains = {}
    seen = set()
    for line in path.read_text(encoding="utf-8").splitlines():
        if line.startswith("ENDMDL"):
            break
        if line.startswith("ATOM  "):
            key = (line[21], line[22:27])
            if key in seen:
                continue
            residue = line[17:20].strip()
            if residue not in RESIDUES:
                raise ValueError(f"Unsupported residue {residue} in input structure.")
            seen.add(key)
            chains.setdefault(key[0], []).append(RESIDUES[residue])
    return ["".join(x) for x in chains.values()]


def resolve_runtime(root, release):
    candidates = [root / "python/bin/python3", root / "bin/python3", root / "python.exe",
                  root / "python/python.exe"]
    executable = next((p for p in candidates if p.is_file()), None)
    if executable is None:
        raise Missing("Restore the pinned ColabFold 1.5.5 runtime and pass its installation prefix with --runtime-dir.")
    expr = ("import importlib.metadata as m,json,sysconfig;print(json.dumps([sysconfig.get_paths()['purelib'],"
            "{n:m.version(n) for n in ('colabfold','alphafold-colabfold')}]))")
    result = subprocess.run([str(executable), "-I", "-c", expr], capture_output=True, text=True)
    if result.returncode:
        raise Missing("The selected Python requires colabfold 1.5.5 and alphafold-colabfold 2.3.6.")
    site, versions = json.loads(result.stdout.strip())
    if versions != release["package_versions"]:
        raise Missing(f"Restore the pinned original runtime. Installed versions are {versions}.")
    for filename, expected in release["sources"].items():
        file = require(Path(site) / filename, "original ColabFold/AlphaFold module")
        if digest(file) != expected:
            raise Missing(f"Restore the pinned original module {filename}.")
    return executable, versions


def check_weights(data, model, release):
    family = release["parameter_families"][model]
    folder = data / "params"
    require(folder / family["marker"], f"offline parameter completion marker for {model}")
    for name, entry in family["files"].items():
        path = require(folder / name, f"original {model} parameter file")
        if path.stat().st_size != entry["bytes"] or digest(path) != entry["sha256"]:
            raise Missing(f"Restore {name} from {family['uri']} generation {family['generation']}.")
    return family["generation"]


def run(job):
    options = job["options"]
    release = json.loads(Path(job["release"]).read_text())
    op = job["operation"]
    executable, versions = resolve_runtime(Path(options["runtime-dir"]), release)
    if op not in ("predict-original", "relax-original"):
        raise ValueError(f"Unknown original operation {op}.")
    predict = op == "predict-original"
    target = options["target"].upper()
    source = require(Path(options["msa" if predict else "pdb"]), "offline A3M" if predict else "structure PDB")
    original_hash = digest(source)
    warnings = []
    details = {"operation": op, "version": release["version"], "packages": versions,
               "input_sha256": original_hash, "warnings": warnings}
    with tempfile.TemporaryDirectory(prefix="cf-", dir=job["scratch"]) as temporary:
        work = Path(temporary)
        output = work / "output"
        output.mkdir()
        name = source.stem if predict else "input"
        if predict and not re.fullmatch("[A-Za-z0-9_.-]+", name):
            name = "query"
        query = work / (name + (".a3m" if predict else ".pdb"))
        shutil.copyfile(source, query)
        if digest(query) != original_hash:
            raise ValueError("The input changed during staging.")
        env = os.environ.copy()
        env.update(PYTHONNOUSERSITE="1", MPLBACKEND="Agg", MPLCONFIGDIR=str(work / "matplotlib"))
        env.pop("PYTHONPATH", None)
        env.pop("PYTHONHOME", None)
        if predict:
            chains, rows = read_msa(query)
            details["a3m_rows"] = rows
            details["targets"] = identify(chains, target, release)
            model = options.get("model-type", "auto")
            if model == "auto":
                model = "alphafold2_ptm" if len(chains) == 1 else "alphafold2_multimer_v3"
            if model not in release["parameter_families"]:
                raise ValueError(f"Unsupported model type {model}.")
            data = Path(options["data"])
            details["parameter_generation"] = check_weights(data, model, release)
            details["model_type"] = model
            module = "colabfold.batch"
            args = [str(query), str(output), "--data", str(data), "--model-type", model,
                    "--host-url", "http://127.0.0.1:9"]
            for key in ("num-models", "num-recycle", "num-seeds", "random-seed", "num-relax", "max-msa"):
                if key in options:
                    args.extend(["--" + key, str(options[key])])
            if rows == 1 or (len(chains) > 1 and rows <= len(chains) + 1):
                warnings.append("Few alignment rows were provided. Interpret model confidence with the supplied MSA depth.")
        else:
            chains = read_pdb(query)
            details["targets"] = identify(chains, target, release)
            module = "colabfold.relax"
            args = [str(query), str(output / "relaxed.pdb")]
            for key in ("max-iterations", "tolerance", "stiffness", "max-outer-iterations"):
                if key in options:
                    args.extend(["--" + key, str(options[key])])
        if not predict or int(options.get("num-relax", 0)):
            probe = subprocess.run([str(executable), "-I", "-c",
                                    "import openmm,pdbfixer; print(openmm.version.short_version)"],
                                   env=env, capture_output=True, text=True)
            if probe.returncode or not probe.stdout.strip().startswith("7.7"):
                raise Missing("Restore the original notebook-compatible OpenMM 7.7 and pdbfixer in the selected runtime.")
        subprocess.run([str(executable), "-I", "-c", f"from {module} import main; main()", *args],
                       cwd=work, env=env, check=True)
        if digest(source) != original_hash:
            raise ValueError("The source input changed during the original run.")
        structures = list(output.glob("*.pdb"))
        if predict:
            scores = sorted(output.glob("*_scores_rank_*.json"))
            expected = int(options.get("num-models", 5)) * int(options.get("num-seeds", 1))
            if len(scores) != expected or len(list(output.glob("*_unrelaxed_rank_*.pdb"))) != expected:
                raise ValueError("ColabFold did not produce every requested model. Check runtime.log for its per-query error.")
            if len(list(output.glob("*_relaxed_rank_*.pdb"))) != min(expected, int(options.get("num-relax", 0))):
                raise ValueError("Original Amber returned an incomplete set of relaxed models. Check runtime.log.")
            length = sum(map(len, chains))
            for f in scores:
                data = json.loads(f.read_text())
                if len(data["plddt"]) != length or any(not math.isfinite(v) for v in data["plddt"]):
                    raise ValueError(f"Invalid per-residue confidence in {f.name}.")
                if len(data["pae"]) != length or any(len(row) != length for row in data["pae"]):
                    raise ValueError(f"Invalid predicted aligned error matrix in {f.name}.")
                rank = f.name.split("_scores_rank_", 1)
                expected_pdb = output / (rank[0] + "_unrelaxed_rank_" + rank[1][:-5] + ".pdb")
                if not expected_pdb.is_file():
                    raise ValueError(f"The model ID of {f.name} lacks a matching structure.")
            details["predicted_models"] = len(scores)
            if "no GPU detected" in (output / "log.txt").read_text():
                warnings.append("ColabFold ran inference on CPU. Larger models may need substantially more time.")
        if not structures or any(read_pdb(p) != chains for p in structures):
            raise ValueError("An original structure is absent or differs from the input residue sequences.")
        dest = Path(job["products"])
        dest.mkdir(parents=True, exist_ok=True)
        details["products"] = {}
        for p in sorted(output.iterdir()):
            if not p.is_file() or p.is_symlink():
                raise ValueError(f"Unexpected original output entry {p.name}.")
            out = dest / p.name
            shutil.copyfile(p, out)
            details["products"][p.name] = {"bytes": out.stat().st_size, "sha256": digest(out)}
    return details


if __name__ == "__main__":
    job = json.loads(Path(sys.argv[1]).read_text(encoding="utf-8"))
    stage = Path(job["stage"])
    try:
        result = run(job)
        (stage / "original-result.json").write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    except Exception as exc:
        message = f"{type(exc).__name__}: {exc}"
        print(message, file=sys.stderr)
        (stage / "runtime-error.txt").write_text(message + "\n", encoding="utf-8")
        sys.exit(3 if isinstance(exc, Missing) else 2)
