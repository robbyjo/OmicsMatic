"""Prepare private Linux Conda environments for the original nf-core/hic 2.1.0 process definitions."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import fcntl
import gzip
import hashlib
import io
import json
import os
from pathlib import Path
import platform
import re
import subprocess
import sys
import tarfile
import tempfile
import urllib.request

RELEASE = "fe4ac656317d24c37e81e7940a526ed9ea812f8e"
MAMBA_VERSION = "2.3.3"
MAMBA_URL = "https://conda.anaconda.org/conda-forge/linux-64/micromamba-2.3.3-0.tar.bz2"
ARCHIVE_SHA = "e7274528ceb9c20d048a428d6c22d7e02e268f8ffb762c4c365422347c8b8ba2"
MAMBA_SHA = "9496f94a8b78c536573c93d946ec9bba74bd9ff79ee55aaa4b546e30db8f511b"


class Unavailable(Exception):
    """The original environment cannot be installed or activated on this host."""


def sha(path):
    result = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(1048576), b""):
            result.update(block)
    return result.hexdigest()


def store(path, contents):
    # Callers hold the install lock. A completed manifest appears in one rename.
    with tempfile.NamedTemporaryFile(mode="w", encoding="utf8", dir=path.parent, delete=False) as f:
        json.dump(contents, f, indent=2)
        f.write("\n")
        tmp = Path(f.name)
    os.replace(tmp, path)


def solver_binary(root, supplied):
    binary = supplied.resolve() if supplied else root / "bin/micromamba"
    if not supplied and not binary.exists():
        binary.parent.mkdir(exist_ok=True)
        with urllib.request.urlopen(MAMBA_URL, timeout=120) as response:
            archive = response.read()
        if hashlib.sha256(archive).hexdigest() != ARCHIVE_SHA:
            raise ValueError("Micromamba archive checksum differs from its release")
        with tarfile.open(fileobj=io.BytesIO(archive), mode="r:bz2") as tf:
            member = tf.getmember("bin/micromamba")
            if not member.isfile():
                raise ValueError("Unexpected micromamba archive")
            data = tf.extractfile(member).read()
        if hashlib.sha256(data).hexdigest() != MAMBA_SHA:
            raise ValueError("Micromamba executable checksum differs from its release")
        with tempfile.NamedTemporaryFile(dir=binary.parent, delete=False) as f:
            f.write(data)
            stage = Path(f.name)
        stage.chmod(0o700)
        os.replace(stage, binary)
    if not binary.is_file():
        raise Unavailable("Provide the pinned micromamba executable or permit its private installation")
    if sha(binary) != MAMBA_SHA:
        raise ValueError("Expected the published x86_64 Linux micromamba 2.3.3 executable")
    return binary


def inventory(prefix, recipe):
    rows = []
    for item in sorted((prefix / "conda-meta").glob("*.json")):
        r = json.loads(item.read_bytes())
        result = {k: r[k] for k in ("name", "version", "build", "channel", "url")}
        for k, width in (("sha256", 64), ("md5", 32)):
            if r.get(k):
                if not re.fullmatch("[a-f0-9]{%d}" % width, r[k]):
                    raise ValueError("Unexpected package hash for " + item.name)
                result[k] = r[k]
        if "sha256" not in result and "md5" not in result:
            raise ValueError("Missing package digest for " + item.name)
        if not result["url"].startswith(("https://conda.anaconda.org/bioconda/", "https://conda.anaconda.org/conda-forge/")):
            raise ValueError("Unexpected package channel for " + item.name)
        if item.name != "{name}-{version}-{build}.json".format(**result):
            raise ValueError("Package metadata filename disagrees with its identity")
        result["metadata_sha256"] = sha(item)
        rows.append(result)
    names = {p["name"]: p for p in rows}
    if len(names) != len(rows):
        raise ValueError("Duplicate Conda package name")
    for arg in recipe:
        channel, spec = arg.split("::")
        name, wanted = spec.split("=")
        row = names.get(name)
        if (not row or not row["url"].startswith("https://conda.anaconda.org/" + channel + "/")
                or not (row["version"] == wanted or row["version"].startswith(wanted + "."))):
            raise ValueError("Installed prefix misses upstream requirement " + arg)
    return rows


def activate(home, prefix):
    # Nextflow 22.10.6 obtains conda_prefix from conda info and sources bin/activate.
    env = dict(os.environ, PATH=str(home / "bin") + os.pathsep + os.environ["PATH"])
    root = Path(json.loads(subprocess.check_output([str(home / "bin/conda"), "info", "--json"], env=env))["conda_prefix"])
    if root.resolve() != home:
        raise ValueError("conda info reports a different activation root")
    cmd = 'source "$1/bin/activate" "$2" && [ "$CONDA_PREFIX" = "$2" ] && [ "${PATH%%:*}" = "$2/bin" ]'
    if subprocess.run(["bash", "-c", cmd, "verify-activation", str(root), str(prefix)], env=env).returncode:
        raise Unavailable("Conda could not activate " + str(prefix) + ". Inspect its activation scripts.")


def startup(home, prefix, recipe, cache):
    programs = {"cooler": "cooler", "multiqc": "multiqc", "hicexplorer": "hicFindTADs", "cooltools": "cooltools"}
    for spec in recipe:
        name = spec.split("::")[1].split("=")[0]
        if name not in programs:
            continue
        cmd = 'source "$1/bin/activate" "$2" && exec "$3" --version'
        env = dict(os.environ, OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1",
                   MPLCONFIGDIR=str(cache / "matplotlib"), XDG_CACHE_HOME=str(cache / "cache"))
        result = subprocess.run(["bash", "-c", cmd, "check-runtime", str(home), str(prefix), programs[name]],
                                env=env, capture_output=True, text=True, timeout=90)
        if result.returncode:
            diagnostic = (result.stderr or result.stdout).strip().splitlines()[-2:]
            raise Unavailable(f"{programs[name]} could not start in {prefix}. {' '.join(diagnostic)} "
                              "Install with the verified portable package lock using --lock and a fresh --prefix.")


def prepare(entry, args, solver, pins):
    root = args.prefix
    rid = entry["id"]
    prefix = root / "envs" / rid
    receipt = root / "ready" / (rid + ".json")
    if pins is not None and pins[rid]["recipe"] != entry["recipe"]:
        raise ValueError("Lock recipe differs for " + rid)
    lock_record = root / "ready" / (rid + ".lock-sha256")
    lock_digest = hashlib.sha256(json.dumps(pins[rid], sort_keys=True).encode()).hexdigest() if pins is not None else None
    if receipt.is_file():
        recorded = json.loads(receipt.read_bytes())
        if recorded != inventory(prefix, entry["recipe"]):
            raise ValueError("Installed package metadata changed in " + str(prefix))
    elif prefix.exists():
        # A failed verification can leave a fully linked prefix. Admit it only after checking every installed path and lock.
        if pins is None or not (prefix / "conda-meta/history").is_file():
            raise Unavailable("Incomplete prefix exists at " + str(prefix) + ". Inspect it and retry under a fresh --prefix.")
        recorded = inventory(prefix, entry["recipe"])
        for item in (prefix / "conda-meta").glob("*.json"):
            for member in json.loads(item.read_bytes())["files"]:
                rel = Path(member)
                if rel.is_absolute() or ".." in rel.parts or not os.path.lexists(prefix / rel):
                    raise Unavailable("Incomplete installed path in " + str(prefix) + ". Retry under a fresh --prefix.")
    else:
        cmd = [str(solver), "create", "--yes", "--no-rc", "--strict-channel-priority", "--override-channels",
               "-c", "conda-forge", "-c", "bioconda", "-p", str(prefix)]
        if pins is None:
            cmd.extend(entry["recipe"])
        else:
            pinned = pins[rid]
            explicit = args.cache / ("explicit-" + rid + ".txt")
            lines = ["@EXPLICIT"]
            for p in pinned["packages"]:
                if not re.fullmatch(r"https://conda\.anaconda\.org/(?:bioconda|conda-forge)/(?:noarch|linux-64)/[a-zA-Z0-9_.+-]+\.(?:conda|tar\.bz2)", p["url"]):
                    raise ValueError("Unexpected URL in package lock")
                digest = p.get("md5") or p["sha256"]
                if not re.fullmatch(r"[0-9a-f]{32}|[0-9a-f]{64}", digest):
                    raise ValueError("Invalid package lock digest")
                lines.append(p["url"] + "#" + digest)
            explicit.write_text("\n".join(lines) + "\n", encoding="utf8")
            cmd.extend(["--file", str(explicit)])
        env = dict(os.environ, MAMBA_ROOT_PREFIX=str(args.cache / "solver-root"),
                   HOME=str(args.cache / "home"), XDG_CACHE_HOME=str(args.cache / "cache"))
        log = args.cache / (rid + ".log")
        with log.open("w") as stream:
            result = subprocess.run(cmd, env=env, stdout=stream, stderr=subprocess.STDOUT)
        if result.returncode:
            raise Unavailable(f"Solver or package installation failed for {rid}. Inspect {log} and retry using a fresh prefix if necessary.")
        recorded = inventory(prefix, entry["recipe"])
    if pins is not None:
        keys = ("name", "version", "build", "url")
        actual = {tuple(r[k] for k in keys): r for r in recorded}
        locked = {tuple(r[k] for k in keys): r for r in pins[rid]["packages"]}
        if len(locked) != len(pins[rid]["packages"]) or actual.keys() != locked.keys():
            raise ValueError("Installed package identities differ from the supplied lock")
        attested = receipt.is_file() and lock_record.is_file() and lock_record.read_text().strip() == lock_digest
        for identity, row in locked.items():
            for algorithm in ("md5", "sha256"):
                expected = row.get(algorithm)
                if not expected:
                    continue
                observed = actual[identity].get(algorithm)
                if not observed:
                    # Micromamba explicit installs can omit SHA-256 from conda-meta when the URL fragment is MD5.
                    if attested:
                        continue
                    archive = args.cache / "solver-root/pkgs" / row["url"].split("/")[-1]
                    if not archive.is_file():
                        raise Unavailable("The cached archive needed to verify " + row["name"] + " is unavailable. Restore into a fresh prefix.")
                    h = hashlib.new(algorithm)
                    with archive.open("rb") as f:
                        for block in iter(lambda:f.read(1048576), b""):
                            h.update(block)
                    observed = h.hexdigest()
                if observed != expected:
                    raise ValueError("Installed explicit package checksum differs for " + row["name"])
    activate(args.conda_home, prefix)
    startup(args.conda_home, prefix, entry["recipe"], args.cache)
    if not receipt.is_file():
        store(receipt, recorded)
    if lock_digest:
        lock_record.write_text(lock_digest + "\n", encoding="ascii")
    print("Prepared", rid, len(recorded), flush=True)
    return dict(id=rid, prefix=str(prefix), recipe=entry["recipe"], packages=recorded)


def run(args):
    if platform.system() != "Linux" or platform.machine() != "x86_64":
        raise Unavailable("Use an authorized x86_64 Linux host")
    if sha(args.recipes) != "3662585b83ab204601519638831d33a9269246d10c1ff9bfc4fa098963428be0":
        raise ValueError("Recipe resource differs from the pinned 2.1.0 process declarations")
    recipes = json.loads(args.recipes.read_bytes())
    if recipes["schema_version"] != 1 or recipes["pipeline"] != "nf-core/hic" or recipes["revision"] != RELEASE:
        raise ValueError("Expected the nf-core/hic 2.1.0 recipe set")
    if len(recipes["processes"]) != 30 or len(recipes["environments"]) != 19:
        raise ValueError("Incomplete process recipe inventory")
    args.prefix, args.conda_home, args.cache = (p.expanduser().resolve() for p in (args.prefix, args.conda_home, args.cache))
    if args.cache == args.prefix or args.prefix in args.cache.parents or args.cache in args.prefix.parents:
        raise ValueError("Place transient --cache and durable --prefix in separate directories")
    activate_files = [args.conda_home / "bin" / f for f in ("conda", "activate")]
    if not all(p.is_file() for p in activate_files):
        raise Unavailable("Supply --conda-home with bin/conda and bin/activate")
    entries = recipes["environments"]
    if any(not re.fullmatch("[A-Za-z0-9_.-]+", e["id"]) for e in entries):
        raise ValueError("Invalid environment identifier")
    if args.only:
        entries = [e for e in entries if e["id"] in args.only]
        if set(args.only) != {e["id"] for e in entries}:
            raise ValueError("Unknown --only selection")
    args.prefix.mkdir(parents=True, exist_ok=True)
    args.cache.mkdir(parents=True, exist_ok=True)
    for p in (args.cache / "home",args.prefix / "envs",args.prefix / "ready"):
        p.mkdir(exist_ok=True)
    with (args.prefix / ".install.lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        solver = solver_binary(args.prefix, args.solver)
        pins = None
        if args.lock:
            raw = args.lock.read_bytes()
            r = json.loads(gzip.decompress(raw) if raw.startswith(b"\x1f\x8b") else raw)
            if r["pipeline"] != recipes["pipeline"] or r["revision"] != RELEASE or r["processes"] != recipes["processes"]:
                raise ValueError("Lock belongs to a different source workflow or process set")
            pins = {e["id"]: e for e in r["environments"]}
            if len(pins) != 19 or len(r["environments"]) != 19 or set(pins) != {e["id"] for e in recipes["environments"]}:
                raise ValueError("Expected all 19 distinct process environments in the lock")
        with ThreadPoolExecutor(max_workers=args.jobs) as pool:
            result = list(pool.map(lambda e:prepare(e,args,solver,pins), entries))
        if len(entries) == len(recipes["environments"]):
            manifest = dict(recipes, environments=result, conda_home=str(args.conda_home),
                            solver=dict(path=str(solver), version=MAMBA_VERSION, sha256=sha(solver)),
                            activation=dict(conda_sha256=sha(activate_files[0]),activate_sha256=sha(activate_files[1])))
            store(args.prefix / "environments.json", manifest)
            print("Complete", args.prefix / "environments.json")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--recipes", type=Path, default=Path(__file__).with_name("RECIPES.json"))
    cli.add_argument("--prefix", type=Path, required=True, help="Private durable environment directory")
    cli.add_argument("--cache", type=Path, required=True, help="Dedicated disposable package and log directory")
    cli.add_argument("--conda-home", type=Path, required=True, help="Conda installation containing bin/activate")
    cli.add_argument("--solver", type=Path, help="Existing unmodified micromamba 2.3.3 Linux executable")
    cli.add_argument("--lock",type=Path,help="Repeat exact upstream package builds using a prior complete environments.json")
    cli.add_argument("--only",action="append",help="Prepare a single recipe, repeatable. A complete manifest requires all recipes.")
    cli.add_argument("--jobs",type=int,choices=range(1,9),default=2)
    try:
        run(cli.parse_args())
    except (Unavailable, OSError, subprocess.TimeoutExpired) as e:
        print("SKIP3.", e, file=sys.stderr)
        sys.exit(3)
    except (ValueError, KeyError, subprocess.CalledProcessError) as e:
        print("FAIL2.", e, file=sys.stderr)
        sys.exit(2)
