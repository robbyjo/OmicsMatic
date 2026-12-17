"""Compare both longread-qc routes against their original Linux programs on synthetic FASTQ files."""

from pathlib import Path
import csv, sys, random, re, gzip, hashlib, os, tempfile, subprocess, json, argparse, ast

PORE = {
    "porechop-runner.py": "3c4dfcab03f23b9fb28c403ef47b6fadae464124c41fcc49e5c164e313c9ff7e",
    "porechop/__init__.py": "e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855",
    "porechop/adapters.py": "2797d2e21904777da7b33df23cb6dc62622cb0058c891bf04186ad35b8fab5ae",
    "porechop/cpp_function_wrappers.py": "80d34307ebc9890b761b709a827d65903a683de621d64809982f0d7e2f3651dd",
    "porechop/misc.py": "8cc8f2cb926fb3c1acedccec445b3082dcf42bea32b5b05389e77c4ae87dffdf",
    "porechop/nanopore_read.py": "f7b1992660368746a5a0a36d6c36a92acd4dc428d714f0a02c23bc50b4d2bad2",
    "porechop/porechop.py": "201083747252e2537fc2178843e5783a660f8425a950b4364d5c8d732ddd6576",
    "porechop/version.py": "aee2f3c9c3682e104dbd929d65c076de631bb7eaa8b7b3046d94e3ba7680b026",
}
HIFI = {
    "DB/pacbio_vectors_db": "1abdff6547c146b2485a042dee2183b467da115a53def59265c1b4d25e09d60c",
    "DB/pacbio_vectors_db.ndb": "9da4854a9888c5f35be75a7b1dbfd6b410aa97fd2937071bca619c7200d98fc1",
    "DB/pacbio_vectors_db.nhr": "eb5f28ab7c5a66e6dec8594f6df85c37d495148762ac750ec89e0b809b46b922",
    "DB/pacbio_vectors_db.nin": "3c2dad7e4ebab2f52372dc96d17cf61714e7cd44f3325951ac2f2158657ea32d",
    "DB/pacbio_vectors_db.nog": "5e4534b0b0caf02033b0bdf90c7117419265f99587230b0c5ab47567bd32d94e",
    "DB/pacbio_vectors_db.nos": "53b1062d4cde85d013bf778ec97ab133c2cd2fdb5893cc8bee2ffb937691ef00",
    "DB/pacbio_vectors_db.not": "7b0a91667ad8d58a00256b3e213b31e2ba8604b9db04b58e6fe5c8f1e693acfc",
    "DB/pacbio_vectors_db.nsq": "48e655920b148955596254a4f676a43f10697c54e3eeee4b63b71bb9cb4a5cb4",
    "DB/pacbio_vectors_db.ntf": "65708ee8b88788b03256fcb4c909a5c5d78f9b8d8ca0c24b5358246bcae0295b",
    "DB/pacbio_vectors_db.nto": "0db201e8371010e5cd3b719cf6c131cea86e18ef7c5bdd394e23b352b8e54f9e",
    "hifiadapterfilt.sh": "c1b9ce009a4a5114f4a84a51d98712130584ea4580d5dc26ed1cba439609eb67",
}


def sha(f):
    h = hashlib.sha256()
    with f.open("rb") as s:
        for b in iter(lambda: s.read(1024 * 1024), b""):
            h.update(b)
    return h.hexdigest()


def check(ok, why):
    if not ok:
        raise ValueError(why)


def fixtures(pore, hifi):
    # Read only the release's existing adapter test material. No participant records.
    source = (pore.parent / "porechop/adapters.py").read_text()
    call = next(
        a
        for a in ast.walk(ast.parse(source))
        if isinstance(a, ast.Call)
        and getattr(a.func, "id", "") == "Adapter"
        and isinstance(a.args[0], ast.Constant)
        and a.args[0].value == "SQK-NSK007"
    )
    adapter = {a.arg: ast.literal_eval(a.value)[1] for a in call.keywords}
    a, b = adapter["start_sequence"], adapter["end_sequence"]
    refs = [
        "".join(x.splitlines()[1:])
        for x in (hifi.parent / "DB/pacbio_vectors_db").read_text().split(">")[1:]
    ]
    rng = random.Random(190953)

    def content(n):
        return "".join(rng.choices("ACGT", k=n))

    u, v = content(1560), content(1700)
    return {
        "porechop": [
            ("control", u),
            ("front", a + u),
            ("back", v + b),
            ("both", a + v + b),
            ("split", a + u + b + a + v + b),
        ],
        "hifi": [("control", u), ("first", v + refs[0] + u), ("second", u + refs[1] + v), ("kept", v)],
        "conflicting": [("ab10", u), ("ab1", v + refs[0] + u)],
        "all": [("first", v + refs[0] + u), ("second", u + refs[1] + v)],
        "clean": [("one", u), ("two", v)],
    }


def encoded(records):
    return "".join(
        "@"
        + name
        + " artificial\n"
        + bases
        + "\n+\n"
        + ("I9J7" * ((len(bases) + 3) // 4))[: len(bases)]
        + "\n"
        for name, bases in records
    ).encode()


def run(cmd, cwd, expected=0, env=None):
    r = subprocess.run(cmd, cwd=cwd, env=env, capture_output=True, timeout=150)
    if r.returncode != expected:
        raise RuntimeError((Path(cmd[0]).name, expected, r.returncode, r.stdout[-280:], r.stderr[-500:]))
    return r


def tsv(path):
    with path.open(encoding="utf-8") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def direct(pore, args, root, data):
    src = root / "reads.fastq"
    src.write_bytes(data)
    runner = args.porechop
    if pore:
        run([runner, "-i", "reads.fastq", "-o", "trimmed.fastq", "--format", "fastq", "-t", "1"], root)
        return (root / "trimmed.fastq").read_bytes()
    # Mirror the fixed local names of the tagged workflow. Resolve only the named BLAST program.
    local = root / "checked"
    local.mkdir()
    (local / "blastn").symlink_to(args.blastn)
    db = root / "HiFiAdapterFilt" / "DB"
    db.parent.mkdir()
    db.symlink_to(args.script.parent / "DB", target_is_directory=True)
    env = dict(os.environ, LC_ALL="C", PATH="./checked:./HiFiAdapterFilt/DB:/usr/bin:/bin")
    run(["/bin/bash", args.script, "-p", "reads", "-t", "1", "-o", "."], root, env=env)
    return gzip.decompress((root / "reads.filt.fastq.gz").read_bytes())


def verify(args, d):
    for base, pins in [(args.porechop.parent, PORE), (args.script.parent, HIFI)]:
        for name, h in pins.items():
            check(sha(base / name) == h, "Unexpected upstream release file " + name)
    samples = fixtures(args.porechop, args.script)
    result = {
        "jar_sha256": sha(args.jar),
        "blastn_sha256": sha(args.blastn),
        "porechop_library": sha(args.porechop.parent / "porechop/cpp_functions.so"),
        "trials": {},
        "checks": {},
    }
    cli = [args.java, "-jar", args.jar, "longread-qc"]
    for mode in ["porechop", "hifi"]:
        pore = mode == "porechop"
        args2 = (
            ["--executable", args.porechop]
            if pore
            else ["--script", args.script, "--blastn", args.blastn]
        )
        for label in [mode, "clean"] if pore else [mode, "clean", "all", "conflicting"]:
            name = mode + "-" + label
            trial = d / name
            trial.mkdir()
            ref = trial / "original"
            ref.mkdir()
            inputs = samples[label]
            data = encoded(inputs)
            original = direct(pore, args, ref, data)
            inp = trial / "source reads.fastq.gz"
            inp.write_bytes(gzip.compress(data, mtime=0))
            pin = sha(inp)
            dest = trial / "checked output"
            cmd = [*cli, mode, "--input", inp, "--out", dest, *args2, "--no-config"]
            err = label == "conflicting"
            proc = run(cmd, trial, 2 if err else 0)
            status = json.loads((dest / "analysis-status.json").read_text())
            check(sha(inp) == pin, "Input changed")
            if err:
                check(
                    not original and (ref / "reads.blocklist").read_text().strip() == "ab1",
                    "Upstream substring case changed",
                )
                check(
                    status == dict(status="failed", exit_code=2)
                    and b"substring" in proc.stderr
                    and not (dest / "reads.fastq.gz").exists(),
                    "Silent read loss",
                )
                result["checks"]["substring"] = "FAIL2"
                continue
            if label == "all":
                check(not original and status == dict(status="NO_RESULT", exit_code=0), "Empty result")
                check(
                    not (dest / "reads.fastq.gz").exists() and b"NO_RESULT" in proc.stderr,
                    "Unexpected empty publication",
                )
            else:
                check(status == dict(status="completed", exit_code=0), "Unexpected success status")
                check(
                    gzip.decompress((dest / "reads.fastq.gz").read_bytes()) == original,
                    "Output differs from original",
                )
            rows = tsv(dest / "decisions.tsv")
            (summary,) = tsv(dest / "summary.tsv")
            check([r["read_id"] for r in rows] == [r[0] for r in inputs], "Input identity")
            check(
                [int(r["original_length"]) for r in rows] == [len(r[1]) for r in inputs], "Input lengths"
            )
            lines = original.splitlines()
            n = len(lines) // 4
            check(summary["mode"] == mode and len(lines) == 4 * n, "Mode or record layout")
            # The fixture IDs contain no underscores. Derive each row from the direct output.
            grouped = {key: [] for key, bases in inputs}
            for header, bases in zip(lines[::4], lines[1::4]):
                token = header.split()[0][1:].decode()
                grouped[token.split("_")[0]].append((token, len(bases)))
            for i, ((key, bases), row) in enumerate(zip(inputs, rows), 1):
                records = grouped[key]
                length = sum(size for token, size in records)
                disposition = "removed"
                if records:
                    if not pore:
                        disposition = "retained"
                    elif records[0][0] != key:
                        disposition = "split"
                    else:
                        disposition = "unchanged" if length == len(bases) else "trimmed"
                expected = dict(
                    input_row=str(i),
                    read_id=key,
                    original_length=str(len(bases)),
                    retained_length=str(length),
                    output_records=str(len(records)),
                    status=disposition,
                )
                check(row == expected, "Decision row differs from direct output for " + name + " " + key)
            check(
                sum(int(r["output_records"]) for r in rows) == n == int(summary["output_records"])
                and len(inputs) == int(summary["input_records"]),
                "Total count",
            )
            check(
                sum(int(r["retained_length"]) for r in rows) == sum(map(len, lines[1::4])),
                "Retained lengths",
            )
            statuses = [r["status"] for r in rows]
            if label == "clean":
                check(n == len(inputs) and b"WARNING" in proc.stderr, "No-match warning")
            if pore and label == mode:
                check(
                    statuses == ["unchanged", "trimmed", "trimmed", "trimmed", "split"] and n == 6,
                    "Porechop decisions",
                )
                nf = trial / "nanofilt"
                run(
                    [
                        args.java,
                        "-jar",
                        args.jar,
                        "nanofilt",
                        "filter",
                        "--input",
                        dest / "reads.fastq.gz",
                        "--length",
                        "800",
                        "--maxlength",
                        "1800",
                        "--quality",
                        "10",
                        "--out",
                        nf,
                        "--no-config",
                    ],
                    trial,
                )
                check((nf / "filtered.fastq").read_bytes() == original, "P217 follow-up differs")
                result["checks"]["nanofilt_retained"] = n
            if not pore:
                if label == mode:
                    check(
                        statuses == ["retained", "removed", "removed", "retained"] and n == 2,
                        "HiFi decisions",
                    )
                for f in ["reads.blocklist", "reads.contaminant.blastout"]:
                    check((dest / f).read_bytes() == (ref / f).read_bytes(), "Different " + f)

                def stats(path):
                    return [s for s in path.read_text().splitlines() if s.startswith("Number of ")]

                check(
                    len(stats(dest / "reads.stats")) == 3
                    and stats(dest / "reads.stats") == stats(ref / "reads.stats"),
                    "Different statistics",
                )
            result["trials"][name] = dict(
                inputs=len(inputs),
                outputs=n,
                statuses=statuses,
                original_sha256=hashlib.sha256(original).hexdigest(),
            )
            if label == mode:
                before = {f: sha(f) for f in dest.rglob("*") if f.is_file()}
                run(cmd, trial, 2)
                check(
                    before == {f: sha(f) for f in dest.rglob("*") if f.is_file()}, "Changed destination"
                )
                result["checks"][mode + "_collision"] = "FAIL2"
    # A failing child can otherwise go unnoticed in the background pipeline.
    stub = d / "failure-control"
    stub.write_text(
        '#!/bin/sh\nif [ "$1" = "-version" ]; then echo "blastn: negative-control"; exit 0; fi\nexit 4\n'
    )
    stub.chmod(0o700)
    dest = d / "check-failure"
    proc = run(
        [
            *cli,
            "hifi",
            "--input",
            inp,
            "--out",
            dest,
            "--script",
            args.script,
            "--blastn",
            stub,
            "--no-config",
        ],
        d,
        2,
    )
    check(
        b"blastn exit" in proc.stderr and not (dest / "reads.fastq.gz").exists(), "Missing blastn failure"
    )
    result["checks"]["child_exit"] = "FAIL2"
    check(result["jar_sha256"] == sha(args.jar), "Package changed")
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("java", "jar", "porechop", "script", "blastn", "out"):
        parser.add_argument("--" + name, type=lambda arg: Path(arg).resolve(), required=True)
    args = parser.parse_args()
    if args.out.exists():
        parser.error("Choose a new output JSON file")
    with tempfile.TemporaryDirectory(dir=Path.cwd()) as d:
        report = verify(args, Path(d))
    with args.out.open("x") as stream:
        json.dump(report, stream, sort_keys=True, indent=2)
        stream.write("\n")


if __name__ == "__main__":
    main()
