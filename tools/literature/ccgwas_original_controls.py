"""Replay the pinned author's published example privately and compare the normal packaged CLI."""
import argparse
import csv
import gzip
import hashlib
import io
import json
import os
from pathlib import Path
import re
import subprocess
import urllib.request

COMMIT = "ce9764da946189623a0164f156ad119773bc32f5"
A = "test.casecontrol.gwas.SCZ.10snps.txt.gz"
B = "test.casecontrol.gwas.BIP.10snps.txt.gz"
EXAMPLES = {
    A: "9f8d50d5b53b72b36e58328018aae8ca9f64cade48cd15c07bca75b4f736b7f6",
    B: "8c226a705a2b219ac766f6c357c4f6889d8ec2d95b1e02b07d07bf790c6ad88f",
    "test.out.results.gz": "51393a55e98a018e8794b4aba5264bab1c47c8d38c5630c87a5e5ea6cbf8cb73",
    "test.out.Fst.pdf": "807eca68706a0d36365f57ec7bfd228ffdee12b539effb0613d9309c0dddd092",
    "test.out.log": "1ca9684c478a38059937a068aa464de22ea464d269d7ae8432f7c13687b5766a",
}
PARAMS = dict(A_name="SCZ", B_name="BIP", K_A1A0=.004, K_A1A0_high=.01, K_A1A0_low=.004,
              K_B1B0=.01, K_B1B0_high=.02, K_B1B0_low=.005, h2l_A1A0=.2, h2l_B1B0=.2,
              rg_A1A0_B1B0=.70, intercept_A1A0_B1B0=.2425, m=10000, N_A1=40675, N_B1=20352,
              N_A0=64643, N_B0=31358, N_overlap_A0B0=24265)


def digest(data):
    return hashlib.sha256(data).hexdigest()


def checked_run(cmd, cwd, expected=0):
    result = subprocess.run([str(s) for s in cmd], cwd=cwd, stdout=subprocess.PIPE,
                            stderr=subprocess.STDOUT, text=True, encoding="utf8", errors="replace")
    if result.returncode != expected:
        raise RuntimeError(f"{cmd[0]} returned {result.returncode}, expected {expected}\n{result.stdout[-3000:]}")
    return result.stdout


def rliteral(v):
    if isinstance(v, bool):
        return "TRUE" if v else "FALSE"
    if isinstance(v, Path):
        v = str(v)
    return json.dumps(v, ensure_ascii=True)


def example_files(folder, fetch):
    folder.mkdir(exist_ok=True, parents=True)
    for name, expected in EXAMPLES.items():
        p = folder / name
        if not p.exists() and fetch:
            url = f"https://raw.githubusercontent.com/wouterpeyrot/CCGWAS/{COMMIT}/test/{name}"
            payload = urllib.request.urlopen(url, timeout=45).read()
            assert digest(payload) == expected, name
            p.write_bytes(payload)
        if not p.is_file() or digest(p.read_bytes()) != expected:
            raise ValueError(f"Restore {name} from the pinned author's test directory, or use --fetch-fixture")


def params_text(parameters):
    rows = ["parameter\tvalue"]
    rows.extend(f"{name}\t{value}" for name, value in parameters.items())
    return "\n".join(rows) + "\n"


def original_run(rscript, library, folder, fields):
    script = folder / "direct.R"
    arguments = ",\n".join(f"{key}={rliteral(value)}" for key, value in fields.items())
    script.write_text(
        f".libPaths(c({rliteral(library)},.libPaths()))\n"
        "suppressPackageStartupMessages({library(data.table);library(R.utils);library(CCGWAS)})\n"
        f"stopifnot(identical(packageDescription('CCGWAS')$RemoteSha,{rliteral(COMMIT)}))\n"
        f"CCGWAS::CCGWAS({arguments})\n", encoding="utf8")
    console = checked_run([rscript, "--vanilla", script], folder)
    (folder / "console.txt").write_text(console, encoding="utf8")


def tsv(data):
    return list(csv.reader(io.StringIO(data.decode("utf8")), delimiter="\t"))


def table_file(p):
    return gzip.decompress(p.read_bytes()) if p.suffix == ".gz" else p.read_bytes()


def normalized_pdf(p):
    data = p.read_bytes()
    assert data.startswith(b"%PDF-") and b"%%EOF" in data
    return re.sub(rb"/(CreationDate|ModDate)\s*\([^)]*\)", rb"/\1(TIMESTAMP)", data)


def normalized_log(p):
    return [s for s in p.read_text(encoding="utf8", errors="replace").splitlines()
            if not s.startswith(("Analyses started at ", "Analyses ended at ", "(Duration  "))]


def compare_case(name, direct, packaged, saved):
    rec = {}
    for file in ["result.results.gz", "result.Fst.txt"] + (["result.results.ALL.gz"] if saved else []):
        a = table_file(direct / file)
        b = table_file(packaged / file)
        assert a == b, (name,file)
        rows = tsv(a)
        assert len(rows) > 1 and len(set(map(len,rows[1:]))) == 1
        rec[file] = dict(rows=len(rows)-1, columns=len(rows[0]), uncompressed_sha256=digest(a))
    assert (packaged / "result.results.ALL.gz").exists() == saved
    assert normalized_pdf(direct / "result.Fst.pdf") == normalized_pdf(packaged / "result.Fst.pdf")
    assert normalized_log(direct / "result.log") == normalized_log(packaged / "result.log")
    rec["pdf_equal_after_timestamp_normalization"] = True
    rec["log_equal_after_timestamp_normalization"] = True
    return rec


def compare_deposit(current, archive):
    rows = tsv(table_file(current))
    published = tsv(table_file(archive))
    assert rows[0] == published[0]
    by_id = {r[0]: r for r in published[1:]}
    assert set(by_id) == {r[0] for r in rows[1:]} and len(rows) == len(published) == 11
    differences = []
    for row in rows[1:]:
        original = by_id[row[0]]
        for label, l, r in zip(rows[0], row, original):
            if l.strip() == r.strip():
                continue
            try:
                match = float(l) == float(r)
            except ValueError:
                match = False
            if not match:
                differences.append(dict(marker=row[0], column=label, current=l, archived=r))
    return dict(rows=len(rows)-1, columns=len(rows[0]), matched_cells=(len(rows)-1)*len(rows[0])-len(differences),
                differences=differences, archived_sha256=EXAMPLES["test.out.results.gz"])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for field in ("jar","rscript","r-library","stage","fixtures","receipt"):
        parser.add_argument("--"+field, type=Path, required=True)
    parser.add_argument("--fetch-fixture",action="store_true")
    parser.add_argument("--java",default="java")
    args = parser.parse_args()
    os.environ.setdefault("R_DATATABLE_NUM_THREADS", "1")
    stage, library, fixtures = [p.resolve() for p in (args.stage, args.r_library, args.fixtures)]
    rscript, jar = args.rscript.resolve(), args.jar.resolve()
    example_files(fixtures, args.fetch_fixture)
    stage.mkdir(parents=True,exist_ok=False)
    base = [args.java,"-jar",jar,"ccgwas","analyze-original"]
    outcomes = {}
    cli = []
    common = dict(sumstats_fileA1A0=fixtures/A,sumstats_fileB1B0=fixtures/B)
    # The third table is a plumbing control. It reuses the B file and has no direct case-case interpretation.
    cases = [("official",{},True,False),("trimmed",{},False,False),("subtypes",{"subtype_data":True},True,False),
             ("plus",dict(N_A1_inA1B1=2500,N_B1_inA1B1=2000,intercept_A1A0_A1B1=0,
                          intercept_B1B0_A1B1=0),True,True)]
    for name, extras, save, plus in cases:
        direct = stage / (name+"-direct")
        direct.mkdir()
        parameters = dict(PARAMS,**extras)
        path = stage / (name+"-parameters.tsv")
        path.write_text(params_text(parameters),encoding="utf8")
        fields = dict(outcome_file="result",**common,**parameters)
        fields["save.all"] = save
        if plus:
            fields["sumstats_fileA1B1"] = fixtures/B
        original_run(rscript, library, direct, fields)
        packaged = stage / (name+"-packaged")
        opts = ["--a",fixtures/A,"--b",fixtures/B,"--parameters",path,"--rscript",rscript,"--r-library",library]
        if save:
            opts.extend(["--save-all","true"])
        if plus:
            opts.extend(["--case-case",fixtures/B])
        checked_run(base+opts+["--out",packaged,"--no-log","--no-config"], stage)
        outcomes[name] = compare_case(name,direct,packaged,save)
        if name=="official":
            cli = opts
    official = stage / "official-packaged"
    runtimes = dict(tsv((official/"runtime.tsv").read_bytes())[1:])
    diagnostics = {}
    def diagnostic(name, options, code, target):
        dest=stage/("diagnostic-"+name)
        checked_run(base+options+["--out",dest,"--no-log","--no-config"],stage,code)
        text=(dest/"WARNINGS.md").read_text(encoding="utf8")
        assert target in text and not (dest/"result.results.gz").exists(),(name,text)
        diagnostics[name]={"exit":code,"diagnostic_contains":target}
    diagnostic("missing-input",["--a",stage/"absent.gz"],3,"--a")
    for name, key in (("missing-interpreter","--rscript"),("missing-package","--r-library")):
        bad=cli.copy()
        bad[bad.index(key)+1]=stage/"absent-runtime"
        diagnostic(name,bad,3,key)
    rejected=stage/"rejected.tsv"
    rejected.write_text(params_text(dict(PARAMS,rg_A1A0_B1B0=.81)),encoding="utf8")
    bad=cli.copy()
    bad[bad.index("--parameters")+1]=rejected
    diagnostic("original-correlation-guard",bad,2,"genetic correlation")
    bad_header=stage/"invalid.tsv"
    bad_header.write_text("invalid\tcolumn\n1\t2\n",encoding="utf8")
    bad=cli.copy()
    bad[bad.index("--parameters")+1]=bad_header
    diagnostic("invalid-parameters",bad,2,"parameter")
    malformed=stage/"malformed.gz"
    malformed.write_bytes(gzip.compress(b"SNP\tWRONG\nrs1\tA\n"))
    bad=cli.copy()
    bad[bad.index("--a")+1]=malformed
    diagnostic("original-column-guard",bad,2,"column names")
    result=dict(jar_sha256=digest(jar.read_bytes()), verifier_sha256=digest(Path(__file__).read_bytes()),
                source_commit=COMMIT,runtime=runtimes, examples_sha256=EXAMPLES,cases=outcomes,diagnostics=diagnostics,
                historical_example=compare_deposit(official/"result.results.ALL.gz",fixtures/"test.out.results.gz"))
    args.receipt.write_text(json.dumps(result,indent=2)+"\n",encoding="utf8")
    print(f"Validated {len(cases)} real original calls and {len(diagnostics)} diagnostics")


if __name__=="__main__":
    main()
