#!/usr/bin/env python3
"""Exercise the normal Java entry with the two authentic FAME executables and compare complete author tables."""
import argparse
import hashlib
import json
import math
import os
from pathlib import Path
import shutil
import subprocess
import yaml


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def run(cmd, work, env, log, expected=0):
    result = subprocess.run(list(map(str, cmd)), cwd=work, env=env, capture_output=True,
                            text=True, timeout=300)
    (work / log).write_text(result.stdout + result.stderr)
    if result.returncode != expected:
        raise ValueError(f"{log} expected {expected}, got {result.returncode}: " +
                         (result.stdout + result.stderr)[-1000:])


def rows(path):
    return [line.split() for line in path.read_text().splitlines()]


def verify(args):
    x, jar, hist, tag, clock = [getattr(args, key).resolve() for key in ("example", "jar", "historical", "tag", "clock")]
    assert sha(jar) == args.jar_sha256
    env = dict(os.environ, TZ="UTC", LD_PRELOAD=str(clock), FAKETIME="2000-01-01 00:00:00",
               FAKETIME_ONLY_CMDS="GENIE_GxG", FAKETIME_DONT_FAKE_MONOTONIC="1")
    out = args.out.resolve()
    out.mkdir()
    single, multi = x / "single-bin/single.annot.small.txt", x / "multi-bin/multi-annot.txt"
    generated = {}
    for original, supplied in ((single,args.generated_single),(multi,args.generated_multi)):
        if supplied:
            if supplied.read_bytes()!=original.read_bytes():
                raise ValueError("Generated annotations differ from author source: "+str(supplied))
            generated[original]=supplied.resolve()
    prefix, y, cov = x / "small", x / "h2_0.5.pheno", x / "small.cov"
    r = {"status": "PASS", "jar_sha256": sha(jar), "original_source_sha256": sha(x.parent / "src/FAME.cpp"),
         "panels": {"samples": 200, "background_snps": 100}, "controls": {}, "negative": {},
         "generated_annotations_sha256":{p.name:sha(v) for p,v in generated.items()},
         "clock": {"epoch": 946684800, "only_process": "GENIE_GxG", "method": "verification-only libfaketime",
                   "library_sha256": sha(clock)}, "runtimes": {}}
    assert len(rows(x / "small.fam")) == 200 and len(rows(x / "small.bim")) == 100
    original_y = y.read_text().splitlines()
    shuffled = out / "reordered.txt"
    shuffled.write_text("\n".join(original_y[:1] + original_y[:0:-1]) + "\n")
    with_missing = out / "missing.txt"
    entries = rows(y)
    entries[5][-1]="NA"
    entries[37][-1]="-9"
    entries[69][-1]="0"
    with_missing.write_text("\n".join(" ".join(e) for e in entries)+"\n")

    def fit(edition, executable, variant, anno, bin_index, nvec, blocks, target, phenotype=y,
            covfile=None, fixed=False, adapter_pheno=None, en=env):
        target.mkdir()
        full = ["-g", prefix, "-p", phenotype, "-gxgbin", bin_index, "-snp", variant, "-k", nvec, "-jn", blocks,
                "-annot", anno]
        cmd = ["java", "-jar", jar, "fame", "fit-original", "--bfile", prefix, "--phenotypes", adapter_pheno or phenotype,
               "--sample-key", "fid", "--variant", "rs" + str(variant), "--annotation", generated.get(anno,anno), "--gxg-bin", bin_index,
               "--random-vectors", nvec, "--jackknife-blocks", blocks, "--version", edition, "--binary", executable,
               "--out", target / "pack"]
        if covfile:
            full += ["-c", covfile]
            cmd += ["--covariates", covfile]
        if fixed:
            full += ["-fixed"]
            cmd += ["--fixed-focal", "true"]
        raw = target / "raw.results"
        run([executable, *full, "-o", raw], target, en, "direct.log")
        run(cmd, target, en, "pack.log")
        assert raw.read_bytes() == (target / "pack/original.results.txt").read_bytes()
        reported, components = rows(raw), rows(target / "pack/components.tsv")
        assert components[0] == "id index chromosome position component vc se".split()
        assert len(components) == 1+len(reported)
        labels = [f"additive_{j}" for j in range(len(reported)-2)]+["gxg","error"]
        chromosome, identifier, _, position, _, _ = rows(x / "small.bim")[variant-1]
        for j, (original, normalized, label) in enumerate(zip(reported, components[1:], labels)):
            assert original[0] == f"sigma^2_{j}:" and original[2] == "se:"
            assert normalized == [identifier,str(variant),chromosome,position,label,original[1],original[3]]
            assert all(math.isfinite(float(original[k])) for k in (1,3))
        manifest = yaml.safe_load((target / "pack/manifest.yaml").read_text())
        assert manifest["executable_sha256"] == sha(executable) and manifest["source_commit"] in (
            "cfdd03f241400ff9dc045370540204013d65fb99","ff9398e6f9d339479ceeeb73e9935f36d2c0fb45")
        return {"components": len(reported), "raw_byte_identical": True, "raw_sha256": sha(raw),
                "values": {label: [float(a[1]),float(a[3])] for label,a in zip(labels,reported)},
                "observed_phenotypes":manifest["observed_phenotypes"], "gxg_partners":manifest["gxg_partners"]}

    for edition, executable in (("cfdd03f",hist),("1.0.0",tag)):
        r["runtimes"][edition] = {"sha256": sha(executable), "source_commit":Path(str(executable)+".source.tsv").read_text().split()[0]}
        specs = [("single",10,single,0,10,10,y,None,False,None),
                 ("multi",10,multi,1,10,10,y,None,False,None),
                 ("multi-other-bin",10,multi,0,100,7,y,None,False,None),
                 ("last-marker",100,multi,1,13,9,y,None,False,None),
                 ("shuffled-phenotypes",10,single,0,10,10,y,None,False,shuffled),
                 ("covariates",10,multi,1,10,10,y,cov,False,None),
                 ("focal-fixed-missing",10,multi,1,10,10,with_missing,cov,True,None)]
        for name, focal, anno, b, k, blocks, phenotype, cv, fixed, alt in specs:
            result=fit(edition,executable,focal,anno,b,k,blocks,out/(edition+"-"+name),phenotype,cv,fixed,alt)
            r["controls"][edition+"-"+name]=result
            if edition=="1.0.0":
                assert result==r["controls"]["cfdd03f-"+name]
        assert r["controls"][edition+"-single"]==r["controls"][edition+"-shuffled-phenotypes"]

    # Independent per-process ordinary invocation checks only shape. Its new random draw need not match.
    ordinary=out/"ordinary"
    normal_env={k:v for k,v in os.environ.items() if not k.startswith("FAKETIME") and k!="LD_PRELOAD"}
    base=["java","-jar",jar,"fame","fit-original","--bfile",prefix,"--phenotypes",y,"--sample-key","fid",
          "--variant","rs10","--annotation",single,"--random-vectors",10,"--jackknife-blocks",10]
    run([*base,"--binary",hist,"--out",ordinary],out,normal_env,"ordinary.log")
    assert len(rows(ordinary/"components.tsv"))==4 and "wall-clock" in (ordinary/"WARNINGS.md").read_text()
    r["ordinary_wall_clock_finite_components"]=3

    # Raw study-era source can report NaNs with exit zero on a fixed homozygous target byte row.
    invalid=out/"fixed-target"
    invalid.mkdir()
    for suffix in (".bim",".fam"):
        shutil.copyfile(str(prefix)+suffix,invalid/("panel"+suffix))
    encoded=bytearray(Path(str(prefix)+".bed").read_bytes())
    encoded[3+9*50:3+10*50]=bytes(50)
    (invalid/"panel.bed").write_bytes(encoded)
    cmd=[hist,"-g",invalid/"panel","-p",y,"-gxgbin",0,"-snp",10,"-k",10,"-jn",10,"-annot",single,"-o",invalid/"raw.txt"]
    run(cmd,invalid,env,"direct.log")
    assert any(not math.isfinite(float(row[1])) or not math.isfinite(float(row[3])) for row in rows(invalid/"raw.txt"))
    badbase=base.copy()
    badbase[badbase.index(prefix)]=invalid/"panel"
    run([*badbase,"--binary",hist,"--out",invalid/"pack"],invalid,env,"cli.log",2)
    assert not (invalid/"pack/components.tsv").exists() and (invalid/"pack/original.results.txt").read_bytes()==(invalid/"raw.txt").read_bytes()
    r["negative"]["upstream_zero_exit_nonfinite"]={"original_exit":0,"cli_exit":2,"retained_raw":True}
    alias=out/"self-supplied"
    alias.mkdir()
    unmarked=alias/"GENIE_GxG"
    os.link(hist,unmarked)
    run([*base,"--binary",unmarked,"--out",alias/"fit"],alias,env,"cli.log")
    manifest=yaml.safe_load((alias/"fit/manifest.yaml").read_text())
    assert manifest["executable_sha256"]==sha(hist) and "source_commit" not in manifest and "SOURCE UNVERIFIED" in (alias/"fit/WARNINGS.md").read_text()
    r["unverified_source_run"]={"exit":0,"source_warning":True,"binary_sha256_preserved":True}
    Path(str(unmarked)+".source.tsv").write_text("not a source receipt\n")
    for name,exe in (("missing_runtime",out/"not-installed"),("mismatched_source_receipt",unmarked)):
        failure=out/name
        run([*base,"--binary",exe,"--out",failure],out,env,name+".log",3)
        assert "runtime_install.py" in (failure/"WARNINGS.md").read_text() and not (failure/"components.tsv").exists()
        r["negative"][name]={"cli_exit":3,"actionable_setup":True}
    (out/"ORIGINAL-QUALIFICATION.json").write_text(json.dumps(r,indent=2)+"\n")


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    for name in ("example","jar","historical","tag","clock","out"):
        parser.add_argument("--"+name,required=True,type=Path)
    parser.add_argument("--generated-single",type=Path)
    parser.add_argument("--generated-multi",type=Path)
    parser.add_argument("--jar-sha256",required=True)
    verify(parser.parse_args())
