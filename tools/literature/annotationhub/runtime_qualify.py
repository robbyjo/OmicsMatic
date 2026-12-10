#!/usr/bin/env python3
"""Compare packaged AnnotationHub query/retrieval with the release's independent R output."""
import argparse
import csv
import hashlib
import json
import os
from pathlib import Path
import subprocess

RESOURCE_SHA = "8d727e6996e37637d0b534e15f89ad77638aba665efe0202406e03682ca7e996"

def digest(file):
    h = hashlib.sha256()
    with file.open("rb") as inp:
        for part in iter(lambda: inp.read(1048576), b""):
            h.update(part)
    return h.hexdigest()

def tsv(file):
    with file.open(encoding="utf-8",newline="") as inp:
        return list(csv.DictReader(inp,delimiter="\t"))

def check(value, message):
    if not value:
        raise ValueError(message)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--jar",type=Path,required=True); p.add_argument("--jar-sha256",required=True)
    p.add_argument("--rscript",required=True); p.add_argument("--r-library",type=Path)
    p.add_argument("--cache",type=Path,required=True); p.add_argument("--version",choices=["2.18.0","4.2.0"],required=True)
    p.add_argument("--work",type=Path,required=True)
    args=p.parse_args()
    jar=args.jar.resolve(); check(digest(jar)==args.jar_sha256,"JAR hash mismatch")
    out=args.work.resolve(); out.mkdir()
    env=os.environ.copy()
    if args.r_library: env["R_LIBS_USER"]=str(args.r_library.resolve())
    env["OPENBLAS_NUM_THREADS"]="1"
    env.setdefault("SSL_CERT_FILE","/etc/ssl/certs/ca-certificates.crt")
    env.setdefault("CURL_CA_BUNDLE","/etc/ssl/certs/ca-certificates.crt")
    cache=args.cache.resolve(); refdir=out/"direct"
    with (out/"direct.log").open("w") as log:
        subprocess.run([args.rscript,"--vanilla",str(Path(__file__).with_name("runtime_reference.R")),
                        str(cache),args.version,str(refdir)],stdout=log,stderr=subprocess.STDOUT,check=True,env=env)
    ref={r["key"]:r["value"] for r in tsv(refdir/"expected.tsv")}
    check(ref["original_dispatch_class"]=="EnsDb" and ref["original_organism"]=="Homo sapiens","Direct EnsDb dispatch")
    check(ref["transcripts"]=="250641" and ref["unique_genes"]=="67998","Unexpected direct Ensembl 99 counts")
    cases={}
    def run(name,op,flags,expected,override=None):
        dest=out/name
        base={"--cache":str(cache),"--rscript":args.rscript,"--version":args.version}
        if args.r_library:base["--r-library"]=str(args.r_library.resolve())
        if override:base.update(override)
        cmd=["java","-jar",str(jar),"annotationhub",op]
        for k,v in base.items():cmd.extend([k,v])
        cmd.extend([*flags,"--out",str(dest)])
        with (out/(name+".log")).open("w") as log:
            status=subprocess.run(cmd,stdout=log,stderr=subprocess.STDOUT,env=env).returncode
        check(status==expected,f"{name}: expected {expected}, observed {status}")
        record={"exit":status}
        if expected:
            warning=(dest/"WARNINGS.md").read_text()
            check(("SKIP3" if expected==3 else "FAIL2") in warning and not (dest/"records.tsv").exists(),name+" warning or partial result")
            record["diagnostic"]=warning.replace(str(out),"<work>").replace(str(cache),"<cache>").strip()[:600]
        cases[name]=record
        return dest
    patterns={"paper-query":("Ensembl 99 EnsDb","Homo sapiens"),"all-human-build":("EnsDb","Homo sapiens"),
              "no-match":("^no-match-ever-in-official-hub-index$",),"prior-snapshot":("Ensembl 99 EnsDb","Homo sapiens"),
              "after-earlier-snapshot":("Ensembl 99 EnsDb","Homo sapiens"),"refresh-default":("Ensembl 99 EnsDb","Homo sapiens"),
              "offline-query":("Ensembl 99 EnsDb","Homo sapiens")}
    for name,terms in patterns.items():
        pattern=out/(name+".txt");pattern.write_text("\n".join(terms)+"\n")
        flags=["--patterns",str(pattern)]
        if name=="prior-snapshot":flags.extend(["--snapshot","2019-05-02"])
        if name in ("offline-query","after-earlier-snapshot"):flags.extend(["--offline","true"])
        if name=="all-human-build":flags.extend(["--species","Homo sapiens","--genome","GRCh38","--rdataclass","EnsDb"])
        dest=run(name,"query-original",flags,0)
        rows=tsv(dest/"records.tsv")
        expected=(refdir/(name+".ids")).read_text().splitlines()
        check([r["id"] for r in rows]==expected,name+" ordered accession mismatch")
        if not rows:check("No resources matched" in (dest/"WARNINGS.md").read_text(),name+" missing empty-result warning")
        if name in ("paper-query","offline-query"):
            check(len(rows)==1 and rows[0]["id"]=="AH78783" and rows[0]["title"]=="Ensembl 99 EnsDb for Homo sapiens" and rows[0]["rdataclass"]=="EnsDb" and rows[0]["genome"]=="GRCh38",name+" metadata mismatch")
        cases[name].update(rows=len(rows),ordered_ids_sha256=hashlib.sha256(("\n".join(expected)).encode()).hexdigest(),original_equivalent=True)
    for mode in ("true","false"):
        name="fetch-offline" if mode=="true" else "fetch-online"
        dest=run(name,"fetch-original",["--id","AH78783","--offline",mode],0)
        keys={r["key"]:r["value"] for r in tsv(dest/"settings.tsv")}
        for k in ("organism_generic_package","organism_method_package"):check(keys[k]==ref[k],name+" "+k)
        check(keys["organism"]==ref["original_organism"] and keys["dispatched_class"]==ref["original_dispatch_class"],name+" dispatch")
        obj=dest/"resource.sqlite"
        check(digest(obj)==RESOURCE_SHA and str(obj.stat().st_size)==ref["resource_bytes"],name+" resource mismatch")
        cases[name].update(resource_sha256=RESOURCE_SHA,bytes=obj.stat().st_size,organism=keys["organism"],original_equivalent=True)
    run("missing-online-id","fetch-original",["--id","AH999999999"],2)
    run("missing-offline-id","fetch-original",["--id","AH999999999","--offline","true"],3)
    run("empty-offline-cache","query-original",["--offline","true"],3,{"--cache":str(out/"absent-cache")})
    run("invalid-snapshot","query-original",["--snapshot","2100-01-01"],2)
    run("version-mismatch","query-original",[],3,{"--version":"4.2.0" if args.version=="2.18.0" else "2.18.0"})
    check(digest(jar)==args.jar_sha256,"JAR changed")
    evidence={"status":"PASS","jar_sha256":args.jar_sha256,"version":args.version,"direct":ref,"cases":cases}
    (out/"qualification.json").write_text(json.dumps(evidence,indent=2)+"\n")
    print(args.version,len(cases),"original-vs-packaged cases PASS")

if __name__=="__main__":
    main()
