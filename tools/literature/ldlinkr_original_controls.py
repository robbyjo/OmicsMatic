"""Compare genuine LDlinkR calls to the published vignette and qualify packaged routes without contacting NIH."""
import argparse
import csv
import hashlib
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
import json
import os
from pathlib import Path
import re
import secrets
import shlex
import subprocess
import tarfile
import threading
from urllib.parse import parse_qs, urlsplit
from ldlinkr_original_setup import RELEASES


def digest(data):
    return hashlib.sha256(data).hexdigest()


def require(condition, message):
    if not condition:
        raise ValueError(message)


def example_data(archive):
    require(digest(archive.read_bytes()) == RELEASES["1.4.0"], "Vignette archive checksum mismatch")
    with tarfile.open(archive) as source:
        text = source.extractfile("LDlinkR/vignettes/LDlinkR.Rmd").read()
    lines = text.decode().splitlines()
    # Use the two numbered original printed tables in the immutable release.
    core = [line.split()[2:] for line in lines[610:616]]
    annotations = [line.split()[2:] for line in lines[617:623]]
    proxies = [a + b for a, b in zip(core, annotations)]
    require(len(proxies) == 6 and proxies[0][0] == "rs456" and all(len(x) == 10 for x in proxies), "Proxy example changed")
    var = [line.split(maxsplit=4)[2:] for line in lines[334:339]]
    haplotypes = [line.split()[2:] for line in lines[342:344]]
    marker_ids = [x[0] for x in var]
    require(marker_ids == ["rs660670","rs556780","rs355","rs356","rs542746"] and
            [x[-2:] for x in haplotypes] == [["183","0.9242"],["15","0.0758"]], "Haplotype example changed")
    proxy_columns = ["RS_Number","Coord","Alleles","MAF","Distance","Dprime","R2","Correlated_Alleles","RegulomeDB","Function"]
    proxy_wire = [proxy_columns] + [[s if s != "<NA>" else "NA" for s in row] for row in proxies]
    hap_wire = [["RS_Number","Position","Allele_Frequency"]] + var + [["#", "", ""], ["Haplotype","Count","Frequency"]]
    hap_wire.extend([["_".join(row[:5]),*row[5:]] for row in haplotypes])
    def tsv(rows):
        return "".join("\t".join(row)+"\n" for row in rows).encode()
    return ({"proxy":tsv(proxy_wire),"hap":tsv(hap_wire)}, {"proxy":proxy_wire,"hap":[marker_ids+["Count","Frequency"]]+haplotypes},
            digest(text))


class Loopback:
    def __init__(self, payload, marker):
        self.mode = "success"
        self.events = []
        self.marker = marker
        self.payload = payload
        state = self

        class Handler(BaseHTTPRequestHandler):
            def log_message(self, *args):
                pass  # The GET request target contains a private per-run fixture marker.

            def do_HEAD(self):
                self.handle_query("HEAD")

            def do_GET(self):
                self.handle_query("GET")

            def handle_query(self, method):
                request = urlsplit(self.path)
                name = request.path.rsplit("/",1)[-1]
                query = parse_qs(request.query,keep_blank_values=True)
                authorized = query.pop("token",[]) == [state.marker]
                state.events.append([method,name,query,authorized])
                code, body = 200, b""
                if request.path not in ("/LDlinkRest/ldproxy","/LDlinkRest/ldhap"):
                    code = 404
                elif state.mode == "preflight-down":
                    code = 503
                elif method == "GET":
                    if not authorized or state.mode == "denied":
                        code = 403
                    elif state.mode == "malformed":
                        body = b"message\nerror\n"
                    else:
                        key = "proxy" if name == "ldproxy" else "hap"
                        body = state.payload[key]
                        if state.mode == "echo-marker":
                            body = body.replace(b"rs456",state.marker.encode(),1)
                self.send_response(code)
                self.send_header("Content-Type","text/plain; charset=utf-8")
                self.send_header("Content-Length",str(len(body)))
                self.end_headers()
                if method == "GET": self.wfile.write(body)
        self.http = ThreadingHTTPServer(("127.0.0.1",0),Handler)
        self.thread = threading.Thread(target=self.http.serve_forever,daemon=True)
        self.thread.start()

    def close(self):
        self.http.shutdown()
        self.http.server_close()
        self.thread.join()


DIRECT = '''a <- commandArgs(TRUE)
.libPaths(c(a[3],.libPaths()))
stopifnot(as.character(packageVersion("LDlinkR")) == a[2])
opts <- list(pop=strsplit(a[4],",",fixed=TRUE)[[1]],token=Sys.getenv("LDLINK_TOKEN"),file=FALSE)
if (a[2] != "1.1.2") opts$genome_build <- a[5]
if (a[1] == "proxy") {
    opts$snp <- a[8]; opts$r2d <- a[6]
    if (a[2] == "1.4.0") opts$win_size <- as.integer(a[7])
    result <- do.call(LDlinkR::LDproxy,opts)
} else {
    opts$snps <- a[-seq_len(7)]
    result <- do.call(LDlinkR::LDhap,opts)
}
write.table(result,"result.tsv",sep="\\t",row.names=FALSE,na="NA",fileEncoding="UTF-8")
'''


def compare_example(path, expected):
    with path.open(encoding="utf8",newline="") as inp:
        table=list(csv.reader(inp,delimiter="\t"))
    require(len(table)==len(expected) and table[0]==expected[0], "Unexpected table dimensions/columns")
    for observed, reference in zip(table[1:],expected[1:]):
        require(len(observed)==len(reference),"Unexpected column count")
        for value, target in zip(observed,reference):
            try: same = float(value)==float(target)
            except ValueError: same = value==target or (value=="NA" and target=="<NA>")
            require(same,"Vignette cell disagreement")


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--stage",required=True,type=Path)
    p.add_argument("--out",required=True,type=Path)
    p.add_argument("--jar",type=Path)
    p.add_argument("--rscript",type=Path,default=Path("/usr/bin/Rscript"))
    args=p.parse_args()
    stage=args.stage.resolve()
    out=args.out.resolve()
    out.mkdir(parents=True,exist_ok=False)
    paths={v:stage/v/f"LDlinkR_{v}.tar.gz" for v in RELEASES}
    for version,path in paths.items():
        require(digest(path.read_bytes())==RELEASES[version],"Unverified CRAN release")
    payload,reference,source_hash=example_data(paths["1.4.0"])
    marker="local_"+secrets.token_hex(18)
    server=Loopback(payload,marker)
    router=Path(__file__).with_name("ldlinkr_offline_router.R").resolve()
    shim=out/"offline-Rscript"
    shim.write_text("#!/bin/sh\nexec "+shlex.quote(str(args.rscript))+" --vanilla "+shlex.quote(str(router))+' "$@"\n')
    shim.chmod(0o700)
    direct=out/"direct.R"
    direct.write_text(DIRECT)
    common=dict(os.environ,LDLINK_TOKEN=marker,LDLINKR_FIXTURE_PORT=str(server.http.server_port))
    receipt={"validation":"Offline unmodified R package; HTTPS destination rerouted at httr HEAD/GET to an isolated loopback fixture.",
             "production_requests":0,"live_service_status":"skipped: no user token supplied",
             "CRAN_archive_sha256":RELEASES,"vignette_sha256":source_hash,"published_results":
             {"proxy":{"query":"rs456","population":"YRI","rows":6,"published_full_row_count":2455},
              "hap":{"population":"CEU","variants":5,"haplotypes":2,"counts":[183,15],"frequencies":[0.9242,0.0758]}},
             "profiles":{},"status_controls":{}}
    jar=args.jar.resolve() if args.jar else None
    if jar: receipt["jar_sha256"]=digest(jar.read_bytes())
    def launch(command, cwd, env, expected):
        result=subprocess.run(command,cwd=cwd,env=env,capture_output=True,timeout=80)
        require(marker.encode() not in result.stdout+result.stderr,"Fixture marker leaked to process output")
        require(result.returncode==expected,"Unexpected exit status "+str(result.returncode)+" (expected "+str(expected)+")")
    def args_for(version,mode):
        ids=["rs456"] if mode=="proxy" else reference["hap"][0][:-2]
        return [mode,version,str(stage/version/"lib"),"YRI" if mode=="proxy" else "CEU","grch37","r2","500000",*ids]
    def packaged(v,mode,interpreter,dest,env,expected,*,pop=None,library=None,extra=()):
        pars=args_for(v,mode)
        variants=out/(mode+"-variants.txt")
        variants.write_text("\n".join(pars[7:])+"\n")
        cmd=["java","-jar",str(jar),"ldlinkr",mode+"-original","--input",str(variants),"--runtime-version",v,
             "--rscript",str(interpreter),"--r-library",library or pars[2],"--pop",pop or pars[3],"--out",str(dest),"--no-log","--no-config",*extra]
        launch(cmd,out,env,expected)
        require(all(marker.encode() not in f.read_bytes() for f in dest.rglob("*") if f.is_file()),"Private marker in output bundle")
        require((dest/"result.tsv").exists()==(expected==0),"Published invalid or missing table")
        if expected: require((dest/"WARNINGS.md").is_file(),"Missing remediation")
    try:
        for v in RELEASES:
            profile={}
            for mode in ("proxy","hap"):
                pars=args_for(v,mode)
                folder=out/(v+"-"+mode+"-direct");folder.mkdir()
                server.events.clear()
                launch([str(shim),"--vanilla",str(direct),*pars],folder,common,0)
                compare_example(folder/"result.tsv",reference[mode])
                result={"rows":len(reference[mode])-1,"published_columns":len(reference[mode][0]),
                        "direct_table_sha256":digest((folder/"result.tsv").read_bytes())}
                calls=list(server.events)
                if jar:
                    dest=out/(v+"-"+mode+"-adapter")
                    server.events.clear()
                    packaged(v,mode,shim,dest,common,0)
                    require((dest/"result.tsv").read_bytes()==(folder/"result.tsv").read_bytes(),"Direct/adapter output disagreement")
                    require(server.events==calls,"Direct/adapter HTTP arguments differ")
                require([x[0] for x in calls]==["HEAD","GET"] and not calls[0][3] and calls[1][3],"Unexpected request flow")
                q=calls[1][2]
                require(q.get("pop")==[pars[3]],"Wrong population")
                require(q.get("var" if mode=="proxy" else "snps")==["\n".join(pars[7:])],"Wrong submitted variants")
                require(q.get("genome_build")==([pars[4]] if v!="1.1.2" else None),"Wrong historical build")
                if mode=="proxy":
                    require(q.get("r2_d")==["r2"] and q.get("window")==(["500000"] if v=="1.4.0" else None),"Wrong proxy options")
                result["verified_get_parameters_except_credential"] = q
                profile[mode]=result
            receipt["profiles"][v]=profile
        if jar:
            server.events.clear()
            packaged("1.4.0","proxy",shim,out/"nondefault-options",common,0,pop="YRI,CEU",
                     extra=["--measure","d","--window","0","--genome-build","grch38"])
            q=server.events[-1][2]
            require(q["pop"]==["YRI+CEU"] and q["r2_d"]==["d"] and q["window"]==["0"] and
                    q["genome_build"]==["grch38"],"Nondefault package parameters disagree")
            receipt["transport_only_nondefault_options"]=q
            server.events.clear()
            packaged("1.3.0","hap",shim,out/"wrong-version",common,3,library=str(stage/"1.2.3/lib"))
            require(not server.events,"Wrong R package version bypassed preflight")
            receipt["status_controls"]["installed-version-mismatch"]=3
            for key,mode,expected in [("preflight-down","hap",3),("denied","proxy",3),("malformed","proxy",2),("echo-marker","proxy",2)]:
                server.mode=key
                packaged("1.4.0",mode,shim,out/key,common,expected)
                receipt["status_controls"][key]=expected
            clean=dict(common)
            clean.pop("LDLINK_TOKEN"); clean.pop("LDLINKR_FIXTURE_PORT")
            for mode in ("proxy","hap"):
                before=len(server.events)
                packaged("1.4.0",mode,args.rscript,out/("credential-absent-"+mode),clean,3)
                require(len(server.events)==before,"Missing token unexpectedly contacted fixture")
                receipt["status_controls"]["actual-Rscript-credential-absent-"+mode]=3
        (out/"receipt.json").write_text(json.dumps(receipt,indent=2)+"\n")
    finally:
        server.close()


if __name__=="__main__":
    main()
