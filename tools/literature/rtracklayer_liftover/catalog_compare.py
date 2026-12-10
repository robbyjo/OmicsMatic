"""Replay the 1.26.0 vignette and compare native mappings, full S4 metadata and published losses."""
import argparse
import csv
import hashlib
from html.parser import HTMLParser
import json
from pathlib import Path
import re
import subprocess


class Preformatted(HTMLParser):
    def __init__(self):
        super().__init__()
        self.blocks = []
        self.current = None

    def handle_starttag(self, tag, attrs):
        if tag == "pre":
            self.current = []

    def handle_data(self, data):
        if self.current is not None:
            self.current.append(data)

    def handle_endtag(self, tag):
        if tag == "pre" and self.current is not None:
            self.blocks.append("".join(self.current))
            self.current = None


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream,"sha256").hexdigest()


def rows(path):
    with path.open(encoding="utf-8",newline="") as stream:
        return list(csv.DictReader(stream,delimiter="\t"))


def require(ok,message):
    if not ok:
        raise ValueError(message)


def qualify(jar, source, rscript, oracle, out):
    out.mkdir()
    direct, native, actual = (out / p for p in ("vignette","native","catalog"))
    direct.mkdir()
    chain=source/"inst/extdata/hg38ToHg19.over.chain"
    java=["java","-Xmx3g","-jar",str(jar),"liftover-r"]
    def run(label,cmd,exit_code=0):
        with (out/(label+".log")).open("xb") as log:
            result=subprocess.run(list(map(str,cmd)),stdout=log,stderr=subprocess.STDOUT)
        require(result.returncode==exit_code, label+" failed; inspect the recorded log")
    run("catalog",java+["catalog-original","--rscript",rscript,"--out",actual])
    run("vignette",[rscript,"--vanilla",oracle,source,direct,actual/"catalog-hg19.rds"])
    run("native",java+["ranges","--chain",chain,"--input",direct/"input.tsv","--out",native])
    expected=rows(direct/"expected.tsv")
    native_ranges=rows(native/"ranges.tsv")
    require(native_ranges==expected,"Native hit coordinates/order, strand or SNP labels differ")
    original=rows(actual/"ranges.tsv")
    require(len(original)==len(expected) and all(
            all(a[k]==b[k] for k in ("input_row","hit","chrom","start","end","strand"))
            and a["SNPS"]==b["snp"] for a,b in zip(original,expected)),"Packaged workflow coordinate mismatch")
    counts=rows(direct/"counts.tsv")
    require(rows(native/"counts.tsv")==counts,"Native input mapping multiplicities differ")
    a_counts=rows(actual/"counts.tsv")
    require([(a["input_row"],a["mappings"]) for a in a_counts]==
            [(b["input_row"],b["mappings"]) for b in counts],"Packaged input mapping multiplicities differ")
    require(rows(actual/"lost-snps.tsv")==rows(direct/"lost.tsv"),"Distinct lost SNP identifiers differ")
    parser=Preformatted()
    parser.feed((source/"inst/doc/liftov.html").read_text(encoding="utf-8"))
    printed,=[s for s in parser.blocks if '"rs757210"' in s and '"rs453755"' in s]
    ids=re.findall(r'"([^"]+)"',printed)
    require(ids==[r["SNPS"] for r in rows(actual/"lost-snps.tsv")],"Lost identifiers differ from the rendered vignette")
    published=[(int(n),int(k)) for s in parser.blocks for n,k in re.findall(r"gwasloc instance with (\d+) records and (\d+) attributes",s)]
    require(published==[(65795,37),(65757,37)] and len(counts)==65795 and len(expected)==65757 and len(ids)==32,
            "Counts differ from the evidence shipped with 1.26.0")
    s4,=rows(direct/"s4-check.tsv")
    require(s4["s4_identical"]==s4["all_metadata_identical"]=="TRUE" and s4["metadata_columns"]=="37" and
            s4["final_genome"]=="hg19","S4 object, metadata or genome label mismatch")
    # Exercise the optional user input on repeated rows and a known unmapped SNP.
    expr = ('suppressPackageStartupMessages(library(liftOver));data(cur,package="liftOver");'
            'z<-cur[c(1L,2L,1L,which(mcols(cur)$SNPS=="rs757210")[1L])];'
            'saveRDS(z,commandArgs(TRUE)[1]);genome(z)<-"hg19";saveRDS(z,commandArgs(TRUE)[2])')
    inp=out/"input.rds"
    wrong=out/"wrong-assembly.rds"
    run("small-input",[rscript,"--vanilla","-e",expr,inp,wrong])
    small=out/"custom-catalog"
    run("custom",java+["catalog-original","--rscript",rscript,"--catalog-rds",inp,"--out",small])
    require([r["mappings"] for r in rows(small/"counts.tsv")]==["1","1","1","0"],"Custom catalog multiplicity")
    require([r["SNPS"] for r in rows(small/"ranges.tsv")]==[a_counts[i]["SNPS"] for i in (0,1,0)],"Custom row order")
    bad=out/"wrong-result"
    run("wrong",java+["catalog-original","--rscript",rscript,"--catalog-rds",wrong,"--out",bad],2)
    require("GRCh38" in (bad/"WARNINGS.md").read_text() and not (bad/"catalog-hg19.rds").exists(),
            "Expected actionable assembly failure")
    result=dict(status="PASS",workflow_version="1.26.0",jar_sha256=digest(jar),
                source_tarball_sha256="c62150ea41127dbbe93df2b6ab0da9aad388198563ae523a1b048dcaeab3d4dd",
                snapshot_sha256=digest(source/"data/cur.rda"),chain_sha256=digest(chain),
                original_vignette_script_sha256=digest(source/"inst/doc/liftov.R"),comparison_script_sha256=digest(oracle),
                published_input_rows=len(counts),published_output_rows=len(expected),distinct_lost_identifiers=len(ids),
                published_lost_identifier_order_verified=True,all_source_and_native_coordinates_and_strands_identical=True,
                source_S4_and_metadata_identical=True,retained_metadata_columns=37,
                original_workflow_summary=rows(actual/"summary.tsv")[0],runtime_versions=rows(actual/"versions.tsv"),
                repeated_custom_rows_and_unmapped_verified=True,wrong_assembly_exit=2,
                results_sha256={p.name:digest(p) for p in [actual/"ranges.tsv",actual/"counts.tsv",actual/"lost-snps.tsv",
                                                          actual/"catalog-hg19.rds",native/"manifest.yaml"]})
    (out/"WORKFLOW-QUALIFICATION.json").write_text(json.dumps(result,indent=2)+"\n")
    print(result["published_input_rows"],result["published_output_rows"],result["distinct_lost_identifiers"])


if __name__ == "__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    for arg in ("jar","source","rscript","oracle","out"):
        parser.add_argument("--"+arg,type=Path,required=True)
    a=parser.parse_args()
    qualify(*(p.resolve() for p in (a.jar,a.source,a.rscript,a.oracle,a.out)))
