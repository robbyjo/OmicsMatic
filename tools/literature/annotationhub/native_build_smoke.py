"""Smoke-test SQLite driver loading through the installed JAR in a fresh JVM per call."""
import argparse
import csv
import hashlib
import json
import os
from pathlib import Path
import sqlite3
import subprocess


def read(path):
    with path.open(newline="",encoding="utf-8") as stream:
        return list(csv.DictReader(stream,delimiter="\t"))


def smoke(jar, work, java):
    work.mkdir()
    src=work/"catalog.sqlite3"
    with sqlite3.connect(src) as con:
        con.executescript("""
            CREATE TABLE resources(id INTEGER PRIMARY KEY,ah_id,title,dataprovider,species,taxonomyid,
                genome,description,coordinate_1_based,maintainer,rdatadateadded,preparerclass,rdatadateremoved);
            CREATE TABLE timestamp(timestamp);
            INSERT INTO timestamp VALUES ('2019-10-30');
            CREATE TABLE biocversions(resource_id,biocversion);
            CREATE TABLE rdatapaths(resource_id,rdataclass,rdatapath);
            CREATE TABLE tags(resource_id,tag);
            CREATE TABLE input_sources(resource_id,sourceurl,sourcetype);
            INSERT INTO resources(id,ah_id,title,species,genome,rdatadateadded)
                VALUES (1,'AHfixture','Ensembl lookup','Homo sapiens','GRCh38','2019-10-29');
            INSERT INTO biocversions VALUES (1,'3.10');
            INSERT INTO rdatapaths VALUES (1,'EnsDb','example.sqlite');
        """)
    db=work/"ensdb.sqlite"
    with sqlite3.connect(db) as con:
        con.executescript("""
            CREATE TABLE metadata(name,value);
            INSERT INTO metadata VALUES ('Db type','EnsDb'),('Organism','Homo sapiens'),('taxonomy_id','9606');
            CREATE TABLE tx(tx_id,tx_id_version,gene_id,tx_seq_start);
            INSERT INTO tx VALUES ('T2','T2.1','G2',5),('T1','T1.7','G1',3);
        """)
    env=os.environ.copy()
    # Require the executable itself to load the JDBC driver.
    for key in ("JAVA_TOOL_OPTIONS","JDK_JAVA_OPTIONS","_JAVA_OPTIONS"):
        env.pop(key,None)
    for op,flags in (("query",["--catalog",src]),("tx2gene",["--ensdb",db])):
        subprocess.run([str(java),"-jar",str(jar),"annotationhub",op,*map(str,flags),"--out",str(work/op)],
                       env=env,check=True)
    assert [r["id"] for r in read(work/"query/resources.tsv")]==["AHfixture"]
    assert read(work/"tx2gene/tx2gene.tsv")==[{"transcript":"T1.7","gene":"G1"},{"transcript":"T2.1","gene":"G2"}]
    with jar.open("rb") as f:
        digest=hashlib.file_digest(f,"sha256").hexdigest()
    result={"status":"PASS","jar_sha256":digest,"catalog_rows":1,"mapped_rows":2,"forced_driver":False}
    (work/"smoke.json").write_text(json.dumps(result,indent=2)+"\n")


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    for key in ("jar","out"):
        parser.add_argument("--"+key,type=Path,required=True)
    parser.add_argument("--java",default="java")
    a=parser.parse_args()
    smoke(a.jar.resolve(),a.out.resolve(),a.java)
