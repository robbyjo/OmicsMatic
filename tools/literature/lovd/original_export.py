"""Reproduce the unmodified LOVD 3.0-30 gene download in a private socket-only fixture database."""
import argparse
from collections import Counter
import hashlib
import json
import os
from pathlib import Path
import re
import secrets
import subprocess
import tarfile
import time
from urllib.request import urlopen
from original_references import ARCHIVE, COMMIT, DATA, INPUTS, hash_stream


def restore_tools(target):
    target.mkdir()
    packages = json.loads(Path(__file__).with_name("original_packages.json").read_text())
    archives = target / "packages"
    archives.mkdir()
    for name, pin in packages.items():
        path = archives / (name + ".deb")
        with urlopen(pin["url"], timeout=90) as response:
            data = response.read()
        if hashlib.sha256(data).hexdigest() != pin["sha256"]:
            raise ValueError("Ubuntu package does not match the pinned checksum: " + name)
        path.write_bytes(data)
        subprocess.run(["dpkg-deb", "-x", path, target], check=True)


# Supply the request variables normally set by the web server. The installed original PHP
# entry points perform their own source routing, access checks, SQL selection and export.
REQUEST = """<?php
$j=json_decode(stream_get_contents(STDIN),true);
$script=$j['root'].'/'.$j['script'];
$_SERVER=array_merge($_SERVER,['SCRIPT_NAME'=>'/'.$j['script'],'SCRIPT_FILENAME'=>$script,
 'PHP_SELF'=>'/'.$j['script'],'HTTP_HOST'=>'localhost','SERVER_NAME'=>'localhost','SERVER_PORT'=>80,
 'SERVER_PROTOCOL'=>'HTTP/1.1','REQUEST_URI'=>$j['uri'],'QUERY_STRING'=>parse_url($j['uri'],PHP_URL_QUERY)??'',
 'REQUEST_METHOD'=>isset($j['post'])?'POST':'GET','REMOTE_ADDR'=>'127.0.0.1','SERVER_ADMIN'=>'fixture@localhost',
 'DOCUMENT_ROOT'=>$j['root'],'HTTP_USER_AGENT'=>'OmicsMatic local qualification']);
parse_str($_SERVER['QUERY_STRING'],$_GET);$_POST=$j['post']??[];$_REQUEST=array_merge($_GET,$_POST);
chdir(dirname($script));require $script;
"""


def verify(path, digest):
    with path.open("rb") as stream:
        if hash_stream(stream)[1] != digest:
            raise ValueError("Unexpected input checksum: " + path.name)


def seed(sql, observations):
    # The source provides only a gene symbol and protein substitution. The transcript
    # foreign key is a local container. Unknown required transcript bounds are zero.
    rows = [line.split("\t") for line in observations.read_text().splitlines()]
    if Counter(g for g, _ in rows) != {"BRCA1": 403, "BRCA2": 400}:
        raise ValueError("Wrong published human observation totals")
    if any(not re.fullmatch("[A-Z][0-9]+[A-Z*]", protein) for gene, protein in rows):
        raise ValueError("Unexpected published protein token")
    commands = ["INSERT INTO lovd_config (system_title,send_stats,include_in_listing) VALUES ('Research export fixture',0,0)"]
    for idx, (g, hgnc, chrom) in enumerate([("BRCA1", 1100, "17"), ("BRCA2", 1101, "13")], 1):
        commands += [
            f"INSERT INTO lovd_genes (id,name,chromosome,id_hgnc,allow_download,created_date) VALUES ('{g}','{g}','{chrom}',{hgnc},1,NOW())",
            "INSERT INTO lovd_transcripts (id,geneid,name,id_ncbi,position_c_mrna_start,position_c_mrna_end,position_c_cds_end,position_g_mrna_start,position_g_mrna_end,created_date) "
            + f"VALUES ({idx},'{g}','Unspecified in published dataset','UNSPECIFIED-{g}',0,0,0,0,0,NOW())"]
    genomes = []
    transcripts = []
    for idx, (gene, protein) in enumerate(rows, 1):
        genomes.append(f"({idx},9,NOW())")
        transcripts.append(f"({idx},{1 if gene=='BRCA1' else 2},'{protein}')")
    commands += ["INSERT INTO lovd_variants (id,statusid,created_date) VALUES "+",".join(genomes),
                 "INSERT INTO lovd_variants_on_transcripts (id,transcriptid,`VariantOnTranscript/Protein`) VALUES "+",".join(transcripts),
                 "INSERT INTO lovd_variants (id,statusid,created_date) VALUES (9000,4,NOW())",
                 "INSERT INTO lovd_variants_on_transcripts (id,transcriptid,`VariantOnTranscript/Protein`) VALUES (9000,1,'fixture-only-hidden')"]
    sql(";\n".join(commands)+";", True)


def run(a):
    work = a.work.resolve()
    work.mkdir(mode=0o700)
    root = a.ubuntu_root
    if root is None:
        root = work / "toolchain"
        restore_tools(root)
    root = root.resolve()
    db = work / "db"
    db.mkdir(mode=0o700)
    sock = db / "mysql.sock"
    if len(os.fsencode(sock)) > 100:
        raise ValueError("Use a shorter private --work path for the Unix socket")
    archive = a.refs / ARCHIVE
    observations = a.refs / DATA
    for path in (archive, observations):
        verify(path, INPUTS[path.name][0])
    with tarfile.open(archive) as tar:
        tar.extractall(work, filter="data")
    source = work / ("LOVD3-"+COMMIT) / "src"
    env = dict(os.environ, LD_LIBRARY_PATH=str(root/"usr/lib/x86_64-linux-gnu"), LANG="C")
    php = root / "usr/bin/php8.3"
    client = root / "usr/bin/mariadb"
    server = root / "usr/sbin/mariadbd"
    args = ["--no-defaults", "--basedir="+str(root/"usr"), "--datadir="+str(db/"data")]
    def sql(statement, installed=False):
        cmd = [client, "--no-defaults", "--socket="+str(sock)]
        if installed:
            cmd.append("lovd_control")
        return subprocess.run(cmd, input=statement, env=env, capture_output=True, text=True, check=True).stdout
    session = work / "request.php"
    session.write_text(REQUEST)
    ini = work / "php.ini"
    ini.write_text("\n".join(["extension_dir="+str(root/"usr/lib/php/20230831"),
        *["extension="+x for x in ("ctype","pdo","mysqlnd","pdo_mysql","iconv","mbstring","xml","simplexml")],
        "pdo_mysql.default_socket="+str(sock),"date.timezone=UTC","allow_url_fopen=0","session.save_path="+str(db),
        "display_errors=0","log_errors=1","error_reporting=22519"]))
    def request(script, uri, post=None):
        job = {"root": str(source), "script":script, "uri":uri}
        if post is not None:
            job["post"] = post
        proc = subprocess.run([php,"-c",ini,session],input=json.dumps(job).encode(),env=env,capture_output=True,check=True,timeout=90)
        if proc.stderr:
            raise ValueError("Original PHP emitted a diagnostic: "+proc.stderr.decode(errors="replace")[:400])
        return proc.stdout
    subprocess.run([root/"usr/bin/mariadb-install-db", *args,"--auth-root-authentication-method=socket",
                    "--auth-root-socket-user="+os.environ["USER"],"--skip-test-db"],env=env,check=True,capture_output=True)
    with (db/"server.log").open("wb") as log:
        child = subprocess.Popen([server,*args,"--socket="+str(sock),"--pid-file="+str(db/"mysql.pid"),
            "--skip-networking","--innodb-buffer-pool-size=64M","--max-connections=8","--lc-messages-dir="+str(root/"usr/share/mysql")],
            env=env,stdout=log,stderr=subprocess.STDOUT)
        try:
            for _ in range(150):
                if sock.exists() or child.poll() is not None:
                    break
                time.sleep(0.1)
            if child.poll() is not None or not sock.exists():
                raise RuntimeError("Local fixture server did not start; consult db/server.log")
            pw=secrets.token_hex(20)
            sql("CREATE DATABASE lovd_control; CREATE USER 'lovd_fixture'@'localhost' IDENTIFIED BY '"+pw+"'; GRANT ALL ON lovd_control.* TO 'lovd_fixture'@'localhost';")
            conf = (source/"config.ini.php-lovd").read_text()
            conf = conf.replace("username = ","username = lovd_fixture").replace("password = ","password = "+pw).replace("database = ","database = lovd_control")
            (source/"config.ini.php").write_text(conf)
            (source/"config.ini.php").chmod(0o600)
            post={"name":"Test operator","institute":"Software qualification","department":"","telephone":"","address":"","city":"",
                  "countryid":"NL","email":"fixture@example.invalid","username":"qualification","password":secrets.token_hex(24),"allowed_ip":"127.0.0.1"}
            if b"Installation of data tables complete!" not in request("install/index.php","/install/?step=2",post):
                raise ValueError("Stock LOVD installer did not finish")
            schema_tables=int(sql("SELECT COUNT(*) AS n FROM information_schema.tables WHERE table_schema=DATABASE();", True).splitlines()[-1])
            if schema_tables != 32:
                raise ValueError("Original install did not create the expected schema")
            seed(sql, observations)
            a.out.mkdir(mode=0o700)
            for gene in ("BRCA1","BRCA2"):
                data = request("download.php","/download/all/gene/"+gene)
                if not data.startswith(b"### LOVD-version 3000-300 ") or b"fixture-only-hidden" in data:
                    raise ValueError("Release header or public filtering failure")
                (a.out/(gene+".txt")).write_bytes(data)
            sql("UPDATE lovd_genes SET allow_download=0 WHERE id='BRCA1';", True)
            refused = request("download.php","/download/all/gene/BRCA1")
            if b"not public and you don't have permission" not in refused or b"{{id}}" in refused:
                raise ValueError("Public gene download unexpectedly allowed")
            (a.out/"permission-denied.txt").write_bytes(refused)
            full = request("download.php","/download/all")
            if b"you need at least Manager clearance" not in full or b"{{id}}" in full:
                raise ValueError("Unauthenticated complete database download unexpectedly allowed")
            (a.out/"manager-required.txt").write_bytes(full)
        finally:
            if child.poll() is None:
                child.terminate()
            child.wait(timeout=60)
    versions={"php":subprocess.check_output([php,"-n","--version"],text=True).splitlines()[0],
              "mariadb":subprocess.check_output([server,"--version"],env=env,text=True).strip().split("Ver ")[-1],
              "schema_tables":schema_tables, "source":"3.0-30", "outbound_url_streams":False, "tcp_listeners":0}
    (a.out/"software.json").write_text(json.dumps(versions,indent=2)+"\n")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--refs",type=Path,required=True)
    p.add_argument("--work",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--ubuntu-root",type=Path)
    run(p.parse_args())
