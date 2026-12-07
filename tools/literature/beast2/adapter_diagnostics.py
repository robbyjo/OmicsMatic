#!/usr/bin/env python3
"""Check the final standalone BEAST 2 adapter diagnostics on the published primate XML."""
import argparse
import gzip
import hashlib
import json
from pathlib import Path
import subprocess
import xml.etree.ElementTree as ET


def digest(p):
    with p.open("rb") as f:
        return hashlib.file_digest(f,"sha256").hexdigest()

def compressed_primate(jar, xml, runtime, work):
    """Change only chain length in the historical XML, using the same biological model."""
    data = xml.read_bytes()
    old = b'chainLength="1000000"'
    if data.count(old) != 1:
        raise ValueError("Historical chain length did not match")
    short = data.replace(old, b'chainLength="2051"')
    raw = work / "Primates.xml"
    raw.write_bytes(short)
    compressed = work / "Primates.xml.gz"
    compressed.write_bytes(gzip.compress(short, mtime=0))
    direct = work / "compressed-direct"
    direct.mkdir()
    direct_state = direct / "run.state"
    command = ["java", "-cp", str(runtime), "beast.app.beastapp.BeastMain",
               "-java", "-seed", "128", "-threads", "1", "-prefix", str(direct) + "/",
               "-statefile", str(direct_state), str(raw)]
    with (direct / "runtime.log").open("w") as log:
        subprocess.run(command, cwd=direct, stdout=log, stderr=subprocess.STDOUT, check=True, timeout=120)
    packaged = work / "compressed-packaged"
    subprocess.run(["java", "-jar", str(jar), "beast2", "run-original", "--xml", str(compressed),
                    "--release", "2.6.7", "--beast-jar", str(runtime), "--threads", "1",
                    "--seed", "128", "--out", str(packaged)], check=True, timeout=120)
    assert json.loads((packaged / "analysis-status.json").read_text())["exit_code"] == 0
    def state_nodes(path):
        root = ET.parse(path).getroot()
        assert root.get("sample") == "2051"
        return {n.get("id"): n.text for n in root.findall("statenode")}
    nodes = state_nodes(direct_state)
    assert nodes and state_nodes(packaged / "run.state") == nodes
    counts = {}
    for name, lines, expected in [
        ("primate-mtDNA.log", lambda line: line.strip() and not line.startswith("#"), 11),
        ("primate-mtDNA.trees", lambda line: line.lower().startswith("tree state_"), 3),
    ]:
        observed = [s for s in (packaged / "logs" / name).read_text().splitlines() if lines(s)]
        referenced = [s for s in (direct / name).read_text().splitlines() if lines(s)]
        assert observed == referenced and len(observed) == expected + int(name.endswith(".log")), name
        counts[name] = expected
    return {"status":"PASS", "release":"2.6.7", "seed":128, "modified_chain_length":2051,
            "source_xml_sha256":digest(xml), "modified_xml_sha256":digest(raw),
            "gzip_source_sha256":digest(compressed), "checkpoint_state_nodes":len(nodes),
            "direct_and_packaged_state_nodes_exact":True, "all_scalar_and_tree_samples_exact":True,
            "logger_records":counts, "last_logged_state":2000, "final_checkpoint":2051}


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    for arg in ["jar","xml","incompatible-xml","beast-jar","work","output"]:
        ap.add_argument("--"+arg,type=Path,required=True)
    for arg in ["producer-sha256","xml-sha256"]:
        ap.add_argument("--"+arg,required=True)
    a=ap.parse_args()
    jar=a.jar.resolve(); xml=a.xml.resolve(); runtime=a.beast_jar.resolve(); w=a.work.resolve()
    assert digest(jar)==a.producer_sha256 and digest(xml)==a.xml_sha256
    incompatible=a.incompatible_xml.resolve()
    newer_hash="dd6d00290bc2e534cb49ff1f3b0671fc96848dccf35fb71b16aa60482f190961"
    assert digest(incompatible)==newer_hash
    assert digest(runtime)=="bd0973b2024a3f3ac4fb3f896900a732f1755b78b1212724360e0cac825f37ac"
    w.mkdir(exist_ok=False,parents=True)
    cases=[]
    model=ET.parse(xml)
    bad=w/'invalid.xml'; bad.write_text('<beast><run')
    logger=next(e for e in model.getroot().iter('logger') if e.get('fileName'))
    cannot_touch=w/'outside.log'; cannot_touch.write_text('preserve this marker\n')
    logger.set('fileName','../outside.log')
    invalid_path=w/'invalid-output.xml'; model.write(invalid_path,encoding='utf-8',xml_declaration=True)
    wrong=w/'wrong.jar'; wrong.write_text('Wrong release control; never executable.')
    def invoke(name,inp,rt,flags,expected,fragment,seed="128"):
        out=w/name
        cmd=['java','-jar',str(jar),'beast2','run-original','--xml',str(inp),'--release','2.6.7','--beast-jar',str(rt),
             '--seed',seed,'--threads','1',*flags,'--out',str(out)]
        r=subprocess.run(cmd,capture_output=True,text=True,timeout=60)
        if r.returncode!=expected: raise AssertionError((name,r.returncode,r.stderr[-600:]))
        status=json.loads((out/'analysis-status.json').read_text())
        warning=(out/'WARNINGS.md').read_text()
        assert status['exit_code']==expected and fragment.lower() in warning.lower(),(name,warning[:900])
        assert not (out/'logs').exists() and not (out/'run.state').exists()
        assert not list(out.glob('mcmc-*'))
        cases.append(dict(name=name,exit_code=expected,diagnostic_verified=True,scientific_outputs=0))
    invoke('missing-model',w/'not-present.xml',runtime,[],3,'Study XML')
    invoke('missing-runtime',xml,w/'absent.jar',[],3,'official BEAST')
    invoke('wrong-runtime',xml,wrong,[],3,'SHA-256')
    invoke('invalid-logger-path',invalid_path,runtime,[],2,'logger fileName')
    invoke('malformed-xml',bad,runtime,[],2,'FAIL2')
    invoke('invalid-seed',xml,runtime,[],2,'positive integer',seed='0')
    invoke('incompatible-original-release',incompatible,runtime,[],3,'class required')
    assert 'BEAST.base v2.7.4' in (w/'incompatible-original-release'/'runtime.log').read_text()
    invoke('timed-original',xml,runtime,['--timeout-seconds','1'],2,'exceeded')
    assert cannot_touch.read_text()=='preserve this marker\n'
    previous=w/'protected-output';previous.mkdir()
    marker=previous/'original.txt';marker.write_text('retain')
    r=subprocess.run(['java','-jar',str(jar),'beast2','run-original','--xml',str(xml),'--release','2.6.7','--out',str(previous)],capture_output=True,text=True)
    assert r.returncode==2 and list(previous.iterdir())==[marker] and marker.read_text()=='retain'
    cases.append(dict(name='protected-output',exit_code=2,diagnostic_verified=True,scientific_outputs=0))
    assert digest(xml)==a.xml_sha256 and digest(runtime)=="bd0973b2024a3f3ac4fb3f896900a732f1755b78b1212724360e0cac825f37ac"
    record=dict(status='PASS',producer_sha256=a.producer_sha256,original_core_2_6_7_sha256=digest(runtime),
        public_primate_xml_sha256=a.xml_sha256,cases=cases,
        incompatible_public_xml_sha256=newer_hash,incompatible_source_commit='5bd82fa6a0dae938934a52b031922a640972b3b0',
        incompatible_original_exit=1,required_package='BEAST.base v2.7.4',real_engine_timeout=True,original_inputs_unchanged=True,partial_scientific_outputs=0)
    record["compressed_primate_control"]=compressed_primate(jar, xml, runtime, w)
    a.output.write_text(json.dumps(record,indent=2)+'\n')

if __name__=='__main__':
    main()
