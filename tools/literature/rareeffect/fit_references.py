"""Stream existing generation-pinned public LDLR references and verify their complete checksums."""
import argparse, hashlib, json, subprocess
from pathlib import Path

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--previous",type=Path,required=True)
    parser.add_argument("--out",type=Path,required=True)
    opts=parser.parse_args()
    items=json.loads(opts.previous.read_bytes())["files"]
    selected={"expression.gz","samples.panel","LDLR.b37.1kg.vcf.gz","vep-full-ldlr.json"}
    result=[]
    for ref in items:
        if ref["name"] not in selected:continue
        h=hashlib.sha256();count=0
        with subprocess.Popen(["gcloud","storage","cat",ref["uri"]+"#"+str(ref["generation"])],stdout=subprocess.PIPE) as proc:
            for block in iter(lambda:proc.stdout.read(1024*1024),b""):
                count+=len(block);h.update(block)
            assert proc.wait()==0
        assert count==ref["bytes"] and h.hexdigest()==ref["sha256"],ref["name"]
        result.append(ref)
    assert {x["name"] for x in result}==selected
    opts.out.write_text(json.dumps(dict(status="PASS",files=result,total_bytes=sum(r["bytes"] for r in result),
                                        complete_generation_readbacks=len(result)),indent=2)+"\n")
if __name__=="__main__":main()
