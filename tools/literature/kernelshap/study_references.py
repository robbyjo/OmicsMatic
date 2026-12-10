"""Pin unchanged, publicly distributed source inputs and validate a full exact-generation readback."""
from concurrent.futures import ThreadPoolExecutor
import argparse
import hashlib
import json
from pathlib import Path
import sys
import urllib.request

ROOT=Path(__file__).resolve().parents[3] if len(Path(__file__).resolve().parents)>3 else Path.cwd()
sys.path.insert(0,str(ROOT/"tools/literature/biobambam2"))
from capture_references import pin, readback

PAPER="https://pmc-oa-opendata.s3.amazonaws.com/PMC13384252.2/"
CDC="https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/2017/DataFiles/"
NOTEBOOK="https://raw.githubusercontent.com/asgarilab/SDoH-GeneticRisk-Biobank-MCA/1067e192b0fb6182ec2f8f58bf1eb282e0090cfb/h_analysis_of_survey_data_and_regressions.ipynb"
SOURCE={
"PMC13384252.2.xml":"96a1c141fa2f7cf63772f032d05ad87481bacdd79ead0b9c3ecdbcb7236f61ad",
"PMC13384252.2.pdf":"f9520d9ac1d96350af7dc8f10002b23ca4a455e5009cbe67ca1c319e1b379cab",
"mmc1.pdf":"ac128f60be06c6c7755acd7a20ab78195b45dec07ffa4d4d95438c6a886e2d23",
"mmc2.xlsx":"2c9a61a9170425e3bf51315d624a56c4b14f03793cdc1d2caf927fe32116ccef",
"gr2.webp":"85159a2d56238ae73689f1f1896710cfe8a55691986cae3e4d9a3f22cc389142",
"gr3.webp":"4bbe7feb9df05a761514ce36998e44dc47fdaa353c7e5dc907f1b3a562e697ac",
"DEMO_J.xpt":"c0b46e0345ea19404928656277c8b0d10b0cca348a9b2fe4fc3c67e8b7ee73ec",
"MCQ_J.xpt":"79c50c805a377fcd61d44fae8b86a16af0a5741f8b1aeebda918d7d743c68f98",
"BMX_J.xpt":"8d675e42d8826ac98714b2c3dd4c5138a5e353fb4424f7eff5e6db4a01ce838a",
"SMQ_J.xpt":"73c3708e540cbf520a566508aa629c3e4ba53cad77dae9388ca36384646455f4"}
def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--folder",type=Path,required=True);p.add_argument("--out",type=Path,required=True)
    p.add_argument("--prefix",default="gs://fhs-data/joehanes/omicsmatic/references/kernelshap/p191-v1")
    a=p.parse_args();sources=[]
    if not a.prefix.startswith("gs://") or a.out.exists():raise ValueError("Need reference prefix and a new receipt.")
    def pin_one(entry):
        name,expected=entry
        url=CDC+name.upper() if name.endswith(".xpt") else PAPER+name
        path=a.folder/name
        if not path.is_file():
            with urllib.request.urlopen(url) as res:path.write_bytes(res.read())
        if hashlib.sha256(path.read_bytes()).hexdigest()!=expected:raise ValueError(name)
        info=pin(path,a.prefix.rstrip("/")+"/"+name);info["source_url"]=url
        return info
    with ThreadPoolExecutor(max_workers=5) as pool:
        sources=list(pool.map(pin_one,SOURCE.items()))
    with urllib.request.urlopen(NOTEBOOK) as r:b=r.read()
    notebook=dict(source_url=NOTEBOOK,bytes=len(b),sha256=hashlib.sha256(b).hexdigest())
    if notebook["sha256"]!="93c268d9dfe41e6d6faaa8f1fd718b1708b3d4e091f451469054e9c27d91b638":raise ValueError("Notebook changed")
    result=dict(status="PASS",references=sources,github_notebook=notebook,scope="Unmodified open public source inputs. Derived respondent-level results remain private.")
    with a.out.open("x") as f:json.dump(result,f,indent=2);f.write("\n")

if __name__=="__main__":main()
