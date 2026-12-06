"""Check the original plotsr -R handling of the reconstructed grape chromosome 1 alignment."""
import argparse
import json
import os
from pathlib import Path
import re
import subprocess
import sys

import original_blocks


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("genomes",type=Path);p.add_argument("syri",type=Path);p.add_argument("out",type=Path)
    a=p.parse_args();out=a.out.absolute()
    opts=["--genomes",str(a.genomes.absolute()),"--sr",str(a.syri.absolute()),"-s","10000","-R"]
    out.mkdir();os.chdir(out);os.environ["MPLBACKEND"]="Agg"
    original_blocks.CASES["joined"]=opts
    original_blocks.capture("joined",out/"joined.json")
    captured=json.loads((out/"joined.json").read_text())
    executable=Path(sys.executable).absolute().with_name("plotsr")
    with (out/"direct.log").open("xb") as log:
        direct=subprocess.run([str(executable),*opts,"-b","agg","-o","direct.png"],stdout=log,stderr=subprocess.STDOUT)
    lines=(out/"direct.log").read_text().splitlines()
    msg=next((s for s in reversed(lines) if re.match(r"^(AttributeError|ValueError|IndexError):",s)),"")
    result={"direct_exit":direct.returncode,"upstream_error":msg,
            "selected_syntenic_blocks":sum(row[9]=="SYN" for row in captured["blocks"]),
            "emitted_figure":(out/"direct.png").is_file()}
    (out/"diagnostics.json").write_text(json.dumps(result,indent=2)+"\n")
