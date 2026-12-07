"""Export per-SNP expected heritability using the same original full-model likelihood fit."""
import argparse
import json
from pathlib import Path
from original_run import invoke


if __name__ == "__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--original",required=True,type=Path)
    ap.add_argument("--out",required=True,type=Path)
    a=ap.parse_args()
    commands=[json.loads(row) for row in (a.original/"commands.jsonl").read_text().splitlines()]
    cmd=next(x["argv"] for x in commands if x["stage"]=="full").copy()
    a.out.mkdir(parents=True,exist_ok=False)
    cmd[cmd.index("--out")+1]=str(a.out.resolve()/"model")
    cmd.append("--make-snps-file")
    invoke(cmd,a.out,"per-snp")
