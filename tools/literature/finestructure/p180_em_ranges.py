"""Fit the 36 original diploid recipient EM trajectories with the same complete donor roster.

Six independent original processes divide only the recipient axis. Every fitted value is checked for
the original recipient, its source terminal update and its position in the complete ID table.
"""
import argparse
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import subprocess
from p180_chr22_em import read_em

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("root",type=Path);p.add_argument("chromosome",type=int);a=p.parse_args()
    chrom=a.chromosome;work=a.root.resolve()/"work";phase=work/f"phase{chrom}"
    out=work/f"em-ranges{chrom}";out.mkdir(exist_ok=False)
    cp=Path.home()/".local/opt/omicsmatic/chromopainterv2/8431f656/bin/ChromoPainterv2"
    ids=[r.split()[0] for r in (phase/"armenia.ids").read_text().splitlines()]
    assert len(ids)==36
    def fit(start):
        stop=start+5;suffix=out/str(start)
        command=[cp,"-g",phase/f"armenia-chr{chrom}.phase","-r",phase/f"armenia-chr{chrom}.recomb","-t",phase/"armenia.ids",
                 "-a",str(start),str(stop),"-i","10","-in","-iM","-s","0","-o",suffix]
        with (out/f"{start}.log").open("w") as f:subprocess.run(command,check=True,stdout=f,stderr=subprocess.STDOUT)
        result=out/f"{start}.EMprobs.out"
        read_em(result,ids[start-1:stop])
        return result.read_bytes()
    with ThreadPoolExecutor(max_workers=6) as pool:
        data=b"".join(pool.map(fit,range(1,37,6)))
    final=out/"direct.EMprobs.out"
    final.write_bytes(data)
    read_em(final,ids)
    old=(work/f"em{chrom}/direct.EMprobs.out")
    if old.exists():
        whole=old.read_bytes()
        if data[:len(whole)]!=whole:raise ValueError("An available whole-cohort trajectory differs")
    (out/"complete").write_text("36 recipients, 11 EM rows each, one full donor panel\n")

if __name__=="__main__":main()
