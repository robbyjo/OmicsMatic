"""Prepare source test samples and a discriminating exon-overlap control."""
import argparse
from pathlib import Path

T_HEADER = "t_id chr strand start end t_name num_exons length gene_id gene_name cov FPKM".split()
E_HEADER = "e_id chr strand start end rcount ucount mrcount cov cov_sd mcov mcov_sd".split()
I_HEADER = "i_id chr strand start end rcount ucount mrcount".split()


def write(path, header, rows):
    with path.open("x") as f:
        for row in [header, *rows]:
            f.write("\t".join(map(str,row))+"\n")


def prepare(root, sample_root):
    root.mkdir()
    folders = sorted(p.resolve() for p in sample_root.glob("sample[0-9][0-9]") if p.is_dir())
    assert len(folders)==20
    write(root/"package.tsv",["sample","directory"],[[f.name,f] for f in reversed(folders)])
    names = ["library-B","library-A"]
    write(root/"overlap.tsv",["sample","directory"],[[name,name] for name in names])
    for idx,name in enumerate(names):
        dest=root/name
        dest.mkdir()
        tx = [[4,"chr1","+",1,40,"T4",2,999,"G","G",.3,2+idx],
              [21,"chr1","+",5,40,"T21",2,20,"G","G",1.7,3],
              [55,"chr1","-",1,10,"T55",1,10,"G","G",2.8,4],
              [116,"chr1",".",1,10,"T116",1,10,"G","G",0,9],
              [200,"chr2","+",100,120,"T200",1,21,"G2","G2",.02,"NA" if idx==0 else 0]]
        ex = [[51,"chr1","+",1,10],[73,"chr1","+",31,40],[80,"chr1","+",5,14],
              [99,"chr1","-",1,10],[2,"chr1","*",1,10],[125,"chr2","+",100,120]]
        ex=[row+[3+idx,2,2.75,.6,.02,.55,.011] for row in ex]
        intr=[[15,"chr1","+",11,30,3+idx,2,2.5],[17,"chr1","+",15,30,1,1,.5]]
        write(dest/"t_data.ctab",T_HEADER,tx if idx else tx[::-1])
        write(dest/"e_data.ctab",E_HEADER,ex if idx else ex[::-1])
        write(dest/"i_data.ctab",I_HEADER,intr if idx else intr[::-1])
        write(dest/"e2t.ctab",["e_id","t_id"],[[51,4],[73,4],[80,21],[73,21],[99,55],[2,116],[125,200]])
        write(dest/"i2t.ctab",["i_id","t_id"],[[15,4],[17,21]])


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--extdata",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    a=p.parse_args()
    prepare(a.out,a.extdata)
