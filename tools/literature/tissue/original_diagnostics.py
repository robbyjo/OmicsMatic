"""Exercise real input and configuration boundaries, preserved original errors, and missing prerequisites."""
import csv
from pathlib import Path
import subprocess
import sys
from original_qualify import argv,sha,save,read

def main(d,jar):
    q=d/("diagnostic-"+sha(jar)[:12]);q.mkdir()
    f=d/"tutorial-seeded/small";records={}
    def check_case(tag,replacements,code,snippet,trace=False):
        out=q/tag;cmd=argv(d,jar,"p009-small",out)
        for key,value in replacements.items():
            flag="--"+key
            if flag in cmd:
                i=cmd.index(flag)
                if value is None:del cmd[i:i+2]
                else:cmd[i+1]=str(value)
            elif value is not None:cmd+= [flag,str(value)]
        p=subprocess.run(cmd,capture_output=True,text=True);(q/(tag+".log")).write_text(p.stdout+p.stderr)
        assert p.returncode==code,(tag,p.returncode,p.stderr)
        notice=(out/"WARNINGS.md").read_text()
        assert snippet.lower() in notice.lower(),(tag,notice)
        assert (out/"upper.tsv").exists()==(code==0)
        if trace:assert (out/"caller.log").stat().st_size>0
        records[tag]=dict(exit_code=code,required_notice=snippet,private_log_retained=(out/"caller.log").is_file())
        return out
    check_case("missing-python",{"python":q/"absent-python"},3,"--python")
    check_case("missing-observations",{"observed":q/"absent.tsv"},3,"--observed")
    check_case("source-revision",{"source":Path.home()/".local/opt/omicsmatic/tissue/1.0.1"},3,"matching --source",True)
    check_case("graph-exclusive",{"graph":q/"links.tsv"},2,"exactly one")
    check_case("unknown-release",{"release":"old"},2,"p009 or 1.0.1")
    check_case("release-weight-pca",{"weight-n-pc":"3"},2,"with --release 1.0.1")
    matrix=read(f/"observed.tsv")
    with (q/"duplicate.tsv").open("w") as s:csv.writer(s,delimiter="\t",lineterminator="\n").writerows(matrix+[matrix[1]])
    check_case("duplicate-cell",{"observed":q/"duplicate.tsv"},2,"unique",True)
    (q/"absent-gene.txt").write_text("gene-without-measurement\n")
    check_case("unmeasured-calibration",{"calibration-genes":q/"absent-gene.txt"},2,"in both",True)
    (q/"graph.tsv").write_text("cell_id\tneighbor\tweight\n"+matrix[1][0]+"\t"+matrix[2][0]+"\t1\n")
    check_case("missing-self-edge",{"graph":q/"graph.tsv","coordinates":None},2,"self-edge",True)
    check_case("masked-condition",{"group1":"absent-category"},2,"two distinct conditions",True)
    check_case("invalid-alpha",{"alpha":1},2,"strictly between",True)
    bad=check_case("paper-15pcs-on-small-gene-panel",{"k":"4","k2":"1","n-pc":15,"n-pc2":15},2,"PCA dimensions",True)
    original=(bad/"caller.log").read_text();assert "n_components=15" in original and "min(n_samples, n_features)" in original
    records["paper-15pcs-on-small-gene-panel"]["upstream_pca_error_confirmed"]=True
    # Preserve a score configuration with zero calibration residuals: both source tails may be empty.
    predicted=read(f/"predicted.tsv");cal=(f/"calibration.txt").read_text().split()
    with (q/"equal.tsv").open("w") as s:csv.writer(s,delimiter="\t",lineterminator="\n").writerows(predicted)
    zero=check_case("empty-score-tails",{"observed":q/"equal.tsv","conditions":None,"group1":None,"group2":None,"n-imputations":None},0,"nonfinite")
    u=read(zero/"upper.tsv");l=read(zero/"lower.tsv")
    assert all(z=="NA" for t in [u,l] for row in t[1:] for z in row[1:])
    records["empty-score-tails"]["undefined_bounds_retained"]=2*(len(u)-1)*(len(u[0])-1)
    save(d/"ORIGINAL-DIAGNOSTICS.json",dict(status="PASS",jar_sha256=sha(jar),profiles=records))
if __name__=="__main__":main(Path(sys.argv[1]),Path(sys.argv[2]))
