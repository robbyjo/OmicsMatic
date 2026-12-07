"""Exercise only the original low-level LD token readers, using buffers sized above the input token count."""
import argparse
import json
import os
from pathlib import Path
import subprocess

CPP=r"""
#include <algorithm>
#include <iostream>
#include <string>
#include <vector>
void fileSize(std::string, int&);
void importData(std::string,double*);
int main(int argc,char** argv){
    if(argc!=2)return 2;
    const double missing=-99999;
    // The fixed control file has eight whitespace tokens at most.
    std::vector<double> values(32,missing);
    int count=0; fileSize(argv[1],count); importData(argv[1],values.data());
    std::cout<<count<<" ";
    std::cout<<std::count_if(values.begin(),values.end(),[&](double v){return v!=missing;});
    for (double v:values)if(v!=missing)std::cout<<" "<<v;
    std::cout<<"\n";
}
"""
def run(root):
    test=root/"reader-control";test.mkdir(exist_ok=True)
    (test/"probe.cpp").write_text(CPP)
    (test/"numeric.ld").write_text("1 0.2\n0.2 1\n")
    (test/"labelled.ld").write_text("rs1 rs2\nrs1 1 0.2\nrs2 0.2 1\n")
    gsl=Path(os.environ.get("GSL_ROOT",str(Path.home()/".local/opt/omicsmatic/dreamlet/gsl-ubuntu/usr")))
    lib=gsl/"lib/x86_64-linux-gnu";results={}
    for v in ("1.0","2.0","2.2"):
        src=next((root/"src"/v).glob("*/CAVIAR-C++"))
        exe=test/("reader-"+v)
        subprocess.run(["g++","-std=gnu++11",str(test/"probe.cpp"),str(src/"Util.cpp"),"-I"+str(gsl/"include"),"-L"+str(lib),
            "-Wl,--disable-new-dtags,-rpath,"+str(lib),"-lgsl","-lgslcblas","-o",str(exe)],check=True)
        rows={}
        for case in ("numeric","labelled"):
            output=subprocess.check_output([exe,test/(case+".ld")],text=True).split()
            n,k=map(int,output[:2]);vals=list(map(float,output[2:]))
            if len(vals)!=k:raise ValueError("Unexpected import count")
            rows[case]=dict(source_count=n,numeric_writes=k,values=vals,equals_expected=vals==[1,.2,.2,1])
        if not rows["numeric"]["equals_expected"] or rows["labelled"]["equals_expected"]:raise ValueError("Unexpected original import behavior")
        results[v]=rows
    return dict(status="PASS",test="Original fileSize and double LD reader on numeric and labelled two-variant inputs",results=results)
if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("--root",type=Path,required=True);p.add_argument("--out",type=Path,required=True)
    a=p.parse_args();a.out.write_text(json.dumps(run(a.root.resolve()),indent=2)+"\n")
