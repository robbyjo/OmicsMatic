"""Compare two THORIN profiles on deterministic synthetic phased genotypes.

Supply https://github.com/RJHFMSTR/THORIN at REV with unmodified source bytes.
The verifier requires no participant data.
"""
import argparse
import collections
import csv
import hashlib
import json
import math
import os
from pathlib import Path
import random
import shutil
import struct
import subprocess
import tempfile

REV="b726e12994eff9d61c23be2dc68dcce1e85ee914"
HASHES={
    "containers/haplotype_set.cpp": "bfd08be15f031aa5df1a8d970466a2db55f62406107cd47e6cde8ce6b6fb894e",
    "containers/haplotype_set.h": "62cca2cbb2c77593293dab021d010fdb5b9604125c8003ecc5868e91603beba3",
    "containers/variant_map.cpp": "22f688c37417d2ac3b1bc28e8a2e3e3efeaf507465e39ccfc7117207e93572c5",
    "containers/variant_map.h": "8a6b88534150caffa51cd7223314ac328ec394af0a30e2e7fdd5d21928055ccd",
    "io/gmap_reader.cpp": "0c6a86c087d86fff081b072903a17afd55a84ac9ac7283fe9ab4b833590d46ed",
    "io/gmap_reader.h": "665c904ebcc1f3a0611dbc85f4eb887b50865c8df59f29845ec45e006b8e3619",
    "models/haploid_hmm.cpp": "880a02fa4967bdc0d8f412371ee39911016d0fa11e1f582aa1311daf7b181d65",
    "models/haploid_hmm.h": "3363680cd0e81f8c9c9004c1670efc3a5861516fecbb0782b23f78fcec793066",
    "objects/hmm_parameters.cpp": "c527952bf381a98dec870cc9429585148ea04ab39043453800f3a0661ddf3660",
    "objects/hmm_parameters.h": "44da9a0a2895391a9d8f0f41d8e9bfc2234d019d1eb4fe1cabe78e613b73dd44"
}

# Bind original numerical methods in a single translation unit. Stub logging
# and file streams. Capture HTS genotype buffers without BCF serialization.
SUPPORT=r"""
#pragma once
#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>
using namespace std;
using input_file=ifstream;
using output_file=ofstream;
struct Messages {
    void bullet(string) {}
    void title(string) {}
    void error(string s){throw runtime_error(s);}
} vrb;
struct Clock {
    void clock() {}
    double rel_time(){return 0;}
} tac;
struct Strings {
    template<typename T> string str(T v,int digits=8){return to_string(v);}
    int split(const string &s,vector<string> &dst,string sep=" \t") {
        dst.clear();
        for(size_t i=s.find_first_not_of(sep);i!=string::npos;) {
            size_t j=s.find_first_of(sep,i);
            dst.push_back(s.substr(i,j-i));
            i=s.find_first_not_of(sep,j);
        }
        return (int)dst.size();
    }
} stb;
struct bitmatrix {
    vector<string> rows;
    bool get(int pos,int col) {return rows.at(pos).at(col)=='1';}
};
struct variant {
    string chr="20",ref="A",alt="G",id=".";
    int bp;
    double cm=-1;
};
using htsFile=ofstream;
struct bcf_hdr_t {vector<string> ids;};
struct bcf1_t {int rid,pos;vector<int> gt;};
htsFile* hts_open(const char* name,const char*){return new htsFile(name);}
bcf_hdr_t* bcf_hdr_init(const char*){return new bcf_hdr_t();}
void bcf_hdr_append(bcf_hdr_t*,const char*){}
void bcf_hdr_add_sample(bcf_hdr_t* h,const char* s){if(s) h->ids.push_back(s);}
int bcf_hdr_write(htsFile*,bcf_hdr_t*){return 0;}
bcf1_t* bcf_init(){return new bcf1_t();}
int bcf_hdr_name2id(bcf_hdr_t*,const char*){return 0;}
void bcf_update_id(bcf_hdr_t*,bcf1_t*,const char*){}
void bcf_update_alleles_str(bcf_hdr_t*,bcf1_t*,const char*){}
int bcf_gt_phased(int v){return ((v+1)<<1)|1;}
int bcf_gt_allele(int v){return (v>>1)-1;}
void bcf_update_genotypes(bcf_hdr_t* h,bcf1_t* rec,int* data,size_t n) {
    assert(n==h->ids.size()*2);
    rec->gt.assign(data,data+n);
}
int bcf_write(htsFile* f,bcf_hdr_t* h,bcf1_t* rec) {
    for(size_t i=0;i<h->ids.size();i++) {
        int a=rec->gt.at(2*i),b=rec->gt.at(2*i+1);
        *f<<h->ids[i]<<'\t'<<(rec->pos+1)<<'\t'<<bcf_gt_allele(a)
          <<((b&1)?'|':'/')<<bcf_gt_allele(b)<<'\n';
    }
    return 0;
}
void bcf_hdr_destroy(bcf_hdr_t* h){delete h;}
void bcf_close(htsFile* h){delete h;}
void bcf_destroy(bcf1_t* rec){delete rec;}
"""

DRIVER=r"""
#include "io/gmap_reader.cpp"
#include "containers/variant_map.cpp"
#include "containers/haplotype_set.cpp"
#include "objects/hmm_parameters.cpp"
#include "models/haploid_hmm.cpp"

int main(){
    ifstream in("matrix.txt");
    variant_map v;
    haplotype_set h;
    int n;
    in>>n>>h.n_hap;
    for(int i=0;i<n;i++){
        string id; in>>id;
        h.IDs.push_back(id);
        h.IDs_map[id]=i;
    }
    string row;
    int bp;
    while(in>>bp>>row){
        assert(row.size()==h.n_hap);
        variant *marker=new variant();
        marker->bp=bp;
        v.push(marker);
        h.H_opt_var.rows.push_back(row);
    }
    h.n_site=v.size();
    assert(h.n_site>1);
    h.readGrouping("groups.txt");
    gmap_reader gm;
    gm.readGeneticMapFile("map.txt");
    v.setGeneticMap(gm);
    hmm_parameters params;
    params.initialise(v,15000,h.n_hap);
    ofstream p("posterior.txt");
    p<<setprecision(9);
    for(int s=0;s<(int)h.targetIDXs.size();s++){
        auto names=h.groupIDs[s];
        names.push_back("HOLE");
        for(int k=0;k<2;k++){
            haploid_hmm hmm(s,k,h,params);
            hmm.forward();
            hmm.backward();
            auto& prob=h.copyingProbabilities.at(2*s+k);
            for(int j=0;j<v.size();j++)for(size_t g=0;g<names.size();g++){
                p<<h.IDs.at(h.targetIDXs.at(s))<<'\t'<<v.vec_pos.at(j)->bp<<'\t'<<k<<'\t'
                 <<names[g]<<'\t'<<prob.at(j*names.size()+g)<<'\n';
            }
        }
    }
    p.close();
    h.computeIbdProbabilities("segments.txt",v,0.0f);
    h.writeParentPhasedBcf("pipeline.txt",v);
    // Original code uses >= with a float length. Successor of 3 encodes >3.
    h.computeIbdProbabilities("paper-segments.txt",v,nextafterf(3.0f,4.0f));
    h.writeParentPhasedBcf("paper.txt",v);
}
"""


def sha(file):
    with file.open("rb") as f:
        return hashlib.file_digest(f,"sha256").hexdigest()


def run(args,folder,expected=0):
    r=subprocess.run(args,cwd=folder,timeout=240,capture_output=True)
    if r.returncode!=expected:
        raise RuntimeError((r.returncode,(r.stdout+r.stderr)[-3000:]))
    if expected:
        assert ("SKIP3" if expected==3 else "FAIL2") in r.stderr.decode(errors="replace")


def build(src,folder):
    for key,h in HASHES.items():
        origin=src/"src"/key
        target=folder/key
        assert sha(origin)==h,origin
        target.parent.mkdir(parents=True,exist_ok=True)
        if key=="containers/haplotype_set.cpp":
            # Keep grouping, IBD classification and parental GT writing.
            # Omit unused dosage writers (including a variable-length array).
            source=origin.read_bytes()
            left=source.index(b"void haplotype_set::writeCopyingProbabilities(")
            right=source.index(b"void haplotype_set::computeIbdProbabilities(string")
            target.write_bytes(source[:left]+source[right:])
        else:
            shutil.copyfile(origin,target)
    (folder/"utils").mkdir(exist_ok=True)
    (folder/"utils/otools.h").write_text(SUPPORT,encoding="utf8")
    for key in ["objects/variant.h","containers/bitmatrix.h"]:
        (folder/key).write_text('#include "utils/otools.h"\n',encoding="utf8")
    (folder/"compare.cpp").write_text(DRIVER,encoding="utf8")
    if os.name=="nt":
        compiler="cl /nologo /EHsc /O2 /fp:strict /std:c++17 /permissive- /I. compare.cpp"
        if shutil.which("cl"):
            run(compiler.split(),folder)
        else:
            vc=Path("C:/Program Files/Microsoft Visual Studio/18/Insiders/VC/Auxiliary/Build/vcvars64.bat")
            if not vc.is_file():
                raise RuntimeError("Open a Visual Studio x64 Native Tools prompt and rerun")
            (folder/"compile.cmd").write_text('@call "'+str(vc)+'" || exit /b 1\n'+compiler+'\n',encoding="ascii")
            run(["cmd.exe","/d","/c","compile.cmd"],folder)
        return folder/"compare.exe"
    run(["c++","-std=c++17","-I.","-ffp-contract=off","-O2","compare.cpp","-o","compare"],folder)
    return folder/"compare"

FAMILY=["A","B","D","Both","First","Second"]
TARGETS=["Both","First","Second"]
SITES=1801


def fixture(folder):
    # Both groups, G1 only and G2 only. Source haplotypes are columns
    # 0..5, targets 6..11 and unrelated haplotypes 12 onward.
    (folder/"groups.txt").write_text("Both G1=A;B G2=D\nFirst G1=B\nSecond G2=D\n")
    panel=["BG"+str(i+1) for i in range(26)]
    rng=random.Random(571234)
    records=[]
    with (folder/"matrix.txt").open("w") as matrix,(folder/"map.txt").open("w") as gm:
        matrix.write(f"{len(FAMILY)} {2*(len(FAMILY)+len(panel))}\n"+" ".join(FAMILY)+"\n")
        gm.write("position rate cM\n")
        for j in range(SITES):
            pos=1000000+5000*j
            if j%10==0:
                gm.write(f"{pos} 1 {1+3*min(j,700)/700+max(0,j-700)/200:.6f}\n")
            alleles=[str(rng.randrange(2)) for i in range(2*(len(FAMILY)+len(panel)))]
            if len(set(alleles[:6]))==1:
                alleles[3]=str(1-int(alleles[3]))
            a,b=((0,5) if j<700 else (4,2) if j<860 else (12,15) if j<1040 else
                 (0,3) if j<1240 else (4,5) if j<1450 else (5,2))
            c,d=((2,18) if j<950 else (16,3) if j<1200 else (20,21) if j<1530 else (2,3))
            e,f=((12,4) if j<150 else (5,13) if j<965 else (4,5) if j<1350 else (18,25))
            alleles[6:12]=[alleles[x] for x in (a,b,c,d,e,f)]
            matrix.write(str(pos)+" "+"".join(alleles)+"\n")
            records.append((pos,[x+"|"+y for x,y in zip(alleles[::2],alleles[1::2])]))
    for filename,names,offset in [("family.vcf",FAMILY,0),("background.vcf",panel,len(FAMILY))]:
        with (folder/filename).open("w") as f:
            f.write('##fileformat=VCFv4.2\n##contig=<ID=20,length=70000000>\n')
            f.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n')
            f.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t"+"\t".join(names)+"\n")
            for pos,gt in records:
                f.write(f"20\t{pos}\tv{pos}\tA\tG\t.\tPASS\t.\tGT\t"+"\t".join(gt[offset:offset+len(names)])+"\n")


def read_table(path):
    with path.open(encoding="utf8",newline="") as f:
        return list(csv.DictReader(f,delimiter="\t"))


def check_labels(path):
    rows=read_table(path)
    assert set(r["Prob"] for r in rows)==set("ABCD")
    assert {r["UPD"] for r in rows}=={"G1","G2","G","U"}
    return rows


def check(folder,profile):
    directory=folder/profile
    # Compare unrounded probabilities by key. Decimal formatting in the
    # release writer would otherwise round the posterior to two places.
    reference={}
    with (folder/"posterior.txt").open() as f:
        for line in f:
            target,pos,hap,group,value=line.split()
            key=target,pos,hap,group
            assert key not in reference
            reference[key]=float(value)
    expected_count=2*(3+2+2)*SITES
    assert len(reference)==expected_count
    matched=0
    largest=0.0
    bitwise=0
    for row in read_table(directory/"probabilities.tsv"):
        key=tuple(row[c] for c in ["target","position","haplotype","group"])
        expected=reference.pop(key)
        actual=float(row["probability"])
        diff=abs(expected-actual)
        assert diff<1e-6,(key,expected,actual)
        largest=max(largest,diff)
        bitwise+=int(struct.pack("f",actual)==struct.pack("f",expected))
        matched+=1
    assert not reference and matched==expected_count
    ref_segments=check_labels(folder/"segments.txt")
    java_segments=check_labels(directory/"segments.tsv")
    assert len(java_segments)==len(ref_segments)
    for original,actual in zip(ref_segments,java_segments):
        for key in ("CHR","start","end","Prob","target","UPD"):
            assert original[key]==actual[key],(original,actual)
        assert float(original["length_CM"])==float(format(float(actual["length_CM"]),".6g")),(original,actual)
    groups=collections.Counter(row["Prob"] for row in ref_segments)
    genotypes={}
    with (folder/(profile+".txt")).open() as f:
        for line in f:
            target,pos,gt=line.split()
            assert (target,pos) not in genotypes
            genotypes[target,pos]=gt
    assert len(genotypes)==SITES*len(TARGETS)
    samples=None
    phased=0
    calls=0
    with (directory/"scaffold.vcf").open() as f:
        for line in f:
            if line.startswith("##"):
                continue
            fields=line.rstrip("\n").split("\t")
            if line.startswith("#CHROM"):
                samples=fields[9:]
                assert samples==TARGETS
                continue
            assert fields[0]=="20" and fields[3:5]==["A","G"] and fields[8]=="GT"
            assert samples and len(fields)==9+len(samples)
            for target,gt in zip(samples,fields[9:]):
                assert gt==genotypes.pop((target,fields[1])),(target,fields[1],gt)
                calls+=1
                phased+=int("|" in gt)
    assert not genotypes
    # Pipeline sample list uses the printed C++ length and >= 3.
    # The paper profile applies the strict threshold to both operations.
    listed=sorted({s["target"] for s in ref_segments if s["Prob"] in ("A","B")
                   and (float(s["length_CM"])>3 if profile=="paper" else float(s["length_CM"])>=3)})
    assert (directory/"scaffolded_samples.txt").read_text().splitlines()==listed
    assert listed==(TARGETS if profile=="pipeline" else TARGETS[1:])
    assert any(s["target"]=="Both" and s["Prob"]=="A" and s["length_CM"]=="3" for s in ref_segments)
    return dict(matched_probabilities=matched,identical_float32=bitwise,maximum_absolute_error=largest,
                matched_segments=len(ref_segments),segment_classes=dict(groups),
                matched_genotypes=calls,phased=phased,listed_targets=listed)


def compare(args,folder):
    cpp=build(args.source,folder)
    fixture(folder)
    run([cpp],folder)
    assert (folder/"segments.txt").read_bytes()==(folder/"paper-segments.txt").read_bytes()
    profiles={}
    for profile in ("pipeline","paper"):
        cmd=[args.java,"-jar",args.jar,"thorin","map","--input","family.vcf",
             "--unrelated","background.vcf","--groups","groups.txt","--map","map.txt",
             "--chromosome","20","--profile",profile,"--out",profile,"--no-config","--no-log"]
        run(cmd,folder)
        profiles[profile]=check(folder,profile)
    assert profiles["pipeline"]["phased"]>profiles["paper"]["phased"]>0
    for name,code in [("missing",3),("invalid",2)]:
        retry=cmd.copy()
        retry[retry.index("--out")+1]=name
        retry[retry.index("--groups")+1]=name+".txt"
        if code==2:
            (folder/"invalid.txt").write_text("Both G1=Both\n")
        run(retry,folder,code)
        assert not (folder/name/"scaffold.vcf").exists()
        assert not (folder/name/"probabilities.tsv").exists()
    return dict(profiles=profiles,sites=SITES,targets=len(TARGETS),missing_groups_exit=3,
                invalid_self_group_exit=2,source_sha256=HASHES,upstream_revision=REV,
                reference="Original C++ grouping, map, HMM, IBD segments and GT encoding with synthetic panel I/O and BCF capture stubs.")


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions for the comparison")
    parser=argparse.ArgumentParser(description=__doc__)
    for key in ["java","jar","source","out"]:
        parser.add_argument("--"+key,required=True,type=Path)
    args=parser.parse_args()
    for k,v in vars(args).items():
        setattr(args,k,v.resolve())
    with tempfile.TemporaryDirectory() as name:
        report=compare(args,Path(name))
    report.update(jar_sha256=sha(args.jar))
    with args.out.open("x",encoding="utf8") as out:
        json.dump(report,out,indent=2)
        out.write("\n")


if __name__=="__main__":
    main()
