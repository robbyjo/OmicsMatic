# SPDX-License-Identifier: GPL-3.0-or-later
"""Build complete fixtures from unchanged original GCTB C++ sample operators.

Run on an allowed Linux host with an existing Eigen header provider. The
generator extracts the original class, sparse/dense collection operator and
stream-header writer verbatim from the locked source ZIP. It does not compile
or execute a complete GCTB Bayesian model. Installed headers are never exported.
"""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess
import zipfile

ARCHIVE_SHA='d1c467b7d849f19527b7aa47a79c3cd383ed1cf40d709d117145d4db24fec649'
HARNESS=r'''
#include <Eigen/Core>
#include <Eigen/Sparse>
#include <boost/format.hpp>
#include <fstream>
#include <iostream>
#include <cstdio>
#include <cstdint>
#include <cstring>
#include <limits>
#include <random>
#include <filesystem>
using namespace std;
using namespace Eigen;
using SpMat=SparseMatrix<float,RowMajor>;
struct Gadget {static bool directoryExist(const string &p){return filesystem::is_directory(p);}};
// ORIGINAL_CLASS
// ORIGINAL_COLLECTION_OPERATOR
// ORIGINAL_STREAM_HEADER_WRITER
static string bits(const VectorXf &v){
 string s;
 for(int i=0;i<v.size();i++){uint32_t b;float f=v[i];memcpy(&b,&f,4);char text[9];snprintf(text,9,"%08x",b);if(i)s+=",";s+=text;}
 return s;
}
int main(int argc,char **argv){
 if(argc!=2)return 2;
 filesystem::path out=argv[1];filesystem::create_directory(out);
 ofstream expected(out/"EXPECTED.tsv");
 expected<<"case\tchain\tburnin\tthin\tcolumns\tmean\tsquared_mean\tpip\tlast\tsd\n";
 mt19937 rng(20261202);
 for(unsigned c=0;c<170;c++){
  unsigned thin=1+rng()%13,chain=thin*(2+rng()%45),burn=rng()%chain,ncol=1+rng()%31;
  if(c<10){thin=3;chain=36;burn=c==2?5:c==3?35:6;ncol=7;}
  string name="case-"+to_string(c),title=(out/name).string();
  filesystem::create_directory(title+".mcmcsamples");
  McmcSamples m("SnpEffects",chain,burn,thin,ncol,"sparse");m.initBinFile(title);
  for(unsigned iter=0;iter<chain;iter++){
   VectorXf x(ncol);
   for(unsigned j=0;j<ncol;j++){
    float v=(rng()%100)<62?0.0f:float(int(rng()%20001)-10000)/8192.0f;
    if(c==0)v=0;
    if(c==1)v=j%2?-0.0f:float(int(iter%7)-3);
    if(c==4)v=j==0?numeric_limits<float>::infinity():j==1?-numeric_limits<float>::infinity():j==2?numeric_limits<float>::quiet_NaN():v;
    if(c==5)v=j%2?numeric_limits<float>::max():-numeric_limits<float>::max();
    if(c==6)v=j%2?numeric_limits<float>::denorm_min():-numeric_limits<float>::denorm_min();
    if(c==7)v=j%2?numeric_limits<float>::min():-numeric_limits<float>::min();
    if(c==8)v=65537.0f+float(iter%2);
    if(c==9)v=(iter%3==0)?float(1e-16):float(-1e-16);
    x[j]=v;
   }
   m.getSample(iter,x,true,false);
  }
  fclose(m.bout);
  VectorXf sd(ncol);for(unsigned j=0;j<ncol;j++)sd[j]=sqrt(m.posteriorSqrMean[j]-m.posteriorMean[j]*m.posteriorMean[j]);
  expected<<name<<"\t"<<chain<<"\t"<<burn<<"\t"<<thin<<"\t"<<ncol<<"\t"<<bits(m.posteriorMean)<<"\t"<<bits(m.posteriorSqrMean)<<"\t"<<bits(m.pip)<<"\t"<<bits(m.lastSample)<<"\t"<<bits(sd)<<"\n";
 }
}
'''


def pin(raw):return dict(bytes=len(raw),sha256=hashlib.sha256(raw).hexdigest())


def build(archive,eigen,work):
    assert not work.exists() and eigen.is_dir()
    raw=archive.read_bytes();assert pin(raw)['sha256']==ARCHIVE_SHA
    with zipfile.ZipFile(archive)as z:
        prefix='gctb_2.05beta_scr/scr/'
        header=z.read(prefix+'mcmc.hpp').decode();cpp=z.read(prefix+'mcmc.cpp').decode()
    original_class=header[header.index('class McmcSamples {'):header.index('\nclass MCMC {')]
    operator=cpp[cpp.index('void McmcSamples::getSample('):cpp.index('\nvoid McmcSamples::getSample(const unsigned iter, const float')]
    writer=cpp[cpp.index('void McmcSamples::initBinFile('):cpp.index('\nvoid McmcSamples::initTxtFile(')]
    source=HARNESS.replace('// ORIGINAL_CLASS',original_class).replace('// ORIGINAL_COLLECTION_OPERATOR',operator).replace('// ORIGINAL_STREAM_HEADER_WRITER',writer)
    work.mkdir();(work/'reference.cpp').write_text(source,encoding='utf8',newline='\n')
    command=['/usr/bin/g++','-std=c++17','-O3','-msse2','-m64','-DNDEBUG','-I',str(eigen),str(work/'reference.cpp'),'-o',str(work/'reference')]
    compile_run=subprocess.run(command,capture_output=True,text=True,timeout=180)
    (work/'compile.stdout').write_text(compile_run.stdout);(work/'compile.stderr').write_text(compile_run.stderr)
    assert compile_run.returncode==0,compile_run.stderr[-4000:]
    run=subprocess.run(['nice','-n','15',str(work/'reference'),str(work/'cases')],capture_output=True,text=True,timeout=90)
    assert run.returncode==0,run.stderr
    files={'EXPECTED.tsv':(work/'cases/EXPECTED.tsv').read_bytes()}
    lines=files['EXPECTED.tsv'].decode().splitlines();assert len(lines)==171
    cells=0;records=0
    for line in lines[1:]:
        name,chain,burn,thin,columns,*_=line.split('\t');p=work/'cases'/(name+'.mcmcsamples/SnpEffects.mcmcsamples.bin')
        files[name+'.bin']=p.read_bytes();cells+=int(chain)//int(thin)*int(columns);records+=(p.stat().st_size-12)//12
    with zipfile.ZipFile(work/'cases.zip','w',compression=zipfile.ZIP_STORED)as z:
        for name,data in sorted(files.items()):
            info=zipfile.ZipInfo(name,(1980,1,1,0,0,0));info.external_attr=0o100644<<16;z.writestr(info,data)
    version=subprocess.run(['/usr/bin/g++','--version'],capture_output=True,text=True,check=True).stdout.splitlines()[0]
    result=dict(status='COMPLETE_UNMODIFIED_ORIGINAL_GCTB205_CPP_SAMPLE_OPERATOR_REFERENCE_ONLY',
        original_archive=pin(raw),extracted_original_class=pin(original_class.encode()),extracted_original_collection_operator=pin(operator.encode()),
        extracted_original_stream_header_writer=pin(writer.encode()),generator=pin(Path(__file__).read_bytes()),compiled_harness=pin(source.encode()),
        compiler=version,command=command,Eigen_include=str(eigen),
        Eigen_Macros_header=pin((eigen/'Eigen/src/Core/util/Macros.h').read_bytes()),
        RcppEigen_package='0.3.4.0.2 (existing read-only header provider)',
        cases=170,complete_sample_cells=cells,stored_records=records,posterior_statistics_per_column=5,
        fixtures={name:pin(data)for name,data in files.items()},fixture_archive=pin((work/'cases.zip').read_bytes()),
        source_operator_body_modified=False,whole_GCTB_model_executed=False,installed_header_or_runtime_payload_exported=False,
        biological_accuracy_validated=False,new_family_credit=0,whole_goal_complete=False)
    (work/'REFERENCE.json').write_text(json.dumps(result,indent=2)+'\n',encoding='utf8',newline='\n')
    return result


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    for name in ['archive','eigen','work']:parser.add_argument('--'+name,type=Path,required=True)
    args=parser.parse_args();v=build(args.archive,args.eigen,args.work)
    print(json.dumps({k:v[k]for k in ['status','cases','complete_sample_cells','stored_records','fixture_archive']}))
