#!/usr/bin/env python3
"""Compare the packaged neighboring-variant model with the unmodified ExpansionHunter 5.0.0 C++ classes."""
import argparse
import csv
import hashlib
import itertools
import json
import math
import subprocess
from pathlib import Path

WRAPPER = r'''
#include "genotyping/SmallVariantGenotyper.hh"
#include "genotyping/AlleleChecker.hh"
#include <iomanip>
#include <iostream>
using namespace ehunter;
int main() {
    int p, r, a;
    double c, threshold;
    std::cout << std::setprecision(17);
    while (std::cin >> p >> c >> r >> a >> threshold) {
        SmallVariantGenotyper caller(c/p, static_cast<AlleleCount>(p));
        AlleleChecker checker(0.02, threshold);
        auto genotype=caller.genotype(r,a);
        auto ref=checker.check(c/p,r,a), alt=checker.check(c/p,a,r);
        if (genotype) std::cout << *genotype;
        else std::cout << (p==1 ? "." : "./.");
        std::cout << '\t' << ref.status << '\t' << alt.status << '\t'
                  << ref.logLikelihoodRatio << '\t' << alt.logLikelihoodRatio << '\n';
    }
}
'''
def sha(path):
    with path.open('rb') as f:
        return hashlib.file_digest(f, 'sha256').hexdigest()

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('source', type=Path, help='include root with unmodified core/Common.hh and genotyping/{AlleleChecker,SmallVariantGenotype,SmallVariantGenotyper}.{hh,cpp}')
    parser.add_argument('jar', type=Path)
    parser.add_argument('new_directory', type=Path)
    args=parser.parse_args()
    root=args.new_directory.resolve()
    root.mkdir()
    wrapper=root/'main.cpp'
    wrapper.write_text(WRAPPER)
    originals=sorted((args.source/'genotyping').glob('*.cpp'))
    assert {p.stem for p in originals}=={'AlleleChecker','SmallVariantGenotype','SmallVariantGenotyper'}
    binary=root/'compare'
    subprocess.run(['g++','-O2','-std=c++14','-I',str(args.source),str(wrapper),*originals,'-o',str(binary)],check=True)
    reads=(0,1,2,4,6,10,20,40,80,130,250,500)
    cases=list(itertools.product((1,2),(10,19.5,30,99.6486486486486,500),reads,reads,(10000,1,.1,0)))
    cpp=subprocess.run([binary],input=''.join('%d %.17g %d %d %.17g\n'%c for c in cases),text=True,capture_output=True,check=True)
    expected=[row.split('\t') for row in cpp.stdout.splitlines()]
    inp=root/'model.tsv'
    with inp.open('w') as f:
        f.write('ploidy\tcoverage\tread_length\tref_reads\talt_reads\tleft_spanning\tright_spanning\tlr_threshold\n')
        for p,c,r,a,threshold in cases:
            f.write(f'{p}\t{c:.17g}\t150\t{r}\t{a}\t5\t5\t{threshold:.17g}\n')
    out=root/'java'
    subprocess.run(['java','-jar',args.jar,'expansionhunter','small-genotype','--input',inp,'--out',out],check=True)
    with (out/'results.tsv').open() as f:
        actual=list(csv.DictReader(f,delimiter='\t'))
    assert len(actual)==len(expected)==len(cases)
    max_error=0.0
    for case,row,(gt,ref,alt,lr,la) in zip(cases,actual,expected):
        assert (row['computed_gt'],row['ref_status'],row['alt_status'])==(gt,ref,alt),case
        for key,value in [('ref_log10_lr',lr),('alt_log10_lr',la)]:
            observed=float(row[key])
            max_error=max(max_error,abs(observed-float(value)))
            assert math.isclose(observed,float(value),rel_tol=1e-11,abs_tol=1e-10),(case,key)
    print(json.dumps(dict(status='PASS',cases=len(cases),calls_and_allele_statuses='all matched',
        thresholds=[10000,1,.1,0],max_abs_log10_lr_error=max_error,jar_sha256=sha(args.jar),
        tagged_source_sha256={p.name:sha(p) for p in originals+sorted(args.source.rglob('*.hh'))}),indent=2))
if __name__ == '__main__':
    main()
