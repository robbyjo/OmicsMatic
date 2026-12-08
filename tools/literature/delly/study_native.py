"""Check the four truly genotyped sites and every native P042 decision on the SEQC2 release."""
import argparse, collections, csv, gzip, hashlib, json, subprocess
from pathlib import Path
from study_seqc import locus, match, truthrows

def rows(path):
    opener=gzip.open if path.name.endswith('.gz') else open
    with opener(path,'rt') as f:
        for line in f:
            if line.startswith('##'):continue
            cols=line.rstrip().split('\t')
            if line.startswith('#'):
                names=cols[9:];continue
            info=dict((x.split('=',1) if '=' in x else (x,True)) for x in cols[7].split(';'))
            fmt=cols[8].split(':')
            yield cols[2],locus(cols[0],int(cols[1]),info['CHR2'],int(info['END']),info['SVTYPE']),info,dict(zip(names,[dict(zip(fmt,s.split(':'))) for s in cols[9:]]))
def main(root,jar,label):
    assert label and all(c.isalnum() or c in ("-","_") for c in label)
    panel=root/'panel'
    genotypes=list(rows(panel/'genotypes.vcf'))
    assert len(genotypes)==4
    obs={};metrics=[];scope=json.loads((panel/'scope.json').read_text())
    samples=sorted(k for k in genotypes[0][3] if k.startswith('NA'))
    assert len(samples)==20
    pair=('WGS_EA_T_1','WGS_EA_N_1')
    for _,key,i,s in genotypes:
        assert set(s)==set(samples)|set(pair)
        eligible=[s[n] for n in samples if int(s[n]['GQ'])>=20 and int(s[n]['RR'])+int(s[n]['RV'])>=10 and '.' not in s[n]['GT']]
        ac=sum(sum(map(int,g['GT'].split('/')))for g in eligible);an=2*len(eligible)
        assert an==40
        obs[key]=ac/an
        metrics.append(dict(type=key[0],chrom=key[1],start=key[3],end=key[4],panel_eligible=len(eligible),alternate_alleles=ac,called_alleles=an,tumor_gt=s[pair[0]]['GT'],normal_gt=s[pair[1]]['GT'],tumor_variant_junction_reads=int(s[pair[0]]['RV']),normal_variant_junction_reads=int(s[pair[1]]['RV'])))
    reference=truthrows(root/'refs/13059_2022_2816_MOESM4_ESM.xlsx')
    actual={i:k for i,k,_,s in genotypes}
    scored={n:match(actual,reference,n) for n in (0,1,50,500)}
    for ident,site in scored[1].items():
        assert actual[site][3]==reference[ident][0][3] and actual[site][4]-reference[ident][0][4]==1
    zero_upper=1-0.05**(1/40)
    slices=[json.loads(p.read_text()) for p in panel.glob('*/slice.meta.json')]
    assert len(slices)==22
    expected_assembly=scope['reference_md5']
    assert all(r['reference_m5'] in (None,expected_assembly) for r in slices)
    out=root/label;out.mkdir(exist_ok=True);names=root/'seqc/tumor-names.json'
    (out/'panel-samples.txt').write_text('\n'.join(samples)+'\n')
    checks=[];native=[]
    for path in sorted((root/'seqc').glob('*.normalized.vcf')):
        rep=path.name.split('.')[0];tumor=json.loads(names.read_text())[rep]
        h=list(rows(path))
        panel_file=out/(rep+'.panel.tsv')
        matched={i:obs[k] for i,k,*_ in h if k in obs}
        with panel_file.open('w') as f:
            f.write('id\tpanel_af\n')
            for i,af in matched.items():f.write(f'{i}\t{af}\n')
        if rep=='EA_T_1':
            assert len(matched)==4
            counts={i:(s[tumor]['GT'],s['NORMAL_UNNAMED']['GT']) for i,k,info,s in h if k in obs}
            assert all(x==('0/1','0/0') for x in counts.values())
        checks.append(dict(replicate=rep,unique_calls=len(h),exact_coordinates_with_panel=len(matched)))
        if jar is None: continue
        for mode,reverse in [('delly',False),('dv',False),('rv',False),('sum',False),('delly',True)]:
            first,second=(('NORMAL_UNNAMED',tumor) if reverse else (tumor,'NORMAL_UNNAMED'))
            dest=out/(rep+'.'+mode+('.reversed' if reverse else ''))
            run(jar,path,first,second,mode,['--panel-file',str(panel_file)],dest)
            checked=check(dest,h,first,second,mode,matched)
            checked.pop('audit_rows')
            native.append(dict(replicate=rep,support_mode=mode,reverse_labels=reverse,**checked))
    cert=dict(status='PASS',original_delly_version='0.7.6',variants=metrics,curated_truth_matched_per_two_breakpoint_tolerance={tol:len(v) for tol,v in scored.items()},truth_coordinate_difference='At all four loci the left breakpoint equals the curated value and DELLY END is one base higher than the curated right breakpoint.',normal_samples=20,tumor_normal_samples=2,scope='First 20 distinct CEU sample names sorted lexically in the enumerated IGSR high-coverage 2504 panel. Local targeted aligns include 10 kb flanks and a 250 kb insert-size calibration window. Reads with mates mapped to another chromosome omitted; all four targets are intrachromosomal and PRECISE.',reference_chr21_md5=expected_assembly,alignment_headers_with_matching_chr21_m5=sum(r['reference_m5']==expected_assembly for r in slices),regional_reads=sum(r['reads'] for r in slices),omitted_other_chromosome_mate_reads=sum(r['omitted_other_contig_mates'] for r in slices),eligibility='Called diploid normal genotypes with GQ>=20 and RR+RV>=10. All 80 observations qualify; panel AF is alternate-allele count divided by the number of called alleles. Relatedness was not re-estimated.',one_sided_95pct_upper_if_40_independent_alleles_and_zero_observed=zero_upper,exact_coordinate_projections=checks)
    (root/'STUDY-PANEL.json').write_text(json.dumps(cert,indent=2)+'\n')
    if jar is None:return
    joint=[]
    for mode in ['delly','dv','rv','sum']:
        dest=out/('joint.'+mode)
        run(jar,panel/'genotypes.bcf',*pair,mode,['--panel-samples',str(out/'panel-samples.txt')],dest)
        observed={i:obs[k] for i,k,info,s in genotypes}
        result=check(dest,genotypes,*pair,mode,observed)
        for r in result['audit_rows']:assert int(r['panel_ac'])==0 and int(r['panel_an'])==40
        joint.append(dict(support_mode=mode,**result))
    bad=next((root/'refs').glob('tumor.illumina.delly.EA_T_1.vcf.gz'))
    error=run(jar,bad,json.loads(names.read_text())['EA_T_1'],'NORMAL_UNNAMED','delly',['--panel-file',str(out/'EA_T_1.panel.tsv')],out/'raw-header-guard',True)
    assert error.returncode and 'Sample missing from #CHROM' in error.stdout
    for r in native+joint:r.pop('audit_rows',None)
    (root/'STUDY-NATIVE.json').write_text(json.dumps(dict(status='PASS',jar_sha256=hashlib.sha256(jar.read_bytes()).hexdigest(),all_rows_checked=sum(r['rows'] for r in native+joint),profiles=native,joint_replays=joint,original_malformed_header_expected_failure=True,unknown_panel_decision='UNTESTABLE even if a separate measured condition also fails. Such separate reasons were checked.'),indent=2)+'\n')
def run(jar,path,t,n,mode,panel,dest,fail=False):
    cmd=['java','-jar',str(jar),'delly','p042-filter','--vcf',str(path),'--tumor',t,'--normal',n,'--support-mode',mode,*panel,'--out',str(dest)]
    proc=subprocess.run(cmd,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True)
    dest.parent.joinpath(dest.name+'.log').write_text(proc.stdout)
    if not fail and proc.returncode:raise RuntimeError(proc.stdout)
    return proc
def check(dest,h,t,n,mode,af):
    with (dest/'evidence.tsv').open() as f:audit=list(csv.DictReader(f,delimiter='\t'))
    assert len(h)==len(audit)
    decisions=collections.Counter()
    for (ident,key,info,s),r in zip(h,audit):
        k='RV' if 'PRECISE' in info else 'DV'
        def reads(g):return int(g[k]) if mode=='delly' else int(g['DV'])+int(g['RV']) if mode=='sum' else int(g[mode.upper()])
        a,b=reads(s[t]),reads(s[n]);mq=int(info['MAPQ']);p=af.get(ident)
        reasons=[v for cond,v in [(a<2,'tumor_support'),(b>1,'normal_support'),(mq<15,'mapping_quality'),(p is None,'missing_panel_AF'),(p is not None and p>.05,'panel_frequency')] if cond]
        expected='UNTESTABLE' if p is None else 'REJECT' if reasons else 'PASS'
        assert (r['id'],int(r['tumor_reads']),int(r['normal_reads']),int(r['mapq']),r['decision'],r['reason'])==(ident,a,b,mq,expected,','.join(reasons) or '.')
        assert (r['panel_af']=='.' if p is None else float(r['panel_af'])==p)
        decisions[expected]+=1
    passed=[r['id'] for r in audit if r['decision']=='PASS']
    with (dest/'calls.vcf').open() as f:assert [line.split('\t')[2] for line in f if not line.startswith('#')]==passed
    return dict(rows=len(h),decisions=dict(decisions),audit_rows=audit)
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('root',type=Path);p.add_argument('--jar',type=Path);p.add_argument('--run-label',default='native');a=p.parse_args();main(a.root,a.jar,a.run_label)
