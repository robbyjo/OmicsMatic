"""Recover exact FGF14 sequence between flanking MAF anchors from the original versioned NCBI contigs."""
import argparse, collections, hashlib, json, re, subprocess, sys, time
from pathlib import Path
from study_assembly import LEFT,RIGHT
def main(root,helper):
    root=root.resolve();ref=root/'refs';out=ref/'assembly-contigs';out.mkdir(exist_ok=True)
    b=(ref/'HPRC-FGF14.maf').read_bytes();labels=dict(re.findall(rb'(GCA_\d+\.\d+)="([^"]+)"',(ref/'HPRC-labels.ra').read_bytes()))
    blocks=[]
    for block in re.finditer(rb'(?m)^a [^\n]*\n(?:(?:s|i|e|q) [^\n]*\n)+',b):
        rows=[x.split() for x in block[0].splitlines()if x.startswith(b's ')]
        ids=collections.Counter(r[1] for r in rows);rows={r[1]:r for r in rows if ids[r[1]]==1}
        blocks.append(rows)
    def block_lookup(p):
        for rr in blocks:
            refrow=rr[b'hg38.chr13'];beg=int(refrow[2]);end=beg+int(refrow[3]);cols=[i for i,v in enumerate(refrow[6])if v!=45]
            if beg<=p<end:return rr,cols[p-beg]
        raise ValueError(p)
    # A 201-bp flanking margin captures the complete repeat across gaps in the multi-assembly alignment.
    start,end=LEFT-100,RIGHT+100;left,i=block_lookup(start);right,j=block_lookup(end-1)
    rc=lambda s:s.translate(bytes.maketrans(b'ACGT',b'TGCA'))[::-1]
    fasta=b''.join((ref/'GRCh38-chr13.fa').read_bytes().splitlines()[1:]);leftfl=fasta[start:start+15];rightfl=fasta[end-15:end]
    assert len(leftfl)==len(rightfl)==15
    haps={};skipped=collections.Counter();saved={}
    selection=json.loads((root/'panel/selection.json').read_bytes())
    for key in sorted(left.keys()&right.keys()):
        match=re.fullmatch(rb'(GCA_\d+\.\d+)\.(\S+)',key)
        if not match or match[1]not in labels:continue
        name=labels[match[1]].decode()
        if name.split('.')[0] not in selection:continue
        aa,zz=left[key],right[key]
        if aa[4]!=zz[4]or aa[5]!=zz[5]or aa[6][i]==45 or zz[6][j]==45:skipped['unpaired_contig_boundary']+=1;continue
        q=int(aa[2])+len(aa[6][:i].replace(b'-',b''));v=int(zz[2])+len(zz[6][:j+1].replace(b'-',b''));n=int(aa[5])
        if not 30<v-q<=15000:skipped['implausible_or_out_of_order_flanks']+=1;continue
        acc=match[2].decode();forward=aa[4]==b'+';lo,hi=(q+1,v)if forward else(n-v+1,n-q);dest=out/(name+'.fa')
        if not dest.exists():
            cfg=dict(endpoint='efetch',response_format='text',save_raw=True,raw_output_path=str(dest),params=dict(db='nuccore',id=acc,seq_start=str(lo),seq_stop=str(hi),strand='1',rettype='fasta',retmode='text'))
            for attempt in range(4):
                proc=subprocess.run([sys.executable,helper],input=json.dumps(cfg),text=True,capture_output=True)
                if proc.returncode==0 and dest.exists():break
                time.sleep(2**attempt)
            if not dest.exists():raise RuntimeError('NCBI efetch failed for source contig '+acc+' '+proc.stdout[-350:])
            time.sleep(.4)
        lines=dest.read_bytes().splitlines();assert lines[0].startswith(b'>') and acc.encode()in lines[0]
        seq=b''.join(lines[1:]).upper();assert len(seq)==hi-lo+1
        if not forward:seq=rc(seq)
        saved[name]=dict(accession=acc,start1=lo,end1=hi,template_orientation='+'if forward else'-',sha256=hashlib.sha256(dest.read_bytes()).hexdigest())
        if seq[:15]!=leftfl or seq[-15:]!=rightfl:skipped['mismatched_15bp_outer_anchors']+=1;continue
        if set(seq)-set(b'ACGT'):skipped['ambiguous_bases']+=1;continue
        inner=seq[15:-15];runs=[(len(w[0])//3,t.decode())for t in (b'AAG',b'AGA',b'GAA',b'CTT',b'TCT',b'TTC') for w in re.finditer(b'(?:'+t+b')+',inner)]
        haps[name]=dict(flank_interval_bp=len(seq),longest_pure_units=max((v for v,_ in runs),default=0))
    (ref/'FGF14-haplotypes.json').write_text(json.dumps(haps,sort_keys=True));(out/'origin.json').write_text(json.dumps(saved,sort_keys=True))
    matches={n:max(haps[n+'.pat']['longest_pure_units'],haps[n+'.mat']['longest_pure_units'])for n in selection if n+'.pat'in haps and n+'.mat'in haps}
    res=json.loads((root/'STUDY-ASSEMBLY.json').read_bytes())
    res['versioned_contig_crosscheck']=dict(queried=len(saved),eligible=len(haps),excluded=dict(skipped),independent_diploid_donors=len(matches),maximum_pure_triplet_units_histogram=dict(sorted(collections.Counter(matches.values()).items())),high_group_ge_50_pure_units=sum(x>=50 for x in matches.values()),short_group_lt_50_pure_units=sum(x<50 for x in matches.values()),group_definition='Maximum among both alleles of pure AAG or a rotation/reverse complement within the original contigs bounded by exact 15-bp outer flanks. The 50-unit boundary corresponds to one 150-bp read. It is not a clinical boundary.')
    (root/'STUDY-ASSEMBLY.json').write_text(json.dumps(res,indent=2)+'\n');print(res['versioned_contig_crosscheck'])
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('root',type=Path);p.add_argument('entrez_helper',type=Path);a=p.parse_args();main(a.root,a.entrez_helper.resolve())
