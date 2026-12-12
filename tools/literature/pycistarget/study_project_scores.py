import argparse,csv,gzip,hashlib,json
from pathlib import Path
import numpy as np
import pandas as pd
import pyarrow.feather as feather

def main():
 parser=argparse.ArgumentParser(description='Project all original motif scores for specified foreground and background database regions.')
 parser.add_argument('--scores',required=True,type=Path)
 parser.add_argument('--foreground',required=True,type=Path)
 parser.add_argument('--background',required=True,type=Path)
 parser.add_argument('--contrast',required=True)
 parser.add_argument('--out',type=Path,required=True)
 args=parser.parse_args();args.out.mkdir()
 groups={name:table.read_text().splitlines() for name,table in [('foreground',args.foreground),('background',args.background)]}
 names=sorted(set(groups['foreground'])|set(groups['background']))
 with (args.out/'membership.tsv').open('w',newline='') as dest:
  w=csv.writer(dest,delimiter='\t',lineterminator='\n');w.writerow(['contrast','group','region_id'])
  for group,values in groups.items():
   assert len(values)==len(set(values))
   w.writerows((args.contrast,group,region) for region in values)
 tab=feather.read_table(args.scores,columns=['motifs',*names],memory_map=True,use_threads=False)
 motifs=tab['motifs'].combine_chunks().to_pylist();assert len(motifs)==len(set(motifs)) and not any('\t' in s or '\n' in s for s in motifs)
 out=args.out/'scores.tsv.gz';nh=hashlib.sha256()
 with gzip.open(out,'wt',compresslevel=3,newline='') as dest:
  dest.write('region_id\t'+'\t'.join(motifs)+'\n')
  for j in range(0,len(names),64):
   chunk=names[j:j+64];matrix=np.array([tab[name].combine_chunks().to_numpy() for name in chunk],dtype=np.float32)
   assert np.all(np.isfinite(matrix))
   nh.update(matrix.astype('<f4',copy=False).tobytes(order='C'))
   pd.DataFrame(matrix,index=chunk).to_csv(dest,sep='\t',header=False,float_format='%.9g')
 del tab
 # Re-read the emitted text values as original binary32 in source row/column order.
 check=hashlib.sha256();count=0
 with gzip.open(out,'rt') as fh:
  assert fh.readline().rstrip('\n').split('\t')==['region_id',*motifs]
  for count,line in enumerate(fh,1):
   key,txt=line.rstrip('\n').split('\t',1);assert key==names[count-1]
   values=np.fromstring(txt,sep='\t',dtype='<f4');assert len(values)==len(motifs);check.update(values.tobytes())
 assert count==len(names) and check.digest()==nh.digest()
 result=dict(contrast=args.contrast,foreground=len(groups['foreground']),background=len(groups['background']),overlap=len(set(groups['foreground']) & set(groups['background'])),unique_database_regions=count,all_motifs=len(motifs),verified_values=count*len(motifs),binary32_values_sha256=check.hexdigest(),score_tsv_gz_sha256=hashlib.file_digest(out.open('rb'),'sha256').hexdigest(),membership_tsv_sha256=hashlib.file_digest((args.out/'membership.tsv').open('rb'),'sha256').hexdigest())
 (args.out/'VERIFIED.json').write_text(json.dumps(result,indent=2)+'\n');print(result,flush=True)
if __name__=='__main__':main()
