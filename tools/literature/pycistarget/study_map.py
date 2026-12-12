import argparse,bisect,collections,csv,hashlib,json,random
from pathlib import Path
def main():
 parser=argparse.ArgumentParser(description="Independently map P008 topic regions against the reference interval roster.")
 parser.add_argument('--database',type=Path,required=True)
 parser.add_argument('--topics',type=Path,required=True)
 parser.add_argument('--output',type=Path,required=True)
 args=parser.parse_args()
 rows=collections.defaultdict(list)
 for line in args.database.open():
  chrom,start,end,name=line.rstrip('\n').split('\t')
  rows[chrom].append((int(start),int(end),name))
 chroms={}
 for chrom,values in rows.items():
  values.sort();maxend=[];largest=-1
  for _,end,_ in values:
   largest=max(largest,end);maxend.append(largest)
  chroms[chrom]=([v[0] for v in values],maxend,values)
 topics=collections.defaultdict(set);mapped={};pairs=0
 target=args.output;target.mkdir(exist_ok=False)
 with (target/'original-topic-mapping.tsv').open('w') as w:
  w.write('set\tquery\tdatabase\n')
  for r in csv.DictReader(args.topics.open(),delimiter='\t'):
   chrom=r['chrom'];s=int(r['start']);e=int(r['end']);key=f'{chrom}:{s}-{e}';topics[r['set']].add(key)
   if key not in mapped:
    found=[];starts,ends,vals=chroms.get(chrom,([],[],[]))
    for a,b,db in vals[bisect.bisect_right(ends,s):bisect.bisect_left(starts,e)]:
     overlap=min(e,b)-max(s,a)
     if overlap>0 and (5*overlap>2*(e-s) or 5*overlap>2*(b-a)):found.append(db)
    mapped[key]=tuple(found)
   for db in mapped[key]:w.write(f"{r['set']}\t{key}\t{db}\n");pairs+=1
 fg=topics['Topic1'];other=set.union(*(v for k,v in topics.items() if k!='Topic1'))-fg
 fdb=set(n for k in fg for n in mapped[k]);bdb=set(n for k in other for n in mapped[k])
 for n,items in [('foreground-query',fg),('background-query',other),('foreground-database',fdb),('background-database',bdb)]:
  (target/(n+'.txt')).write_text(''.join(i+'\n' for i in sorted(items)))
 doc=dict(sets=len(topics),memberships=sum(map(len,topics.values())),unique_queries=len(mapped),eligible_foreground_query=len(fg),eligible_background_query=len(other),mapped_foreground_database=len(fdb),mapped_background_database=len(bdb),database_overlap=len(fdb&bdb),unmapped_unique_query=sum(not vals for vals in mapped.values()),mapped_pairs=pairs)
 (target/'summary.json').write_text(json.dumps(doc,indent=2)+'\n');print(doc,flush=True)
if __name__=='__main__':main()
