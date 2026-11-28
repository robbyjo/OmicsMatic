"""Check frozen STAR/STARsolo source roles, spelling recovery and explicit gene-homonym exclusion."""
import argparse,copy,gzip,hashlib,json,re,xml.etree.ElementTree as ET
from pathlib import Path
from collect_omics_review import paragraphs,tool_matches,publication_record,validate_supporting_evidence

ROOT=Path(__file__).resolve().parents[2];ROWS='tools/literature/star-use-reviews.json'
PATTERNS=dict(star=r'(?-i:(?<![A-Za-z0-9_])STAR)(?![A-Za-z0-9_]|(?i:\s+solo\b))',
              starsolo=r'(?i:(?<![A-Za-z0-9_])STAR[ .-]?solo(?![A-Za-z0-9_]))')
def pin(path):
 raw=Path(path).read_bytes();return dict(bytes=len(raw),sha256=hashlib.sha256(raw).hexdigest())
def require(value,message):
 if not value:raise ValueError(message)
def encoded(value):return(json.dumps(value,ensure_ascii=False,indent=2,allow_nan=False)+'\n').encode()
def audit(root,xml_root):
 rows=json.loads((root/ROWS).read_bytes());papers={p['paper_id']:p for p in json.loads((root/'docs/literature/omics-2023-2026/papers.json').read_bytes())}
 registry={r['id']:r for r in json.loads((root/'tools/literature/tool-registry.json').read_bytes())}
 for tool,pattern in PATTERNS.items():registry[tool]=dict(registry[tool],pattern=pattern)
 require(len(rows)==49,'Expected46 pending STAR decisions and3 newly recovered STARsolo observations')
 seen=set();proof=[];excluded=[]
 for row in rows:
  paper=papers[row['paper_id']]
  raw=gzip.decompress((xml_root/(paper['pmcid']+'.xml.gz')).read_bytes())
  require(hashlib.sha256(raw).hexdigest()==row['source_xml_sha256']==paper['xml_sha256'],'Frozen whole article identity differs')
  source=paragraphs(ET.fromstring(raw));by_index={p['paragraph_index']:p for p in source}
  def checked_pointer(pointer):
   p=by_index[pointer['paragraph_index']]
   require(p['section']==pointer['section']and hashlib.sha256(p['text'].encode()).hexdigest()==pointer['paragraph_sha256'],'Original paragraph pointer differs')
   return p
  if row['excluded_homonym']:
   require(row['paper_id']=='P117'and row['prior_tool_id']=='star'and not row['new_source_role'],'Unexpected source exclusion')
   require([p['paragraph_index']for p in row['evidence']]==[60,4,5],'Incomplete original gene-homonym evidence')
   texts=[checked_pointer(p)['text']for p in row['evidence']]
   require('steroidogenic enzymes STAR'in texts[0]and'AddModuleScore'in texts[0]and all('STAR+'in text for text in texts[1:]),'Source no longer establishes the explicit gene/cell-marker ambiguity')
   named=[p['paragraph_index']for p in source if re.search(registry['star']['pattern'],p.get('match_text',p['text']),re.I)]
   require(named==[4,5,60],'Additional STAR-named article passages require semantic review before exclusion')
   excluded.append(dict(paper_id=paper['paper_id'],pmcid=paper['pmcid'],doi=paper['doi'],source_xml_sha256=paper['xml_sha256'],evidence=row['evidence'],reason=row['exclusion_reason'],new_review_credit=0));continue
  review=row['review'];key=(paper['pmcid'],review['tool_id'])
  require(key not in seen and review['tool_id']in PATTERNS,'Duplicate or wrong reviewed tool role');seen.add(key)
  primary=by_index[row['primary_paragraph']]
  require(review['pmcid']==paper['pmcid']and review['doi']==paper['doi']and hashlib.sha256(primary['text'].encode()).hexdigest()==review['evidence_paragraph_sha256'],'Primary source identity differs')
  release=review['version_reported_near_name'];require(not release or release in primary['text'],'Reported release absent from the selected original paragraph')
  validate_supporting_evidence(source,[review],registry)
  context=review.get('workflow_context_evidence',[])
  if paper['paper_id']=='P160':
   require(review['tool_id']=='starsolo'and row['primary_paragraph']==53 and [p['paragraph_index']for p in context]==[54,55,56],'Original contiguous STARsolo parameter context differs')
   require(primary['text'].endswith('with the following parameters used:'),'Author parameter-introduction relation differs')
   details=[checked_pointer(p)for p in context]
   require(all(p['section']==primary['section']for p in details)and all(p['relation']=='adjacent-author-parameter-continuation'for p in context),'Parameter paragraph identity/section relation differs')
   require(details[0]['text'].startswith('–soloCellFilter EmptyDrops_CR %s ')and details[1]['text']=='–soloCBmatchWLtype 1MM_multi_Nbase_pseudocounts'and details[2]['text'].startswith('Reads were aligned using the GRCh38.p13 gencode V35 primary sequence assembly.'),'Original unresolved placeholder, explicit barcode option or reference details differ')
  elif paper['paper_id']=='P187':
   require(review['tool_id']=='star'and row['primary_paragraph']==8 and len(context)==1 and context[0]['paragraph_index']==7 and context[0]['relation']=='preceding-assay-alignment-provenance','Assay/alignment context relation differs')
   assay=checked_pointer(context[0]);require('CellRanger-ARC Count v.2'in assay['text']and'mapq = 255 from STAR'in primary['text'],'Original embedded-aligner provenance differs')
  else:require(not context,'Undeclared workflow context needs an explicit source relation')
  found=tool_matches(source,[registry[review['tool_id']]],{review['tool_id']:review['evidence_paragraph_sha256']})
  require(len(found)==1 and found[0]['evidence_paragraph_index']==row['primary_paragraph'],'Reviewed named-tool paragraph cannot be recovered')
  selected=publication_record(dict(paper,tools=found),[review])['tools'][0]
  for field in ['use_summary','implementation_scope_note','version_reported_near_name','usage_context']:
   require(selected[field]==review[field],'Published source-role field differs: '+field)
  if context:selected['workflow_context_evidence']=copy.deepcopy(context)
  proof.append(dict(paper_id=paper['paper_id'],pmcid=paper['pmcid'],doi=paper['doi'],source_xml_sha256=paper['xml_sha256'],
                    prior_tool_id=row['prior_tool_id'],prior_primary_paragraph=row['prior_primary_paragraph'],primary_paragraph=row['primary_paragraph'],
                    observed_role=row['observed_role'],new_observation=row['new_source_role'],selected_tool=selected))
 require(len(proof)==48 and len(excluded)==1,'Complete original source decision population differs')
 require({p['paper_id']for p in proof if p['new_observation']}=={'P160','P161','P192'},'New paper-tool observations differ')
 require({p['paper_id']for p in proof if p['prior_tool_id']=='star'and p['selected_tool']['tool_id']=='starsolo'}=={'P024','P104'},'STAR/STARsolo source relabeling differs')
 return dict(schema_version=1,status='PASS48_STAR_AND_STARSolo_SOURCE_REVIEWS_ONE_GENE_HOMONYM_EXCLUSION',source_roles=48,
             new_observations=3,reclassified_observations=2,excluded_false_observations=1,new_family_credit=0,
             rows=pin(root/ROWS),curator=pin(Path(__file__)),named_patterns=PATTERNS,proof=proof,excluded=excluded,
             original_runtime_reexecuted=False,paper_wide_completeness_established=False,whole_goal_complete=False)

def main():
 parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--root',type=Path,default=ROOT);parser.add_argument('--xml-root',type=Path,required=True);parser.add_argument('--out',type=Path,required=True);args=parser.parse_args();args.out.mkdir(parents=True,exist_ok=False)
 try:
  result=audit(args.root.resolve(),args.xml_root.resolve());(args.out/'QUALIFICATION.json').write_bytes(encoded(result));print(json.dumps({k:result[k]for k in ['status','source_roles','new_observations','reclassified_observations','excluded_false_observations','new_family_credit']},indent=2));return 0
 except Exception as failure:
  (args.out/'FAIL2.json').write_bytes(encoded(dict(status='FAIL2_NO_STAR_SOURCE_REVIEW_ADMISSION',cause=repr(failure),required_action='Preserve source XML, drafts and failed audit. Resolve the exact frozen-source, source-role, name/continuation relation or pointer discrepancy before NEW output; never alter article identities, repair reported options or infer unknown releases to pass.')));raise
if __name__=='__main__':raise SystemExit(main())
