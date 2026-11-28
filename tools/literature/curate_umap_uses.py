"""Audit manually curated UMAP source uses without exporting article excerpts or claiming new software."""
import argparse,gzip,hashlib,json,re,xml.etree.ElementTree as ET
from pathlib import Path
from collect_omics_review import paragraphs,tool_matches,publication_record,validate_supporting_evidence

ROOT=Path(__file__).resolve().parents[2]
ROWS='tools/literature/umap-use-reviews.json'
def pin(path):
    raw=Path(path).read_bytes();return dict(bytes=len(raw),sha256=hashlib.sha256(raw).hexdigest())
def require(condition,message):
    if not condition:raise ValueError(message)
def encoded(value):return(json.dumps(value,ensure_ascii=False,indent=2)+'\n').encode()

def audit(root,xml_root):
    root,xml_root=map(Path,(root,xml_root));rows=json.loads((root/ROWS).read_bytes());papers={p['paper_id']:p for p in json.loads((root/'docs/literature/omics-2023-2026/papers.json').read_bytes())};registry={r['id']:r for r in json.loads((root/'tools/literature/tool-registry.json').read_bytes())};seen=set();proof=[]
    require(len(rows)==46,'Expected the complete46 previously pending UMAP uses')
    for row in rows:
        paper=papers[row['paper_id']];review=row['review'];key=(review['pmcid'],review['tool_id']);require(key not in seen and review['tool_id']=='umap','Repeated or wrong source-use identity');seen.add(key)
        require(paper['pmcid']==review['pmcid']and paper['doi']==review['doi']and paper['xml_sha256']==row['source_xml_sha256'],'Frozen paper/source identity differs')
        raw=gzip.decompress((xml_root/(paper['pmcid']+'.xml.gz')).read_bytes());require(hashlib.sha256(raw).hexdigest()==paper['xml_sha256'],'Original whole article XML changed: '+paper['paper_id']);source=paragraphs(ET.fromstring(raw));primary=source[row['primary_paragraph']-1]
        require(primary['paragraph_index']==row['primary_paragraph']and hashlib.sha256(primary['text'].encode()).hexdigest()==review['evidence_paragraph_sha256'],'Primary article paragraph differs')
        validate_supporting_evidence(source,[review],registry);found=tool_matches(source,[registry['umap']],{'umap':review['evidence_paragraph_sha256']});require(len(found)==1 and found[0]['evidence_paragraph_index']==row['primary_paragraph'],'Selected named method cannot be recovered')
        checked=publication_record(dict(paper,tools=found),[review])['tools'][0]
        for field in ['use_summary','implementation_scope_note','version_reported_near_name','usage_context']:require(checked[field]==review[field],'Published source use differs: '+field)
        excluded=[]
        for pointer in row['excluded_homonym_evidence']:
            p=source[pointer['paragraph_index']-1];require(p['section']==pointer['section']and hashlib.sha256(p['text'].encode()).hexdigest()==pointer['paragraph_sha256'],'Excluded homonym source differs');require('mappability'in p['text'].lower()and re.search(registry['umap']['pattern'],p.get('match_text',p['text']),re.I),'Excluded passage does not establish the named mappability ambiguity');excluded.append(pointer)
        require(row['new_source_role']is False,'No new paper-tool observation is being recovered by this source review')
        proof.append(dict(paper_id=paper['paper_id'],pmcid=paper['pmcid'],doi=paper['doi'],source_xml_sha256=paper['xml_sha256'],primary_paragraph=row['primary_paragraph'],primary_sha256=review['evidence_paragraph_sha256'],observed_role=row['observed_role'],supporting_pointers=len(review.get('supporting_evidence',[])),reported_umap_release=review['version_reported_near_name'],excluded_homonym_evidence=excluded,selected_tool=checked))
    return dict(schema_version=1,status='PASS46_UMAP_SOURCE_ROLE_REVIEWS',source_roles=46,primary_paragraphs=46,supporting_pointers=sum(p['supporting_pointers']for p in proof),explicit_release_roles=sum(bool(p['reported_umap_release'])for p in proof),rows=pin(root/ROWS),curator=pin(Path(__file__)),proof=proof,new_family_credit=0,new_observation_credit=0,paper_wide_completeness_established=False,new_original_runtime_or_native_implementation_qualified=False,whole_goal_complete=False)

def main():
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--root',type=Path,default=ROOT);parser.add_argument('--xml-root',type=Path,required=True);parser.add_argument('--out',type=Path,required=True);args=parser.parse_args();args.out.mkdir(parents=True,exist_ok=False)
    try:
        result=audit(args.root.resolve(),args.xml_root.resolve());(args.out/'QUALIFICATION.json').write_bytes(encoded(result));print(json.dumps({k:result[k]for k in ['status','source_roles','supporting_pointers','explicit_release_roles','new_family_credit','new_observation_credit']},indent=2));return 0
    except Exception as failure:
        (args.out/'FAIL2.json').write_bytes(encoded(dict(status='FAIL2_NO_UMAP_REVIEW_ADMISSION',cause=repr(failure),required_action='Retain original article caches, review drafts and failed audit. Resolve the exact frozen-source, pointer, named-method or paraphrase discrepancy before NEW output; never replace a source identity or assign host versions to UMAP merely to pass.')));raise
if __name__=='__main__':raise SystemExit(main())
