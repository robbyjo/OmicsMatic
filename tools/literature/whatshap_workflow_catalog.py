"""Admit one original WhatsHap cohort family and three primary role reviews.

The frozen corpus, all 2070 preceding reviews and unrelated tool/provider entries
must remain unchanged. Native helper components earn no additional family credit.
"""
import argparse
import copy
import html
import json
import os
from pathlib import Path
import re
import zipfile

import bismark_yap_workflow_catalog as prior
import whatshap_dispatch_checkpoint as dispatch
import whatshap_source_audit as source
from ascat_catalog import checksums, verify_sums
from catalog_count_invariants import validate
from catalog_fixed_cohort import verify_fixed_cohort

ROOT=Path(__file__).resolve().parents[2];DATA=prior.DATA;META=prior.META
read=prior.read;pin=prior.pin;identity=prior.identity;encoded=prior.encoded;require=prior.require
FOLDER='docs/literature/whatshap-workflow-admission'
VALIDATION='docs/literature/whatshap-workflow-validation'
Q=VALIDATION+'/QUALIFICATION.json';TESTS=VALIDATION+'/CATALOG-TESTS.json'
SOURCE_REVIEW='docs/literature/whatshap-source-audit/SOURCE-REVIEW.json'
GUIDE='docs/whatshap-development.md'
REVIEWS_COMPAT=DATA+'/whatshap-reviews-shared-source-compatibility.json'
COVERAGE=DATA+'/whatshap-workflow-coverage.json';PROOF=DATA+'/whatshap-workflow-validation.json'
NEW=[dispatch.COMPAT,REVIEWS_COMPAT,COVERAGE,PROOF]
ENTRY='src/main/java/org/jlinalg/cli/WhatsHapToolsCli.java'
MEMBERS=['P210','P214','P247']
NOTE=('Scoped original WhatsHap2.3/2.4 trusted-GT read-based phase, haplotag and combined execution over complete declared task/VCF/alignment cohorts. All input samples, genotype alleles/ploidy and ordered BAM core/non-phase fields are checked. Original PySAM whole-VCF BGZF/tabix transport preserves decoded bytes; complete mapped index populations and phase/tag tables are checked. Reference policy is explicit: require matching REF or report every mismatch and preserve original alleles. Retain missing-RG/sample zero outcomes and flag-specific original unmapped mapping annotations. Original2.3 fails on the identical whole PacBio CRAM context that2.4 completes; retain its raw refusal and FAIL2/no completed cohort, without patches, conversion or automatic version substitution. P214 names2.4, P247 phase2.3, and P210 does not report an edition. Pedigree/genotype-changing modes, other algorithms, author recipes, biological phase accuracy and whole-paper reproduction are separate. Native integrity helpers add no family credit.')
ACTION=('Use whatshap-tools --help and the guide. Read root WARNINGS.md, FAILURE.json and all original process logs. Exact prerequisites missing, forbidden or unqualified: SKIP3/exit3, skip dependent analysis and use separate permitted setup or exact offline archives. Keep local WSL disabled. Invalid data, integrity, process or whole-cohort capacity failure: FAIL2/exit2, no completed prefix; preserve inputs/partial outputs and diagnose in a NEW path. Never patch packages, refresh old identities, rename biological IDs, drop input records, silently repair REF or automatically upgrade editions. Source2.3 CRAM refusals and zero results remain explicit; no biological absence or whole-paper/whole-goal completion is inferred. Cell Ranger/ARC remain excluded; MaxQuant remains skipped/pending.')
NOTICE=('250 frozen papers; 453 labels; 492 providers; 2744 observations; 2073 reviewed uses and 671 pending. There are201 scoped families (37 native,164 upstream) and231 missing labels. One scoped upstream WhatsHap family and three source reviews are added; all2070 preceding reviews and every unrelated observation/provider remain unchanged. Native helpers add no extra family credit. Whole-paper and whole-goal completion remain open.')
CODE=['tools/literature/whatshap_workflow_catalog.py','tools/literature/test_whatshap_workflow_catalog.py','tools/literature/whatshap_dispatch_checkpoint.py','tools/literature/whatshap_source_audit.py','tools/literature/whatshap_cohort_controls.py','tools/literature/whatshap_original_controls.py',GUIDE,Q,TESTS,SOURCE_REVIEW,dispatch.BEFORE+'/JLinAlgCli-before.java.txt',dispatch.BEFORE+'/CHECKPOINT.json',dispatch.CLI,'.github/workflows/whatshap-cohort-validation.yml']
CODE+=sorted(p.relative_to(ROOT).as_posix()for p in(ROOT/'src/main/java/org/jlinalg/cli').glob('WhatsHap*.java'))
CODE+=sorted(p.relative_to(ROOT).as_posix()for p in(ROOT/'src/test/java/org/jlinalg/cli').glob('WhatsHap*Test.java'))
CODE+=sorted(p.relative_to(ROOT).as_posix()for p in(ROOT/'src/main/resources/org/jlinalg/omics/whatshap').rglob('*')if p.is_file())
CODE+=[FOLDER+'/.gitattributes',VALIDATION+'/.gitattributes',dispatch.BEFORE+'/.gitattributes','docs/literature/whatshap-source-audit/.gitattributes']
CODE+=['.github/workflows/.gitattributes']
CODE=sorted(set(CODE))


def totals():
    value=prior.totals();value.update(reviewed_uses=2073,pending_uses=671,scoped_families=201,upstream=164,missing_labels=231);return value


def qualification(q):
    require(q['schema_version']==1 and q['status']=='PASS_SCOPED_ORIGINAL_WHATSHAP_PUBLIC_COHORTS','Actual complete public original cohort qualification required')
    require(q['windows_tests']==q['linux_tests']==dict(tests=99,failures=0,errors=0,skipped=0),'All99 focused platform tests required')
    run=q['public_run'];require(run['status']=='completed'and run['conclusion']=='success'and len(run['head_sha'])==40 and len(run['jobs'])==3 and all(x['conclusion']=='success'for x in run['jobs']),'Public Linux source jobs incomplete')
    require(set(q['contexts'])=={'2.3','2.4'},'Both exact original editions required')
    for edition,negative,tasks,comparisons in [('2.3',6,6,7),('2.4',5,7,8)]:
        c=q['contexts'][edition]
        require(c['status']=='ACTUAL_JAVA_WHATSHAP_COHORT_CONTROLS_PASSED'and c['edition']==edition and c['public_main_dispatch']is True,'Actual public cohort entry required')
        require(c['positive_cohort_invocations']==3 and c['negative_invocations']==negative and c['whole_original_positive_tasks']==tasks,'Whole actual invocation/task population differs')
        require(len(c['complete_original_data_comparisons'])==comparisons and c['additional_genuine_original_baseline_commands']==3,'Every complete original comparison and genuine baseline required')
        expected_rows={'phase-original-task-1':4,'phase-original-task-2':5,'phase-original-one-read-CRAM':1,'combined-original-phase':4,'combined-original-tags':2,'haplotag-original-twenty-reads':20,'haplotag-original-unmapped':6}
        if edition=='2.4':expected_rows['haplotag-original-pacbio-CRAM']=26
        require({x['case']:x['records']for x in c['complete_original_data_comparisons']}==expected_rows and all(re.fullmatch('[a-f0-9]{64}',x['sha256'])for x in c['complete_original_data_comparisons']),'Complete original variant/alignment populations or witnesses differ')
        expected_cases={'phase-whole-three-task-cohort':0,'phase-and-tag-whole-indels':0,'haplotag-whole-supported-task-cohort':0,'negative-late-index':2,'negative-record-capacity':2,'negative-late-reference-disagreement':2,'negative-owned-process-wall':2,'negative-unqualified-edition':3}
        if edition=='2.3':expected_cases['negative-original-confirmed-late-CRAM']=2
        require({x['case']:x['exit_code']for x in c['cases']}==expected_cases and all(x['failure']['complete_cohort']is False for x in c['cases']if x['exit_code']!=0),'Every whole-cohort refusal must retain no completed prefix')
        require(c['actual_producing_jar']==q['actual_linux_jar'],'Actual producing JAR differs')
        require(c['original_source_or_package_patches']is False and c['biological_accuracy_proven']is False and c['author_recipe_reproduced']is False and c['catalog_credit']==0,'Unqualified biological/source claim')
        refusals=c['original_source_refusals'];require(len(refusals)==(1 if edition=='2.3'else 0),'Original source refusal cannot be hidden or reassigned')
        if refusals:require(refusals[0]['original_exit_code']==1 and refusals[0]['whole_original_alignment']==dict(bytes=38094,sha256='06abb4034e71e6a23c65b06c69eb23178c87a91e50d82530fe9060c210191aeb')and refusals[0]['original_source_patched']is False and refusals[0]['automatic_version_substitution']is False,'Whole original2.3 CRAM discrepancy differs')
    require(q['primary_XMLs_checked']==250 and q['new_primary_reviews']==3 and q['native_helper_extra_family_credit']is False and q['whole_goal_complete']is False,'Source scope or family accounting differs')


def qualified_sources(root,q):
    qualification(q)
    require(all(pin(root/name)==value for name,value in q['source_pins'].items()),'Qualified scientific/entry source or packaged asset changed')
    require(pin(root/SOURCE_REVIEW)==q['source_review_pin'],'Complete primary source report differs')


def archived_predecessor(root,before):
    view=dispatch.PriorRoot(root);require(read(root/dispatch.COMPAT)==dispatch.compatibility(root),'Literal dispatcher inverse differs')
    base=read(root/prior.FOLDER/'BASELINE.json')
    require({n:pin(view/n)for n in prior.CODE}==base['sources'],'Preceding qualified source identities differ')
    # The preceding archived checker reconstructs the complete 198->200
    # transition from its immutable metadata/source records, not only totals.
    prior.qualified_sources(view,read(root/prior.Q))
    folder=root/prior.FOLDER
    require(pin(folder/'metadata-before.zip')==base['archive']and pin(folder/'PREVIOUS-SHA256SUMS')==base['previous_checksums'],'Whole preceding admission archive differs')
    with zipfile.ZipFile(folder/'metadata-before.zip')as z:
        require(set(z.namelist())==set(META),'Whole preceding archive population differs');older={n:z.read(n)for n in META}
    require({n:identity(v)for n,v in older.items()}==base['metadata'],'Whole preceding metadata bytes differ')
    registry=prior.archived_predecessor(view,older)
    expected,registry,_=prior.transition(view,older,registry,read(root/prior.Q))
    require(before==expected and read(folder/'REGISTRY.json')==registry,'Exact whole 200-family predecessor transition differs')
    return registry


def transition(root,before,registry,q,audit=None):
    qualification(q);audit=read(root/SOURCE_REVIEW)if audit is None else audit
    require(audit['status']=='PASS_COMPLETE_FROZEN_XML_WHATSHAP_ROLE_CENSUS'and audit['counts']==dict(papers=250,genuine_paper_tool_uses=3,software_paragraphs=3,supporting_table_cells=1,bibliography_text_contexts=2,bibliography_attribute_contexts=1),'Whole primary-role census required')
    papers,inventory,summary,ledger=[json.loads(before[META[i]])for i in[0,1,2,7]];registry=copy.deepcopy(registry)
    require(validate(papers,inventory,summary,ledger,registry)==prior.totals(),'Exact200-family predecessor arithmetic differs')
    old_reviews=copy.deepcopy(ledger['reviews']);require(len(old_reviews)==2070 and all(x['tool_id']!='whatshap'for x in old_reviews),'Prior review population differs')
    roles={x['paper_id']:x for x in audit['software_paragraphs']};reviews={x['pmcid']:x for x in audit['proposed_reviews']}
    require(set(roles)==set(MEMBERS)and len(reviews)==3,'Exact three genuine primary reviews required')
    for pid in MEMBERS:
        paper=next(x for x in papers if x['paper_id']==pid);use=next(x for x in paper['tools']if x['tool_id']=='whatshap');role=roles[pid];review=reviews[paper['pmcid']]
        require(role['semantically_reported_edition']==source.ROLES[pid]['method_reported_version']and role['raw_near_name_version']==source.ROLES[pid]['raw_reported_version'],'Reported edition cannot be inferred, substituted or copied into raw extraction fields')
        require(review['doi']==paper['doi']and review['evidence_paragraph_sha256']==use['evidence_paragraph_sha256']==role['paragraph_sha256']and use['evidence_paragraph_index']==role['paragraph_index']and use['version_reported_near_name']==role['raw_near_name_version'],'Original DOI, raw-version extraction or source anchor differs')
        require(review['use_summary']==role['use_summary']and review['implementation_scope_note']==role['implementation_scope_note'],'Role-review content differs')
        use.update(use_summary=review['use_summary'],implementation_scope_note=review['implementation_scope_note'],supporting_evidence=copy.deepcopy(review['supporting_evidence']),review_status='individually-reviewed-primary-source-roles; whole-paper-method-review-open',evidence_selection='individually-reviewed-complete-named-context-census');ledger['reviews'].append(copy.deepcopy(review))
    require(ledger['reviews'][:-3]==old_reviews,'Earlier reviews changed')
    tool=next(x for x in inventory if x['id']=='whatshap');require(tool['implementation_status']=='missing'and tool['papers']==MEMBERS,'Whole original missing WhatsHap membership differs')
    tool.update(current_coverage='upstream-adapter-validated',existing_source=ENTRY,coverage_note=NOTE,implementation_status='upstream-adapter-validated',implementation_source=ENTRY,implementation_scope=NOTE,validation_note=NOTE,workflow_qualification=Q,source_review_qualification=SOURCE_REVIEW,paper_role_qualification=roles,source_review_status='complete-frozen-primary-XML-named-context-census; scoped-original-cohorts-qualified; author-recipes-and-whole-paper-review-open')
    definition=next(x for x in registry if x['id']=='whatshap');definition.update(current_coverage='upstream-adapter-validated',existing_source=ENTRY,coverage_note=NOTE)
    summary['implementation_status_counts']['upstream-adapter-validated']+=1;summary['implementation_status_counts']['missing']-=1
    for key in ['scoped','upstream','including_existing_adapters']:summary['integration_family_counts'][key]+=1
    summary.update(reviewed_tool_uses=2073,pending_tool_use_reviews=671,current_effective_registry=FOLDER+'/REGISTRY.json',whatshap_workflow_qualification=Q)
    require(validate(papers,inventory,summary,ledger,registry)==totals(),'Whole transition arithmetic differs')
    after=dict(before)
    for i,value in[(0,papers),(1,inventory),(2,summary),(7,ledger)]:after[META[i]]=encoded(value)
    prefix=('# Current original WhatsHap phase and haplotag cohorts\n\n'+NOTICE+'\n\n'+NOTE+'\n\n**Warnings and required actions:** '+ACTION+'\n\nSee [guide](../../whatshap-development.md) and [qualification](../whatshap-workflow-validation/QUALIFICATION.json). Earlier notices remain retained history.\n\n---\n\n').encode()
    for name in META[3:7]:after[name]=prefix+before[name]
    aside='<aside id="whatshap-workflow-notice"><h2>Original WhatsHap cohort workflows</h2><p>'+html.escape(NOTICE)+'</p><p>'+html.escape(NOTE)+'</p><p><strong>Warnings and required actions:</strong> '+html.escape(ACTION)+'</p></aside>'
    for name in META[8:]:
        page=before[name].decode();require('id="whatshap-workflow-notice"'not in page and'<body>'in page,'Repeated/unrecognised development report')
        if name==META[8]:
            match=re.search(r'(<script id="review-data" type="application/json">)(.*?)(</script>)',page,re.S);require(match and json.loads(match[2])==dict(papers=json.loads(before[META[0]]),tools=json.loads(before[META[1]]),summary=json.loads(before[META[2]])),'Whole embedded predecessor differs');payload=json.dumps(dict(papers=papers,tools=inventory,summary=summary),ensure_ascii=False).replace('<','\\u003c');page=page[:match.start(2)]+payload+page[match.end(2):]
        after[name]=page.replace('<body>','<body>'+aside,1).encode()
    coverage=dict(schema_version=1,tool_id='whatshap',qualification=Q,source_review=SOURCE_REVIEW,scope=NOTE,required_action=ACTION,new_family_credit=1,new_native_family_credit=0,new_primary_review_credit=3,all2070_preceding_reviews_unchanged=True,raw_near_name_versions_unchanged=True,whole_paper_reproduced=False,whole_goal_complete=False)
    return after,registry,coverage


def review_compatibility(before,after):
    old,new=json.loads(before),json.loads(after);require(new['reviews'][:-3]==old['reviews']and {k:v for k,v in old.items()if k!='reviews'}=={k:v for k,v in new.items()if k!='reviews'},'Only three qualified primary reviews may be appended')
    return dict(schema_version=1,status='passed-dispatch-catalog-only-source-deltas',tool_ids=['whatshap'],scope='Three qualified original primary-source role reviews appended; every preceding review and unrelated ledger field preserved.',paths=[dispatch.delta(META[7],before,after)])


def proof_record():
    return dict(schema_version=1,status='SCOPED_ORIGINAL_WHATSHAP_COHORT_WORKFLOWS',qualification=Q,guide=GUIDE,source_review=SOURCE_REVIEW,totals=totals(),new_family_credit=1,new_native_family_credit=0,new_primary_review_credit=3,all2070_preceding_reviews_unchanged=True,literature_pages_published=False,whole_goal_complete=False)


def check(root):
    tests=read(root/TESTS);require(tests['tests']==8 and tests['failures']==tests['errors']==0,'Eight catalog preservation/refusal tests required')
    folder=root/FOLDER;base=read(folder/'BASELINE.json');require(pin(folder/'metadata-before.zip')==base['archive']and pin(folder/'PREVIOUS-SHA256SUMS')==base['previous_checksums'],'Exact metadata baseline differs')
    require({n:pin(root/n)for n in CODE}==base['sources'],'Qualified source/profile/guide changed');qualified_sources(root,read(root/Q))
    with zipfile.ZipFile(folder/'metadata-before.zip')as z:require(set(z.namelist())==set(META),'Whole predecessor archive population differs');before={n:z.read(n)for n in META}
    require({n:identity(v)for n,v in before.items()}==base['metadata'],'Archived metadata bytes differ');registry=archived_predecessor(root,before)
    after,registry,coverage=transition(root,before,registry,read(root/Q));require(all((root/n).read_bytes()==v for n,v in after.items()),'Catalog is not the exact qualified transition')
    require(read(folder/'REGISTRY.json')==registry and read(root/COVERAGE)==coverage and read(root/PROOF)==proof_record(),'Whole registry/coverage/proof differs')
    require(read(root/REVIEWS_COMPAT)==review_compatibility(before[META[7]],after[META[7]]),'Only exact qualified ledger additions may use compatibility')
    verify_fixed_cohort(root,root/DATA,json.loads(after[META[0]]))
    previous=checksums((folder/'PREVIOUS-SHA256SUMS').read_bytes());sums=checksums((root/DATA/'SHA256SUMS').read_bytes())
    require(len(sums)==987 and set(sums)==set(previous)|{Path(n).name for n in NEW},'Whole checksum population differs')
    changed={Path(n).name for n in META if n.startswith(DATA+'/')};require(all(sums[n]==v or n in changed for n,v in previous.items()),'Unrelated checksum changed');verify_sums(root,sums);return totals()


def apply(root,private,out,cache):
    require((not(root/FOLDER).exists()or {p.name for p in(root/FOLDER).iterdir()}=={'.gitattributes'})and out.is_relative_to(private)and not out.exists(),'Require NEW admission and private receipt paths; only its byte-preservation attributes may preexist')
    require(source.collect(root,cache)==read(root/SOURCE_REVIEW),'Complete primary XML replay differs');require(dispatch.check(root)['totals']==prior.totals(),'Whole200-family predecessor differs')
    q=read(root/Q);qualified_sources(root,q);before={n:(root/n).read_bytes()for n in META};registry=read(root/prior.FOLDER/'REGISTRY.json');after,registry,coverage=transition(root,before,registry,q)
    previous=(root/DATA/'SHA256SUMS').read_bytes();sums=checksums(previous);require(len(sums)==983,'Whole predecessor checksum population differs');verify_sums(root,sums)
    require(all((root/n).is_file()for n in CODE),'All qualified source/profile/test files required before mutation');out.mkdir();folder=root/FOLDER;folder.mkdir(exist_ok=True)
    with zipfile.ZipFile(folder/'metadata-before.zip','x',zipfile.ZIP_DEFLATED,compresslevel=9)as z:
        for n,v in before.items():z.writestr(n,v)
    (folder/'PREVIOUS-SHA256SUMS').write_bytes(previous);(folder/'BASELINE.json').write_bytes(encoded(dict(schema_version=1,archive=pin(folder/'metadata-before.zip'),previous_checksums=pin(folder/'PREVIOUS-SHA256SUMS'),metadata={n:identity(v)for n,v in before.items()},sources={n:pin(root/n)for n in CODE})))
    (out/'PLAN.json').write_bytes(encoded(dict(before={n:identity(v)for n,v in before.items()},after={n:identity(v)for n,v in after.items()},totals=totals(),all2070_prior_reviews_preserved=True)))
    for i,(name,value)in enumerate(after.items()):
        require((root/name).read_bytes()==before[name],'Concurrent metadata mutation');stage=out/('stage-'+str(i));stage.write_bytes(value);os.replace(stage,root/name)
    for name,value in[(FOLDER+'/REGISTRY.json',registry),(REVIEWS_COMPAT,review_compatibility(before[META[7]],after[META[7]])),(COVERAGE,coverage),(PROOF,proof_record())]:(root/name).write_bytes(encoded(value))
    for name in[n for n in META if n.startswith(DATA+'/')]+NEW:sums[Path(name).name]=pin(root/name)['sha256']
    newline='\r\n'if previous.count(b'\n')==previous.count(b'\r\n')else'\n';stage=out/'SHA256SUMS';stage.write_bytes(''.join(v+'  '+n+newline for n,v in sorted(sums.items())).encode());os.replace(stage,root/DATA/'SHA256SUMS')
    result=check(root);(out/'COMPLETED.json').write_bytes(encoded(dict(status='PASS_ONE_WHATSHAP_FAMILY_THREE_PRIMARY_REVIEWS',totals=result,checksums=len(sums),whole_goal_complete=False)));return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--root',type=Path,default=ROOT);p.add_argument('--private',type=Path);p.add_argument('--out',type=Path);p.add_argument('--xml-cache',type=Path);p.add_argument('--apply',action='store_true');a=p.parse_args()
    if a.apply:
        require(a.private and a.out and a.xml_cache,'Apply requires private receipts and whole primary XML cache');value=apply(a.root.resolve(),a.private.resolve(),a.out.resolve(),a.xml_cache.resolve())
    else:value=check(a.root.resolve())
    print(json.dumps(value,indent=2))
