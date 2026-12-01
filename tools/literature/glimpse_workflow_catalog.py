"""Admit one scoped GLIMPSE family and three primary-source role reviews.

Only complete, successful original-tool comparisons can admit this transition.
The entire 201-family predecessor and all 2073 earlier reviews remain exact.
"""
import argparse
import copy
import html
import json
import os
from pathlib import Path
import re
import zipfile

import whatshap_workflow_catalog as prior
import glimpse_dispatch_checkpoint as dispatch
import glimpse_source_audit as source
from ascat_catalog import checksums, verify_sums
from catalog_count_invariants import validate
from catalog_fixed_cohort import verify_fixed_cohort

ROOT=Path(__file__).resolve().parents[2];DATA=prior.DATA;META=prior.META
read=prior.read;pin=prior.pin;identity=prior.identity;encoded=prior.encoded;require=prior.require
FOLDER='docs/literature/glimpse-workflow-admission'
VALIDATION='docs/literature/glimpse-workflow-validation'
Q=VALIDATION+'/QUALIFICATION.json';TESTS=VALIDATION+'/CATALOG-TESTS.json'
SOURCE_REVIEW='docs/literature/glimpse-source-audit/SOURCE-REVIEW.json'
GUIDE='docs/glimpse-development.md'
REVIEWS_COMPAT=DATA+'/glimpse-reviews-shared-source-compatibility.json'
COVERAGE=DATA+'/glimpse-workflow-coverage.json';PROOF=DATA+'/glimpse-workflow-validation.json'
NEW=[dispatch.COMPAT,REVIEWS_COMPAT,COVERAGE,PROOF]
ENTRY='src/main/java/org/jlinalg/cli/GlimpseToolsCli.java';MEMBERS=['P071','P078','P092']
NOTE=('Scoped original GLIMPSE1.1.1 likelihood-based and GLIMPSE2.0.1 read-based genotype imputation/phasing. '
      'Whole-source chr22 tutorial comparisons cover all3199 prepared reference samples and929834 reference variants, '
      'complete original target likelihoods or the complete original1x BAM, and every ordered output INFO/FORMAT payload bit. '
      'GLIMPSE1 produces929834 phased GT plus original ligated GP records; GLIMPSE2 produces928514 records after its '
      'source-directed1320 monomorphic-site exclusions. Original missing PL/GL fields remain absent and are warned, '
      'rather than filled. Complete input/index/allele-occurrence checks precede external analysis; late-task failures '
      'and owned-process limits admit no completed cohort prefix. Native GT/GP association and index helpers add no '
      'extra family credit. Whole tutorial execution validates these configurations; other input/model combinations '
      'are not represented as author-recipe or biological validation. P078 reports1.1.1 in primary code availability; '
      'P071/P092 report generation2 without a patch release. Explicit runtime2.0.1 does not repair those raw fields. '
      'AncIBD, Eagle, upstream likelihood calling, historical panels, author datasets and whole-paper reproduction remain separate.')
ACTION=('Use glimpse-tools --help and the guide. Review WARNINGS.md, FAILURE.json and every original stage log. '
        'Missing, forbidden or unsupported prerequisites: SKIP3/exit3; skip dependent analysis and use separate '
        'permitted Linux x86_64 AVX2 setup or the exact pinned offline files. Keep local WSL disabled. Invalid inputs, '
        'integrity, process, capacity or numerical failures: FAIL2/exit2; no completed prefix, diagnose and retry in '
        'a NEW directory. Do not refresh saved bindings, rename biological IDs, repair alleles/counts, normalize '
        'probabilities, drop inputs or substitute editions. Unavailable likelihoods and source monomorphic exclusions '
        'are explicit warnings, not biological absence. Cell Ranger/ARC remain excluded; MaxQuant remains skipped/pending.')
NOTICE=('250 frozen papers;453 labels;492 providers;2744 observations;2076 reviewed uses and668 pending. '
        'There are202 scoped families (37 native,165 upstream) and230 missing labels. One scoped upstream GLIMPSE '
        'family and three primary role reviews are added; all2073 preceding reviews and unrelated observations/providers '
        'remain unchanged. Native helpers add no extra family credit. Whole-paper and whole-goal completion remain open.')
CODE=['tools/literature/glimpse_workflow_catalog.py','tools/literature/test_glimpse_workflow_catalog.py',
      'tools/literature/glimpse_dispatch_checkpoint.py','tools/literature/glimpse_source_audit.py',
      'tools/literature/glimpse_workflow_controls.py','tools/literature/glimpse_workflow_qualification.py',GUIDE,Q,TESTS,SOURCE_REVIEW,
      dispatch.BEFORE+'/JLinAlgCli-before.java.txt',dispatch.BEFORE+'/CHECKPOINT.json',
      dispatch.BEFORE+'/.gitattributes',dispatch.CLI,'.github/workflows/glimpse-workflow-validation.yml',
      FOLDER+'/.gitattributes',VALIDATION+'/.gitattributes']
CODE+=sorted(p.relative_to(ROOT).as_posix()for p in(ROOT/'src/main/java/org/jlinalg/cli').glob('Glimpse*.java'))
CODE+=sorted(p.relative_to(ROOT).as_posix()for p in(ROOT/'src/test/java/org/jlinalg/cli').glob('Glimpse*Test.java'))
CODE+=sorted(p.relative_to(ROOT).as_posix()for p in(ROOT/'src/main/resources/org/jlinalg/omics/glimpse').rglob('*')if p.is_file())
CODE+=sorted(p.relative_to(ROOT).as_posix()for p in(ROOT/'tools/literature/glimpse').glob('*.java'))
CODE=sorted(set(CODE))
SCIENTIFIC=sorted(set([dispatch.CLI]+[n for n in CODE if n.startswith(('src/main/java/','src/main/resources/','tools/literature/glimpse/'))]
    +['src/main/java/org/jlinalg/cli/'+name+'.java'for name in ['ShapeitBcf','NextflowFiles','NextflowJson','NextflowParameters','NextflowProcess',
      'MinimacVcf','Strelka2Inputs','WhatsHapAlignments','WhatsHapTransport']]+['src/main/java/org/jlinalg/sequence/FastaIndexes.java',
      'build.gradle','gradle/wrapper/gradle-wrapper.properties','tools/literature/bismark-central.init.gradle',
      'tools/literature/glimpse_workflow_controls.py','tools/literature/glimpse_source_audit.py','.github/workflows/glimpse-workflow-validation.yml']))
CODE=sorted(set(CODE+SCIENTIFIC))


def totals():
    value=prior.totals();value.update(reviewed_uses=2076,pending_uses=668,scoped_families=202,upstream=165,missing_labels=230);return value


def qualification(q):
    require(q['schema_version']==1 and q['status']=='PASS_SCOPED_ORIGINAL_GLIMPSE_PUBLIC_COHORTS','Complete original public GLIMPSE qualification required')
    require(q['windows_tests']==q['linux_tests']==dict(tests=103,failures=0,errors=0,skipped=0),'All103 focused tests on both platforms required')
    run=q['public_run']
    require(run['status']=='completed'and run['conclusion']=='success'and re.fullmatch('[a-f0-9]{40}',run['head_sha'])and q['source_commit']==run['head_sha']
            and len(run['jobs'])==3 and all(x['conclusion']=='success'for x in run['jobs']),'Final public Linux run is incomplete')
    require(set(q['contexts'])=={'1.1.1','2.0.1'},'Both exact original editions required')
    profiles=read(ROOT/'src/main/resources/org/jlinalg/omics/glimpse/PROFILES.json')['profiles']
    expected_cases={'negative-missing-runtime':3,'negative-whole-record-capacity':2,'negative-late-task-index':2,'negative-owned-process-wall':2}
    for edition,rows,chunks,stages in [('1.1.1',929834,28,31),('2.0.1',928514,16,34)]:
        c=q['contexts'][edition]
        require(c['status']=='PASS_COMPLETE_PUBLIC_NATIVE_WORKFLOW_VERSUS_FRESH_ORIGINALS_WITH_REFUSALS'and c['edition']==edition
                and c['source_commit']==profiles[edition]['source_commit']and c['public_jar_entrypoint']is True,'Actual public original-source execution required')
        require(c['reference_samples']==3199 and c['reference_variants']==929834 and c['complete_chunks']==chunks,'Whole original tutorial populations differ')
        require(c['producing_jar']==q['actual_linux_jar']and c['native_complete']['producing_jar']['sha256']==q['actual_linux_jar']['sha256']
                and c['native_complete']['producing_jar']['bytes']==q['actual_linux_jar']['bytes'],'Actual producing JAR differs')
        require(c['native_complete']['status']=='COMPLETE_ORIGINAL_GLIMPSE_DECLARED_COHORT'and c['native_complete']['tasks']==1
                and c['native_complete']['original_analysis_commands']==stages,'Complete original native stage population differs')
        witness=c['final_native_witness']
        require(witness['records']==witness['phased_GT_cells']==rows and witness['samples']==['NA12878']
                and witness['missing_GT_cells']==witness['nonfinite_nonmissing_float_values_retained']==0,'Whole final native call/finite-value witness differs')
        native=c['complete_native_results']
        require(len(native)==1 and native[0]['records']==native[0]['genotype_cells']==native[0]['phased_diploid_cells']==rows
                and native[0]['complete']is True and len(native[0]['original_commands'])==stages
                and all(x['exit_code']==0 and x['owned_live_after_cleanup']==[]for x in native[0]['original_commands']),
                'Whole output population or owned-process admission differs')
        labels=['WHOLE-LIGATED-COMPARISON','WHOLE-SOLVED-COMPARISON','WHOLE-FINAL-COMPARISON']if edition=='1.1.1'else['WHOLE-LIGATED-COMPARISON','WHOLE-FINAL-COMPARISON']
        comparisons=c['comparisons']
        require([x['label']for x in comparisons]==labels and all(x['report']['status']=='PASS_WHOLE_ORDERED_BCF_TYPED_PAYLOAD_COMPARISON'
                and x['report']['records']==rows and x['report']['samples']==1 and x['report']['all_INFO_and_FORMAT_payload_bits_compared']is True
                and x['report']['all_declared_contigs_compared']is True for x in comparisons),'Every ordered original record/typed field comparison required')
        refusals=c['complete_cohort_refusal_controls']
        require(refusals['status']=='PASS_COMPLETE_COHORT_REFUSAL_CONTROLS'and refusals['edition']==edition and refusals['producing_jar']==q['actual_linux_jar']
                and {x['case']:x['exit_code']for x in refusals['cases']}==expected_cases,'All original whole-cohort refusals required')
        require(all(x['failure']['complete_cohort']is False and x['failure']['status']==('SKIP3'if x['exit_code']==3 else'FAIL2')
                    and x['original_processes']==(1 if x['case']=='negative-owned-process-wall'else 0)for x in refusals['cases']),
                'A failed cohort cannot admit a completed prefix or start analysis before preflight')
        require(c['biological_accuracy_proven']is False and c['author_recipe_reproduced']is False and c['extra_input_subsets']is False
                and c['automatic_catalog_credit']==0 and c['whole_goal_complete']is False,'Unqualified scientific or automatic catalog claim')
    require(q['primary_XMLs_checked']==250 and q['new_primary_reviews']==3 and q['native_helper_extra_family_credit']is False
            and q['whole_goal_complete']is False,'Source scope or family accounting differs')


def qualified_sources(root,q):
    qualification(q)
    require(set(q['source_pins'])==set(SCIENTIFIC),'Complete qualified scientific/entry/asset source population required')
    require(all(pin(root/name)==value for name,value in q['source_pins'].items()),'Qualified scientific/entry source or asset changed')
    require(pin(root/SOURCE_REVIEW)==q['source_review_pin'],'Whole primary source review changed')


def archived_predecessor(root,before):
    view=dispatch.PriorRoot(root);require(read(root/dispatch.COMPAT)==dispatch.compatibility(root),'Literal public dispatcher inverse differs')
    base=read(root/prior.FOLDER/'BASELINE.json');folder=root/prior.FOLDER
    require({n:pin(view/n)for n in prior.CODE}==base['sources'],'Preceding201-family source identities differ')
    prior.qualified_sources(view,read(root/prior.Q))
    require(pin(folder/'metadata-before.zip')==base['archive']and pin(folder/'PREVIOUS-SHA256SUMS')==base['previous_checksums'],'Whole preceding archive differs')
    with zipfile.ZipFile(folder/'metadata-before.zip')as z:
        require(set(z.namelist())==set(META),'Whole preceding metadata archive population differs');older={n:z.read(n)for n in META}
    require({n:identity(v)for n,v in older.items()}==base['metadata'],'Preceding metadata bytes differ')
    registry=prior.archived_predecessor(view,older)
    expected,registry,_=prior.transition(view,older,registry,read(root/prior.Q))
    require(before==expected and read(folder/'REGISTRY.json')==registry,'Exact whole201-family predecessor transition differs')
    return registry


def transition(root,before,registry,q,audit=None):
    qualification(q);audit=read(root/SOURCE_REVIEW)if audit is None else audit
    require(audit['status']=='PASS_COMPLETE_FROZEN_XML_GLIMPSE_ROLE_CENSUS'and audit['counts']==dict(papers=250,genuine_paper_tool_uses=3,
            software_paragraphs=9,excluded_ordinary_word_paragraphs=1,remaining_text_contexts=2,attribute_contexts=1),'Whole primary-role census required')
    papers,inventory,summary,ledger=[json.loads(before[META[i]])for i in[0,1,2,7]];registry=copy.deepcopy(registry)
    verify_fixed_cohort(root,root/DATA,papers)
    require(validate(papers,inventory,summary,ledger,registry)==prior.totals(),'Exact201-family predecessor arithmetic differs')
    old_reviews=copy.deepcopy(ledger['reviews']);require(len(old_reviews)==2073 and all(x['tool_id']!='glimpse'for x in old_reviews),'Prior review population differs')
    reviews={x['pmcid']:x for x in audit['proposed_reviews']};roles=audit['paper_roles']
    require(set(roles)==set(MEMBERS)and len(reviews)==3,'Exact three genuine primary reviews required')
    for pid in MEMBERS:
        paper=next(x for x in papers if x['paper_id']==pid);use=next(x for x in paper['tools']if x['tool_id']=='glimpse');role=roles[pid];reported=source.ROLES[pid];review=reviews[paper['pmcid']]
        require(role['reported_generation']==reported['generation']and role['semantically_reported_edition']==reported['edition']
                and role['raw_near_name_version']is None and use['version_reported_near_name']is None,'Author patch versions cannot be inferred or raw extraction repaired')
        require(review['doi']==paper['doi']and review['evidence_paragraph_sha256']==use['evidence_paragraph_sha256']==reported['sha256']
                and use['evidence_paragraph_index']==reported['index'],'Original DOI, anchor or paragraph index differs')
        require(review['use_summary']==reported['use_summary']and review['implementation_scope_note']==reported['implementation_scope_note'],'Primary role summary differs')
        expected_support=[dict(paragraph_index=x['paragraph_index'],section=x['section'],paragraph_sha256=x['paragraph_sha256'])
                          for x in audit['software_paragraphs']if x['paper_id']==pid and x['paragraph_index']!=reported['index']]
        require(review['supporting_evidence']==expected_support,'Complete named-context supporting evidence differs')
        use.update(use_summary=review['use_summary'],implementation_scope_note=review['implementation_scope_note'],supporting_evidence=copy.deepcopy(review['supporting_evidence']),
                   review_status='individually-reviewed-primary-source-roles; whole-paper-method-review-open',evidence_selection='individually-reviewed-complete-named-context-census')
        ledger['reviews'].append(copy.deepcopy(review))
    require(ledger['reviews'][:-3]==old_reviews,'Earlier reviews changed')
    tool=next(x for x in inventory if x['id']=='glimpse');require(tool['implementation_status']=='missing'and tool['papers']==MEMBERS,'Whole original GLIMPSE membership differs')
    tool.update(current_coverage='upstream-adapter-validated',existing_source=ENTRY,coverage_note=NOTE,implementation_status='upstream-adapter-validated',
                implementation_source=ENTRY,implementation_scope=NOTE,validation_note=NOTE,workflow_qualification=Q,source_review_qualification=SOURCE_REVIEW,
                paper_role_qualification=roles,source_review_status='complete-frozen-primary-XML-named-context-census; scoped-original-cohorts-qualified; author-recipes-and-whole-paper-review-open')
    definition=next(x for x in registry if x['id']=='glimpse');definition.update(current_coverage='upstream-adapter-validated',existing_source=ENTRY,coverage_note=NOTE)
    summary['implementation_status_counts']['upstream-adapter-validated']+=1;summary['implementation_status_counts']['missing']-=1
    for key in ['scoped','upstream','including_existing_adapters']:summary['integration_family_counts'][key]+=1
    summary.update(reviewed_tool_uses=2076,pending_tool_use_reviews=668,current_effective_registry=FOLDER+'/REGISTRY.json',glimpse_workflow_qualification=Q)
    require(validate(papers,inventory,summary,ledger,registry)==totals(),'Whole transition arithmetic differs')
    after=dict(before)
    for i,value in [(0,papers),(1,inventory),(2,summary),(7,ledger)]:after[META[i]]=encoded(value)
    prefix=('# Current original GLIMPSE imputation/phasing workflows\n\n'+NOTICE+'\n\n'+NOTE+'\n\n**Warnings and required actions:** '+ACTION+
            '\n\nSee [guide](../../glimpse-development.md) and [qualification](../glimpse-workflow-validation/QUALIFICATION.json). Earlier notices remain retained history.\n\n---\n\n').encode()
    for name in META[3:7]:after[name]=prefix+before[name]
    aside='<aside id="glimpse-workflow-notice"><h2>Original GLIMPSE imputation and phasing</h2><p>'+html.escape(NOTICE)+'</p><p>'+html.escape(NOTE)+'</p><p><strong>Warnings and required actions:</strong> '+html.escape(ACTION)+'</p></aside>'
    for name in META[8:]:
        page=before[name].decode();require('id="glimpse-workflow-notice"'not in page and'<body>'in page,'Repeated/unrecognised development report')
        if name==META[8]:
            match=re.search(r'(<script id="review-data" type="application/json">)(.*?)(</script>)',page,re.S)
            require(match and json.loads(match[2])==dict(papers=json.loads(before[META[0]]),tools=json.loads(before[META[1]]),summary=json.loads(before[META[2]])),'Whole embedded predecessor differs')
            payload=json.dumps(dict(papers=papers,tools=inventory,summary=summary),ensure_ascii=False).replace('<','\\u003c');page=page[:match.start(2)]+payload+page[match.end(2):]
        after[name]=page.replace('<body>','<body>'+aside,1).encode()
    coverage=dict(schema_version=1,tool_id='glimpse',qualification=Q,source_review=SOURCE_REVIEW,scope=NOTE,required_action=ACTION,new_family_credit=1,
                  new_native_family_credit=0,new_primary_review_credit=3,all2073_preceding_reviews_unchanged=True,raw_near_name_versions_unchanged=True,
                  whole_paper_reproduced=False,whole_goal_complete=False)
    return after,registry,coverage


def review_compatibility(before,after):
    old,new=json.loads(before),json.loads(after)
    require(new['reviews'][:-3]==old['reviews']and {k:v for k,v in old.items()if k!='reviews'}=={k:v for k,v in new.items()if k!='reviews'},'Only three qualified primary reviews may be appended')
    return dict(schema_version=1,status='passed-dispatch-catalog-only-source-deltas',tool_ids=['glimpse'],
                scope='Three qualified primary role reviews appended; every preceding review and unrelated field preserved.',paths=[dispatch.delta(META[7],before,after)])


def proof_record():
    return dict(schema_version=1,status='SCOPED_ORIGINAL_GLIMPSE_COHORT_WORKFLOWS',qualification=Q,guide=GUIDE,source_review=SOURCE_REVIEW,totals=totals(),
                new_family_credit=1,new_native_family_credit=0,new_primary_review_credit=3,all2073_preceding_reviews_unchanged=True,literature_pages_published=False,whole_goal_complete=False)


def metadata_tests(root):
    tests=read(root/TESTS)
    require(tests['status']=='PASSED_SYNTHETIC_METADATA_PRESERVATION_TESTS_ONLY'and tests['tests']==8
            and tests['failures']==tests['errors']==tests['skipped']==0 and tests['qualifies_original_runtime']is False,
            'Eight metadata preservation tests must pass without claiming runtime qualification')
    names=['tools/literature/glimpse_workflow_catalog.py','tools/literature/test_glimpse_workflow_catalog.py']
    require(tests['source_sha256']=={name:pin(root/name)['sha256']for name in names},'Catalog verifier/test source changed after the saved test run')


def check(root):
    metadata_tests(root)
    folder=root/FOLDER;base=read(folder/'BASELINE.json')
    require(pin(folder/'metadata-before.zip')==base['archive']and pin(folder/'PREVIOUS-SHA256SUMS')==base['previous_checksums'],'Exact metadata baseline differs')
    require({n:pin(root/n)for n in CODE}==base['sources'],'Qualified source/profile/guide changed');qualified_sources(root,read(root/Q))
    with zipfile.ZipFile(folder/'metadata-before.zip')as z:require(set(z.namelist())==set(META),'Whole predecessor archive population differs');before={n:z.read(n)for n in META}
    require({n:identity(v)for n,v in before.items()}==base['metadata'],'Archived metadata bytes differ');registry=archived_predecessor(root,before)
    after,registry,coverage=transition(root,before,registry,read(root/Q));require(all((root/n).read_bytes()==v for n,v in after.items()),'Catalog is not the exact qualified transition')
    require(read(folder/'REGISTRY.json')==registry and read(root/COVERAGE)==coverage and read(root/PROOF)==proof_record(),'Whole registry/coverage/proof differs')
    require(read(root/REVIEWS_COMPAT)==review_compatibility(before[META[7]],after[META[7]]),'Only exact qualified ledger additions may use compatibility')
    verify_fixed_cohort(root,root/DATA,json.loads(after[META[0]]))
    previous=checksums((folder/'PREVIOUS-SHA256SUMS').read_bytes());sums=checksums((root/DATA/'SHA256SUMS').read_bytes())
    require(len(sums)==991 and set(sums)==set(previous)|{Path(n).name for n in NEW},'Whole checksum population differs')
    changed={Path(n).name for n in META if n.startswith(DATA+'/')};require(all(sums[n]==v or n in changed for n,v in previous.items()),'Unrelated checksum changed')
    verify_sums(root,sums);return totals()


def apply(root,private,out,cache):
    require((not(root/FOLDER).exists()or {p.name for p in(root/FOLDER).iterdir()}=={'.gitattributes'})and out.is_relative_to(private)and not out.exists(),
            'Require new admission and private receipt paths; only preservation attributes may preexist')
    metadata_tests(root)
    require(source.collect(root,cache)==read(root/SOURCE_REVIEW),'Complete primary XML replay differs')
    require(dispatch.check(root)['totals']==prior.totals(),'Whole201-family predecessor differs')
    q=read(root/Q);qualified_sources(root,q);before={n:(root/n).read_bytes()for n in META};registry=read(root/prior.FOLDER/'REGISTRY.json')
    after,registry,coverage=transition(root,before,registry,q)
    previous=(root/DATA/'SHA256SUMS').read_bytes();sums=checksums(previous);require(len(sums)==987,'Whole predecessor checksum population differs');verify_sums(root,sums)
    require(all((root/n).is_file()for n in CODE),'All qualified source/profile/test files required before mutation');out.mkdir();folder=root/FOLDER;folder.mkdir(exist_ok=True)
    with zipfile.ZipFile(folder/'metadata-before.zip','x',zipfile.ZIP_DEFLATED,compresslevel=9)as z:
        for n,v in before.items():z.writestr(n,v)
    (folder/'PREVIOUS-SHA256SUMS').write_bytes(previous)
    (folder/'BASELINE.json').write_bytes(encoded(dict(schema_version=1,archive=pin(folder/'metadata-before.zip'),previous_checksums=pin(folder/'PREVIOUS-SHA256SUMS'),
        metadata={n:identity(v)for n,v in before.items()},sources={n:pin(root/n)for n in CODE})))
    (out/'PLAN.json').write_bytes(encoded(dict(before={n:identity(v)for n,v in before.items()},after={n:identity(v)for n,v in after.items()},totals=totals(),all2073_prior_reviews_preserved=True)))
    for i,(name,value)in enumerate(after.items()):
        require((root/name).read_bytes()==before[name],'Concurrent metadata mutation');stage=out/('stage-'+str(i));stage.write_bytes(value);os.replace(stage,root/name)
    for name,value in [(FOLDER+'/REGISTRY.json',registry),(REVIEWS_COMPAT,review_compatibility(before[META[7]],after[META[7]])),(COVERAGE,coverage),(PROOF,proof_record())]:(root/name).write_bytes(encoded(value))
    for name in [n for n in META if n.startswith(DATA+'/')]+NEW:sums[Path(name).name]=pin(root/name)['sha256']
    newline='\r\n'if previous.count(b'\n')==previous.count(b'\r\n')else'\n';stage=out/'SHA256SUMS'
    stage.write_bytes(''.join(v+'  '+n+newline for n,v in sorted(sums.items())).encode());os.replace(stage,root/DATA/'SHA256SUMS')
    result=check(root);(out/'COMPLETED.json').write_bytes(encoded(dict(status='PASS_ONE_GLIMPSE_FAMILY_THREE_PRIMARY_REVIEWS',totals=result,checksums=len(sums),whole_goal_complete=False)));return result


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--root',type=Path,default=ROOT)
    parser.add_argument('--private',type=Path);parser.add_argument('--out',type=Path);parser.add_argument('--xml-cache',type=Path);parser.add_argument('--apply',action='store_true')
    args=parser.parse_args()
    if args.apply:
        require(args.private and args.out and args.xml_cache,'Apply requires private receipts and the whole primary XML cache')
        value=apply(args.root.resolve(),args.private.resolve(),args.out.resolve(),args.xml_cache.resolve())
    else:value=check(args.root.resolve())
    print(json.dumps(value,indent=2))
