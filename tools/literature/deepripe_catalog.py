"""Qualify DeepRiPe for the two human variant studies and rebuild the fixed-cohort catalog."""
import argparse
from collections import Counter
import json
from pathlib import Path

import colabfold_catalog as prior
from catalog_count_invariants import validate
from catalog_current_coverage import reconcile_named_coverage
from catalog_fixed_cohort import verify_fixed_cohort
from illumina_study_catalog import update_checksums
from majiq_catalog import encode
from paper_role_publication import publish_review_views, require, update_outputs
from deepripe.study_sources import audit

ROOT, META, DATA, SUMS, HANDOVER = prior.ROOT, prior.META, prior.DATA, prior.SUMS, prior.HANDOVER
BASE = '596a350ca39be06e35872920d302281f5e8db760'
DIR = 'docs/literature/deepripe/'
SOURCE, SCOPE, REGISTRY = [DIR+s for s in ('PAPERS-SOURCE-ROLES.json','CATALOG-SCOPE.json','REGISTRY.json')]
GUIDE, ENTRY = 'literature/deepripe/README.md', 'src/main/java/org/jlinalg/cli/DeepRipeCli.java'
TOOL, NOTICE = 'deepripe','deepripe-notice'
NATIVE = ['deepripe '+s for s in ('scores','study-workbook','feature-importance','paired-disruption','panels')]
UPSTREAM = ['deepripe predict-original']
COMMANDS = NATIVE + UPSTREAM
EVIDENCE = ['BUILD.json','PAPERS-SOURCE-ROLES.json','STUDY-COMPARISON.json','STUDY-REFERENCES.json','NATIVE-COMPARISON.json',
            'NATIVE-REFERENCES.json','ORIGINAL-COMPARISON.json','ORIGINAL-REFERENCES.json','ORIGINAL-DIAGNOSTICS.json',
            'ORIGINAL-RUNTIME.json','PAIRED-COMPARISON.json','P154-SPLITS-GCS.json']
DETAIL = ('DeepRiPe reads released human RNA-binding scores and preserves the reported alleles, strand, assay, cell line and model. '
          'Native projections agreed on all 4,446,120 chromosome 21 variant–model scores, 62,196 published study rows and 510 feature-importance values. '
          'The original CPU models reproduced the published probabilities for 174 observed P238 allele changes within 10⁻⁵.')
ACTION = ('Keep signed ALT minus REF and absolute differences distinct. Preserve the study’s reported allele order and verify the genome reference and strand before interpreting a model. '
          'The chromosome 21 release stores rounded REF and delta and omits raw ALT. For SKIP3 restore the named runtime, weights or input from its source and generation. '
          'For FAIL2 check panel IDs and file schemas, then rerun in a fresh output directory.')
METHODS = {
    'P154':('Included sequence-only DeepRiPe predictions of allele effects on six RNA-binding proteins across three cell lines in DeepRVAT rare-variant analyses.', 'RNA-binding variant annotation and downstream feature importance'),
    'P238':('Compared absolute differences between the two reported allele scores at cis-SNPs within 500 bases of associated splice sites and compared query distributions with matched controls.', 'Splice-proximal RNA-binding effects in two human cohorts'),
}
PRIMARY = {'P154':55,'P238':15}
PAPER_NOTES = {
    'P154':'Eight model-specific annotation columns cover six RBPs. The 15 published analysis splits reproduce all 34 feature means and all 23 plotted quantitative bars. The 208,981-row quick-start example is randomly generated. Participant-level historical annotations remain unavailable.',
    'P238':'Both reported allele scores and all 29 published significant P values were recovered from Table S3. The matched control draws remain unavailable. The 16 BGVEX curves match 1,600 of 1,600 sampled points. The 13 curves labeled CMC match 223 of 1,300 CMC points and all 1,300 corresponding BGVEX points within the stated tolerances.',
}
PRIORITY = ('**Prioritize LOVD for the APC and JAG1 variant-curation studies.** P206 used a May 2022 APC download and reconciled it with ClinVar. '
            'P232 attributed two benign or likely benign and six pathogenic or likely pathogenic JAG1 controls to LOVD. '
            'Check the published variant tables and the recorded database date against the LOVD3 export or API used at each installation. '
            'The source is public and individual databases specify their sharing terms. MaxQuant (six papers), Guppy (five) and DRAGEN (four) still need their original distributions or compatible platform. '
            'BCL Convert, Harmony imaging and MSFragger each have three uses and need their corresponding software. '
            'At the recent rate of roughly 21 families per active day, 226 remaining would take about 11 further active days if access and difficulty stayed comparable. '
            '[APC study](https://doi.org/10.1016/j.ajhg.2024.09.002) · [JAG1 controls](https://doi.org/10.1016/j.ajhg.2024.06.011) · '
            '[LOVD releases](https://lovd.nl/3.0/download) · [Database access](https://lovd.nl/3.0/faq)')
raw_git, sha = prior.raw_git, prior.sha


def read(name):
    return json.loads((ROOT/DIR/name).read_bytes())


def totals():
    old=prior.totals()
    return dict(old,scoped_families=old['scoped_families']+1,native=old['native']+1,missing_labels=old['missing_labels']-1)


def source_record(cache):
    verify_fixed_cohort(ROOT,ROOT/DATA,json.loads(raw_git(BASE,META[0])))
    record=audit(cache)
    require(record==read('PAPERS-SOURCE-ROLES.json') and record['articles_checked']==250
            and set(record['applied'])==set(record['matches'])==set(METHODS), 'Complete source cohort or tool attribution changed')
    a,b=[record['matches'][p] for p in METHODS]
    require([v['paragraph_index'] for v in a['body']]==[11] and [v['paragraph_index'] for v in a['named_method_sections']]==[55]
            and [v['paragraph_index'] for v in b['body']]==[15,31] and a['method_references']==['CR43'] and b['method_references']==['bib57'],
            'The application, named method or primary software citation changed')
    return record


def source_rows(papers,ledger,record):
    for paper in papers:
        pid=paper['paper_id']
        if pid not in METHODS:
            continue
        src=record['matches'][pid]
        role,=[v for v in src['body']+src['named_method_sections'] if v['paragraph_index']==PRIMARY[pid]]
        require(src['pmcid']==paper['pmcid'] and src['xml_sha256']==paper['xml_sha256'],'Source identity changed at '+pid)
        item,=[r for r in paper['tools'] if r['tool_id']==TOOL]
        review,=[r for r in ledger['reviews'] if r['tool_id']==TOOL and r['pmcid']==paper['pmcid']]
        for row in (item,review):
            require(row['evidence_paragraph_sha256']==role['paragraph_sha256'],'Reviewed anchor changed at '+pid)
            evidence=dict(record=SOURCE,role='applied',study_comparison=DIR+'STUDY-COMPARISON.json')
            if 'source_role_qualification' in row:
                evidence['previous_source_review']=row['source_role_qualification']
            row.update(evidence_section=role['section'],use_summary=METHODS[pid][0],analysis_role=METHODS[pid][1],
                       implementation_scope_note=PAPER_NOTES[pid],source_role_qualification=evidence)

def handover(raw):
    first, intro, *sections=raw.decode().split('\n\n')
    for template,key in [('**{} tool families**','scoped_families'),('{} native Java','native'),('{} missing labels','missing_labels'),('{:,} cataloged paper–tool observations','observations')]:
        old=template.format(prior.totals()[key])
        require(intro.count(old)==1,'Previous handover census differs')
        intro=intro.replace(old,template.format(totals()[key]))
    old=prior.REGISTRY.removeprefix('docs/literature/')
    require(old in intro and sections.count(prior.PRIORITY)==1,'Previous family handover differs')
    intro=intro.replace(old,REGISTRY.removeprefix('docs/literature/'))
    summary=DETAIL+' [Commands](deepripe/README.md) · [Paper comparisons](deepripe/PAPERS.md)'
    paper_notes='\n'.join(f'- **{pid}** {note}' for pid,note in PAPER_NOTES.items())
    return '\n\n'.join([first,intro,summary,paper_notes,ACTION,PRIORITY,*[s for s in sections if s!=prior.PRIORITY]]).encode()


def transition(cache):
    before={p:raw_git(BASE,p) for p in [*META,SUMS,HANDOVER,prior.REGISTRY]}
    papers,inventory,summary,ledger,registry=[json.loads(before[p]) for p in [*META[:3],META[7],prior.REGISTRY]]
    require(validate(papers,inventory,summary,ledger,registry)==prior.totals(),'Previous catalog differs')
    record=source_record(cache)
    gate=qualify()
    item,=[r for r in inventory if r['id']==TOOL]
    provider,=[r for r in registry if r['id']==TOOL]
    require(item['papers']==list(METHODS) and item['implementation_status']==provider['current_coverage']=='missing','Previous family anchor differs')
    source_rows(papers,ledger,record)
    status='native-subset-validated'
    provider.update(current_coverage=status,existing_source=ENTRY,coverage_note=DETAIL)
    item.update(provider,implementation_status=status,implementation_source=ENTRY,implementation_scope=DETAIL,validation_note=ACTION,
                paper_count=len(METHODS),papers=list(METHODS),public_commands=COMMANDS,native_commands=NATIVE,upstream_commands=UPSTREAM,
                public_CLI_available=True,global_CLI_dispatch_available=True,current_qualification=SCOPE,source_role_qualification=SOURCE,
                current_documentation='docs/'+GUIDE,new_scoped_integration_credit=1,new_native_family_credit=1,new_upstream_family_credit=0)
    n=totals()
    statuses=Counter(r['implementation_status'] for r in inventory)
    summary.update(current_effective_registry=REGISTRY,deepripe_scope=SCOPE,implementation_status_counts=dict(statuses),
                   paper_tool_observations=n['observations'],reviewed_tool_uses=n['reviewed_uses'])
    summary['integration_family_counts'].update(scoped=n['scoped_families'],native=n['native'],
                                               including_existing_adapters=n['scoped_families']+statuses['existing-adapter'])
    checks=reconcile_named_coverage(inventory,registry)
    require(not any(checks['provider_fields_corrected'].values()) and validate(papers,inventory,summary,ledger,registry)==n,'New census differs')
    for rows,path,key in ((inventory,META[1],'id'),(registry,prior.REGISTRY,'id'),(ledger['reviews'],META[7],'tool_id')):
        old=json.loads(before[path])
        if path==META[7]:
            old=old['reviews']
        require([r for r in rows if r[key]!=TOOL]==[r for r in old if r[key]!=TOOL],'Unrelated record changed in '+path)
    def unrelated(rows):
        return [dict(p,tools=[r for r in p['tools'] if r['tool_id']!=TOOL]) for p in rows]
    require(unrelated(papers)==unrelated(json.loads(before[META[0]])),'Unrelated original paper changed')
    gate.update(counts=n,previous_catalog=BASE,source_role_record=SOURCE,previous_status='missing',new_native_family_credit=1,new_upstream_family_credit=0,
                qualified_family_credit=1,new_observations=0,applied_papers=list(METHODS),quantitatively_checked_papers=list(METHODS),
                status=status,implementation_scope=DETAIL,required_actions=ACTION,paper_notes=PAPER_NOTES)
    after={k:encode(v) for k,v in zip([*META[:3],META[7],SCOPE,REGISTRY],[papers,inventory,summary,ledger,gate,registry])}
    after[HANDOVER]=handover(before[HANDOVER])
    counts=(f"250 papers · 572 named tools · {n['scoped_families']} validated families ({n['native']} native, "
            f"{n['upstream']} upstream) · {n['reviewed_uses']:,} of {n['observations']:,} uses reviewed · {n['missing_labels']} missing labels")
    notice=('DeepRiPe RNA-binding effects in human variant studies',counts,DETAIL+' '+' '.join(PAPER_NOTES.values()),ACTION,GUIDE,NOTICE,prior.NOTICE)
    after.update(publish_review_views(before,META,papers,inventory,summary,[(item,METHODS)],None,notice))
    update_checksums(before,after)
    return before,after


def check_references():
    checked={}
    for name in ('NATIVE-REFERENCES.json','ORIGINAL-REFERENCES.json','STUDY-REFERENCES.json'):
        record=read(name)
        if name=='STUDY-REFERENCES.json':
            require(record['objects']==115 and record['bytes']==68788122,'Complete study source count or bytes changed')
        else:
            require(record['status']=='PASS','Reference validation did not finish: '+name)
        refs=record['objects']
        if not isinstance(refs,list):
            refs=record['references']
        pairs=set()
        for r in refs:
            uri=r.get('uri',r.get('gcs',''))
            gen=str(r['generation'])
            size=r.get('bytes',r.get('gcs_bytes',0))
            require(uri.startswith('gs://') and gen.isdecimal() and size>0 and len(r['sha256'])==64
                    and r['full_generation_readback_verified'] and (uri,gen) not in pairs and (uri+'#'+gen) in r['restore'],
                    'Reference has no unique verified generation: '+name)
            pairs.add((uri,gen))
        checked[name]=len(refs)
    require(checked['NATIVE-REFERENCES.json']==6 and checked['ORIGINAL-REFERENCES.json']==17 and checked['STUDY-REFERENCES.json']==115,
            'Complete public source and model generations missing')
    split=read('P154-SPLITS-GCS.json')
    require(split['status']=='PASS' and split['rows']==510 and split['features']==34 and split['splits']==15
            and split['bytes']==37282 and split['generation']=='1796597512376311' and split['full_generation_readback_verified']
            and split['uri']+'#'+split['generation'] in split['restore'], 'Independently restored split-importance table differs')
    return checked


def qualify():
    build=read('BUILD.json')
    digest=build['jar_sha256']
    commit=build['tested_implementation_commit']
    require(digest=='d551a018b04de6afd7ba5d655348ef787269540869cb0fa48bf09bec07700801' and build['jar_bytes']==251394181
            and commit=='489f08b862d3f28b5da3bfed2ac110430cebb512' and build['status']=='PASS' and not build['hosted_actions_used']
            and sum(build['unit_and_regression_test_counts'].values())==11 and len(build['windows_checks'])==7
            and set(build['packaged_commands'])=={v.split()[1] for v in COMMANDS},'Release identity, tests or public routes changed')
    hashes={}
    for path,expected in build['implementation_files'].items():
        source=raw_git(commit,path)
        hashes[path]=sha(source)
        expected_hashes={hashes[path],sha(source.replace(b'\r\n',b'\n').replace(b'\n',b'\r\n'))}
        require(expected in expected_hashes,'Immutable build source changed: '+path)
        if path.startswith('src/main/resources/'):
            require(build['verified_packaged_entries'][path.removeprefix('src/main/resources/')] in expected_hashes,
                    'Packaged resource differs: '+path)
    originals=read('ORIGINAL-COMPARISON.json')
    native=read('NATIVE-COMPARISON.json')
    study=read('STUDY-COMPARISON.json')
    paired=read('PAIRED-COMPARISON.json')
    diagnostic=read('ORIGINAL-DIAGNOSTICS.json')
    require(all(r['status']=='PASS' and r['jar_sha256']==digest for r in (originals,native,study,paired,diagnostic)),
            'A scientific receipt belongs to a different producer')
    preds=originals['cases']
    orig=preds['p238_observed']
    unchanged=preds['p238_unchanged_source']
    require(orig['all_keys_match'] and orig['rows']==24708 and orig['variant_cases']==174 and orig['released_raw_probabilities']==49416
            and orig['above_1e_5']==0 and unchanged['variant_cases']==83 and unchanged['probabilities']==23572 and unchanged['above_1e_5']==0
            and originals['outside_reported_genomic_allele_pair_excluded']==181 and originals['all_source_variant_cases']==438
            and preds['original_mbnl1']['all_keys_match'] and preds['original_mbnl1']['max_absolute_difference_from_printed_notebook']<4e-9
            and preds['selected_ids']['rows']==284 and preds['selected_ids']['all_keys_match'],'Real original model results or study bounds changed')
    runtime=read('ORIGINAL-RUNTIME.json')
    clean=runtime['clean_independent_install']
    require(runtime['status']=='PASS' and runtime['source_commit']==originals['source_commit']=='278402c27f74f57bdc82c4b57d8e6d49ede647e1'
            and runtime['deployed_hdf5_weights']==11 and runtime['qualified_versions']['tensorflow']=='1.1.0'
            and runtime['qualified_versions']['keras']=='2.2.4' and clean['passed'] and clean['fresh_prediction_tsv_byte_identical'],
            'Original runtime or independent install quit before result verification')
    dr=diagnostic['cases']
    require(len(dr)==7 and all(r['expected_exit']==r['observed_exit'] and not r['has_synthetic_prediction_output'] for r in dr.values())
            and Counter(r['observed_exit'] for r in dr.values())=={3:4,2:3},'Original diagnostics differ')
    groups=native['cases']
    for cases in groups.values():
        for case in cases.values():
            require(case['all_ordered_identifiers_and_source_channels_equal'] and case['all_raw_signed_and_absolute_scores_equal']
                    and case['score_observations']==case['present']+case['missing'],'Native variant, model or score value differs')
    h=groups['hdf']
    require(all(h[k]['source_dtype']=='float16' and not h[k]['source_has_altscore'] and h[k]['channels']==201
                and h[k]['variants']==h[k]['released_rows_with_any_abs_delta_at_least_0_25']==n
                and h[k]['score_observations']==201*n for k,n in [('plus',10842),('minus',11278)])
            and h['threshold_before_channel_selection']['rows_selected_by_all_source_channels']==1651
            and h['threshold_before_channel_selection']['selected_qki_rows_below_threshold']==1534
            and groups['parquet']['author_parquet']['score_observations']==1671848
            and [groups[k]['predictions']['score_observations'] for k in ('p238-chain','mbnl1-chain')]==[24708,4]
            and groups['study-chain']['workbook_chain']['score_observations']==62196,'Full score sources or normal entrypoint chains differ')
    p154,p238=study['P154'],study['P238']
    figures=study['published_figures']
    require(p154['splits']==15 and p154['features']==34 and p154['split_feature_rows']==510 and p154['DeepRiPe_features']==8
            and p154['all_keys_status_and_plot_labels_equal'] and p154['max_abs_errors']['max_mean_all_34']<6e-20
            and figures['P154']['within_figure_tolerance']==23 and figures['P154']['max_abs_error']<1.41e-7
            and p238['score_rows']==62196 and p238['original_reported_score_cells']==124392 and p238['all_original_score_cells_equal']
            and p238['all_signed_and_absolute_differences_equal'] and p238['model_RBP_cohort_rows']==284 and p238['max_group_mean_abs_error']<3.5e-17
            and p238['all_reported_p_values_equal'] and (p238['reported_significant_CMC'],p238['reported_significant_BGVEX'],p238['shared_RBPs'])==(13,16,12)
            and not p238['matched_control_draw_ids_and_scores_available']
            and figures['P238']['BGVEX']['matching_own_cohort_probes']==1600 and figures['P238']['CMC']['matching_own_cohort_probes']==223
            and figures['P238']['CMC']['matching_other_cohort_probes']==1300,'Released study estimates, figures or original matched control availability differs')
    require(paired['pair_rows']==87 and paired['max_absolute_p_difference']<2e-16
            and {'seven','seventy','ties','zeros'}<=paired['r'].keys(), 'Independent signed-rank results differ')
    return dict(jar_sha256=digest,jar_bytes=build['jar_bytes'],source_commit=commit,source_sha256=hashes,
                public_commands=COMMANDS,native_commands=NATIVE,upstream_commands=UPSTREAM,
                upstream_commit=runtime['source_commit'],reference_generations=check_references(),
                source_score_cells=4446120,software_fixture_score_cells=1671848,study_reported_probabilities=124392,
                study_reported_p_values=29,study_feature_values=510,independently_checked_original_allele_changes=174,
                original_unchanged_inputs=83,excluded_from_original_prediction=181,
                evidence_sha256={f:sha((ROOT/DIR/f).read_bytes()) for f in EVIDENCE})


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--xml-cache',type=Path,required=True)
    p.add_argument('--stage',choices=['source','qualified'],default='qualified')
    p.add_argument('--apply',action='store_true')
    args=p.parse_args()
    if args.stage=='source':
        source_record(args.xml_cache)
        print('Verified all 250 XML checksums, both named paper uses, cited methods and original paragraph anchors.')
    else:
        missing=[f for f in [*EVIDENCE,'PAPERS.md'] if not (ROOT/DIR/f).is_file()]
        if missing:p.exit(3,'SKIP3. Outstanding evidence: '+', '.join(missing)+'\n')
        before,after=transition(args.xml_cache)
        update_outputs(ROOT,DATA,SUMS,before,after,args.apply)
        print(json.dumps(totals(),sort_keys=True))
