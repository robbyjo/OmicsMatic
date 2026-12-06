"""Qualify ColabFold on its documented four-paper scope and regenerate the fixed-cohort catalog."""
import argparse
from collections import Counter
import json
import subprocess
from pathlib import Path

import washu_catalog as prior
from catalog_count_invariants import validate
from catalog_current_coverage import reconcile_named_coverage
from catalog_fixed_cohort import verify_fixed_cohort
from illumina_study_catalog import update_checksums
from majiq_catalog import encode
from paper_role_publication import publish_review_views, require, update_outputs
from colabfold.study_sources import audit

ROOT, META, DATA, SUMS, HANDOVER = prior.ROOT, prior.META, prior.DATA, prior.SUMS, prior.HANDOVER
BASE = 'cec1de199957c4043eea6513a580eb243c750034'
DIR = 'docs/literature/colabfold/'
SOURCE, SCOPE, REGISTRY = [DIR+s for s in ('PAPERS-SOURCE-ROLES.json','CATALOG-SCOPE.json','REGISTRY.json')]
GUIDE, ENTRY = 'literature/colabfold/README.md', 'src/main/java/org/jlinalg/cli/ColabfoldCli.java'
TOOL, NOTICE = 'colabfold','colabfold-notice'
NATIVE = ['colabfold '+s for s in ('scores','distances','compare-structures')]
UPSTREAM = ['colabfold '+s for s in ('predict-original','relax-original')]
COMMANDS = NATIVE + UPSTREAM
EVIDENCE = ['PAPERS-SOURCE-ROLES.json','BUILD.json','NATIVE-SCORES-COMPARISON.json','NATIVE-SCORES-REFERENCES.json',
            'STUDY-COMPARISON.json','STUDY-P028-PAE.json','STUDY-REFERENCES.json',
            'ORIGINAL-COMPARISON.json','ORIGINAL-DIAGNOSTICS.json','ORIGINAL-REFERENCES.json','ORIGINAL-RUNTIME.json','MSA-REFERENCES.json']
DETAIL = ('ColabFold ranks and summarizes saved prediction confidence, measures Cα distances and compares aligned structures. '
          'The native score reader matched the ranking logs, residue confidence and aligned errors from 20 published human models and fresh v1.5.5 controls. '
          'The original v1.5.5 runtime supports offline prediction and relaxation for the reference human study proteins. '
          'Native Cα distances matched independent calculations on all 127,802 requested residue pairs, including missing coordinates, '
          'and all 8,782 rigid-fit residuals agreed within 10⁻¹² Å.')
ACTION = ('Use the recorded rank and saved score precision when interpreting close models. Missing ipTM or chain boundaries can leave the ranking unresolved. '
          'Original inference needs a compatible offline alignment, weights and runtime. For SKIP3 restore the indicated input. '
          'For FAIL2 check the model, chain identifiers, residue numbering and diagnostics before retrying in a fresh directory.')
METHODS = {
    'P017': ('Used ColabFold to predict structures for a representative protein catalogue and annotate confidence.', 'Protein catalogue structure prediction'),
    'P026': ('Used ColabFold v1.5.2 for structural modelling of study protein complexes.', 'Protein-complex structure prediction'),
    'P028': ('Predicted three overlapping human apoB100 fragments with AlphaFold2 through ColabFold as inputs to cryo-EM and molecular-dynamics refinement.', 'Human apoB100 structural model building'),
    'P232': ('Used ColabFold v1.5.5 with MMseqs2 for JAG1–NOTCH2 structural modelling and reported pTM scores for the JAG1 series.', 'Human JAG1 structure and prediction confidence'),
}
PRIMARY = {'P017':71,'P026':53,'P028':22,'P232':25}
PAPER_NOTES = {
    'P017':'The source documents protein-catalogue modelling. Validation for this paper is limited to literature evidence.',
    'P026':'The source identifies ColabFold v1.5.2 for its complex models. Validation for this paper is limited to literature evidence.',
    'P028':'The three apoB100 predictions seeded subsequent refinement. The primary deposited model reproduces all 446 published crosslink distances at their printed precision. Among 145 high-confidence pairs, published tables place 88 within 20 Å and the two deposited models place 86. Both give 132 within 50 Å. Three rank-one PAE images survive, while raw prediction scores remain unavailable.',
    'P232':'The paper reports pTM 0.777 and ipTM 0.795 for JAG1–NOTCH2 and nine JAG1 pTM values. Its original ranked models, alignment and numerical confidence files remain unavailable. Independent original v1.5.5 predictions and deposited reference-structure checks are reported separately.',
}
PRIORITY = ('**Prioritize DeepRiPe for the P154 and P238 human variant analyses.** P154 used RNA-binding predictions in rare-variant association tests. '
            'P238 compared naturally observed splice-proximal alleles against controls. The original code, six published cell-line model sets and precomputed human annotations provide independent checks. '
            'MaxQuant (six papers), Guppy (five) and DRAGEN (four) have higher reuse and need the original distribution or compatible platform. '
            'BCL Convert, Harmony imaging and MSFragger each have three uses and require their respective runnable software. '
            'The catalog grew from 201 to 324 validated families between December 1 and December 6, 2026. At roughly 21 families per active day, the remaining 227 would take about 11 more active days if access and difficulty stayed comparable. '
            '[P154](https://doi.org/10.1038/s41588-024-01919-z) · [P238](https://doi.org/10.1016/j.ajhg.2024.06.001) · '
            '[Original DeepRiPe code](https://github.com/ohlerlab/DeepRiPe) · [Released models](https://github.com/HealthML/faatpipe/tree/master/data/deepripe_models) · '
            '[Human variant annotations](https://doi.org/10.5281/zenodo.6912352)')
raw_git, sha = prior.raw_git, prior.sha


def read(name):
    return json.loads((ROOT/DIR/name).read_bytes())


def totals():
    old=prior.totals()
    return dict(old, scoped_families=old['scoped_families']+1,native=old['native']+1,missing_labels=old['missing_labels']-1)


def source_record(cache):
    verify_fixed_cohort(ROOT,ROOT/DATA,json.loads(raw_git(BASE,META[0])))
    record=audit(cache)
    require(record==read('PAPERS-SOURCE-ROLES.json') and record['articles_checked']==250 and set(record['applied'])==set(METHODS)
            and set(record['matches'])==set(METHODS)|{'P052'} and not record['matches']['P052']['body']
            and 'P052' in record['additional_citation_linked'] and record['matches']['P052']['body_citation_contexts']
            and record['applied']['P026']['version']=='1.5.2' and record['applied']['P232']['version']=='1.5.5',
            'The four named applications and additional citation-linked prediction context must match frozen XML')
    return record


def source_rows(papers,ledger,record):
    for paper in papers:
        pid=paper['paper_id']
        if pid not in METHODS:
            continue
        source=record['matches'][pid]
        role,=[r for r in source['body'] if r['paragraph_index']==PRIMARY[pid]]
        require(source['pmcid']==paper['pmcid'] and source['xml_sha256']==paper['xml_sha256'],'Article source changed at '+pid)
        observation,=[r for r in paper['tools'] if r['tool_id']==TOOL]
        review,=[r for r in ledger['reviews'] if r['tool_id']==TOOL and r['pmcid']==paper['pmcid']]
        for row in (observation,review):
            require(row['evidence_paragraph_sha256']==role['paragraph_sha256'],'Primary paragraph changed at '+pid)
            evidence=dict(record=SOURCE,role='applied',scope='literature evidence only' if pid in ('P017','P026') else 'human study comparisons')
            if pid in ('P028','P232'):
                evidence['study_comparison']=DIR+'STUDY-COMPARISON.json'
            if 'source_role_qualification' in row:
                evidence['previous_source_review']=row['source_role_qualification']
            row.update(evidence_section=role['section'],use_summary=METHODS[pid][0],analysis_role=METHODS[pid][1],implementation_scope_note=PAPER_NOTES[pid],
                       source_role_qualification=evidence)


def handover(raw):
    first, intro, *sections=raw.decode().split('\n\n')
    for template,key in [('**{} tool families**','scoped_families'),('{} native Java','native'),('{} missing labels','missing_labels'),('{:,} cataloged paper–tool observations','observations')]:
        old=template.format(prior.totals()[key])
        require(intro.count(old)==1,'Previous handover census differs')
        intro=intro.replace(old,template.format(totals()[key]))
    old=prior.REGISTRY.removeprefix('docs/literature/')
    require(old in intro and sections.count(prior.PRIORITY)==1,'Previous family handover differs')
    intro=intro.replace(old,REGISTRY.removeprefix('docs/literature/'))
    summary=DETAIL+' [Commands](colabfold/README.md) · [Paper comparisons](colabfold/PAPERS.md)'
    paper_notes='\n'.join(f'- **{pid}** {note}' for pid,note in PAPER_NOTES.items())
    return '\n\n'.join([first,intro,summary,paper_notes,ACTION,PRIORITY,*[s for s in sections if s!=prior.PRIORITY]]).encode()


def transition(cache, include_followup=True):
    before={p:raw_git(BASE,p) for p in [*META,SUMS,HANDOVER,prior.REGISTRY]}
    papers,inventory,summary,ledger,registry=[json.loads(before[p]) for p in [*META[:3],META[7],prior.REGISTRY]]
    require(validate(papers,inventory,summary,ledger,registry)==prior.totals(),'Previous catalog differs')
    record=source_record(cache)
    gate=qualify(include_followup=include_followup)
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
    summary.update(current_effective_registry=REGISTRY,colabfold_scope=SCOPE,implementation_status_counts=dict(statuses),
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
                qualified_family_credit=1,new_observations=0,applied_papers=list(METHODS),quantitatively_checked_papers=['P028','P232'],literature_only_papers=['P017','P026'],additional_citation_context={'P052':'Cites ColabFold while describing AlphaFold2-derived structures. The origin of the predictions is unspecified.'},
                status=status,implementation_scope=DETAIL,required_actions=ACTION,paper_notes=PAPER_NOTES)
    after={k:encode(v) for k,v in zip([*META[:3],META[7],SCOPE,REGISTRY],[papers,inventory,summary,ledger,gate,registry])}
    after[HANDOVER]=handover(before[HANDOVER])
    counts=(f"250 papers · 572 named tools · {n['scoped_families']} validated families ({n['native']} native, "
            f"{n['upstream']} upstream) · {n['reviewed_uses']:,} of {n['observations']:,} uses reviewed · {n['missing_labels']} missing labels")
    notice=('ColabFold prediction confidence and human protein structure comparisons',counts,DETAIL+' '+' '.join(PAPER_NOTES.values()),ACTION,GUIDE,NOTICE,prior.NOTICE)
    after.update(publish_review_views(before,META,papers,inventory,summary,[(item,METHODS)],None,notice))
    update_checksums(before,after)
    return before,after


def reference_rows(records):
    require(records and len({(r['uri'],str(r['generation'])) for r in records})==len(records),
            'Repeated or missing restored reference generation')
    for r in records:
        require(r['bytes']>0 and len(r['sha256'])==64 and r['full_generation_readback_verified'] and
                r['uri']+'#'+str(r['generation']) in r['restore'],'Incomplete generation-specific recovery manifest')
    return sum(r['bytes'] for r in records)


def check_scores():
    proof=read('NATIVE-SCORES-COMPARISON.json')
    cases=proof['cases']
    four={'1dk8_A','1ef1_D','1egw_B','1fcz_A'}
    require(proof['status']=='PASS' and proof['zip_entrypoint']['all_three_tables_byte_equal'] and
            all(cases[k]['models']==5 and cases[k]['original_version']=='1.5.1' for k in four) and
            all(c['original_version']=='1.5.5' for k,c in cases.items() if k not in four) and
            cases['direct-orthologs']['models']==2,'Four released human jobs and the newly generated 1.5.5 controls are required')
    sums=Counter()
    for k,c in cases.items():
        rows=c['rows']
        differences=c['max_absolute_difference']
        require(rows['ranked_logs_matched']==c['models'] and rows['plddt_residues']>0 and rows['pae_values']>0 and
                rows['directed_chain_blocks']>=c['models'] and rows['separate_rank1_pae_values']>0 and
                differences['mean_plddt']<1e-10 and differences['pdb_bfactor_to_score_json']<=0.011 and
                differences['directed_block_mean_pae']<1e-10 and c['rank_outcomes'].get('different',0)==0,
                'Rank, confidence or PAE comparison failed for '+k)
        sums.update(rows)
    ref=read('NATIVE-SCORES-REFERENCES.json')
    require(reference_rows([ref])==2632574 and ref['status']=='PASS' and set(ref['human_chains'])==four and
            ref['original_members']==56,'Original human result archive is not fully recoverable')
    return proof['jar_sha256'],dict(sums)


def check_studies():
    study=read('STUDY-COMPARISON.json')
    p028,p232=study['p028'],study['p232']
    main=p028['high_confidence_common_by_domain']['all']
    unique=p028['unique_published_pair_vs_deposited_coordinate']
    require(study['status']=='PASS' and
            (main['n'],main['paper_20'],main['paper_50'],main['deposited_20'],main['deposited_50'])==(145,88,132,86,132) and
            len(p028['author_table_vs_deposited_coordinates'])==5 and
            [unique[k]['within_rounding_0_05_angstrom'] for k in ('9EA7','9EAG')]==[446,21] and
            [p028['all_lysine_geometry'][k]['within_20_angstrom'] for k in ('9EA7','9EAG')]==[848,865],
            'Deposited apoB100 refinements or the released crosslink results differ')
    distances=study['coordinate_distances'].values()
    fits=study['structure_fits'].values()
    require(len(distances)==8 and sum(r['native_rows'] for r in distances)==127802 and
            all(r['native_rows']==r['pairs'] and r['ordered_coordinates_and_present_amino_acids_equal'] and
                r['max_abs_error_angstrom']<6e-14 for r in distances) and
            len(fits)==4 and sum(r['native_residuals'] for r in fits)==8782 and
            all(r['max_abs_residual_error_angstrom']<1e-12 for r in fits),
            'An independent structure fit or ordered distance observation differs')
    require(p232['published_complex']=={'pTM':0.777,'ipTM':0.795,'weighted_score_from_published_scalars':0.7914}
            and len(p232['published_table_S4_pTM'])==9,'Published JAG1/NOTCH2 score measurements changed')
    panel=read('STUDY-P028-PAE.json')
    require(panel['status']=='PASS' and panel['rank_shown']==1 and panel['score_scale_angstrom']==[0,30] and
            len(panel['results'])==3 and all(r['sampled_pixels']==32761 for r in panel['results']),
            'Require all three calibrated, figure-only PAE measurements')
    refs=read('STUDY-REFERENCES.json')
    require(reference_rows(refs['references'])==refs['bytes']==66344897 and len(refs['references'])==refs['objects']==26,
            'Real study source generations or byte counts differ')
    msa=read('MSA-REFERENCES.json')
    require(msa['status']=='PASS' and reference_rows(msa['references'])==msa['total_bytes'] and
            msa['upstream_1_5_5']['lengths']==[301,195] and msa['occupancy']['serialized_rows']==37799
            and msa['occupancy']['both_chains']==1749,'Original alignment and chain parsing are unverified')
    return study['jar_sha256']


def validate_build(build):
    require(build['status']=='PASS' and build['hosted_actions_used'] is False and
            set(build['packaged_commands'])=={c.split()[1] for c in COMMANDS} and
            sum(build['unit_and_regression_test_counts'].values())>=35 and
            len(build['verified_packaged_entries'])>=10,'Source and packaged ColabFold tests must pass')
    commit=build['tested_implementation_commit']
    files=subprocess.check_output(['git','ls-tree','-r','--name-only',commit,'src'],cwd=ROOT).decode().splitlines()
    selected=[p for p in files if '/Colabfold' in p or '/colabfold/' in p or p.endswith('/JLinAlgCli.java')]
    require(ENTRY in selected and all(any(p.endswith(x) for p in selected) for x in
            ('ColabfoldScores.java','ColabfoldScoresData.java','ColabfoldCoordinates.java','original.py','release.json')),
            'Source commit is missing a qualified scientific implementation')
    digests={p:sha(raw_git(commit,p)) for p in selected}
    for path in selected:
        if path.startswith('src/main/resources/'):
            data=raw_git(commit,path)
            windows=sha(data.replace(b'\r\n',b'\n').replace(b'\n',b'\r\n'))
            require(build['verified_packaged_entries'][path.removeprefix('src/main/resources/')] in {digests[path],windows},
                    'Packaged resource differs from immutable Git source at '+path)
    return digests



def compatible(build, producer):
    if producer==build['jar_sha256']:
        return
    other=build['study_validation_package']
    require(producer==other['jar_sha256']=='896386ab15cae30d415eb39dace8f97a4d8fe56a086ee5f9768d2834f7603bce'
            and other['changed_entries']==['org/jlinalg/cli/ColabfoldOriginal.class']
            and other['unchanged_entries']==len(build['verified_packaged_entries'])-1,
            'Earlier scientific package lacks equivalence for checked scientific classes and original resources')


def check_reconstruction(build):
    prediction=read('STUDY-P232-PREDICTION.json')
    for k in ('prediction_jar_sha256','coordinate_jar_sha256'):
        compatible(build,prediction[k])
    require(prediction['status']=='PASS' and prediction['input_a3m_sha256']==read('MSA-REFERENCES.json')['input']['a3m_sha256']
            and prediction['fresh_confidence']['PAE_dimensions']==[496,496] and prediction['submitted_a3m']['sequence_records']==37799
            and [r['observed_pairs'] for r in prediction['dimensions']]==[301,191]
            and {r['case'] for r in prediction['comparisons']}=={'ligand_only','receptor_only','ligand_fit_receptor_held_out'}
            and all(r['native_vs_numpy_max_error_angstrom']<2e-5 for r in prediction['comparisons'])
            and prediction['interface_CA_contact_cutoff_angstrom']==8,'The fresh human model and historical homolog comparator differ')
    return prediction


def check_upstream(build):
    runtime=read('ORIGINAL-RUNTIME.json')
    clean=runtime['clean_independent_install']
    require(runtime['status']=='PASS' and runtime['source_commit']=='675f93a44eee6589a003164b047e7d4183073d1e'
            and runtime['colabfold']=='1.5.5' and runtime['alphafold_colabfold']=='2.3.6'
            and clean['passed'] and clean['same_installed_versions'] and clean['complete_pip_distribution_hashes']==72
            and clean['complete_conda_compressed_distribution_hashes']==41,'Original runtime release identity or independent installation differs')
    diagnostics=read('ORIGINAL-DIAGNOSTICS.json')
    expected={'missing-python':3,'missing-weights':3,'missing-msa':3,'wrong-uniprot-target':2,'wrong-chain-lengths':2,
              'zero-models':2,'zero-seeds':2}
    require(diagnostics['status']=='PASS' and diagnostics['jar_sha256']==build['jar_sha256'] and
            all(diagnostics['cases'][k]['observed_exit']==v and diagnostics['cases'][k]['published_scientific_files']==0
                for k,v in expected.items()),'Original missing-input, invalid configuration, or target diagnostics differ')
    original=read('ORIGINAL-COMPARISON.json')
    compatible(build,original['jar_sha256'])
    controls=original['cases']
    require(original['status']=='PASS' and 'separate_amber' in controls and len(controls)>=5,
            'Independent original predictions and relaxation are missing')
    models=[]
    require(controls.keys()==original['case_producers'].keys() and {'mono','complex','orthologs','apob','separate_amber','final_monomer','final_amber'}<=controls.keys(),
            'Require the original human predictions plus final-package repeat controls')
    for entry,digest in original['identical_original_resources_across_producers'].items():
        require(digest==build['verified_packaged_entries'][entry],'Release worker identity changed')
    for name,c in controls.items():
        compatible(build,original['case_producers'][name])
        if name in ('separate_amber','final_amber'):
            require(c['direct_vs_packaged']['heavy_atoms']==c['direct_vs_direct_repeat']['heavy_atoms']>0,
                    'Amber relaxation original control has inconsistent atom identity')
            continue
        require(c['original_a3m_and_complete_aligned_error_byte_identical'] and c['source_figures_byte_identical']>0
                and set(c['config_differences'])<={'host_url'},'The saved configuration, alignment or figures differ for '+name)
        for m in c['models']:
            require(m['score_file_byte_identical'] and m['pae_cells']==m['residues']**2 and m['structure']['byte_identical']
                    and m['structure']['max_atom_distance_angstrom']==0,'Original score or unrelaxed coordinates differ')
            models.append(m)
    require(len(models)>=5 and any(len(c.get('models',[]))==2 for c in controls.values()) and
            controls['separate_amber']['direct_vs_packaged']['alpha_carbons']>0 and
            controls['separate_amber']['direct_vs_direct_repeat']['alpha_carbons']>0,
            'Source confidence, comparative ranking or separate Amber controls changed')
    refs=read('ORIGINAL-REFERENCES.json')
    weights=refs['original_parameter_archives']
    require(refs['status']=='PASS' and reference_rows(refs['objects'])>0
            and {r['family'] for r in weights}=={'ptm','multimer_v3'} and
            all(r['full_generation_readback_verified'] and len(r['parameter_files'])==5 and r['generation']
                and len(r['sha256'])==64 and r['bytes']>0 for r in weights),'Original parameters or runtime recovery resources differ')
    return original['jar_sha256'],len(models)


def qualify(include_followup=True):
    build=read('BUILD.json')
    hashes=validate_build(build)
    check_source='326b4b38801ac5ea1d1523af105e7a213a53d968'
    require(build['tested_implementation_commit']==check_source and
            build['jar_sha256']=='78f3f7220f4f56659acd9ea0eabe82fefd0319861331b2f2e582a5089b5e6526'
            and build['jar_bytes']==251310040 and sum(build['unit_and_regression_test_counts'].values())==50
            and len(build['verified_packaged_entries'])==28 and len(build['windows_checks'])==5,
            'The validated implementation commit, package identity or regression suite differs')
    for path,digest in build['implementation_files'].items():
        data=raw_git(check_source,path)
        require(digest in {sha(data),sha(data.replace(b'\r\n',b'\n').replace(b'\n',b'\r\n'))},
                'Build source bytes differ from the immutable Git history for '+path)
        hashes[path]=sha(data)
    score_jar,score_rows=check_scores()
    require(score_jar==build['jar_sha256'] and score_rows['plddt_residues']>=3094 and score_rows['pae_values']>=479876
            and score_rows['ranked_logs_matched']>=25,'Complete historical and current source scores are required')
    study_jar=check_studies()
    compatible(build,study_jar)
    extra='STUDY-P232-PREDICTION.json'
    completed=include_followup and (ROOT/DIR/extra).is_file()
    reconstruction=check_reconstruction(build) if completed else None
    evidence=[*EVIDENCE,extra] if completed else EVIDENCE
    original_jar,predictions=check_upstream(build)
    return dict(jar_sha256=build['jar_sha256'],jar_bytes=build['jar_bytes'],source_commit=check_source,source_sha256=hashes,
                public_commands=COMMANDS,native_commands=NATIVE,upstream_commands=UPSTREAM,
                native_score_jar=score_jar,native_score_comparisons=score_rows,study_coordinate_jar=study_jar,
                human_prediction_followup='validated' if completed else 'in progress',
                human_prediction_jar=reconstruction['prediction_jar_sha256'] if completed else None,
                human_homolog_comparison_jar=reconstruction['coordinate_jar_sha256'] if completed else None,
                original_comparison_jar=original_jar,original_comparison_case_producers=read('ORIGINAL-COMPARISON.json')['case_producers'],original_model_comparisons=predictions,
                evidence_sha256={f:sha((ROOT/DIR/f).read_bytes()) for f in evidence})

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--xml-cache',type=Path,required=True)
    parser.add_argument('--stage',choices=['source','qualified'],default='qualified')
    parser.add_argument('--apply',action='store_true')
    args=parser.parse_args()
    if args.stage=='source':
        source_record(args.xml_cache)
        print('Verified four named applications, two human structural comparisons and the additional P052 citation-linked prediction context across all 250 original articles.')
    else:
        missing=[name for name in [*EVIDENCE,'PAPERS.md'] if not (ROOT/DIR/name).is_file()]
        if missing:parser.exit(3,'SKIP3. Outstanding original evidence: '+', '.join(missing)+'\n')
        before,after=transition(args.xml_cache)
        # A later study result may extend the already published qualification of the same family.
        if args.apply and (ROOT/SCOPE).is_file() and json.loads(after[SCOPE])['human_prediction_followup']=='validated':
            current=json.loads((ROOT/SCOPE).read_bytes())
            if current.get('human_prediction_followup')=='in progress' and current.get('jar_sha256')==json.loads(after[SCOPE])['jar_sha256']:
                _,earlier=transition(args.xml_cache,include_followup=False)
                require(all((ROOT/p).read_bytes()==v for p,v in earlier.items()),'Earlier qualified outputs differ from their reproducible snapshot')
                before={**before,**earlier}
        update_outputs(ROOT,DATA,SUMS,before,after,args.apply)
        print(json.dumps(totals(),sort_keys=True))
