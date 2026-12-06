"""Bind the fixed 250-paper catalog to genuine WashU scientific and source-role evidence."""
import argparse
from collections import Counter
import json
import subprocess
from pathlib import Path

import saw_catalog as prior
from catalog_count_invariants import validate
from catalog_current_coverage import reconcile_named_coverage
from catalog_fixed_cohort import verify_fixed_cohort
from illumina_study_catalog import update_checksums
from majiq_catalog import encode
from paper_role_publication import publish_review_views, require, update_outputs
from washu.study_sources import audit

ROOT, META, DATA, SUMS, HANDOVER = prior.ROOT, prior.META, prior.DATA, prior.SUMS, prior.HANDOVER
BASE = '42698ea038adff04e84e0c069d8f8e2465f07cab'
DIR = 'docs/literature/washu/'
SOURCE, SCOPE, REGISTRY = [DIR+s for s in ('PAPERS-SOURCE-ROLES.json','CATALOG-SCOPE.json','REGISTRY.json')]
GUIDE, ENTRY = 'literature/washu/README.md', 'src/main/java/org/jlinalg/cli/WashuCli.java'
TOOL, NOTICE = 'washu-epigenome','washu-notice'
VERSION_COMMIT = '97a18543afb410c8b03785a37bd22c88082a45e9'
NATIVE = ['washu '+s for s in ('contacts','longrange','states','align-region','prepare-hub')]
UPSTREAM = ['washu render-original']
COMMANDS = NATIVE + UPSTREAM
EVIDENCE = ['PAPERS-SOURCE-ROLES.json','BUILD.json','NATIVE-CONTACT-COMPARISON.json','NATIVE-CONTACT-INDEXED.json','ORIGINAL-COMPARISON.json',
            'ORIGINAL-RUNTIME.json','ORIGINAL-DIAGNOSTICS.json','ORIGINAL-REFERENCES.json','STUDY-COMPARISON.json','STUDY-H1-HISTORICAL.json','STUDY-REFERENCES.json','NATIVE-PROJECTION.json','NATIVE-HUB-VIEW.json']
DETAIL = ('WashU regional genome tracks support contact-matrix extraction, paired BED anchors, comparative alignment projection, '
          'categorical chromatin states and portable data hubs. The original browser renders qualifying local tracks. '
          'Native Java matched all coordinates and scores across 19,667 original contact records. '
          'Eleven direct and packaged original browser views matched in track data and all 16,828,000 rendered pixels.')
ACTION = ('Match the track assembly and browser position before querying. Genomic output is BED zero-based and half-open. '
          'WashU can return raw counts when a selected Hi-C chromosome lacks normalization vectors. An unavailable file-wide '
          'normalization produces an empty table. For SKIP3 restore the input, index or original browser runtime. '
          'For FAIL2 check assembly, track format and diagnostic files before retrying in a fresh directory.')
METHODS = {
    'P003': ('Plotted the chr2 chromatin profile with WashU and IGV and obtained EpiMap bigWig inputs from the WashU portal.', 'Chromatin-profile visualization and data acquisition'),
    'P046': ('Shared the glial-cell hg38 data through a public WashU session.', 'Published data exploration and dissemination'),
    'P053': ('Displayed aligned mammalian cortical regions and their epigenomic tracks, including human and macaque L2/3 IT and FOXP2/RYR3 comparisons.', 'Comparative cortical epigenome visualization'),
    'P089': ('Visualized GM12878 Hi-C maps for the lymphoma analysis using WashU 54.0.4.', 'Regional Hi-C matrix visualization'),
    'P126': ('Displayed 25-state Roadmap chromatin annotations across 127 epigenomes at a type 2 diabetes locus.', 'Human regulatory chromatin-state visualization'),
}
PRIMARY = {'P003':147,'P046':74,'P053':5,'P089':38,'P126':53}
PAPER_NOTES = {
    'P003':'WashU and IGV plotted the H1 chr2:20404583–58108703 profile. The authors’ H1 SPIN source contains 40 intervals and agrees with the printed colour in 861 of 960 columns. The 4DN alternative has 25 intervals and agrees in 558. The authors’ compartment track matches the 4DN file byte for byte and agrees in direction in 919 of 959 columns. The authors separately obtained EpiMap inputs from WashU.',
    'P046':'The public hg38 session distributes 35 tracks. Its four indexed longrange tracks return 306 glial-cell links at the saved viewport, with both anchors visible for 74. The authors cite it in data availability. Their printed figures have separate analysis provenance.',
    'P053':'Fourteen rough and fine genome-alignment queries matched the original browser intervals. The published macaque labels calibrated the human windows. Those windows also tested the marmoset and mouse projections.',
    'P089':'Ten regional matrix queries matched the independent reader. The best tested source-to-figure rank correlations were 0.997, 0.890 and 0.954 for panels 5b–d. The authors reported neither resolution nor normalization. The figure uses GRCh38 and the separate bait-selection maps use GRCh37.',
    'P126':'All 2,874 source intervals and 381 coverage rows matched across 127 Roadmap tracks. Four labelled inset rows agreed with printed colour boundaries within one pixel. The authors credit UCSC for other regulatory and contact views.',
}
PRIORITY = ('**Prioritize ColabFold, used in P017, P026, P028 and P232.** Start with the human JAG1–NOTCH2 analysis in P232, which reports v1.5.5 with MMseqs2, '
            'and the independently documented AlphaFold2 use for human apoB100 in P028. Pin the original weights and search inputs, compare confidence scores and structural coordinates, '
            'and record differences from the P232 crystal-structure comparator. MaxQuant (six papers), Guppy (five) and DRAGEN (four) need an available original distribution or compatible runtime. '
            'BCL Convert, Harmony imaging and MSFragger each have three documented uses. '
            '[P232](https://doi.org/10.1016/j.ajhg.2024.06.011) · [P028](https://doi.org/10.1038/s41586-024-08467-w) · [ColabFold original protocol and saved inputs](https://github.com/steineggerlab/colabfold-protocol)')
raw_git, sha = prior.raw_git, prior.sha


def read(name):
    return json.loads((ROOT/DIR/name).read_bytes())


def totals():
    old = prior.totals()
    return dict(old, observations=old['observations']+3, reviewed_uses=old['reviewed_uses']+3,
                scoped_families=old['scoped_families']+1,native=old['native']+1,missing_labels=old['missing_labels']-1)


def source_record(cache):
    verify_fixed_cohort(ROOT,ROOT/DATA,json.loads(raw_git(BASE,META[0])))
    record = audit(cache)
    require(record == read('PAPERS-SOURCE-ROLES.json') and record['articles_checked']==250
            and set(record['applied'])=={'P003','P053','P089','P126'} and 'P046' in record['other_roles']
            and set(record['matches'])==set(METHODS) and {r['paragraph_index'] for r in record['matches']['P003']['body']}>={92,147} and record['applied']['P089']['version_reported']=='54.0.4',
            'Require four applied studies, the public glial-cell session and the additional P003 resource retrieval')
    return record


def checked_refs(name):
    refs = read(name)
    if isinstance(refs['objects'],int):
        objects=[o for group in refs['groups'].values() for o in group]
        require(len(objects)==refs['objects'] and sum(o['bytes'] for o in objects)==refs['bytes'],
                'Study reference counts or bytes differ from the complete group list')
    else:
        objects=refs['objects']
    require(refs['status']=='PASS' and objects and all(o['generation'] and o['full_generation_readback_verified']
            and len(o['sha256'])==64 and o['bytes']>0 and o['uri']+'#'+str(o['generation']) in o['restore'] for o in objects),
            'A reference object lacks a complete recoverable generation in '+name)
    require(len({(o['uri'],o['generation']) for o in objects})==len(objects),'Duplicate immutable reference')
    return len(objects)


def check_contacts(producer):
    result = read('NATIVE-CONTACT-COMPARISON.json')
    require(result['status']=='PASS' and result['jar_sha256']==producer and result['source_commit']==VERSION_COMMIT and
            result['hic_straw']=='2.0.3' and result['linked_source_rows']==9448 and result['records_across_queries']==19667 and
            result['assembly_mismatch_exit']==2,'Original/native contact comparison does not bind the qualified producer')
    expected={'chr22_NONE':346,'chr22_KR':345,'chr22_VC':346,'chr22_VC_SQRT':346,'auto_strict_50':225,'nearest_tie':341,
              'long_window':14051,'reversed_cis':15,'forward_trans':662,'reversed_trans':662,'absent_normalization':0,
              'absent_per_axis_vector':439,'missing_chromosome':0,'hiccups_chr9':27,'hiccups_chr1':1862}
    require(expected=={k:v['rows'] for k,v in result['cases'].items()} and all(v['original_exit']==v['packaged_exit']==0 and
            v['ordered_loci_equal'] and v['all_scores_binary64_equal'] for v in result['cases'].values()) and
            'raw counts' in result['cases']['absent_per_axis_vector']['warning'],'Contact or normalized score behavior changed')
    indexed=read('NATIVE-CONTACT-INDEXED.json')
    require(indexed['status']=='PASS' and indexed['jar_sha256']==producer and indexed['source_commit']==VERSION_COMMIT and
            indexed['tabix_module_version']=='1.5.2' and indexed['published_records']==306 and
            {k:v['rows'] for k,v in indexed['cases'].items()}==dict(vRG=69,oRG=66,Oligo=51,Microglia=120,**{'cap-order':99999}) and
            indexed['cases']['cap-order']['tabix_candidates']==100001 and all(v['ordered_loci_equal'] and v['all_scores_binary64_equal'] and
            v['original_exit']==v['packaged_exit']==0 for v in indexed['cases'].values()),'Verify every published P046 indexed arc and source cap order')
    return result['records_across_queries']


def source_rows(papers,ledger,record):
    for paper in papers:
        pid=paper['paper_id']
        if pid not in METHODS:
            continue
        original=record['matches'][pid]
        require(original['pmcid']==paper['pmcid'] and original['xml_sha256']==paper['xml_sha256'],'Primary source differs')
        role,=[p for p in original['body'] if p['paragraph_index']==PRIMARY[pid]]
        observed=[r for r in paper['tools'] if r['tool_id']==TOOL]
        reviewed=[r for r in ledger['reviews'] if r['tool_id']==TOOL and r['pmcid']==paper['pmcid']]
        if pid in ('P003','P053','P046'):
            require(not observed and not reviewed,'Newly identified source relationship already exists')
            anchor=dict(tool_id=TOOL,matched_text=role['matched_names'][0],evidence_paragraph_index=role['paragraph_index'],
                        evidence_paragraph_sha256=role['paragraph_sha256'],evidence_section=role['section'],
                        evidence_locator=paper['fulltext_url']+' (section: '+role['section']+')')
            obs=dict(anchor,tool='WashU Epigenome Browser',usage_context='published-data-dissemination' if pid=='P046' else 'current-study-analysis',
                     evidence_source_kind='primary-jats',review_status='usage-summary-reviewed; paper-wide-completeness-review-open',
                     evidence_selection='individually-reviewed-paragraph',version_reported_near_name=None)
            rev=dict(anchor,pmcid=paper['pmcid'],doi=paper['doi'],version_reported=None)
            paper['tools'].append(obs)
            ledger['reviews'].append(rev)
        else:
            obs,=observed
            rev,=reviewed
        for row in (obs,rev):
            require(row['evidence_paragraph_sha256']==role['paragraph_sha256'],'Evidence paragraph changed for '+pid)
            evidence=dict(record=SOURCE,study_comparison=DIR+'STUDY-COMPARISON.json',role='dissemination' if pid=='P046' else 'applied')
            if 'source_role_qualification' in row:
                evidence['previous_source_review']=row['source_role_qualification']
            row.update(use_summary=METHODS[pid][0],analysis_role=METHODS[pid][1],implementation_scope_note=PAPER_NOTES[pid],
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
    summary=DETAIL+' [Commands](washu/README.md) · [Paper comparisons](washu/PAPERS.md)'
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
    require(item['papers']==['P089','P126'] and item['implementation_status']==provider['current_coverage']=='missing','Previous family anchor differs')
    source_rows(papers,ledger,record)
    status='native-subset-validated'
    provider.update(current_coverage=status,existing_source=ENTRY,coverage_note=DETAIL)
    item.update(provider,implementation_status=status,implementation_source=ENTRY,implementation_scope=DETAIL,validation_note=ACTION,
                paper_count=len(METHODS),papers=list(METHODS),public_commands=COMMANDS,native_commands=NATIVE,upstream_commands=UPSTREAM,
                public_CLI_available=True,global_CLI_dispatch_available=True,current_qualification=SCOPE,source_role_qualification=SOURCE,
                current_documentation='docs/'+GUIDE,new_scoped_integration_credit=1,new_native_family_credit=1,new_upstream_family_credit=0)
    n=totals()
    statuses=Counter(r['implementation_status'] for r in inventory)
    summary.update(current_effective_registry=REGISTRY,washu_scope=SCOPE,implementation_status_counts=dict(statuses),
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
                qualified_family_credit=1,new_observations=3,newly_reviewed={'P003':'chromatin-profile visualization and separate data acquisition','P053':'comparative visualization','P046':'published session dissemination'},
                additional_acquisition={'P003':'EpiMap input tracks, paragraph 92'},status=status,implementation_scope=DETAIL,required_actions=ACTION,paper_notes=PAPER_NOTES)
    after={k:encode(v) for k,v in zip([*META[:3],META[7],SCOPE,REGISTRY],[papers,inventory,summary,ledger,gate,registry])}
    after[HANDOVER]=handover(before[HANDOVER])
    counts=(f"250 papers · 572 named tools · {n['scoped_families']} validated families ({n['native']} native, "
            f"{n['upstream']} upstream) · {n['reviewed_uses']:,} of {n['observations']:,} uses reviewed · {n['missing_labels']} missing labels")
    notice=('WashU genomic contact maps, comparative tracks and chromatin states',counts,DETAIL+' '+' '.join(PAPER_NOTES.values()),ACTION,GUIDE,NOTICE,prior.NOTICE)
    after.update(publish_review_views(before,META,papers,inventory,summary,[(item,METHODS)],None,notice))
    update_checksums(before,after)
    return before,after


def validate_build(build):
    require(build['status']=='PASS' and build['hosted_actions_used'] is False and
            set(build['packaged_commands'])=={c.split()[1] for c in COMMANDS} and
            build['tested_implementation_commit']=='e372d18348e0a97db18b74d2a113e6f69f95ddaa' and
            build['jar_sha256']=='1465b53fef0844c91c83a54f028ce6fd7b3f4010cdf19440e85df2a9c3691007' and build['jar_bytes']==251247783 and
            len(build['verified_packaged_entries'])==43 and len(build['windows_checks'])==5 and sum(build['unit_and_regression_test_counts'].values())==25,
            'Require the packaged commands and independent Juicer/CLI regression checks')
    commit=build['tested_implementation_commit']
    require(len(commit)==40 and len(build['jar_sha256'])==64 and build['jar_bytes']>0,'Missing immutable build identity')
    paths=[x for x in subprocess.check_output(['git','ls-tree','-r','--name-only',commit,'src'],cwd=ROOT).decode().splitlines()
           if '/Washu' in x or '/washu/' in x or x.endswith('/JuicerHic8.java') or x.endswith('/JLinAlgCli.java')]
    require(ENTRY in paths and 'src/main/java/org/jlinalg/cli/WashuContactsAssembly.java' in paths and
            'src/main/java/org/jlinalg/omics/contact/JuicerHic8.java' in paths,'Build does not include file/dictionary-aware contact methods')
    hashes={p:sha(raw_git(commit,p)) for p in paths}
    for path,digest in hashes.items():
        if path.startswith('src/main/resources/'):
            packaged=build['verified_packaged_entries'][path.removeprefix('src/main/resources/')]
            # Git stores LF text. Some Gradle resource entries match Windows checkout CRLF bytes.
            original=raw_git(commit,path)
            windows=sha(original.replace(b'\r\n',b'\n').replace(b'\n',b'\r\n'))
            require(packaged in (digest,windows),'Packaged source worker differs beyond line endings')
    return hashes


def equivalent_native_producer(build, actual):
    if actual==build['jar_sha256']:
        return
    checkpoint=build['equivalent_native_producers'][actual]
    previous=json.loads(raw_git(checkpoint['receipt_commit'],DIR+'BUILD.json'))
    now=build['verified_packaged_entries']
    old=previous['verified_packaged_entries']
    differences={k for k in now if now[k]!=old.get(k)}
    original_workers={'org/jlinalg/washu/inspect.js','org/jlinalg/washu/original.py'}
    require(previous['jar_sha256']==actual and now.keys()==old.keys() and
            differences==set(checkpoint['different_entries']) and differences<=original_workers and
            sum(now[k]==old[k] for k in now)==checkpoint['identical_packaged_entries'],
            'Packaged native classes or viewer assets differ between scientific producers')


def check_studies(build, study):
    producers=study['native_producers']
    for key in ('states','contacts','alignments','h1_states','session_unindexed'):
        equivalent_native_producer(build,producers[key])
    h1=study['p003']
    require(h1['status']=='PASS' and h1['jar_sha256']==producers['h1_states'] and h1['all_source_intervals_native_equal']
            and sorted(h1['native_equal_by_track'].values())==[25,1509] and
            h1['spin_matching_named_colors']==558 and h1['spin_source_covered_columns']==960 and
            h1['compartment_same_sign']==919 and h1['compartment_nonzero_covered_columns']==959,
            'P003 source profiles or independently measured figure differences changed')
    historic=read('STUDY-H1-HISTORICAL.json')
    require(historic['status']=='PASS' and historic['region_bed']==h1['region_bed'] and
            historic['authors_compartment_track_byte_identical_to_4DNFIOUDCJRH'] and
            not historic['authors_and_4dn_state_intervals_identical_in_view'] and
            {r['source']:(r['viewport_intervals'],r['covered_raster_columns'],r['exact_named_figure_color'])
             for r in historic['spin_comparisons']}=={'author_archive':(40,960,861),'4DNFI22FB8HD':(25,960,558)},
            'P003 original study archive, 4DN source and measured historical figure comparisons differ')
    contacts=study['p089']
    require(len(contacts['contacts'])==10 and contacts['reported_score_range']==[10,200] and
            all(r['all_keys_equal'] and r['all_scores_within_tolerance'] and r['max_relative_difference']<1e-5 for r in contacts['contacts']) and
            len(contacts['figure_calibration'])>=24,'P089 published windows and source contact scores differ')
    states=study['p126']['states']
    inset=study['p126']['printed_inset']
    require(states['jar_sha256']==producers['states'] and states['tracks']==127 and states['comparison_rows']==2874
            and states['query_track_coverage_rows']==381 and states['full_interval_state_palette_match']
            and states['all_coverage_records_equal'] and len(inset['rows'])==4
            and all(r['max_boundary_error_pixels']<=1 for r in inset['rows']),'P126 original rows, palette or printed inset differ')
    alignment=study['p053']
    require(alignment['jar_sha256']==producers['alignments'] and len(alignment['alignments'])==14
            and all(r['all_original_intervals_exact'] for r in alignment['alignments'])
            and {r['mode'] for r in alignment['alignments']}=={'rough','fine'},'P053 source block projections differ')
    session=study['p046']['session']
    require(session['jar_sha256']==producers['session_unindexed'] and session['deposited_tracks']==35 and len(session['longrange'])==4 and
            sum(r['original_both_anchors_visible'] for r in session['longrange'])==74 and
            all(r['all_visible_first_anchor_rows_scores_exact'] for r in session['longrange']) and
            sum(r['precise_visible_rows'] for r in session['longrange'])==306,
            'P046 session and source-visible anchors differ')


def qualify():
    build=read('BUILD.json')
    hashes=validate_build(build)
    producer=build['jar_sha256']
    contact_producer=read('NATIVE-CONTACT-COMPARISON.json')['jar_sha256']
    equivalent_native_producer(build,contact_producer)
    records=check_contacts(contact_producer)
    projection=read('NATIVE-PROJECTION.json')
    require(projection['status']=='PASS' and
            len(projection['controls'])==12 and projection['oracle_sha256'],'Projection controls or producer differ')
    equivalent_native_producer(build,projection['jar_sha256'])
    hub=read('NATIVE-HUB-VIEW.json')
    equivalent_native_producer(build,hub['jar_sha256'])
    require(hub['status']=='PASS' and hub['prepared_tracks']==127 and hub['htslib_region_comparisons']==381 and
            hub['physical_records_compared']==2874 and hub['verified_palette_and_tooltips'] and
            not hub['page_errors'] and not hub['unexpected_network_requests'],'Genuine interactive track/hub control differs')
    runtime=read('ORIGINAL-RUNTIME.json')
    require(runtime['status']=='PASS' and runtime['source_commit']==VERSION_COMMIT and runtime['version']=='54.0.4'
            and runtime['upstream_frontend_packages']['hic-straw']=='2.0.3' and
            runtime['independent_rebuild']['identical_application_files']==runtime['required_application_files']==56
            and runtime['independent_rebuild']['same_chromium_binary'],'The original source or installed browser differs')
    diagnostics=read('ORIGINAL-DIAGNOSTICS.json')
    require(diagnostics['status']=='PASS' and diagnostics['jar_sha256']==producer and
            {k:v['exit'] for k,v in diagnostics['cases'].items()}==
            dict(missing_browser=3,missing_local_track=3,unrestored_remote_track=3,mismatched_saved_genome=2,
                 invalid_selected_index=2,invalid_actual_tabix=2,missing_unselected_mapped_file=0,missing_selected_mapped_file=3)
            and all(v['scientific_png_published']==(v['exit']==0) for v in diagnostics['cases'].values()),
            'Restore, invalid-input, selected and unselected track diagnostics differ')
    original=read('ORIGINAL-COMPARISON.json')
    studies=read('STUDY-COMPARISON.json')
    require(original['status']==studies['status']=='PASS' and original['jar_sha256']==producer,'Unverified original browser producer')
    equivalent_native_producer(build,studies['jar_sha256'])
    cases=original['cases']
    require(set(cases)=={'P003_fig7f','P046_session','P053_atac','P053_etv1','P053_foxp2','P053_ryr3',
                         'P089_chr12','P089_chr18','P089_chr9','P126_states','hic_chr22'} and
            sum(r['direct_vs_packaged']['pixels'] for r in cases.values())==16828000 and
            all(r['direct_vs_packaged']['different_pixels']==0 for r in cases.values())
            and original['source_commit']==VERSION_COMMIT and original['version']=='54.0.4' and
            all(row['ordered_data_resolution_alignment_and_geometry_equal'] and row['exit_code']==0 and
                row['selected_locus'] and row['track_count']>0 and row['direct_vs_packaged']['pixels']>0
                for row in original['cases'].values()),'Direct and packaged original browser views differ')
    check_studies(build, studies)
    original_ref_count=checked_refs('ORIGINAL-REFERENCES.json')
    study_ref_count=checked_refs('STUDY-REFERENCES.json')
    require(original_ref_count==5 and study_ref_count==305 and read('STUDY-REFERENCES.json')['bytes']==45369825511 and
            any('4DNFI22FB8HD' in row['name'] or '4DNFI22FB8HD' in row.get('source_url','')
                for group in read('STUDY-REFERENCES.json')['groups'].values() for row in group),
            'Require the recovered H1 source references alongside the four other study data sets')
    return dict(jar_sha256=producer,jar_bytes=build['jar_bytes'],source_commit=build['tested_implementation_commit'],source_sha256=hashes,
                public_commands=COMMANDS,native_commands=NATIVE,upstream_commands=UPSTREAM,contact_records_compared=records,
                original_browser_cases=len(original['cases']),native_contact_jar=contact_producer,study_producers=studies['native_producers'],native_study_jar=studies['jar_sha256'],native_projection_jar=projection['jar_sha256'],native_hub_jar=hub['jar_sha256'],
                validated_original_references=original_ref_count,validated_study_references=study_ref_count,
                evidence_sha256={f:sha((ROOT/DIR/f).read_bytes()) for f in EVIDENCE})


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--xml-cache',type=Path,required=True)
    parser.add_argument('--stage',choices=['source','qualified'],default='qualified')
    parser.add_argument('--apply',action='store_true')
    args=parser.parse_args()
    if args.stage=='source':
        source_record(args.xml_cache)
        print('Verified four analytic roles, one dissemination role and separate data-source attribution across all 250 original articles.')
    else:
        missing=[name for name in [*EVIDENCE,'PAPERS.md'] if not (ROOT/DIR/name).is_file()]
        if missing:parser.exit(3,'SKIP3. Outstanding original evidence: '+', '.join(missing)+'\n')
        before,after=transition(args.xml_cache)
        update_outputs(ROOT,DATA,SUMS,before,after,args.apply)
        print(json.dumps(totals(),sort_keys=True))
