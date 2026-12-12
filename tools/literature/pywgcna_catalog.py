"""Admit one PyWGCNA family and the independently confirmed P157 article observation."""
import argparse
import hashlib
import json
import re
from collections import Counter

import pycistarget_catalog as previous
from catalog_count_invariants import validate
from catalog_current_coverage import reconcile_named_coverage
from catalog_fixed_cohort import verify_fixed_cohort
from dragen_catalog import encode, raw_git
from illumina_study_catalog import update_checksums
from paper_role_publication import publish_review_views, require, update_outputs


ROOT, DATA, META, SUMS, HANDOVER = previous.ROOT, previous.DATA, previous.META, previous.SUMS, previous.HANDOVER
BASE = '2c622513a781b63f4523ebe3a7a7cd4dd134a1e0'
DIR = 'docs/literature/pywgcna/'
GUIDE = 'literature/pywgcna/README.md'
SCOPE, REGISTRY = DIR + 'CATALOG-SCOPE.json', DIR + 'REGISTRY.json'
NOTICE = 'pywgcna-notice'
STATUS = 'upstream-adapter-validated'
ENTRY = 'src/main/java/org/jlinalg/cli/PyWgcnaCli.java'
ROLE = {
    'P062': 'Used PyWGCNA 2.2.1 for coexpression-module discovery in excitatory hippocampal neurons from six mice. Extended Data Fig. 5c,d shows the discovery modules. The seven-month cortical validation used a separate cohort.',
    'P157': 'Reported PyWGCNA 1.20.3. The authors’ released script fits separate human blood mRNA and plasma protein networks on shared genes and compares their modules using Jaccard overlap.'
}
QUALIFIED = ('Java calculates fixed-power adjacency, connectivity and topological overlap. The tested upstream adapter '
             'runs original PyWGCNA 2.2.1 module discovery from a supplied expression matrix. This earns one upstream '
             'family credit for end-to-end module discovery. The native operations earn no additional family credit.')
SUMMARY = ('A balanced reconstruction from six P062 discovery mice retained 768 nuclei and 512 genes. Direct and packaged '
           'PyWGCNA 2.2.1 returned identical gene assignments and 1,536 eigengene values. Java matched the two 512-by-512 '
           'source adjacency and topological-overlap matrices. P157 reports PyWGCNA 1.20.3 for separate blood mRNA and '
           'plasma protein networks. Historical reconstruction of the published networks remains unverified.')
ACTION = ('Supply an observations-by-genes expression matrix. For original module discovery, use a Python environment '
          'with PyWGCNA 2.2.1. Exit 3 identifies a missing or mismatched dependency. For exit 2, inspect the recorded '
          'source exception or input error, correct the input or disclosed settings and retry in a new directory.')


def totals():
    t = previous.totals()
    return dict(t, scoped_families=t['scoped_families'] + 1, upstream=t['upstream'] + 1,
                missing_labels=t['missing_labels'] - 1, observations=t['observations'] + 1,
                reviewed_uses=t['reviewed_uses'] + 1)


def evidence(commit):
    require(re.fullmatch(r'[a-f0-9]{40}', commit or '') is not None, 'Use the immutable science commit')
    names = ['PAPER-ROLES','P062-STUDY','P062-REFERENCES','DIRECT-VALIDATION','NATIVE-VALIDATION',
             'ADAPTER-CONTROLS','LOCAL-VALIDATION','P062-NETWORK-ARCHIVE','DIRECT-STUDY-ARCHIVE']
    raw = {n: raw_git(commit,DIR+n+'.json') for n in names}
    roles, study, refs, direct, native, controls, local, network_archive, fit_archive = (json.loads(raw[n]) for n in names)
    require(set(roles) == ROLE.keys() and roles['P062']['reported_version'] == '2.2.1' and
            roles['P157']['reported_version'] == '1.20.3', 'Paper version review changed')
    require(roles['P157']['author_code']['sha256'] == '8fd8fe4edd94a3dba82d256c29381e8d5f8d988351cc264d77dd8780bb224214',
            'The P157 released-source review must identify the verified author script')
    jar = local['jar_sha256']
    require(len(jar)==64 and local['status']==direct['status']==native['status']=='PASS' and
            jar==direct['final_jar_sha256']==native['jar_sha256']==controls['jar_sha256'], 'Package validation differs')
    require(controls['status']=='passed' and {2,3} <= {r['exit'] for r in controls['rows'].values()},
            'Missing original failure or skip control')
    require(refs['libraries']==6 and len(refs['files'])==18 and refs['prior_generations_read_back']==6 and
            refs['new_archive']['readback_member_sha256_verified'] and refs['new_archive']['complete_generation_readback'],
            'Incomplete discovery-source readback')
    check=study['independent']
    fit=direct['cases']['study']
    require(check['status']=='passed' and check['values']==768*512 and check['ordered_features_exact'] and
            check['expression_sha256']==fit['direct']['input_sha256'] and fit['direct']['version']=='2.2.1' and
            fit['ordered_gene_assignments_equal'] and fit['ordered_input_rosters_and_inclusion_equal'] and
            fit['signed_unaltered_eigengenes']['compared']==1536 and fit['signed_unaltered_eigengenes']['max_absolute_difference']==0,
            'Original fit and reconstructed expression verification must match')
    n=native['study']
    require((n['samples'], n['genes'], n['power'])==(768,512,fit['direct']['selected_power']) and
            all(n[k]['finite_entries']==512**2 and n[k]['maximum_absolute_difference']<1e-12 for k in ['adjacency','tom']),
            'Native fixed-power adjacency/TOM comparison differs')
    require(network_archive['full_member_readback'] and fit_archive['complete_member_readback'] and
            study['scientific_archive']['all_members_read_back'], 'Scientific study archive verification missing')
    for src in [ENTRY,'src/main/java/org/jlinalg/cli/PyWgcnaNetworkCli.java',
                'src/main/java/org/jlinalg/network/PyWgcnaNetwork.java', 'docs/'+GUIDE]:
        require(raw_git(commit,src), 'Missing implementation or guide: '+src)
    return roles, dict(scientific_commit=commit, qualified_scope=QUALIFIED, summary=SUMMARY, jar_sha256=jar,
                       evidence_sha256={DIR+n+'.json':hashlib.sha256(b).hexdigest() for n,b in raw.items()},
                       native_commands=['pywgcna network'],upstream_commands=['pywgcna modules'],
                       source_versions={k:r['reported_version'] for k,r in roles.items()},
                       original_qualification_version='2.2.1',full_study_workflows_reproduced=False)


def handover(before):
    blocks = before.decode().split('\n\n')
    for old,new in [('**443 tool families**','**444 tool families**'),('259 upstream integrations','260 upstream integrations'),
                    ('3,078 cataloged','3,079 cataloged'),('136 missing labels','135 missing labels'),
                    ('3,092 documented','3,093 documented'),('pycistarget/REGISTRY.json','pywgcna/REGISTRY.json')]:
        require(blocks[1].count(old)==1,'Unexpected prior handover header: '+old)
        blocks[1]=blocks[1].replace(old,new)
    blocks[2:2]=[SUMMARY+' [Paper evidence](pywgcna/PAPERS.md)',QUALIFIED+' '+ACTION+' [Commands](pywgcna/README.md)']
    i=next(i for i,b in enumerate(blocks) if b.startswith('**Remaining software priorities.**'))
    blocks[i]=('**Remaining software priorities.** HPRep (P046) measured biological-replicate concordance '
               'of chromatin-interaction maps in developing human cortex. Its independent original whole-autosome '
               'comparison is in progress. [Study evidence](hprep/README.md)')
    return '\n\n'.join(blocks).encode()


def transition(commit):
    before={p:raw_git(BASE,p) for p in [*META,SUMS,HANDOVER,previous.REGISTRY]}
    papers,tools,summary,ledger,providers=(json.loads(before[p]) for p in [*META[:3],META[7],previous.REGISTRY])
    require(validate(papers,tools,summary,ledger,providers)==previous.totals(),'Previous census differs')
    verify_fixed_cohort(ROOT,ROOT/DATA,papers)
    roles,proof=evidence(commit)
    scopes = {'P062': QUALIFIED+' Published discovery barcode labels and full historical module memberships are unavailable.',
              'P157': 'The verified source script fits separate RNA and protein networks. The module-discovery adapter is qualified against 2.2.1. A version-matched historical 1.20.3 replication is unverified.'}
    for pid in ROLE:
        paper,=(p for p in papers if p['paper_id']==pid)
        src=roles[pid]
        require(paper['doi']==src['doi'] and paper['xml_sha256']==src['xml_sha256'] and paper['pmcid']==src['pmcid'],'Paper identity differs')
        uses=[r for r in paper['tools'] if r['tool_id']=='pywgcna']
        reviews=[r for r in ledger['reviews'] if r['tool_id']=='pywgcna' and r['pmcid']==paper['pmcid']]
        if pid=='P062':
            require(len(uses)==len(reviews)==1,'Expected one prior discovery use')
            use,=uses
            review,=reviews
            require(use['evidence_paragraph_index']==src['index']==43 and use['version_reported_near_name']==src['reported_version'] and
                    use['evidence_paragraph_sha256']==review['evidence_paragraph_sha256']==src['sha256'],'P062 evidence differs')
            for row in (use,review):
                row['superseded_use_summary']=row['use_summary']
                row['superseded_implementation_scope_note']=row['implementation_scope_note']
        else:
            require(not uses and not reviews,'P157 observation was already counted')
            peers=[r for r in paper['tools'] if r['evidence_section']==src['section'] and
                   r['evidence_paragraph_index']==src['index']==71 and r['evidence_paragraph_sha256']==src['sha256']]
            require(len(peers)>=1, 'P157 needs the exact previously verified Code availability paragraph')
            use=dict(tool_id='pywgcna',tool='PyWGCNA',analysis_role='Python coexpression network analysis',
                     evidence_section=src['section'],evidence_paragraph_index=src['index'],matched_text='PyWGCNA',
                     evidence_selection='individually-reviewed-primary-paragraph',evidence_paragraph_sha256=src['sha256'],
                     evidence_locator=peers[0]['evidence_locator'],version_reported_near_name=src['reported_version'],
                     review_status='usage-summary-reviewed; paper-wide-completeness-review-open')
            review=dict(pmcid=paper['pmcid'],doi=paper['doi'],tool_id='pywgcna',evidence_paragraph_sha256=src['sha256'])
            paper['tools'].append(use)
            ledger['reviews'].append(review)
        for row in (use,review):
            row.update(use_summary=ROLE[pid],implementation_scope_note=scopes[pid],pywgcna_qualification=SCOPE)
    tool,=(t for t in tools if t['id']=='pywgcna')
    provider,=(t for t in providers if t['id']=='pywgcna')
    require(tool['papers']==['P062'] and tool['implementation_status']==provider['current_coverage']=='missing','Prior tool status differs')
    for row in (tool,provider):
        row.setdefault('superseded_coverage_notes',[]).append(row['coverage_note'])
    provider.update(current_coverage=STATUS,existing_source=ENTRY,coverage_note=QUALIFIED)
    tool.update(provider,implementation_status=STATUS,implementation_source=ENTRY,implementation_scope=QUALIFIED,
                papers=list(ROLE),paper_count=len(ROLE),native_commands=proof['native_commands'],upstream_commands=proof['upstream_commands'],
                public_commands=proof['native_commands']+proof['upstream_commands'],current_qualification=SCOPE,
                current_documentation='docs/'+GUIDE,source_roles_reviewed=2,paper_role_coverage=ROLE,validation_note=ACTION,
                study_validation_note=SUMMARY,public_CLI_available=True,global_CLI_dispatch_available=True,
                project_adapter_available=True,native_workflow_available=True,new_scoped_integration_credit=1,
                new_native_family_credit=0,new_upstream_family_credit=1,full_study_workflows_reproduced=False)
    counts=Counter(t['implementation_status'] for t in tools)
    census=totals()
    summary.update(current_effective_registry=REGISTRY,pywgcna_scope=SCOPE,implementation_status_counts=dict(counts),
                   paper_tool_observations=census['observations'],reviewed_tool_uses=census['reviewed_uses'])
    summary['integration_family_counts'].update(native=census['native'],upstream=census['upstream'],
        scoped=census['scoped_families'],including_existing_adapters=census['scoped_families']+counts['existing-adapter'])
    extension=summary['released_code_extension']
    require('P157' not in extension['study_papers'] and extension['combined_distinct_tools']==615 and
            (extension['article_text_uses'],extension['released_code_uses'],extension['combined_documented_observations'])==(3078,14,3092),
            'Unexpected released-code census or overlap')
    extension.update(article_text_uses=census['observations'],combined_documented_observations=census['observations']+extension['released_code_uses'])
    corrected=reconcile_named_coverage(tools,providers)
    require(not any(corrected['provider_fields_corrected'].values()) and validate(papers,tools,summary,ledger,providers)==census,'New census differs')
    scope=dict(proof,previous_catalog=BASE,counts=census,applied_papers=list(ROLE),applied_labels=['pywgcna'],
               new_observations=1,new_observation_papers=['P157'],new_native_family_credit=0,new_upstream_family_credit=1,
               family_credit_rationale=QUALIFIED,required_actions=ACTION)
    values=(papers,tools,summary,ledger,providers,scope)
    after={p:encode(v) for p,v in zip([*META[:3],META[7],REGISTRY,SCOPE],values)}
    after[HANDOVER]=handover(before[HANDOVER])
    headline=('250 papers · 615 distinct tool names · 444 validated families (184 native, 260 upstream) · '
              '3,079 article-text uses plus 14 released-code uses · 3,093 documented observations · 135 missing article-text labels')
    review_views={p:{'use_summary':ROLE[p],'primary':{'section':r['section'],'sha256':r['sha256']}} for p,r in roles.items()}
    notice=('PyWGCNA expression-network analysis',headline,SUMMARY,ACTION,GUIDE,NOTICE,previous.NOTICE)
    after.update(publish_review_views(before,META,papers,tools,summary,[(tool,review_views)],None,notice))
    update_checksums(before,after)
    return before,after


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--study',required=True)
    mode=parser.add_mutually_exclusive_group(required=True)
    for flag in ('plan','apply','check'):
        mode.add_argument('--'+flag,action='store_true')
    opts=parser.parse_args()
    before,after=transition(opts.study)
    if not opts.plan:
        update_outputs(ROOT,DATA,SUMS,before,after,opts.apply)
    print(json.dumps(dict(scientific_commit=opts.study,counts=totals(),paths=sorted(after))))
