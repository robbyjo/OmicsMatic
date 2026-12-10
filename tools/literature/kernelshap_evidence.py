"""Check the published P191 kernelshap evidence at an immutable repository commit."""
import hashlib
import json
import math
from pathlib import Path
import re
import subprocess

ROOT = Path(__file__).resolve().parents[2]
DOC = 'docs/literature/kernelshap/'
TOOLS = 'tools/literature/kernelshap/'
VERSION = '0.9.1'
R_SOURCE = '40bf27daf89d10771e2541853baa56377455141b5187186cf239878f268b359c'


def require(ok, message):
    if not ok:
        raise ValueError('kernelshap evidence: ' + message)


def blob(pin, path):
    require(isinstance(pin, str) and re.fullmatch('[0-9a-f]{40}',pin), 'immutable full Git commit required')
    return subprocess.check_output(['git','show',pin+':'+path],cwd=ROOT)


def sha(data):
    return hashlib.sha256(data).hexdigest()


def digest(value):
    return isinstance(value,str) and re.fullmatch('[0-9a-f]{64}',value) is not None


def bound(x, limit):
    return math.isfinite(x) and 0 <= x <= limit


def build(b, study):
    code = b['source_commit']
    require(subprocess.run(['git','merge-base','--is-ancestor',code,study],cwd=ROOT).returncode == 0, 'package ancestry')
    classes = {'KernelShap'+k for k in ('Cli','NativeCli','Inputs','Regression','Sampler','SummaryCli','OriginalCli',
                                        'NativeCliTest','SummaryCliTest','OriginalCliTest')}
    require(classes <= {Path(p).stem for p in b['source_sha256_lf']}, 'source and test manifest')
    for path, expected in b['source_sha256_lf'].items():
        require(sha(blob(code,path).replace(b'\r\n',b'\n')) == expected,'unmatched package source ' + path)
    require(b['hosted_actions_used'] is False and b['all_project_class_files_in_jar'] > 0 and
            b['total_tests'] == sum(b['test_groups'].values()) and b['test_groups']['org.jlinalg.cli.KernelShapNativeCliTest'] >= 4
            and {'global','group','explain','explain-original','summarize'} <= set(b['packaged_entry_checks'])
            and digest(b['jar_sha256']), 'executable and test coverage')
    require(b['packaged_original_R_sha256'] == b['source_sha256_lf']['src/main/resources/org/jlinalg/cli/kernelshap/original.R']
            and 'src/main/java/org/jlinalg/mrpresso/MrPressoRandom.java' in b['source_sha256_lf'], 'packaged R provider and seeded RNG')
    return b['jar_sha256']


def native(r, study):
    require(r['source_package_sha256'] == R_SOURCE and r['upstream']['package'] == VERSION and
            (int(r['upstream']['observed_strata']),int(r['upstream']['cases']),int(r['upstream']['controls']),
             int(r['upstream']['features'])) == (88,200,775,11) and
            r['native_reference_sha256'] == sha(blob(study,TOOLS+'native_reference.R')), 'independent human aggregate control')
    expected = {'exact-probability','hybrid-probability','pure-probability','one-iteration',
                'study-scale-margin','blackbox-exact','blackbox-hybrid','blackbox-draw-replay'}
    require(set(r['cases']) == expected, 'native comparison cases')
    for name, c in r['cases'].items():
        count, outputs, features = (1,2,6) if name.startswith('blackbox') else (4,2,11)
        require(len(c['iterations']) == len(c['converged']) == count and c['warned'] == (not all(c['converged'])),
                'convergence warning ' + name)
        for f, fields, rows in (('shap.tsv',{'shap','se'},count*outputs*features),
                                ('predictions.tsv',{'prediction','baseline'},count*outputs)):
            d = c[f]
            require(d['rows'] == rows and set(d['numeric']) == fields and
                    digest(d['original_sha256']) and digest(d['packaged_sha256']), 'scientific table ' + name + '/' + f)
            for field, v in d['numeric'].items():
                undef = rows if field == 'se' and name in ('exact-probability','blackbox-exact','one-iteration') else 0
                require(v['both_undefined'] == undef and v['finite'] == rows-undef and bound(v['max_abs'],2e-10),
                        'numerical comparison ' + name + '/' + field)
    c = r['cases']
    require(c['exact-probability']['iterations'] == [0]*4 and c['one-iteration']['converged'] == [False]*4 and
            c['hybrid-probability']['iterations'] == [8,2,3,2] and c['pure-probability']['iterations'] == [8,3,2,2] and
            c['blackbox-hybrid']['iterations'] == [6] and c['blackbox-draw-replay']['shap.tsv']['packaged_sha256'] ==
            c['blackbox-hybrid']['shap.tsv']['packaged_sha256'], 'paired sampling, replay and real nonconvergence')
    g = c['blackbox-exact']['independent_subset_marginals']
    require(g['cells'] == 12 and bound(g['max_abs'],1e-12),'independent Shapley marginal-contribution oracle')


def summary(r, study):
    require(r['validator_sha256'] == sha(blob(study,TOOLS+'summary_control.py')) and r['sample_count'] == 18 and
            len(r['outputs']) == 2 and len(r['features']) == 6 and r['input_rows'] == 216, 'independent summary control')
    for name,nrows in {'features':12,'groups':8,'strata':24}.items():
        c = r['cases'][name]
        require(c['rows'] == nrows and digest(c['importance_sha256']) and bound(c['max_mean_abs_error'],1e-14),
                'signed grouped importance and rank ' + name)


def runtime(r):
    expected = {'cv-exact-link','cv-exact-risk','cv-one-se','coef-exact-link','coef-exact-risk','cv-hybrid',
                'cv-sampling','cv-auto','limited-iterations','univariate-multioutput','standard-glm'}
    require(set(r['cases']) == expected and r['negative']['missing_model_package'] == 3 and
            r['negative']['wrong_weight_ids'] == 2, 'upstream scientific cases and recovery')
    for name,v in r['cases'].items():
        require(bound(v['efficiency_max_abs_error'],1e-8) and 0 <= v['prop_exact'] <= 1+1e-12, 'efficiency ' + name)
        for f in ('shap','predictions','diagnostics'):
            table = v[f]
            require(table['rows'] > 0 and bound(table['max_abs_difference'],1e-10), 'original adapter ' + name + '/' + f)
    require(r['cases']['limited-iterations']['nonconverged_rows'] > 0, 'source nonconvergence retained')


def verify_evidence(study):
    fingerprints = {}
    def document(name):
        path = DOC + name + '.json'
        raw = blob(study,path)
        fingerprints[path] = sha(raw)
        data = json.loads(raw)
        require(data['status'] == 'PASS', name)
        return data

    jar = build(document('BUILD-QUALIFICATION'),study)
    native_result = document('NATIVE-QUALIFICATION')
    original = document('ORIGINAL-QUALIFICATION')
    modern = document('ORIGINAL-MODERN')
    grouped = document('SUMMARY-QUALIFICATION')
    empirical = document('STUDY-QUALIFICATION')
    historical = document('STUDY-HISTORICAL')
    require(all(x['jar_sha256'] == jar for x in (native_result,original,modern,grouped,empirical,historical)), 'final package hashes')
    native(native_result,study)
    runtime(original)
    runtime(modern)
    require(original['runtime']['R'].startswith('R version 4.5.0 ') and original['runtime']['glmnet'] == '4.1.8' and
            modern['runtime']['R'].startswith('R version 4.6.2 ') and modern['runtime']['glmnet'] == '5.0' and
            all(r['runtime']['kernelshap'] == VERSION and r['negative']['singular_sampled_design']['cli_exit'] == 2
                for r in (original,modern)), 'paper-era and current original R execution')
    summary(grouped,study)
    role = document('STUDY-SOURCE-ROLES')
    require(role['frozen_papers'] == 250 and role['direct_uses'] == 1 and set(role['papers']) == {'P191'},
            'frozen census and study identity')
    primary = role['papers']['P191']['primary']
    require(primary['doi'] == '10.1016/j.ajhg.2026.05.014' and primary['pmcid'] == 'PMC13384252' and
            primary['paragraph'] == 20 and primary['paragraph_sha256'] == '5236e4f599b8363313a88fa49600564c28f6541b4f697b946ecd92a5945c74f0'
            and primary['xml_sha256'] == 'bbebe3e62f8b9224f40e8de19d2bd1d63234fcaabf742de36a379b05a0750db2',
            'publisher methods paragraph')
    paper = document('STUDY-SOURCE')
    panels = document('STUDY-PANELS')
    refs = document('STUDY-REFERENCES')
    original_refs = document('ORIGINAL-REFERENCES')
    installer = document('ORIGINAL-INSTALLER')
    verify_sources(paper,panels,refs,original_refs,installer)
    verify_study(panels,empirical)
    verify_study(panels,historical)
    require(all(c['direct']['R'] == '4.5.0' for c in historical['cases'].values()) and
            all(c['direct']['R'] == '4.6.2' for c in empirical['cases'].values()), 'two complete original release environments')
    return dict(study=study,jar_sha256=jar,evidence_sha256=fingerprints,paper_reported_version=None,
                notebook_reported_version=VERSION,historical_all_of_us_rerun=False,
                study_results=len(empirical['cases']), study_attributions=sum(c['shap_values'] for c in empirical['cases'].values()),
                validated_runtime_versions=[VERSION],
                scientific_scope='Weighted, model-agnostic Kernel SHAP with exact enumeration or paired iterative sampling, '
                    'signed importance aggregation and an original R adapter. P191 used log odds at lambda.min. '
                    'The author notebook and aggregate scientific controls were checked. Individual-level historical '
                    'All of Us explanations require controlled-access participant predictors.')

def verify_sources(paper,panels,refs,original_refs,installer):
    require(paper['commit'] == '1067e192b0fb6182ec2f8f58bf1eb282e0090cfb' and
            paper['notebook_sha256'] == '93c268d9dfe41e6d6faaa8f1fd718b1708b3d4e091f451469054e9c27d91b638' and
            paper['session']['R'] == '4.5.0' and paper['session']['glmnet'] == '4.1-8' and
            paper['session']['kernelshap'] == VERSION and paper['foreground_target'] == 500 and
            paper['background_target'] == 250 and paper['link'] == 'log odds' and paper['participant_shap_released'] is False,
            'paper notebook version, scale and unreleased participant explanations')
    require(all(digest(paper['cell_sha256'][i]) for i in ('118','123','125','146','189')) and
            len(paper['figure2']['panels']) == 6 and paper['figure2']['printed_labels'] == 28 and
            sum(len(row['labels']) for row in paper['figure2']['panels']) == 28, 'notebook cells and published summaries')
    pub = paper['manuscript_full_model']
    require(pub == panels['published'] and pub['full_model_rows'] == sum(pub['coefficients_by_outcome'].values()) == 232 and
            sorted(pub['coefficients_by_outcome'].values()) == [38,38,39,39,39,39] and pub['table_rows'] == 954 and
            (pub['foreground'],pub['background']) == (3,9) and 'constructed' in pub['design'],
            'published six models and constructed verification rows')
    nh = panels['nhanes']
    require((nh['eligible'],nh['train'],nh['test'],nh['foreground'],nh['background']) == (4304,3443,861,496,245) and
            len(nh['features']) == 6 and nh['survey_group_count'] == 6 and
            all(bound(x,1e-12) for x in nh['model_coefficient_prediction_difference'].values()),
            'independent measured NHANES panel, supporting both output scales')
    study_paths = {x['file']:x for x in refs['references']}
    require(set(study_paths) == {'PMC13384252.2.xml','PMC13384252.2.pdf','mmc1.pdf','mmc2.xlsx',
            'gr2.webp','gr3.webp','DEMO_J.xpt','MCQ_J.xpt','BMX_J.xpt','SMQ_J.xpt'} and
            study_paths['PMC13384252.2.pdf']['sha256'] == paper['journal_pdf_sha256'] and
            study_paths['mmc2.xlsx']['sha256'] == '2c9a61a9170425e3bf51315d624a56c4b14f03793cdc1d2caf927fe32116ccef'
            and refs['github_notebook']['sha256'] == paper['notebook_sha256'] and
            paper['commit'] in refs['github_notebook']['source_url'], 'study source versions and exact notebook')
    for obj in study_paths.values():
        require(obj['bytes'] > 0 and str(obj['generation']).isdecimal() and
                obj['uri'] + '#' + str(obj['generation']) in obj['restore'] and
                digest(obj['sha256']) and obj['complete_generation_readback'] is True, 'study source restoration')
    objs = original_refs['objects']
    require(original_refs['original_package'] == 'kernelshap 0.9.1' and len(objs) == 3,'original source bundles')
    for obj in objs:
        require(obj['bytes'] > 0 and obj['generation'].isdecimal() and
                obj['uri'] + '#' + obj['generation'] in obj['restore'] and
                digest(obj['sha256']) and obj['full_generation_readback_sha256'] == obj['sha256'],
                'complete original restore')
    archive, = (o for o in objs if o['uri'].endswith('/kernelshap-sources.tar'))
    require(installer['package'] == 'kernelshap' and installer['version'] == VERSION and
            installer['library_source_archive_sha256'] == archive['sha256'] and
            installer['installer_sha256'] == sha(blob(installer['installer_commit'],TOOLS+'runtime_install.py')),
            'source installation identity')
    for name, version in (('historical','4.1-8'),('modern','5.0')):
        m = installer['modes'][name]
        require(m['fresh_private_library_install'] is True and m['independent_one_feature_smoke'] is True and
                m['packages']['kernelshap'] == VERSION and m['packages']['glmnet'] == version,
                'independent private upstream library ' + name)
    parts = {r['name']:r for obj in objs for r in obj.get('members',[])}
    require(parts['kernelshap_0.9.1.tar.gz']['sha256'] == R_SOURCE and
            parts['kernelshap_0.9.1.tar.gz']['bytes'] == 193696 and 'glmnet_4.1-8.tar.gz' in parts,
            'versions matching notebook session')

def verify_study(panels,result):
    expected = {'nhanes-identity':(496,245,6,1),'nhanes-logit':(496,245,6,1),'published-identity':(3,9,38,6)}
    require(set(result['cases']) == set(expected) and result['tolerance'] == 1e-8,'full scientific control set')
    for name,(n,bg,p,k) in expected.items():
        c = result['cases'][name]
        d = c['direct']
        require((d['foreground'],d['background'],d['features'],d['outputs']) == (n,bg,p,k) and
                c['shap_values'] == n*p*k and c['predictions'] == n*k and d['kernelshap'] == VERSION and
                d['exact'] == name.startswith('nhanes-') and d['all_converged'] is True, 'study direct fit ' + name)
        for metric in ('independent_oracle_max_absolute_shap_difference','independent_oracle_max_prediction_error',
                       'independent_oracle_max_baseline_error'):
            require(bound(c[metric],1e-8), 'study independent oracle ' + name + '/' + metric)
        routes = {'native','original','rds'} if name.startswith('nhanes-') else {'native','original'}
        require(set(c['routes']) == routes, 'study prediction routes ' + name)
        for route, q in c['routes'].items():
            for metric in ('shap_max_abs','se_max_abs','prediction_max_abs','baseline_max_abs','max_local_accuracy_residual'):
                require(bound(q[metric],1e-8), name + '/' + route + '/' + metric)
            if route != 'rds':
                require((q['aggregate_rows'],q['rank_lists']) == ((70,14) if name.startswith('nhanes-') else (774,36)) and bound(q['importance_max_abs'],1e-8),
                        'signed importance and group sizes ' + name)
