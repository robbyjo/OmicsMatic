"""Check the authors' Gviz figure scripts, released public inputs and historical figure requirements."""
import argparse
import csv
from concurrent.futures import ThreadPoolExecutor
import hashlib
from io import BytesIO, StringIO
import json
from pathlib import Path
import re
from urllib.request import Request, urlopen

from openpyxl import load_workbook


ROOT = Path(__file__).resolve().parents[3]
OUT = ROOT / 'docs/literature/gviz/STUDY-SOURCES.json'
RAW = 'https://raw.githubusercontent.com/'
A = 'anderssonlab/scE2G_analysis/8096f6548b112f97f0f2eb739f25c6c9dbdba8b4/'
B = 'jlian121/ongoing-selection/84153d705393aae3dab1ac2c62fe8265717fea89/'
C = 'tvdStichele/interval_misexpression_manuscript/dbedae20b640a22c7c394a2bbc16be08505db698/'
LOCUS = '5.Prediction_Properties/locus_plots/'
FUSION = '7_mech_dissect/4_tx_fusion/'
RESOURCE = {
    'P153/scorer.R': RAW+A+LOCUS+'get_scores_for_gene.R',
    'P153/one_gene.R': RAW+A+LOCUS+'plot_enhancer_heatmap.R',
    'P153/two_genes.R': RAW+A+LOCUS+'plot_enhancer_heatmap_two_genes.R',
    'P153/loci.tsv': RAW+A+LOCUS+'locus_key.tsv',
    'P153/samples.tsv': RAW+A+LOCUS+'sample_key.tsv',
    'P153/journal.xlsx': 'https://pmc-oa-opendata.s3.amazonaws.com/PMC13447104.1/41588_2026_2695_MOESM3_ESM.xlsx',
    'P175/README': RAW+B+'README.md',
    'P175/S7.xlsx': RAW+B+'suppl_tbls/tbl_S7_TWB2_after2013all_72634_candi_wgs1487_LD_800kb_0.5_vep_r2_eQTL.xlsx',
    'P175/BRCA1_LD': RAW+B+'summary_stats/LD_iSAFE/BRCA1/BRCA1_genotyping_72635ind_LDheatmap_variant_LDmtx.csv',
    'P227/figures.Rmd': RAW+C+'figs/interval_misexp_fig_gviz.Rmd',
    'P227/max_sensitivity.sh': RAW+C+FUSION+'max_sensitivity/star_fusion_max_sensitivity.sh',
    'P227/stringent.sh': RAW+C+FUSION+'stringent/star_fusion_stringent_qc.sh',
    'P227/journal.xlsx': 'https://pmc-oa-opendata.s3.amazonaws.com/PMC11339615.1/mmc2.xlsx',
}
SAMPLES = ['merged','MK_E_prog','Erythroblast','Normoblast','HSC','G_M_prog']


def need(condition, message):
    if not condition:
        raise ValueError(message)


def fetch(url):
    with urlopen(Request(url,headers={'User-Agent':'OmicsMatic source review'}),timeout=120) as response:
        return response.read()


def build():
    with ThreadPoolExecutor(6) as pool:
        files = dict(zip(RESOURCE,pool.map(fetch,RESOURCE.values())))
    def text(key):
        return files[key].decode('utf-8-sig')
    def table(key):
        return list(csv.DictReader(StringIO(text(key)),delimiter='\t'))
    def attest(key,strings):
        lines=text(key).splitlines()
        result={}
        for token in strings:
            hits=[i for i,s in enumerate(lines,1) if token in s]
            need(hits,'Source code differs in '+key+' for '+token)
            result[token]=hits
        return result
    def tree(repo_ref):
        owner,repo,ref=repo_ref.rstrip('/').split('/')
        data=json.loads(fetch(f'https://api.github.com/repos/{owner}/{repo}/git/trees/{ref}?recursive=1'))
        need(not data['truncated'],'Incomplete study repository listing')
        return [a['path'] for a in data['tree'] if a['type']=='blob']
    stage = attest('P153/one_gene.R',('e2g_threshold <- 0.177','fdr = scaled_widths',
        'interaction.measure = "fdr"','interaction.dimension = "width"','scores <- log10(scores)',
        '(scores - threshold) / (1 - threshold)','return(flipped)','col.interactions = scaled_colors',
        'geneTrack = GeneRegionTrack','DataTrack(range = atac_file','type = c("heatmap")','ordered_biosample_names_Pearson_jaccard.rds'))
    selection = attest('P153/scorer.R',('TargetGene == gene','class != "promoter"','filter(score >= threshold)',
        'makeGRangesFromDataFrame(scores','x[x$score >= e2g_threshold]','E2G.Score.qnorm'))
    locus, = [x for x in table('P153/loci.tsv') if x['gene']=='SPTA1']
    need(locus['locus']=='chr1:158,605,000-158,702,000','Published SPTA1 window differs')
    ids=locus['biosamples_expanded'].split(',')
    samplefiles={x['biosample']:x['ATAC_bw'] for x in table('P153/samples.tsv')}
    wb=load_workbook(BytesIO(files['P153/journal.xlsx']),read_only=True,data_only=True)
    try:
        sheet=iter(wb['Table S6'].values)
        header=next(row for row in sheet if row[0]=='cell_type_id')
        by_id={r[0]:r[header.index('scE2G_Multiome_full_prediction_file')] for r in sheet}
    finally:
        wb.close()
    journal_ids=['BMMC22' if s=='BMMC22_combined' else s for s in ids]
    urls=[by_id[sample] for sample in journal_ids]
    need(all(n.endswith('.'+t+'.tsv.gz') for n,t in zip(urls,SAMPLES)),'Unexpected source cell-type mapping')
    region_files=tree(B); study_scripts=sorted(f for f in region_files if f.startswith('scripts/'))
    need(all(s.endswith('.py') for s in study_scripts) and len(study_scripts)==3,'Regional source-code inventory changed')
    w=load_workbook(BytesIO(files['P175/S7.xlsx']),read_only=True,data_only=True)
    try:
        s7 = {sh.title:sh.max_row for sh in w}
    finally:
        w.close()
    fusion = attest('P227/figures.Rmd',('finspector.fa','finspector.gtf','finspector.consolidated.bam',
        'type = c("coverage", "sashimi")','### ROPN1B inversion','ropn1b_geneTrack <- GeneRegionTrack',
        'tracklist = list(gTrack, sv_track, ropn1b_geneTrack)','width = sv_end - sv_start',
        'window_left <- 7500','window_right <- 7500','HighlightTrack(trackList = tracklist'))
    shell={'P227/max_sensitivity.sh':attest('P227/max_sensitivity.sh',('STAR-Fusion','--STAR_max_mate_dist 50000','--max_sensitivity')),
           'P227/stringent.sh':attest('P227/stringent.sh',('STAR-Fusion','--FusionInspector validate','--denovo_reconstruct','--examine_coding_effect'))}
    files227=tree(C)
    missing=['misexp_vrnt_features.tsv','finspector.gtf','finspector.fa','finspector.consolidated.bam']
    need(not any(Path(f).name in missing for f in files227),'Author release now supplies a key participant file')
    return dict(sources={k:dict(url=url,bytes=len(files[k]),sha256=hashlib.sha256(files[k]).hexdigest())
                         for k,url in RESOURCE.items()},
        P153=dict(reported_versions={'Gviz':'1.46.1','GenomicInteractions':'1.36.0'},locus_row=locus,
                  single_gene_source_lines=stage,selection_source_lines=selection,
                  fig1d_sources=dict(zip(ids,urls)),normalized_accessibility_paths_are_author_local=
                  all(samplefiles[s].startswith('/oak/') for s in ids),
                  GTF='GENCODE v43 basic filtered to author gene universe',score_column='E2G.Score.qnorm',
                  coordinate_note='Original makeGRangesFromDataFrame call uses its one-based start default.',
                  missing_historical_inputs=['directly downloadable historical normalized ATAC bigWigs from sample_key',
                      'full precomputed ordering of all biosamples as saved in the cited RDS file']),
        P175=dict(reported_gviz_version=None,author_revision=B,source_scripts=study_scripts,
                  released_S7_sheets=s7,public_LD_tables=sorted(p for p in region_files if 'LDmtx.csv' in p),
                  independent_workflow='LDheatmap R package for pairwise r-squared; different input from Gviz genome tracks.',
                  individual_data_access='Taiwan Biobank Data Access Committee'),
        P227=dict(reported_gviz_version='1.38.4',reported_STAR_Fusion_version='1.10.1',
                  reported_FusionInspector_version=None,source_lines=fusion,discovery_script_lines=shell,
                  figure_5F='Public genomic inversion coordinates and GENCODE v31 support axis, annotation and transcript tracks.',
                  figure_5D='Authors use an individual FusionInspector virtual reference, GTF and paired alignments.',
                  missing_from_repository=missing,controlled_accessions=['EGAD00001008015','EGAD00001008661']))


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--write',action='store_true')
    args=parser.parse_args()
    raw=(json.dumps(build(),indent=2,ensure_ascii=False)+'\n').encode()
    if args.write:
        OUT.write_bytes(raw)
    else:
        need(OUT.read_bytes()==raw,'Stored study source evidence differs')
    print(f'{OUT.name} {len(raw)} bytes {hashlib.sha256(raw).hexdigest()}')
