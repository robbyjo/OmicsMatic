"""Recover P089 public data, validating the original Git blobs. Write only source metadata to the receipt."""
import argparse,hashlib,json,subprocess,urllib.request
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
OWNER='ForceField17/WatchDHL'
COMMIT='0c2acf16705d189007f140e2b210c2b900994892'
ROOT_URL='https://pmc-oa-opendata.s3.amazonaws.com/PMC10703697.1/'
WORKBOOK='41588_2023_1561_MOESM3_ESM.xlsx'
FIGURE='41588_2023_1561_MOESM4_ESM.xlsx'
PROJECT='BCL2_and_MYC_rearrangement/'
FILES=['README.md','WGS_data_preprocessing/Run_BWA_mapping.sh','WGS_data_preprocessing/Sample_Index.txt','sequencing_design/sample_table.txt',
'All_SVs/CircosPlot/DHL.confident_SVs.txt','All_SVs/CircosPlot/FL.confident_SVs.txt','All_SVs/CircosPlot/figures_DHL.R','All_SVs/CircosPlot/figures_FL.R']
FILES += [PROJECT+n for n in ('Allele_frequency/FIGURE.R','Allele_frequency/SV_read_count.txt','Allele_frequency/Fig1d_AF_BCL2.pdf','Allele_frequency/Fig1e_AF_MYC.pdf','Circles/BCL2_MYC.bedpe','breakpoint_position.txt','gencode_annotation.txt','plot_breakpoints.R')]
def remote(url):return urllib.request.urlopen(urllib.request.Request(url,headers={'User-Agent':'Published human study source verification'}),timeout=100).read()
def main(root):
    ref=root/'refs';ref.mkdir(mode=0o700,parents=True,exist_ok=True)
    tree_url=f'https://api.github.com/repos/{OWNER}/git/trees/{COMMIT}?recursive=1'
    tree=json.loads(remote(tree_url));assert tree['sha']==COMMIT and not tree['truncated']
    members={x['path']:x for x in tree['tree'] if x['type']=='blob'}
    sources=[(f'watch/{p}',f'https://raw.githubusercontent.com/{OWNER}/{COMMIT}/{p}',members[p]['sha']) for p in FILES]
    sources += [(n,ROOT_URL+n,None) for n in (WORKBOOK,FIGURE,'PMC10703697.1.xml','41588_2023_1561_MOESM1_ESM.pdf')]
    def pull(task):
        name,url,blob=task;p=ref/name;p.parent.mkdir(parents=True,exist_ok=True)
        if not p.exists():p.write_bytes(remote(url))
        data=p.read_bytes()
        if blob:assert hashlib.sha1(b'blob '+str(len(data)).encode()+b'\0'+data).hexdigest()==blob
        return dict(resource=name,source=url,bytes=len(data),sha256=hashlib.sha256(data).hexdigest(),source_git_blob=blob)
    with ThreadPoolExecutor(max_workers=4) as ex:results=list(ex.map(pull,sources))
    (root/'STUDY-SOURCES.json').write_text(json.dumps(dict(status='PASS',project_commit=COMMIT,repository_entries=len(tree['tree']),repository_VCF_BCF_BAM_CRAM_files=[n for n in members if n.lower().endswith(('.vcf','.vcf.gz','.bcf','.bam','.cram'))],sources=results,raw_study_access='Controlled dbGaP phs003398.v1.p1; this verification uses released statistical summaries, coordinates, and figure code.'),indent=2)+'\n')
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('root',type=Path);main(p.parse_args().root)
