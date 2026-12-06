"""Archive and fully verify original public WARP paper references, or restore an exact generation."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
import json
from pathlib import Path
import subprocess
import sys
import urllib.request

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from pinned_reference import mirror_original

PREFIX = 'gs://fhs-data/joehanes/omicsmatic/references/warp-exome/papers-v1/'
GIT = '81413cefd32520d036c53f88e8c2922db55546c0'
EUTILS = 'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/'
PMC = 'https://pmc-oa-opendata.s3.amazonaws.com/'
RAW = f'https://raw.githubusercontent.com/comp-med/seer-pqtl-elgh/{GIT}/05_fine_mapping/'


def source_urls():
    return {
        'P168-article.xml': PMC+'PMC13447103.1/PMC13447103.1.xml',
        'P168-tables.xlsx': PMC+'PMC13447103.1/41588_2026_2697_MOESM4_ESM.xlsx',
        'P168-author-tree.json': f'https://api.github.com/repos/comp-med/seer-pqtl-elgh/git/trees/{GIT}?recursive=1',
        'P168-fine-mapping.R': RAW+'04_fine_mapping_fused.R',
        'P168-get-region-wes.sh': RAW+'get_region_wes.sh',
        'P230-article.xml': PMC+'PMC11339613.1/PMC11339613.1.xml',
        'P230-supplement.pdf': PMC+'PMC11339613.1/mmc1.pdf',
        'P230-HDAC3-protein.fa': EUTILS+'efetch.fcgi?db=protein&id=NP_003874.2&rettype=fasta&retmode=text',
        'P230-hg38-RefSeq.json': 'https://api.genome.ucsc.edu/getData/track?genome=hg38;track=ncbiRefSeqCurated;chrom=chr5;start=141620880;end=141636849',
        'P230-clinvar-search.json': EUTILS+'esearch.fcgi?db=clinvar&term=HDAC3%5Bgene%5D&retmax=500&retmode=json',
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--sources', type=Path, required=True)
    operation = parser.add_mutually_exclusive_group(required=True)
    operation.add_argument('--archive', type=Path, help='New JSON receipt')
    operation.add_argument('--restore', type=Path, help='Generation-pinned receipt')
    args = parser.parse_args()
    args.sources.mkdir(exist_ok=True, parents=True)
    if args.restore:
        receipt = json.loads(args.restore.read_bytes())
        for item in receipt['objects']:
            path = args.sources / item['name']
            if not path.exists():
                subprocess.run(['gcloud','storage','cp',item['uri']+'#'+item['generation'],str(path)],check=True)
            assert path.stat().st_size == item['bytes'] and sha256(path.read_bytes()).hexdigest() == item['sha256']
        return
    urls = source_urls()
    def fetch(name):
        path = args.sources / name
        if not path.exists():
            with urllib.request.urlopen(urls[name], timeout=120) as response, path.open('xb') as file:
                file.write(response.read())
        return path
    ids = json.loads(fetch('P230-clinvar-search.json').read_bytes())['esearchresult']['idlist']
    urls['P230-clinvar-summary.json'] = EUTILS+'esummary.fcgi?db=clinvar&retmode=json&id='+','.join(ids)
    def archive(name):
        file = fetch(name)
        info = dict(name=name,source=urls[name],bytes=file.stat().st_size,sha256=sha256(file.read_bytes()).hexdigest())
        return mirror_original(file, name, info, PREFIX)
    with ThreadPoolExecutor(max_workers=4) as pool:
        objects = list(pool.map(archive,sorted(urls)))
    receipt = dict(schema_version=1,status='PASS',prefix=PREFIX,objects=objects,
                   total_bytes=sum(v['bytes'] for v in objects),
                   reused_GRCh38_reference='docs/literature/nfcore-hic210-conda/P228-REFERENCE-GCS.json',
                   additional_WARP_reference_names=['exome_calling_regions.v1.interval_list','exome_evaluation_regions.v1.interval_list',
                                                    '1000g.phase3.100k.b38.vcf.gz.dat.bed','1000g.phase3.100k.b38.vcf.gz.dat.UD',
                                                    '1000g.phase3.100k.b38.vcf.gz.dat.mu'])
    with args.archive.open('x') as fp:
        json.dump(receipt, fp, indent=2)
        fp.write('\n')


if __name__ == '__main__':
    main()
