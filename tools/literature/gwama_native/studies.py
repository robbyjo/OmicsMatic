# SPDX-License-Identifier: GPL-3.0-or-later
"""Recheck the five catalog mappings against exact versioned PMC inputs, offline."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
from xml.etree import ElementTree as ET
import zipfile

CATALOG = Path(__file__).resolve().parents[3] / 'docs/literature/catalog-20261224'
PAPERS = {
    'P074': ('PMC12807872', 'b6df843a644e0ce7341601dbb3dad54f840fffe0e23388ed0eddf0dfebffc09b',
             {46: ['gwama', '2.2.2', 'intercept', '0.001', '0.05/261', 'random-effects', '0.3']},
             'Fixed effects per stratum, quality and frequency filters, reported lead sensitivity',
             'Supply harmonized summaries, aggregate MAF and the independent leads with reported q values.'),
    'P128': ('PMC13553296', 'c3652af7340956299b010c23821c8fc1b9fd5a9a48dc80b1954f92a3908f2f5b',
             {44: ['gwama', '2.1', 'japanese', 'korean'], 48: ['gwama', '2.1', 'finngen'],
              50: ['gwama', '2.1', 'ldpred2']},
             'Keep the three summary-statistic combinations separate',
             'The historical 2.1 runtime and settings are unresolved. No PRS fitting here.'),
    'R011': ('PMC12597818', '9438f3e8f2b2706c2adc1dd50a738de15c42fc2650f41faf8c9368d2435aa919',
             {37: ['gwama', 'fixed-effects', 'inverse-variance']},
             'Fixed inverse-variance pooling of lead estimates per measurement',
             'Supply a checked lead list, measurement units and independent cohort estimates.'),
    'R035': ('PMC12119359', '291633c64026113423643d10c2c471846c0c0dc3a6105f8e47f063485476dce3',
             {57: ['gwama', 'differentiated', 'heterogeneity'], 108: ['gwama', '2.2.2']},
             'Use the dedicated gwama-sex command for the between-sex tests',
             'Partitioning rows by stratum alone does not test a difference between strata.'),
    'R047': ('PMC12443626', '172605c82458a985adda4641543cef493468794378f9c8d41a395a856b1ab175',
             {213: ['five ancestries', 'metal', 'fixed-effects', 'random-effect', 'gwama']},
             'Random effects across ancestry estimates with separate fixed-effect METAL analysis',
             'DerSimonian-Laird is the selected GWAMA 2.2.2 estimator. Verify the original version.'),
}
SUPPLEMENT = '6321a014eb442239930e6ccc830256e4cf351950671a9c5f0c484a9b286d4b13'


def table(name):
    with (CATALOG / name).open(encoding='utf-8-sig', newline='') as f:
        return list(csv.DictReader(f, delimiter='\t'))


def verify(file, digest):
    if hashlib.sha256(file.read_bytes()).hexdigest() != digest:
        raise ValueError(f'Unexpected version of {file.name}. Restore the pinned source.')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source', type=Path, required=True)
    args = parser.parse_args()
    articles = {r['paper_id']: r for r in table('papers.tsv')}
    uses = [r for r in table('tool-uses.tsv') if r['tool_id'] == 'gwama']
    if sorted(r['paper_id'] for r in uses) != sorted(PAPERS):
        raise ValueError('GWAMA roster changed. Review all five source mappings.')
    result = []
    for name, (pmcid, digest, anchors, scope, limit) in PAPERS.items():
        paper = articles[name]
        xml = args.source / (name + '.xml')
        verify(xml, digest)
        root = ET.parse(xml)
        ids = [e.text for e in root.iter('article-id')]
        if (pmcid != paper['pmcid'] or paper['doi'] not in ids
                or pmcid not in ids and pmcid[3:] not in ids):
            raise ValueError(f'Article identity mismatch for {name}')
        base = f'https://pmc-oa-opendata.s3.amazonaws.com/{pmcid}.1/'
        item = dict(paper_id=name, pmcid=pmcid, doi=paper['doi'], version=1, xml_sha256=digest,
                    xml_url=base+pmcid+'.1.xml', scope=scope, limitation=limit, study_reproduced=False)
        if name == 'R047':
            file = args.source / 'R047.docx'
            verify(file, SUPPLEMENT)
            with zipfile.ZipFile(file) as archive:
                doc = ET.fromstring(archive.read('word/document.xml'))
            ns = '{http://schemas.openxmlformats.org/wordprocessingml/2006/main}'
            paragraphs = [''.join(e.text or '' for e in p.iter(ns+'t')) for p in doc.iter(ns+'p')]
            item.update(supplement_sha256=SUPPLEMENT,
                        supplement_url=next(r['source_url'] for r in uses if r['paper_id']==name))
        else:
            paragraphs = [''.join(p.itertext()) for p in root.iter('p')]
        checked = []
        for idx, words in anchors.items():
            text = ' '.join(paragraphs[idx - 1].split())
            if not all(w in text.lower() for w in words):
                raise ValueError(f'Review source evidence for {name}, paragraph {idx}')
            checked.append(dict(paragraph_one_based=idx,
                                normalized_text_sha256=hashlib.sha256(text.encode()).hexdigest()))
        result.append(dict(item, checks=checked))
    print(json.dumps(result, indent=2))


if __name__ == '__main__':
    main()
