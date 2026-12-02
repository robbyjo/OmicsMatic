# SPDX-License-Identifier: GPL-3.0-or-later
"""Extract every marker from two complete locked public portal snapshots, offline."""
import argparse
import csv
import hashlib
from html.parser import HTMLParser
import json
from pathlib import Path

SOURCES = {
    'human_pbmc': dict(sha256='56351d37e2df918c6b7e08a2a56f6c7c67e78045b7b9cc010577a0a9e8c4946a',classes=[7,30,57],marker_rows=[70,300,566]),
    'human_liver': dict(sha256='12f78dee4fa9e40ae06f3b247fa2a56a276b5902ec87ca4d4fc813f6b1732218',classes=[8,23],marker_rows=[80,230])}
HEADER = ['reference','annotation_level','source_heading','source_label','expanded_label','ontology_label','ontology_url','marker_rank','gene']
PROFILE = 'complete-PBMC-liver-public-portal-marker-snapshot-20261202-v1'


def require(value,message):
    if not value:raise ValueError(message)


class Tables(HTMLParser):
    def __init__(self):
        super().__init__(convert_charrefs=True)
        self.tables=[];self.table=None;self.row=None;self.cell=None;self.summary=None;self.heading=None
    def handle_starttag(self,tag,attrs):
        if tag=='summary':self.summary=[]
        elif tag=='table':
            require(self.table is None,'Nested tables unsupported')
            self.table=dict(heading=self.heading,rows=[]);self.tables.append(self.table)
        elif tag=='tr' and self.table is not None:
            self.row=[];self.table['rows'].append(self.row)
        elif tag in ['th','td'] and self.row is not None:
            self.cell=dict(parts=[],links=[])
        elif tag=='a' and self.cell is not None:
            href=dict(attrs).get('href')
            if href is not None:self.cell['links'].append(href)
    def handle_endtag(self,tag):
        if tag=='summary' and self.summary is not None:
            self.heading=' '.join(''.join(self.summary).split());self.summary=None
        elif tag in ['th','td'] and self.cell is not None:
            self.row.append(dict(text=' '.join(''.join(self.cell['parts']).split()),links=self.cell['links']));self.cell=None
        elif tag=='tr':self.row=None
        elif tag=='table':self.table=None
    def handle_data(self,data):
        if self.summary is not None:self.summary.append(data)
        if self.cell is not None:self.cell['parts'].append(data)


def extract(source,out):
    require(source.is_dir() and not out.exists() and out.parent.is_dir(),'Existing source directory and NEW output required')
    rows=[];groups=[];sources={}
    for reference,expected in SOURCES.items():
        path=source/(reference+'.html');raw=path.read_bytes()
        require(hashlib.sha256(raw).hexdigest()==expected['sha256'],'Locked whole HTML source changed; restore the exact GCS generation: '+reference)
        parser=Tables();parser.feed(raw.decode('utf8'));parser.close()
        require(len(parser.tables)==len(expected['classes']),'Complete named table population required')
        sources[reference]=dict(bytes=len(raw),sha256=expected['sha256'],source_url='https://azimuth.hubmapconsortium.org/references/'+reference+'/')
        for index,table in enumerate(parser.tables):
            level='celltype.l'+str(index+1)
            require(table['heading'] in [level,level+' (default)'],'Unexpected original table heading')
            header=[cell['text'] for cell in table['rows'][0]]
            require(header==(['Label','Expanded Label','OBO Ontology ID','Markers'] if reference=='human_pbmc' else ['Label','Markers']),
                    'Complete original marker table schema required')
            data=table['rows'][1:];require(len(data)==expected['classes'][index],'Complete original class population required')
            labels=set();genes=[]
            for cells in data:
                require(len(cells)==len(header),'Complete original table row required')
                label=cells[0]['text'];require(label and label not in labels,'Literal unique source class required');labels.add(label)
                markers=[gene.strip() for gene in cells[-1]['text'].split(',')]
                require(markers and all(markers),'Complete nonempty original marker list required')
                expanded=cells[1]['text'] if reference=='human_pbmc' else ''
                ontology=cells[2]['text'] if reference=='human_pbmc' else ''
                links=cells[2]['links'] if reference=='human_pbmc' else []
                require(len(links)<=1,'Unexpected multiple source ontology links')
                for rank,gene in enumerate(markers,1):
                    row=[reference,level,table['heading'],label,expanded,ontology,links[0] if links else '',str(rank),gene]
                    require(all(not any(c in value for c in '\t\r\n\0') for value in row),'TSV separator in literal source field')
                    rows.append(row);genes.append(gene)
            require(len(genes)==expected['marker_rows'][index],'Complete original variable-length marker lists required')
            groups.append(dict(reference=reference,annotation_level=level,source_heading=table['heading'],classes=len(data),
                               marker_rows=len(genes),unique_genes=len(set(genes))))
    require(len(rows)==1246 and sum(x['classes'] for x in groups)==125,'Complete two-reference five-level population required')
    out.mkdir(mode=0o700)
    with (out/'markers.tsv').open('x',encoding='utf8',newline='') as stream:
        writer=csv.writer(stream,delimiter='\t',lineterminator='\n',quoting=csv.QUOTE_NONE,escapechar=None)
        writer.writerow(HEADER);writer.writerows(rows)
    raw=(out/'markers.tsv').read_bytes()
    result=dict(schema_version=1,status='COMPLETE_LOCKED_PORTAL_MARKER_TABLE_EXTRACTION_ONLY',profile=PROFILE,
        sources=sources,table=dict(bytes=len(raw),sha256=hashlib.sha256(raw).hexdigest()),groups=groups,
        references=2,annotation_levels=5,classes=125,marker_rows=1246,
        short_original_PBMC_L3_lists={'B memory kappa':9,'B naive kappa':9,'CD8 TEM_1':8},
        spelling_order_and_source_ontology_links_preserved=True,
        missing_liver_expanded_labels_or_ontology_invented=False,historical_paper_panel_or_release_inferred=False,
        differential_marker_selection_reimplemented=False,enrichment_test_executed=False,new_family_credit=0,whole_goal_complete=False)
    with (out/'PANEL.json').open('x',encoding='utf8') as stream:stream.write(json.dumps(result,indent=2)+'\n')
    return result


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source',type=Path,required=True);parser.add_argument('--out',type=Path,required=True)
    args=parser.parse_args()
    try:
        result=extract(args.source.resolve(strict=True),args.out.absolute())
        print(json.dumps(dict(status=result['status'],table=result['table'],groups=result['groups'],new_family_credit=0)))
    except Exception as error:
        raise SystemExit('FAIL2: no complete source marker panel admitted. Restore both exact source HTML snapshots from the generation-pinned GCS receipt and use a NEW output: '+str(error))
