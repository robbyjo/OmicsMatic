"""Qualify the packaged native MendelVar operations against the released Bristol Yap example."""
import argparse
from collections import Counter, defaultdict
import csv
import hashlib
import json
from pathlib import Path
import re
import subprocess
import zipfile


YAP = "df3164472e0f2913489770f612767d943ddbe6097a77a5c44abda304e6202a1d"
BUILD = "GRCh38"
RELEASE = "Bristol-Yap2018-example-" + YAP[:12]
LOCI = ["ID", "chrom", "interval_start", "interval_end"]
GENE = ["gene_name", "alias_symbol", "hgnc_id", "Ensembl_gene_id", "gene_start", "gene_end", "strand"]
FIELDS = ["disease_name", "hpo", "do", "disease_description"]
TERMS = ["thyroid", "immune", "immuno"]


def digest(path):
    with path.open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def read_table(path):
    with path.open(encoding="utf8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        return reader.fieldnames, list(reader)


def write_table(path, header, rows):
    with path.open("x", encoding="utf8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(header)
        writer.writerows(rows)


def packaged(args, operation, name, **opts):
    dest = args.stage / name
    cmd = [args.java, "-jar", str(args.jar), "mendelvar", operation, "--no-log", "--no-config",
           "--genome-build", BUILD, "--annotation-version", RELEASE, "--out", str(dest)]
    for key, value in opts.items():
        cmd.extend(["--" + key.replace("_", "-"), str(value)])
    subprocess.run(cmd, check=True, capture_output=True, text=True)
    status = json.loads((dest / "analysis-status.json").read_text())
    assert status["exit_code"] == 0, status
    return dest


def compare_review(args, original, rows, header):
    term_file = args.stage / "keywords.txt"
    term_file.write_text("\n".join(TERMS) + "\n")
    result = packaged(args, "review", "keyword-review", input=original, keywords=term_file, fields=",".join(FIELDS))
    found = []
    kept = []
    counts = Counter()
    for number, r in enumerate(rows, 1):
        matches = [(field, term) for field in FIELDS for term in TERMS if term in r[field].lower()]
        for field, term in matches:
            found.append([str(number), r["ID"], r["gene_name"], field, term])
            counts[field, term] += 1
        if matches:
            kept.append(r)
    selected_header, selected = read_table(result / "selected.tsv")
    assert (header, kept) == (selected_header, selected), "Selection or evidence/order differs"
    with (result / "keyword-matches.tsv").open(encoding="utf8", newline="") as handle:
        evidence = list(csv.reader(handle, delimiter="\t"))
    assert evidence == [["source_record", "ID", "gene_name", "field", "keyword"], *found]
    ontology_fields = {}
    for field in ("hpo", "do"):
        tokens = [re.split("[;,]", row[field]) for row in rows]
        assert all(t.isdecimal() or t in ("", "NA") for values in tokens for t in values)
        with_ids = sum(any(t.isdecimal() for t in values) for values in tokens)
        ontology_fields[field] = dict(rows_with_numeric_ids=with_ids, rows_without_ids=len(rows)-with_ids,
                                      published_description_text=False)
    return dict(input_rows=len(rows), terms=TERMS, searched_fields=FIELDS, ontology_fields=ontology_fields,
                selected_rows=len(kept), selected_loci=len({r["ID"] for r in kept}),
                selected_genes=len({r["hgnc_id"] for r in kept}), explicit_field_term_hits=len(found),
                counts=[dict(field=f, keyword=t, matches=n) for (f, t), n in sorted(counts.items())],
                selected_sha256=digest(result/"selected.tsv"), field_matches_sha256=digest(result/"keyword-matches.tsv"))


def obo_reference(path, namespace):
    """Parse the declared class stanzas directly as tagged text for the independent readback."""
    import gzip
    text = (gzip.open(path, "rt",encoding="utf8") if path.suffix==".gz" else path.open(encoding="utf8"))
    with text as stream:
        content = stream.read()
    release, = re.findall(r"^data-version:\s*([^\n]+)", content[:content.index("[Term]")], flags=re.M)
    def unescape(term):
        return re.sub(r"\\(.)",lambda m:{"n":"\n","t":"\t","W":" "}.get(m[1],m[1]),term)
    direct={}
    alternatives=defaultdict(set)
    for raw in re.findall(r"^\[Term\]\s*\n(.*?)(?=^\[|\Z)",content,flags=re.M | re.S):
        tags=defaultdict(list)
        for line in raw.splitlines():
            key,sep,val=line.partition(": ")
            if sep:tags[key].append(val)
        if not tags["id"]:continue
        canonical=tags["id"][0].split()[0]
        if not canonical.startswith(namespace+":"):continue
        label=unescape(re.match(r"(?:\\.|[^\\!])*", tags["name"][0])[0]).rstrip()
        definition=unescape(re.match(r'^"((?:\\.|[^"\\])*)"',tags["def"][0])[1]) if tags["def"] else ""
        obsolete="true" if tags["is_obsolete"] and tags["is_obsolete"][0].split()[0]=="true" else "false"
        direct[canonical]=(canonical,label,definition,obsolete)
        for alt in tags["alt_id"]:
            key=alt.split()[0]
            if key.startswith(namespace+":"):alternatives[key].add(canonical)
    ambiguous={key for key,targets in alternatives.items() if len(targets)>1 and key not in direct}
    mapping={key:direct[next(iter(targets))] for key,targets in alternatives.items() if len(targets)==1}
    mapping.update(direct)
    return release.strip(),mapping,ambiguous,len(direct.keys() & alternatives.keys())


def compare_ontology(args,original,rows,header):
    namespace={"hpo":"HP","do":"DOID"}
    sources={field:obo_reference(path,namespace[field]) for field,path in [("hpo",args.hpo_obo),("do",args.do_obo)]}
    output=packaged(args,"review","ontology-review",input=original,keywords=args.stage/"keywords.txt",fields=",".join(FIELDS),
                    hpo_obo=args.hpo_obo,do_obo=args.do_obo)
    expected=[];selected=[];unmapped=[];resolved=Counter(); unresolved=Counter(); nature=Counter(); added=0
    for number,r in enumerate(rows,1):
        literal=any(t in r[f].lower() for t in TERMS for f in FIELDS)
        hits=[]
        for field,(release,mapping,ambiguous,_) in sources.items():
            tokens=dict.fromkeys(t.strip() for t in re.split("[;,|]",r[field]) if t.strip() not in ("","NA","."))
            for token in tokens:
                key=token if ":" in token else namespace[field]+":"+token
                term=mapping.get(key)
                prefix=[str(number),r["ID"],r["gene_name"],field,token]
                if term is None:
                    reason="wrong_namespace" if not key.startswith(namespace[field]+":") else (
                            "ambiguous_alternate" if key in ambiguous else "absent_from_release")
                    unmapped.append([*prefix,release,reason]);unresolved[field,token]+=1;continue
                resolved[field]+=1
                canonical,label,definition,obsolete=term
                for prop,text in (("name",label),("definition",definition)):
                    for t in TERMS:
                        if t in text.lower():
                            hits.append([*prefix,canonical,"primary" if key==canonical else "alternate",obsolete,prop,t,text,release])
                            nature[field,prop,t]+=1
        if literal or hits:selected.append(r)
        if hits and not literal:added+=1
        expected.extend(hits)
    oh,actual=read_table(output/"selected.tsv")
    assert oh==header and actual==selected
    for file,oracle in [("ontology-matches.tsv",expected),("ontology-unmapped.tsv",unmapped)]:
        with (output/file).open(encoding="utf8",newline="") as handle:
            reader=csv.reader(handle,delimiter="\t");next(reader);assert list(reader)==oracle,file
    return dict(all_input_rows=len(rows),selected_rows=len(selected),selected_loci=len({r["ID"] for r in selected}),
                selected_genes=len({r["hgnc_id"] for r in selected}),additional_rows_selected_only_through_ontology=added,
                sources={k:dict(data_version=v[0],lookup_ids_including_alternate=len(v[1]),direct_and_alias_ids=v[3],
                                sha256=digest(args.hpo_obo if k=="hpo" else args.do_obo)) for k,v in sources.items()},
                resolved_record_field_identifiers=dict(resolved),unresolved_occurrences=len(unmapped),
                unresolved_distinct_identifiers=len(unresolved),matched_properties=len(expected),
                hits_by_property=[dict(field=f,property=p,keyword=k,matches=n) for (f,p,k),n in sorted(nature.items())],
                output_sha256={f:digest(output/f) for f in ("selected.tsv","keyword-matches.tsv","ontology-matches.tsv","ontology-unmapped.tsv")})

def compare_projection(args, header, rows, points):
    query = args.stage / "intervals.tsv"
    write_table(query, ["genome_build", *LOCI],
                ([BUILD, locus, chrom, max(1, pos - 500000), pos + 500000] for chrom, pos, locus in points))
    intervals = {locus: (chrom.removeprefix("chr"), max(1, pos - 500000), pos + 500000) for chrom, pos, locus in points}
    assert len(points) == len(intervals)
    genes = defaultdict(lambda: defaultdict(Counter))
    gene_columns = header[len(LOCI):]
    assert header[:len(LOCI)] == LOCI and gene_columns[:len(GENE)] == GENE
    for record in rows:
        assert intervals[record["ID"]] == (record["chrom"].removeprefix("chr"), int(record["interval_start"]), int(record["interval_end"]))
        evidence = tuple(record[col] for col in gene_columns)
        genes[record["hgnc_id"]][record["ID"]][(record["chrom"], *evidence)] += 1
    # Use one locus per gene to recover its published annotation. All other occurrences are withheld.
    annotation = args.stage / "projected-annotations.tsv"
    first_locus = {}
    records = []
    for gene, by_locus in genes.items():
        seed = first_locus[gene] = next(iter(by_locus))
        for evidence in by_locus[seed].elements():
            records.append([BUILD, RELEASE, *evidence])
    write_table(annotation, ["genome_build", "annotation_version", "chrom", *gene_columns], records)
    result = packaged(args, "overlap", "projected-overlap", intervals=query, annotations=annotation)
    returned_header, returned = read_table(result/"disease_overlap.txt")
    assert returned_header == header
    def multiset(data):
        return Counter(tuple(r[k] for k in header) for r in data)
    reference, observed = multiset(rows), multiset(returned)
    # Exhaustively test every projected gene against every source locus, independently of the Java interval tree.
    predicted = []
    for chrom, pos, locus in points:
        start, end = max(1,pos-500000), pos+500000
        chrom = "chr" + chrom.removeprefix("chr")
        for gene, by_locus in genes.items():
            for annotation, copies in by_locus[first_locus[gene]].items():
                annotated_chrom, *values = annotation
                gene_start = int(values[gene_columns.index("gene_start")])
                gene_end = int(values[gene_columns.index("gene_end")])
                if annotated_chrom == chrom and start <= gene_end and gene_start <= end:
                    predicted.extend([(locus,chrom,str(start),str(end),*values)]*copies)
    assert Counter(predicted) == observed, "Independent exhaustive intersection disagrees with packaged output"
    def discrepancies(diff):
        groups = Counter()
        for row, number in diff.items():
            r = dict(zip(header,row))
            groups[(r["ID"], r["chrom"], r["hgnc_id"], int(r["interval_start"]), int(r["interval_end"]),
                    int(r["gene_start"]), int(r["gene_end"]))] += number
        return [dict(locus=locus, chromosome=chrom, hgnc_id=gene, locus_start=a,locus_end=b,gene_start=c,gene_end=d,
                     interval_gap_bp=max(0,a-d,c-b),evidence_rows=n) for (locus,chrom,gene,a,b,c,d),n in sorted(groups.items())]
    released_only, generated_only = reference-observed, observed-reference
    held_out_published = sum(r["ID"] != first_locus[r["hgnc_id"]] for r in rows)
    held_out_native = sum(r["ID"] != first_locus[r["hgnc_id"]] for r in returned)
    assert (sum(released_only.values()),sum(generated_only.values())) == (56,8)
    sort_keys = [(23 if r["chrom"]=="chrX" else 24 if r["chrom"]=="chrY" else int(r["chrom"][3:]),
                  *(int(r[k]) for k in ("interval_start","interval_end","gene_start","gene_end"))) for r in returned]
    assert sort_keys == sorted(sort_keys)
    return dict(input_loci=len(points), published_matched_loci=len({r["ID"] for r in rows}),
                native_matched_loci=len({r["ID"] for r in returned}), projected_gene_count=len(genes),
                native_gene_count=len({r["hgnc_id"] for r in returned}),
                seed_locus_annotation_rows=len(records), repeated_genes=sum(len(group)>1 for group in genes.values()),
                held_out_published_locus_rows=held_out_published, held_out_native_locus_rows=held_out_native,
                published_rows=len(rows), independent_geometric_rows=len(predicted), native_rows=len(returned),
                identical_to_exhaustive_intersections=True, published_and_native_rows=sum((reference & observed).values()),
                published_only_rows=sum(released_only.values()),native_only_rows=sum(generated_only.values()),
                published_only_pairs=discrepancies(released_only),native_only_pairs=discrepancies(generated_only),
                compared_columns=len(header),result_sha256=digest(result/"disease_overlap.txt"),
                cohort_scope="Annotation rows were projected from the Bristol example. Genes and diseases outside the example were not tested.")


def compare_boundaries(args):
    query = args.stage / "boundary-loci.tsv"
    loci = [(str(n), i) for n in (1, 2) for i in (1, 97, 98, 100, 104, 105, 106, 110, 111, 112)]
    write_table(query, ["genome_build", *LOCI], ([BUILD, f"{c}-{p}", c, p, p] for c, p in loci))
    annotation = args.stage / "boundary-annotations.tsv"
    write_table(annotation, ["genome_build","annotation_version","chrom",*GENE,"disease_name"],
                [[BUILD, RELEASE, "1", "G1", "NA", "1", "ENSG1", 100, 105, "+", "evidence"],
                 [BUILD, RELEASE, "2", "G2", "NA", "2", "ENSG2", 100, 105, "-", "evidence"]])
    output = packaged(args, "overlap", "boundaries", intervals=query, annotations=annotation, gene_upstream=6, gene_downstream=2)
    _, results = read_table(output/"disease_overlap.txt")
    expected = {f"{c}-{p}" for c,p in loci if (94 <= p <= 107 if c=="1" else 98 <= p <= 111)}
    assert Counter(r["ID"] for r in results) == Counter(expected)
    assert all((r["gene_start"],r["gene_end"])==("100","105") for r in results)
    return dict(one_base_queries=len(loci), matched=len(expected), original_coordinates_retained=True,
                gene_five_prime_flank=6, gene_three_prime_flank=2)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("upstream-zip","jar","stage","receipt","hpo-obo","do-obo"):
        parser.add_argument("--"+name,type=Path,required=True)
    parser.add_argument("--original-replay", type=Path, help="Genuine MendelVar/GIGGLE rerun on the same Yap projection")
    parser.add_argument("--p120-overlap", type=Path, help="Original-program P120 interval run over the Bristol public gene projection")
    parser.add_argument("--java",default="java")
    args = parser.parse_args()
    assert digest(args.upstream_zip)==YAP
    assert digest(args.hpo_obo)=="19d7ced710fcc986514b53b5a6cb85e108f79c8c7d32cd8d527e49a2b4958798"
    assert digest(args.do_obo)=="f1a6aed4af13c7df6f680c2dfe414de8ee7a10c61c5f03171185c5b43e6429f1"
    args.stage.mkdir(exist_ok=False,parents=True)
    original = args.stage / "disease_overlap.txt"
    with zipfile.ZipFile(args.upstream_zip) as upstream:
        original.write_bytes(upstream.read("inrich_results/disease_overlap.txt"))
        encoded=upstream.read("inrich_results/input_file.bed")
        point_rows=[line.split() for line in encoded.decode().splitlines() if line.strip()]
        points=[(chrom,int(pos),identifier) for chrom,pos,identifier in point_rows]
    assert digest(original)=="1043df2c02a8e1acdc40e62e898d6770144edfcfc8c0c2fac7dfd3ae08906c60"
    header,rows=read_table(original)
    result=dict(status="PASS",jar_sha256=digest(args.jar),genome_build=BUILD,annotation_version=RELEASE,
                published_archive_url="https://mendelvar.mrcieu.ac.uk/static/inrich_sample_yap2018.zip",
                published_archive_sha256=YAP,published_table_sha256=digest(original),
                raw_locus_file_sha256=hashlib.sha256(encoded).hexdigest(),interval_flank_bp=500000,
                positional_gene_flanks_bp=0,independent_keyword_review=compare_review(args,original,rows,header),
                ontology_keyword_review=compare_ontology(args,original,rows,header),
                public_projection=compare_projection(args,header,rows,points),boundary_controls=compare_boundaries(args))
    if args.original_replay:
        parsed=read_table(args.original_replay)
        assert parsed==read_table(args.stage/"projected-overlap/disease_overlap.txt")
        result["original_replay"]=dict(sha256=digest(args.original_replay),rows=len(parsed[1]),columns=len(parsed[0]),
                                       complete_parsed_table_and_row_order_identical=True)
    if args.p120_overlap:
        file_hash=digest(args.p120_overlap)
        assert file_hash=="99fe3dae41db196a3c8da8dee68176d7da6f1748224f1936e7c250cb0594d314"
        study=argparse.Namespace(**vars(args));study.stage=args.stage/"P120";study.stage.mkdir()
        header,rows=read_table(args.p120_overlap)
        assert len(rows)==981
        result["P120_public_projection_review"]=dict(input_sha256=file_hash,input_rows=len(rows),
                source_loci=350, overlap_loci=len({r["ID"] for r in rows}),overlap_genes=len({r["hgnc_id"] for r in rows}),
                independent_keyword_review=compare_review(study,args.p120_overlap,rows,header),
                ontology_keyword_review=compare_ontology(study,args.p120_overlap,rows,header),
                interpretation="Original MendelVar run over 350 P120 lead intervals using only the public Bristol projected gene evidence.")
    with args.receipt.open("x", encoding="utf8") as handle:
        json.dump(result,handle,indent=2);handle.write("\n")


if __name__ == "__main__":
    main()
