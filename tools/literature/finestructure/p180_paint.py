"""Run the four-autosome Armenian public-data reconstruction, including original and packaged programs.

All recipient-level products stay in the supplied private working directory. The receipt uses group-level counts.
"""
from argparse import ArgumentParser
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
import csv
from hashlib import sha256
import json
import math
from pathlib import Path
import re
from statistics import mean
import subprocess
import xml.etree.ElementTree as ET
import zipfile

from p180_chr22_em import MATRICES, read_em

CHROMOSOMES = (1, 4, 15, 22)
ORIGINAL = Path.home()/".local/opt/omicsmatic"


def execute(argv, cwd, log):
    with (cwd/log).open("w") as sink:
        subprocess.run([str(s) for s in argv],cwd=cwd,stdout=sink,stderr=subprocess.STDOUT,check=True)


def matrix(path):
    with path.open() as f:
        records=[line.split() for line in f if line.strip() and not line.startswith("#")]
    names=records[0][1:]
    return names, {r[0]:[float(value) for value in r[1:]] for r in records[1:]}


def regions(root):
    with zipfile.ZipFile(root/"refs/P180-mmc2.xlsx") as z:
        strings=["".join(el.itertext()) for el in ET.fromstring(z.read("xl/sharedStrings.xml"))]
        rows=ET.fromstring(z.read("xl/worksheets/sheet1.xml")).findall(".//{*}row")
    group={}
    for row in rows:
        d={}
        for cell in row.findall("{*}c"):
            v=cell.findtext("{*}v","")
            d[re.sub(r"[0-9]+$","",cell.get("r"))]=strings[int(v)] if v and cell.get("t")=="s" else v
        if d.get("A") in ("Central Armenians","Eastern Armenians","Western Armenians"):current=d["A"].split()[0]
        if d.get("E") in ("M","F"):group[d["A"]]="Sasun" if d["B"]=="Sasun" else current
    result={}
    with (root/"work/phase22/private-original-id-map.tsv").open() as f:
        for r in csv.DictReader(f,delimiter="\t"):result[r["surrogate"]]=group[r["source"]]
    assert Counter(result.values())=={"Central":13,"Eastern":7,"Western":11,"Sasun":5} and len(group)==len(result)==36
    return result


def partition(text):
    return [[name.strip() for name in r.split(",")] for r in re.findall(r"\(([^()]*)\)",text)]


def xml_check(direct,packaged,ids):
    a,b=ET.parse(direct).getroot(),ET.parse(packaged).getroot()
    rows=a.findall(".//Iteration")
    assert len(rows)==len(b.findall(".//Iteration")) and rows
    fields=0
    for x,y in zip(rows,b.findall(".//Iteration"),strict=True):
        assert [(t.tag,t.text) for t in x]==[(t.tag,t.text) for t in y]
        members=partition(x.findtext("Pop"))
        if not members:members=partition(x.findtext("Populations"))
        assert sorted(z for cluster in members for z in cluster)==sorted(ids)
        fields+=len(x)
    assert a.findtext("Tree")==b.findtext("Tree")
    return rows,dict(records=len(rows),fields=fields,complete_partitions_and_numbers_exact=True,
                     complete_fitted_newick_exact=a.findtext("Tree") is not None)


def main():
    p=ArgumentParser(description=__doc__)
    for n in ["root","jar","out","receipt"]:p.add_argument("--"+n,required=True,type=Path)
    p.add_argument("--java",default="java")
    p.add_argument("--completed-paintings",type=Path,help="Read and revalidate completed per-chromosome comparisons in this directory.")
    args=p.parse_args();root=args.root.resolve();work=root/"work";out=args.out.resolve();out.mkdir(exist_ok=False,parents=True)
    jar=args.jar.resolve()
    front=[args.java,"-jar",jar,"finestructure"]
    cp=ORIGINAL/"chromopainterv2/8431f656/bin/ChromoPainterv2"
    co=ORIGINAL/"chromocombine/0.0.4/bin/chromocombine"
    fs=ORIGINAL/"finestructure/0.0.2/bin/finestructure"
    names=[s.split()[0] for s in (work/"phase22/armenia.ids").read_text().splitlines()]
    geog=regions(root)
    em={}
    for chrom in CHROMOSOMES:
        assert (work/f"phase{chrom}/armenia.ids").read_bytes()==(work/"phase22/armenia.ids").read_bytes()
        assert (work/f"phase{chrom}/private-original-id-map.tsv").read_bytes()==(work/"phase22/private-original-id-map.tsv").read_bytes()
        parallel=work/f"em-ranges{chrom}"
        source=parallel if (parallel/"complete").is_file() else work/f"em{chrom}"
        em[chrom]=read_em(source/"direct.EMprobs.out",names)
    # The paper reports averaging across chromosomes. Each chromosome weights all 36 fitted diploid recipients equally.
    ne,mu=(format(mean(v[k] for v in em.values()),".15g") for k in ["mean_ne","mean_mutation"])
    paint_root=args.completed_paintings.resolve() if args.completed_paintings else out
    def finish(chrom):
        stage=paint_root/f"chr{chrom}";data=work/f"phase{chrom}";prefix=stage/"direct"
        phase=data/f"armenia-chr{chrom}.phase";rec=data/f"armenia-chr{chrom}.recomb";ids=data/"armenia.ids"
        if args.completed_paintings:
            import yaml
            assert json.loads((stage/"pack/analysis-status.json").read_bytes())["exit_code"]==0
            manifest=yaml.safe_load((stage/"pack/manifest.yaml").read_text())
            opts=manifest["options"]
            assert opts["release"]=="chromopainterv2" and opts["ne"]==ne and opts["mutation"]==mu and str(opts["samples"])=="0"
            for name,path in {"phase":phase,"ids":ids,"recomb":rec}.items():
                assert opts[name]==str(path) and manifest["input_sha256"][name]==sha256(path.read_bytes()).hexdigest()
        else:
            stage.mkdir()
            execute([cp,"-g",phase,"-t",ids,"-a","0","0","-r",rec,"-n",ne,"-M",mu,"-s","0","-o",prefix],stage,"direct.log")
            execute(front+["paint-original","--release","chromopainterv2","--phase",phase,"--ids",ids,
                     "--recomb",rec,"--ne",ne,"--mutation",mu,"--samples","0","--out",stage/"pack"],stage,"pack.log")
        equal={}
        for suffix in MATRICES:
            src=stage/("direct."+suffix);dst=stage/("pack/paint."+suffix)
            h=sha256(src.read_bytes()).hexdigest()
            assert src.read_bytes()==dst.read_bytes()
            equal[suffix]=h
        axes,m=matrix(stage/"direct.chunkcounts.out")
        assert axes==list(m)==names and all(len(v)==len(names) and all(math.isfinite(n) for n in v) for v in m.values())
        return dict(chromosome=chrom,markers=int(phase.open().readlines()[1]),counts_checked=36*36,
                    all_five_scientific_matrix_bytes_exact=True,original_matrix_sha256=equal)
    with ThreadPoolExecutor(max_workers=4) as pool:results=list(pool.map(finish,CHROMOSOMES))
    prefixes=[paint_root/f"chr{c}/direct" for c in CHROMOSOMES]
    paths=out/"paintings.txt";paths.write_text("".join(str(s)+"\n" for s in prefixes))
    execute([co,"-o",out/"direct-combined",*prefixes],out,"combine.log")
    execute(front+["combine-original","--release","chromocombine-0.0.4","--paintings",paths,"--out",out/"combined"],out,"pack-combine.log")
    native_count=out/"combined/combined.chunkcounts.out";direct_count=out/"direct-combined.chunkcounts.out"
    equal_combined={}
    for suffix in MATRICES:
        src=out/("direct-combined."+suffix);dst=out/("combined/combined."+suffix)
        assert src.read_bytes()==dst.read_bytes()
        equal_combined[suffix]=sha256(src.read_bytes()).hexdigest()
    factor=float(direct_count.open().readline().split()[-1])
    assert factor>0 and math.isfinite(factor)
    donor_axis,combined_counts=matrix(direct_count)
    assert donor_axis==list(combined_counts)==names
    by_region=defaultdict(list)
    for recipient,values in combined_counts.items():
        for donor,value in zip(names,values,strict=True):
            if donor!=recipient:by_region[(geog[recipient],geog[donor])].append(value)
    assert sum(map(len,by_region.values()))==36*35
    copying_groups=[dict(recipient_region=r,donor_region=d,ordered_nonself_pairs=len(v),
        mean_chunks_per_pair=mean(v),pairs_above_S9_display_cap_100=sum(x>100 for x in v)) for (r,d),v in sorted(by_region.items())]
    old=["--release","0.0.2"]
    chain=out/"direct-chain.xml";tree=out/"direct-tree.xml";seed="73180"
    def chains(pack):
        if pack:
            execute(front+["mcmc-original",*old,"--counts",native_count,"--burnin","100000","--iterations","2000000",
                     "--thin","10000","--seed",seed,"--out",out/"chain"],out,"pack-mcmc.log")
            execute(front+["tree-original",*old,"--counts",native_count,"--mcmc",out/"chain/mcmc.xml","--iterations","10000",
                           "--comparisons","1500","--seed",seed,"--out",out/"tree"],out,"pack-tree.log")
        else:
            execute([fs,"-X","-Y","-m","oMCMC","-s",seed,"-x","100000","-y","2000000","-z","10000",
                     direct_count,chain],out,"direct-mcmc.log")
            execute([fs,"-X","-Y","-m","T","-s",seed,"-x","10000","-t","1500",direct_count,chain,tree],out,"direct-tree.log")
    with ThreadPoolExecutor(max_workers=2) as pool:list(pool.map(chains,[False,True]))
    chain_rows,checked_chain=xml_check(chain,out/"chain/mcmc.xml",names)
    tree_rows,checked_tree=xml_check(tree,out/"tree/tree.xml",names)
    newick=ET.parse(tree).getroot().findtext("Tree")
    assert newick
    tree_text=out/"reconstructed.nwk";tree_text.write_text(newick.rstrip().rstrip(";")+";\n")
    roster=out/"group-counts.tsv";roster.write_text("leaf\tpopulation\tcount\n"+"".join(f"{n}\t{geog[n]}\t1\n" for n in names))
    focus_file=out/"sasuns.txt";focus_file.write_text("Sasun\n")
    execute(front+["clade-counts","--tree",tree_text,"--counts",roster,"--focus",focus_file,"--out",out/"sasuns"],out,"sasuns.log")
    summary=json.loads((out/"sasuns/summary.json").read_bytes())
    assert summary["leaves"]==36 and summary["focus_individuals"]==5
    with (out/"sasuns/focus.tsv").open() as f:
        mrca={r["population"]:int(r["count"]) for r in csv.DictReader(f,delimiter="\t")}
    assert mrca["Sasun"]==5 and sum(mrca.values())==summary["focus_clade_individuals"]
    counts=Counter(int(r.findtext("K")) for r in chain_rows)
    focus={n for n,region in geog.items() if region=="Sasun"}
    pair_counts=Counter();cohort_counts=Counter()
    for sample in chain_rows:
        parts=partition(sample.findtext("Pop") or sample.findtext("Populations") or "")
        is_focus=[frozenset(c) for c in parts if focus.intersection(c)]
        if len(is_focus)==1:cohort_counts["all_five_same_cluster"]+=1
        if focus in is_focus:cohort_counts["all_five_exclusive_cluster"]+=1
        for cluster in parts:
            for i,a in enumerate(cluster):
                for b in cluster[:i]:pair_counts[tuple(sorted((a,b)))]+=1
    def pairmeans(within):
        numbers=[pair_counts.get(tuple(sorted((a,b))),0)/len(chain_rows) for i,a in enumerate(names) for b in names[:i]
                 if (a in focus and b in focus if within else (a in focus)!=(b in focus))]
        return dict(pairs=len(numbers),mean=mean(numbers),minimum=min(numbers),maximum=max(numbers))
    phase_checks={}
    for c in CHROMOSOMES:
        f=work/(f"phase{c}.json" if c!=22 else "P180-PHASE.json")
        ph=json.loads(f.read_bytes())
        raw_sites=ph.get("input_chromosome_records",ph.get("input_chr22_records"))
        assert raw_sites>=ph["passed_within_study_filters"]>=ph["allele_matched_sites"]>0
        phase_checks[c]=dict(input_sites=raw_sites,filtered_sites=ph["passed_within_study_filters"],
            map_morgans=ph["map_morgans"],genotype_fields=dict(ph["genotype_comparison"]),
            markers=ph["allele_matched_sites"],phase_sha256=ph["phase_sha256"],map_sha256=ph["recomb_sha256"],
            reference_subjects=ph["reference_panel_samples"],genotype_fields_verified=ph["genotype_comparison"]["exact_genotypes"],
            unphased_input_heterozygotes=ph["genotype_comparison"]["unphased_input_heterozygotes"])
    stat=dict(status="PASS",software_sha256={p.name:sha256(p.read_bytes()).hexdigest() for p in [cp,co,fs]},
              phase_inputs=phase_checks,jar_sha256=sha256(jar.read_bytes()).hexdigest(),study="P180",recipients=36,
              report_panel_people=926,report_panel_markers=482117,calibration_chromosomes=list(CHROMOSOMES),
              independent_em=em,fixed_ne=float(ne),fixed_global_mutation_rate=float(mu),fixed_paintings=results,
              whole_paper_neighbouring_populations_available=False,combined_nonself_copying_by_region=copying_groups,
              original_combined_matrix_sha256=equal_combined,c_factor=factor,whole_study_genome_reconstructed=False,
              clustering_release="0.0.2",reported_clustering_release="4.1.1",burnin=100000,iterations=2000000,thin=10000,
              independent_seed=int(seed),mcmc=checked_chain,tree=checked_tree,fitted_tree_tip_count=len(names),
              fitted_tree_sasun_mrca_counts=mrca,fitted_tree_five_sasun_exclusive=(mrca=={"Sasun":5}),published_S10_sasun_terminal_count=5,
              posterior_K_counts=dict(counts),sasuns_in_one_cluster_draws=cohort_counts["all_five_same_cluster"],
              exclusive_sasun_cluster_draws=cohort_counts["all_five_exclusive_cluster"],sasuns_within=pairmeans(True),
              sasuns_vs_other_Armenians=pairmeans(False))
    args.receipt.write_text(json.dumps(stat,indent=2)+"\n",encoding="utf8")
if __name__=="__main__":main()
