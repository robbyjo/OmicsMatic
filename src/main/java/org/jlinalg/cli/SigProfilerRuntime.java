/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

/** Entry points for the two original, pinned engines. */
final class SigProfilerRuntime {
    private SigProfilerRuntime() {}
    static final String SCRIPT = """
            from pathlib import Path
            import csv, sys, os, random, hashlib, re, pickle, ast, inspect
            from importlib.metadata import version
            from collections import Counter, defaultdict


            def check(test, message):
                if not test:
                    raise ValueError(message)


            def tsv(p):
                with open(p, encoding="utf-8", newline="") as f:
                    r = csv.DictReader(f, delimiter="\\t")
                    for row in r:
                        check(None not in row and None not in row.values() and len(r.fieldnames)==len(row), "Check TSV width and header")
                        yield row


            def dna_reader(assembly):
                from SigProfilerMatrixGenerator.scripts import SigProfilerMatrixGenerator as reader
                directory, repo = reader.reference_paths(assembly)
                return Path(directory), Path(repo) / "references" / "chromosomes" / "tsb_BED" / assembly


            def verify_source(module, expected):
                check(hashlib.sha256(Path(module.__file__).read_bytes()).hexdigest() == expected,
                      "Unexpected release source for " + module.__name__ + ". Install the pinned PyPI wheel.")


            def valid_chrom(c):
                return c in {str(i) for i in range(1,23)} | {"X","Y"}


            def simulate(assembly, seed):
                from SigProfilerSimulator import mutational_simulator as engine
                verify_source(engine, "50abcf9b2adf45c76dde2f6c82a6b846b0439553b50100e6d7aa00be435fc3fa")
                check(version("SigProfilerSimulator") == "1.1.4", "Install SigProfilerSimulator 1.1.4")
                directory, beds = dna_reader(assembly)
                tsb = {4*i+j: [s, b] for i,s in enumerate("NTUB") for j,b in enumerate("ACGT")}
                tsb.update({16+i:[s,"N"] for i,s in enumerate("NTUB")})
                reverse = {s:{b:k for k,(t,b) in tsb.items() if t==s} for s in "NTUB"}
                counts = {}
                for r in tsv("burden.tsv"):
                    c, kind, n = r["chrom"], r["context"], int(r["count"])
                    check(valid_chrom(c) and n > 0 and re.fullmatch(r"[NTUB]:[ACGT]{2}\\[[CT]>[ACGT]\\][ACGT]{2}",kind)
                          and kind[5] != kind[7], "Expected chromosome, SBS6144 context and positive integer count")
                    check(kind not in counts.setdefault(c,{}), "Duplicate context within a chromosome")
                    counts[c][kind] = n
                check(counts, "Empty mutation burdens")
                random.seed(seed)
                output = Path("sim")
                output.mkdir()
                with open("null.tsv","w",newline="") as f, open("references.tsv","w",newline="") as meta:
                    w = csv.writer(f,delimiter="\\t")
                    w.writerow(["simulation","chrom","pos","ref","alt","assembly"])
                    wr = csv.writer(meta,delimiter="\\t")
                    wr.writerow(["chrom","reference","sha256"])
                    for c, strata in sorted(counts.items()):
                        for file in (directory / (c+".txt"), beds / (c+"_BED_TSB.txt")):
                            if not file.is_file():
                                raise ImportError("Install the MatrixGenerator "+assembly+" TSB and BED for chromosome "+c)
                            with file.open("rb") as stream:
                                h = hashlib.sha256()
                                for chunk in iter(lambda:stream.read(1048576),b""):
                                    h.update(chunk)
                                wr.writerow([c,file.name,h.hexdigest()])
                        data = {"6144":{"TUMOR":{k:{c:v} for k,v in sorted(strata.items())}}}
                        engine.simulator(["TUMOR"],data,str(directory)+os.sep,tsb,reverse,100,
                                         seed+int({"X":"23","Y":"24"}.get(c,c)),100,str(output)+os.sep,
                                         False,[c],"project",assembly,False,None,["6144"],False,
                                         str(Path.cwd())+os.sep,False,"simulation.log",1,False,0,False,None)
                        for i in range(1,101):
                            path = output / (str(i)+"_"+c+".maf")
                            check(path.exists(),"Missing simulated chromosome output")
                            with path.open() as maf:
                                rows = [line.rstrip().split("\\t") for line in maf]
                            check(len(rows)==sum(strata.values()) and all(r[4]==c and r[15]=="TUMOR_"+str(i) for r in rows),
                                  "Simulation did not preserve chromosome burden. Check reference and context coverage.")
                            pos = sorted(int(r[5]) for r in rows)
                            check(len(pos)==len(set(pos)) and min(pos)>0,"Invalid simulated positions")
                            for row in sorted(rows,key=lambda r:int(r[5])):
                                w.writerow([i,c,row[5],row[10],row[12],assembly])
                            path.unlink()



            def clusters(assembly, seed):
                from SigProfilerClusters import SigProfilerClusters as engine, hotspot, classifyFunctions as classes
                verify_source(engine,"f1a9660f933307748f3a35a98f24c3e7ae39c67ad19173bc8da50ac944994655")
                verify_source(hotspot,"169e94f3eb5bde2d34aa5eb34c8698cb691c83da98253c7668b70db572d753c4")
                verify_source(classes,"0472a0e8c049853b9674eb6ba5ce6badd15da8a34a6b7e2527fd4d4e137623bc")
                check(version("SigProfilerClusters")=="1.0.11","Install SigProfilerClusters 1.0.11")
                centromeres = next(ast.literal_eval(e.value) for e in ast.walk(ast.parse(inspect.getsource(engine.analysis)))
                                   if isinstance(e,ast.Assign) and getattr(e.targets[0],"id",None)=="centromeres")
                random.seed(seed)
                directory, _ = dna_reader(assembly)
                offsets, lengths, size = {}, {}, 0
                for c in [str(i) for i in range(1,23)]+["X","Y"]:
                    file = directory/(c+".txt")
                    if file.exists():
                        offsets[c] = size
                        lengths[c] = file.stat().st_size
                        size += lengths[c]
                def locus(row):
                    c, p = row["chrom"], int(row["pos"])
                    check(valid_chrom(c) and p>0, "Use human chromosome labels and positive positions")
                    if c not in lengths:
                        raise ImportError("Install MatrixGenerator "+assembly+" chromosome "+c)
                    check(p<=lengths[c], "Position exceeds chromosome length")
                    return c,p

                observed = defaultdict(dict)
                for r in tsv("observed.tsv"):
                    c,p = locus(r)
                    ref,alt,vaf = r["ref"],r["alt"],float(r["vaf"])
                    check(ref!=alt and re.fullmatch("[ACGT]{2}",ref+alt) and len(ref)==1 and 0<=vaf<=1,
                          "Expected distinct A/C/G/T substitutions and finite VAF in [0,1]")
                    check(p not in observed[c], "Duplicate observed locus")
                    observed[c][p]=(ref,alt,r["vaf"])
                check(observed and all(len(v)>1 for v in observed.values()),
                      "Distance analysis requires at least two calls per observed chromosome")
                paths = ["original","dist","synthetic","sorted","simdist","output/simulations/data",
                         "output/vcf_files_corrected/project_clustered","other"]
                for folder in paths:
                    Path(folder).mkdir(parents=True)
                chroms = [c for c in offsets if c in observed]
                for c in chroms:
                    with open("original/"+c,"w") as f:
                        for p,(ref,alt,vaf) in sorted(observed[c].items()):
                            print("TUMOR",c,p,ref,alt,sep="\\t",file=f)
                engine.distance_one_file(chroms,"original/","dist/","96",assembly,centromeres)
                sizes=Counter({k:len(v) for k,v in observed.items()})
                counts=defaultdict(Counter)
                previous={}
                handles={}
                try:
                    for r in tsv("null.tsv"):
                        c,p=locus(r)
                        i=int(r["simulation"])
                        check(r["assembly"]==assembly,"Simulated assembly differs from observed assembly")
                        check(1<=i<=100 and c in observed and p>previous.get((i,c),0),
                              "Expected ordered, unique simulated loci per chromosome and replicate 1 to 100")
                        previous[i,c]=p
                        counts[i][c]+=1
                        if i not in handles:
                            handles[i]=open("synthetic/"+str(i),"w")
                            print("simulation",file=handles[i])
                        check(r["ref"]!=r["alt"] and len(r["ref"])==1 and re.fullmatch("[ACGT]{2}",r["ref"]+r["alt"]),
                              "Invalid simulated alleles")
                        print(".",".","sims",assembly,c,p,p,"+1",".","SNP",r["ref"],".",r["alt"],".",".",
                              "TUMOR_"+str(i),sep="\\t",file=handles[i])
                finally:
                    for f in handles.values():
                        f.close()
                check(len(counts)==100 and all(x==sizes for x in counts.values()),"All 100 simulation burdens must match")
                engine.distance_multiple_files_sims("simdist/",list(map(str,range(1,101))),"synthetic/","sorted/","96",
                                                   assembly,centromeres,True)
                check(len(list(Path("simdist/TUMOR").glob("*.txt")))==100,"Incomplete simulated distance files")
                root = "output/vcf_files_corrected/project_clustered/"
                args = ("project",["TUMOR"],"simdist/","dist/",root,"other/",True,assembly,1000000,False,"96","",False,True,{assembly:offsets})
                status = hotspot.calculateSampleIMDs(*args)
                cutoff, regional, regions = status[0],status[13],status[23]
                check("TUMOR" in cutoff and 0<cutoff["TUMOR"]<=10000,"No usable distance cutoff from SigProfilerClusters")
                with open("cutoffs.tsv","w") as f:
                    print("region_end","cutoff",sep="\\t",file=f)
                    print("global",cutoff["TUMOR"],sep="\\t",file=f)
                    for pos in regions["TUMOR"]:
                        print(pos,regional.get("TUMOR",{}).get(pos,"NA"),sep="\\t",file=f)
                for name,obj in (("imds",cutoff),("imds_corrected",regional)):
                    with open("output/simulations/data/"+name+".pickle","xb") as f:
                        pickle.dump(obj,f)
                lines=Path(root+"project_clustered.txt").read_text().splitlines()
                input_keys=set()
                with open(root+"project_clustered_vaf.txt","w") as f:
                    print("clustered",file=f)
                    for line in lines:
                        x=line.split()
                        c,p=x[5],int(x[6])
                        input_keys.add((c,p))
                        print(*x,observed[c][p][2],sep="\\t",file=f)
                check(len(lines)==len(input_keys),"Duplicate clustered loci")
                other = [line.split() for line in Path("other/project_nonClustered.txt").read_text().splitlines()]
                outside = {(x[5],int(x[6])) for x in other}
                check(len(outside)==len(other) and not input_keys.intersection(outside),"Ambiguous upstream call classifications")
                check(input_keys.union(outside)=={(c,p) for c in observed for p in observed[c]},
                      "Original distance calculation omitted loci. Check chromosome arms and singletons.")
                if len(lines)>=2:
                    classes.findClustersOfClusters("project",False,"./",1000000,{assembly:offsets},regions,
                                                  "matrices.log",assembly,1,regional,True,False)
                found={}
                if len(lines)>=2:
                    for label in ("1a","1b","1c","2","3"):
                        path=Path(root+"subclasses/class"+label+"/project_clustered_class"+label+".txt")
                        for line in path.read_text().splitlines()[1:]:
                            x=line.split()
                            if not x:
                                continue
                            key=(x[5],int(x[6]))
                            check(key in input_keys and key not in found,"Inconsistent upstream subclass output")
                            found[key]=(label,x[12])
                with open("calls.tsv","w") as f:
                    print("sample","chrom","pos","class","group",sep="\\t",file=f)
                    for c in chroms:
                        for p in sorted(observed[c]):
                            missing="unclassified" if (c,p) in input_keys else "outside"
                            label,group=found.get((c,p),(missing,"."))
                            print('TUMOR',c,p,label,group,sep="\\t",file=f)

            if __name__ == "__main__":
                try:
                    if sys.version_info[:2] != (3,9) or version("SigProfilerMatrixGenerator") != "1.2.4":
                        raise ImportError("Use Python 3.9 with SigProfilerMatrixGenerator 1.2.4")
                    if sys.argv[1]=="simulate":
                        simulate(sys.argv[2],int(sys.argv[3]))
                    else:
                        clusters(sys.argv[2],int(sys.argv[3]))
                except ImportError as error:
                    print("Missing prerequisite:",error,file=sys.stderr)
                    sys.exit(3)
            """;
}
