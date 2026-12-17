/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** scCODA inference and the reference rotation reported in the human atlas study R020. */
final class PertpyCli {
    private PertpyCli() {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || args[0].equals("--help")) {
            out.println("""
                    pertpy fit --counts CELLS.tsv --covariates BINARY.tsv --python EXE --out NEW
                    pertpy consensus --effects EFFECTS.tsv --out NEW
                    pertpy votes --votes VOTES.tsv --out NEW
                    Fit runs pertpy 0.4.0 scCODA once per cell type as reference.
                    Defaults are --seed 67 --warmup 1000 --draws 10000 --target-accept 0.8 --timeout 86400 seconds.
                    Consensus uses nonzero final parameters and a strict majority of all references.
                    Votes takes an aggregate grid and reports decisions only. See docs/literature/pertpy.md.
                    SKIP3 missing data or runtime. FAIL2 invalid data or failed fit. Inspect WARNINGS.md.""");
            return 0;
        }
        try {
            var keys = switch (args[0]) {
                case "fit" -> Set.of("counts","covariates","python","seed","warmup","draws","target-accept","timeout","out");
                case "consensus" -> Set.of("effects","out");
                case "votes" -> Set.of("votes","out");
                default -> throw new IllegalArgumentException("Choose fit, consensus or votes");
            };
            var opts = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),keys);
            return VariantScoreAnalysis.execute("pertpy",args[0],opts,out,err,(dir,m,w) -> {
                if ("fit".equals(args[0])) {
                    fit(opts,dir,m,w);
                } else {
                    boolean aggregate = "votes".equals(args[0]);
                    String key = aggregate ? "votes" : "effects";
                    Pin pin = input(opts,key);
                    summarize(dir,pin.path(),aggregate,m,w,null,null);
                    pin.check();
                    m.put(key+"_sha256",pin.sha256());
                }
            });
        } catch (Exception ex) {
            err.println("FAIL2. "+ex.getMessage()+". See pertpy --help.");
            return 2;
        }
    }

    private record Key(String cell, String term) {}
    private static final class Tally {
        final Set<String> references = new HashSet<>();
        int votes;
        double sum;
        void add(String ref, double parameter, double change, String cell) throws IOException {
            if (!references.add(ref)) throw new IOException("Duplicate cell, term and reference combination");
            if (parameter == 0) return;
            if (ref.equals(cell)) throw new IOException("The reference cell type cannot vote for itself");
            votes++;
            sum += change;
            if (!Double.isFinite(sum)) throw new IOException("Non-finite fold change total");
        }
    }

    private static void summarize(Path dir, Path file, boolean aggregate, Map<String,Object> m,
                                  List<String> warnings, Set<String> expectedCells, Set<String> expectedTerms) throws IOException {
        var grid = new LinkedHashMap<Key,Tally>();
        var types = new LinkedHashSet<String>();
        var terms = new LinkedHashSet<String>();
        String[] required = aggregate ? new String[]{"cell_type","covariate","votes"}
                : new String[]{"reference","cell_type","covariate","parameter","log2_fold_change"};
        try (var r=open(file,required)) {
            for (var row:r) {
                if (!row.isConsistent()) throw new IOException("Inconsistent row width at "+row.getRecordNumber());
                String type=field(row,"cell_type"), term=field(row,"covariate");
                types.add(type);
                terms.add(term);
                Key key = new Key(type,term);
                if (aggregate) {
                    var t = new Tally();
                    if (grid.putIfAbsent(key,t)!=null) throw new IOException("Duplicate aggregate row");
                    t.votes = Integer.parseInt(field(row,"votes"));
                } else {
                    var t = grid.computeIfAbsent(key,k->new Tally());
                    t.add(field(row,"reference"),number(field(row,"parameter"),"parameter"),
                            number(field(row,"log2_fold_change"),"log2_fold_change"),type);
                    if (r.getHeaderMap().containsKey("inclusion")) {
                        double p = number(field(row,"inclusion"),"inclusion");
                        if (p<0 || p>1) throw new IOException("Expected inclusion in [0,1]");
                    }
                }
            }
        }
        if (types.size()<2 || grid.size()!=(long)types.size()*terms.size())
            throw new IOException("Supply every cell type and covariate combination, including zero votes");
        if (expectedCells!=null && (!types.equals(expectedCells) || !terms.equals(expectedTerms)))
            throw new IOException("Coefficient labels differ from input columns");
        int total=types.size(), selected=0;
        String[] header=aggregate
                ? new String[]{"cell_type","covariate","votes","references","fraction","credible"}
                : new String[]{"cell_type","covariate","votes","references","fraction","credible","log2_fold_change"};
        try (var writer=output(dir,"consensus.tsv",header)) {
            for (var e:grid.entrySet()) {
                var key=e.getKey();
                var t=e.getValue();
                if (!aggregate && !t.references.equals(types))
                    throw new IOException("Require one effect per reference, including the reference and all zero effects");
                if (t.votes<0 || t.votes>=total) throw new IOException("Vote count must be between zero and references minus one");
                boolean majority=t.votes>total/2;
                if (majority) selected++;
                double fraction=(double)t.votes/total;
                if (aggregate) writer.printRecord(key.cell,key.term,t.votes,total,fraction,majority);
                else writer.printRecord(key.cell,key.term,t.votes,total,fraction,majority,majority ? t.sum/t.votes : 0.0);
            }
        }
        if (aggregate) warnings.add("Aggregate counts cannot verify individual reference fits or estimate fold changes. Confirm the table includes every cell type.");
        if (total==2) warnings.add("With two reference types a strict majority is impossible. Interpret single fits separately.");
        m.put("references",total);
        m.put("covariates",terms.size());
        m.put("majority_effects",selected);
    }

    private static Set<String> header(Path file) throws IOException {
        try (var r=open(file,"sample")) {
            var fields = new LinkedHashSet<>(r.getHeaderNames());
            fields.remove("sample");
            return fields;
        }
    }

    private static void fit(Map<String,String> opts,Path dir,Map<String,Object> m,List<String> warnings) throws Exception {
        int seed=positive(opts.getOrDefault("seed","67"),"seed");
        int warmup=positive(opts.getOrDefault("warmup","1000"),"warmup");
        int draws=positive(opts.getOrDefault("draws","10000"),"draws");
        int timeout=positive(opts.getOrDefault("timeout","86400"),"timeout");
        double target=number(opts.getOrDefault("target-accept","0.8"),"target-accept");
        if (target<=0 || target>=1) throw new IOException("Require 0 < target-accept < 1");
        if (!opts.containsKey("python") || !Files.isRegularFile(Path.of(opts.get("python"))))
            throw new VariantScoreAnalysis.Unavailable("Supply --python from the pertpy 0.4.0 CPU environment");
        Path python=Path.of(opts.get("python")).toAbsolutePath().normalize();
        Path stage=Files.createDirectory(dir.resolve("fit"));
        for (String name:List.of("counts","covariates")) {
            Pin p=input(opts,name);
            Path copy=Files.copy(p.path(),stage.resolve(name+".tsv"));
            p.check();
            if (!FollowupSupport.hash(copy).equals(p.sha256())) throw new IOException("Input changed during copy");
            m.put(name+"_sha256",p.sha256());
        }
        var types=header(stage.resolve("counts.tsv"));
        var terms=header(stage.resolve("covariates.tsv"));
        var script=Files.writeString(stage.resolve("fit.py"),SCRIPT);
        Path log=dir.resolve("runtime.log");
        m.put("engine","pertpy 0.4.0 scCODA NUTS");
        m.put("adapter_sha256",FollowupSupport.hash(script));
        m.put("seed",seed);
        m.put("target_accept",target);
        m.put("warmup",warmup);
        m.put("draws",draws);
        int rc=process(List.of(python.toString(),"-I","-B",script.toString(),Integer.toString(seed),
                Integer.toString(warmup),Integer.toString(draws),Double.toString(target)),log,stage,timeout);
        if (rc==3) throw new VariantScoreAnalysis.Unavailable("Check the pinned pertpy CPU environment. "+diagnostic(log));
        if (rc!=0) throw new IOException("Check the sample tables, binary covariates and model diagnostics. "+diagnostic(log));
        Path effects=stage.resolve("effects.tsv"), diagnostics=stage.resolve("diagnostics.tsv");
        if (!Files.isRegularFile(effects) || !Files.isRegularFile(diagnostics))
            throw new IOException("Incomplete inference output");
        var seen=new LinkedHashSet<String>();
        long divergences=0;
        try (var r=open(diagnostics,"reference","seed","warmup","draws","divergences","mean_acceptance")) {
            for (var row:r) {
                int n=Integer.parseInt(field(row,"divergences"));
                double acceptance=number(field(row,"mean_acceptance"),"mean_acceptance");
                if (n<0 || n>draws || acceptance<0 || acceptance>1 || !row.isConsistent()
                        || Long.parseLong(field(row,"seed"))!=(long)seed+seen.size()
                        || Integer.parseInt(field(row,"warmup"))!=warmup || Integer.parseInt(field(row,"draws"))!=draws
                        || !seen.add(field(row,"reference"))) throw new IOException("Invalid reference fit diagnostics");
                divergences+=n;
            }
        }
        if (!new ArrayList<>(seen).equals(new ArrayList<>(types))) throw new IOException("Reference fits do not match counts header");
        if (divergences>0) warnings.add("NUTS reported "+divergences+" divergent transitions. Do not interpret these effects. Inspect diagnostics.tsv, review the model and retry with higher --target-accept.");
        if (warmup<1000 || draws<10000) warnings.add("Reduced sampling. Use release defaults and review posterior diagnostics before inference.");
        m.put("divergences",divergences);
        summarize(dir,effects,false,m,warnings,types,terms);
        Files.move(effects,dir.resolve("effects.tsv"));
        Files.move(diagnostics,dir.resolve("diagnostics.tsv"));
        FollowupSupport.removeTree(stage);
    }

    private static final String SCRIPT = """
            import os
            import sys
            import csv
            import re
            import hashlib
            import importlib.util
            from importlib.metadata import distribution, PackageNotFoundError
            from pathlib import Path

            os.environ["JAX_PLATFORMS"] = "cpu"
            os.environ["MPLCONFIGDIR"] = str(Path("mpl").resolve())


            def require(ok, message):
                if not ok:
                    raise ValueError(message)


            def model_type():
                package = distribution("pertpy")
                if package.version != "0.4.0":
                    raise ImportError("Install pertpy 0.4.0")
                # Load only the two inference modules. Avoid importing unrelated perturbation tools.
                for name, digest in (
                    ("_base_coda", "969888b1242bacc3af1e81640bd2ed359fa12bb6e9632fc4e15a73b7f301601f"),
                    ("_sccoda", "5f2f527f73b3f405939208f51c680fd95072151832445ea0b49b05faccaaf829"),
                ):
                    module = "pertpy.tools._coda." + name
                    file = package.locate_file("pertpy/tools/_coda/" + name + ".py")
                    if not file.is_file() or hashlib.sha256(file.read_bytes()).hexdigest() != digest:
                        raise ImportError("Restore the original pertpy 0.4.0 PyPI wheel")
                    spec = importlib.util.spec_from_file_location(module, file)
                    obj = importlib.util.module_from_spec(spec)
                    sys.modules[module] = obj
                    spec.loader.exec_module(obj)
                return obj.Sccoda


            def load_table(path):
                with open(path, encoding="utf-8-sig", newline="") as f:
                    reader = csv.reader(f, delimiter="\\t")
                    header = next(reader, [])
                    require(len(header) >= 2 and header[0] == "sample" and len(header) == len(set(header)),
                            "Expected sample and unique column names in " + path)
                    require(all(x.strip() == x and x and not any(c in x for c in "\\t\\n\\r") for x in header),
                            "Remove empty or padded names in " + path)
                    data = {}
                    for row in reader:
                        require(len(row) == len(header) and row[0].strip() == row[0] and row[0] and row[0] not in data,
                                "Check row width and unique sample identifiers in " + path)
                        require(all(re.fullmatch("[0-9]+", x) for x in row[1:]), "Expected nonnegative integers in " + path)
                        data[row[0]] = list(map(int, row[1:]))
                require(data, "No data in " + path)
                return header[1:], data


            def fit(seed, warmup, draws, target):
                labels, x = load_table("counts.tsv")
                names, z = load_table("covariates.tsv")
                require(len(labels) >= 2 and x.keys() == z.keys(), "Need at least two cell types and matching sample sets")
                require(all(sum(row) > 0 for row in x.values()) and all(sum(col) > 0 for col in zip(*x.values())),
                        "Drop empty samples and unused cell types before fitting")
                require(all(set(col) == {0, 1} for col in zip(*z.values())), "Use binary covariates with both 0 and 1 observed")
                require(seed + len(labels) <= 2**32, "Seed exceeds the available random keys")
                for dep, pin in (("numpyro", "0.11.0"), ("jax", "0.4.23"), ("jaxlib", "0.4.23"), ("pandas", "1.5.3")):
                    if distribution(dep).version != pin:
                        raise ImportError("Install " + dep + "==" + pin + " from the pinned CPU environment")
                cls = model_type()
                import pandas as pd
                import numpy as np
                from anndata import AnnData
                design = np.array([z[s] for s in x])
                require(len(x) > len(names)+1 and np.linalg.matrix_rank(np.column_stack([np.ones(len(x)), design])) == len(names)+1,
                        "Require independent covariates and more samples than model coefficients")
                # Internal labels keep arbitrary user text out of Patsy formulas and pertpy's label substitutions.
                aliases = ["x" + str(i) for i in range(len(names))]
                types = ["c" + str(i) for i in range(len(labels))]
                columns = {k + "T.yes": v for k, v in zip(aliases, names)}
                obs = pd.DataFrame({a: pd.Categorical(["yes" if v else "no" for v in design[:, i]],
                                                      categories=["no", "yes"]) for i, a in enumerate(aliases)}, index=list(x))
                with open("effects.tsv", "x", newline="", encoding="utf8") as ef, open("diagnostics.tsv", "x", newline="", encoding="utf8") as dg:
                    effects = csv.writer(ef, delimiter="\\t")
                    diagnostics = csv.writer(dg, delimiter="\\t")
                    effects.writerow(["reference", "cell_type", "covariate", "parameter", "log2_fold_change", "inclusion"])
                    diagnostics.writerow(["reference", "seed", "warmup", "draws", "divergences", "mean_acceptance"])
                    for i, reference in enumerate(types):
                        np.random.seed(seed+i)
                        model = cls()
                        adata = AnnData(np.asarray(list(x.values()), dtype=float), obs=obs.copy(), var=pd.DataFrame(index=types))
                        data = model.load(adata, type="sample_level")
                        data = model.prepare(data, modality_key="coda", formula=" + ".join(aliases), reference_cell_type=reference)
                        model.run_nuts(data, modality_key="coda", rng_key=seed+i, num_samples=draws, num_warmup=warmup,
                                       target_accept_prob=target)
                        frame = model.get_effect_df(data, modality_key="coda")
                        extra = model.mcmc.get_extra_fields()
                        require(len(extra["diverging"]) == draws and np.isfinite(extra["potential_energy"]).all(),
                                "Incomplete or non-finite posterior draws")
                        diagnostics.writerow([labels[i], seed+i, warmup, draws, int(np.sum(extra["diverging"])),
                                              float(np.mean(extra["accept_prob"]))])
                        require(len(frame) == len(columns)*len(types) and frame.index.is_unique, "Incomplete coefficient grid")
                        for (term, cell), row in frame.iterrows():
                            require(term in columns and cell in types, "Unexpected model labels. Restore the pinned Python releases.")
                            effects.writerow([labels[i], labels[types.index(cell)], columns[term], row["Final Parameter"],
                                              row["log2-fold change"], row["Inclusion probability"]])


            if __name__ == "__main__":
                try:
                    fit(*map(int, sys.argv[1:4]), float(sys.argv[4]))
                except (ImportError, PackageNotFoundError) as ex:
                    print("Missing runtime or inaccessible file.", ex, file=sys.stderr)
                    sys.exit(3)
            """;
}
