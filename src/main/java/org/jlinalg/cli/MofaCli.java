/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;

import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** R026. Rank variance-stabilized features within views and fit the shared MOFA model. */
final class MofaCli {
    private MofaCli() {}

    private static final String HELP = """
            mofa prepare --input VST.tsv --samples META.tsv --out NEW [--top 3000]
            mofa fit --input VST.tsv --samples META.tsv --python EXE --out NEW
              [--top 3000] [--seed 42] [--timeout 1800]
              Provide view and feature columns followed by sample IDs. Use VST values and
              literal NA only for whole missing replicates within a view. Metadata requires
              sample, condition and experiment. Samples are matched by ID, never by position.
              Fit uses mofapy2 0.7.5, five factors, weighted and scaled views and slow convergence.
              SKIP3. Restore files or install the Python provider. FAIL2. Check IDs, coverage,
              values and model diagnostics. See docs/literature/mofa.md and retry with new output.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length==0 || Arrays.asList(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        try {
            boolean fit = args[0].equals("fit");
            if (!fit && !args[0].equals("prepare")) throw new IllegalArgumentException("Choose prepare or fit");
            var keys = new HashSet<>(List.of("input","samples","out","top"));
            if (fit) keys.addAll(List.of("python","seed","timeout"));
            var opts = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),keys);
            return VariantScoreAnalysis.execute("mofa",args[0],opts,out,err,(dir,m,w) -> {
                Pin table = input(opts,"input"), meta = input(opts,"samples");
                m.put("input_sha256",table.sha256());
                m.put("samples_sha256",meta.sha256());
                int top = FollowupSupport.integer(opts,"top",3000,1,Integer.MAX_VALUE);
                m.put("top",top);
                List<String> samples = metadata(meta.path(),dir);
                var views = prepare(table.path(),samples,top,dir,w);
                m.put("samples",samples.size());
                m.put("selected_features",views);
                if (fit) fit(opts,samples,views,dir,m,w);
                table.check();
                meta.check();
            });
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See mofa --help.");
            return 2;
        }
    }

    private static List<String> metadata(Path path, Path dir) throws Exception {
        Set<String> samples = new LinkedHashSet<>();
        try (var rows = open(path,"sample","condition","experiment");
             var meta = output(dir,"samples.tsv","sample","condition","experiment")) {
            for (var row : rows) {
                String id = field(row,"sample");
                if (!samples.add(id)) throw new IOException("Duplicate sample " + id);
                meta.printRecord(id,field(row,"condition"),field(row,"experiment"));
            }
        }
        if (samples.isEmpty()) throw new IOException("Supply sample metadata");
        return List.copyOf(samples);
    }

    private record Feature(String id,double sd,double[] values) {}

    private static Map<String,Integer> prepare(Path table, List<String> samples, int top, Path dir,
                                               List<String> warnings) throws Exception {
        Map<String,List<Feature>> groups = new LinkedHashMap<>();
        Map<String,Set<String>> ids = new HashMap<>();
        Map<String,BitSet> absent = new HashMap<>();
        int constant = 0;
        try (var rows = open(table,"view","feature")) {
            var header = rows.getHeaderNames();
            if (!header.subList(0,2).equals(List.of("view","feature")) || header.size()!=samples.size()+2
                    || !new HashSet<>(header.subList(2,header.size())).equals(new HashSet<>(samples)))
                throw new IOException("Use view, feature, then exactly the sample IDs from metadata");
            for (var row : rows) {
                String view = field(row,"view"), id = field(row,"feature");
                if (view.contains("/") || view.equals(".") || view.indexOf('\0')>=0)
                    throw new IOException("Use view names safe for HDF5 group keys");
                if (!ids.computeIfAbsent(view,k -> new HashSet<>()).add(id))
                    throw new IOException("Duplicate feature " + id + " in view " + view);
                var group = groups.computeIfAbsent(view,k -> new ArrayList<>());
                double[] values = new double[samples.size()];
                BitSet missing = new BitSet();
                double mean = 0, m2 = 0;
                int n = 0;
                for (int i=0;i<samples.size();i++) {
                    String raw = field(row,samples.get(i));
                    if (raw.equals("NA")) {
                        values[i] = Double.NaN;
                        missing.set(i);
                        continue;
                    }
                    double value = number(raw,"VST value");
                    values[i] = value;
                    double delta = value-mean;
                    mean += delta/++n;
                    m2 += delta*(value-mean);
                }
                BitSet old = absent.putIfAbsent(view,missing);
                if (old!=null && !old.equals(missing))
                    throw new IOException("Partial missingness in " + view + ". Supply complete measured replicates");
                if (n<2 || !Double.isFinite(m2)) throw new IOException("Check sample coverage and VST scale in " + view);
                if (m2==0) { constant++; continue; }
                group.add(new Feature(id,Math.sqrt(m2/(n-1)),values));
            }
        }
        if (groups.size()<2) throw new IOException("Supply at least two modalities");
        if (constant>0) warnings.add("Omitted " + constant + " constant features. Review preprocessing and VST input.");
        BitSet uncovered = new BitSet();
        uncovered.set(0,samples.size());
        int missingCount = 0;
        for (BitSet missing : absent.values()) {
            uncovered.and(missing);
            missingCount += missing.cardinality();
        }
        if (!uncovered.isEmpty()) throw new IOException("No measurements for " + samples.get(uncovered.nextSetBit(0)));
        if (missingCount>0) warnings.add("Preserved " + missingCount + " missing view/sample combinations. Confirm replicate coverage.");
        Map<String,Integer> counts = new LinkedHashMap<>();
        var keys = new ArrayList<>(List.of("view","feature","sd"));
        if (samples.contains("sd")) throw new IOException("Rename the reserved sample ID sd");
        keys.addAll(samples);
        try (var selected = output(dir,"selected.tsv",keys.toArray(String[]::new))) {
            for (var entry : groups.entrySet()) {
                List<Feature> features = entry.getValue();
                if (features.isEmpty()) throw new IOException("No variable features for " + entry.getKey());
                features.sort(Comparator.comparingDouble(Feature::sd).reversed());
                int count = Math.min(top,features.size());
                counts.put(entry.getKey(),count);
                for (Feature feature : features.subList(0,count)) {
                    Object[] fields = new Object[keys.size()];
                    fields[0] = entry.getKey();
                    fields[1] = feature.id();
                    fields[2] = feature.sd();
                    for (int i=0;i<samples.size();i++) {
                        double v = feature.values()[i];
                        fields[i+3] = Double.isNaN(v) ? "NA" : v;
                    }
                    selected.printRecord(fields);
                }
            }
        }
        return counts;
    }

    private static void fit(Map<String,String> opts, List<String> samples, Map<String,Integer> views,
                            Path dir, Map<String,Object> m, List<String> warnings) throws Exception {
        if (samples.size()<=5 || views.values().stream().mapToLong(Integer::longValue).sum()<5)
            throw new IOException("Use more than five samples and at least five selected features for five factors");
        int seed = FollowupSupport.integer(opts,"seed",42,1,Integer.MAX_VALUE);
        int timeout = FollowupSupport.integer(opts,"timeout",1800,1,604800);
        m.put("seed",seed);
        m.put("factors",5);
        String exe = FollowupSupport.executable(FollowupSupport.required(opts,"python"));
        Path script = Files.writeString(dir.resolve("fit.py"),PROVIDER);
        Path log = dir.resolve("provider.log");
        int code = process(List.of(exe,"-B","-X","utf8",script.toString(),Integer.toString(seed)),log,dir,timeout);
        if (code==3) throw new VariantScoreAnalysis.Unavailable(
                "Install mofapy2==0.7.5 and dependencies in the selected Python. " + diagnostic(log));
        if (code!=0) throw new IOException("MOFA failed. Check the data and Python versions. " + diagnostic(log));
        for (String name : List.of("model.hdf5","scores.tsv","weights.tsv","variance.tsv","versions.txt"))
            if (!Files.isRegularFile(dir.resolve(name)) || Files.size(dir.resolve(name))==0)
                throw new IOException("Incomplete provider output " + name + ". Check mofapy2");
        int i = 0;
        try (var scores = open(dir.resolve("scores.tsv"),"sample","condition","experiment")) {
            for (var row : scores) {
                if (i>=samples.size() || !field(row,"sample").equals(samples.get(i++)))
                    throw new IOException("Check returned factor score order");
                for (int k=1;k<=5;k++) number(field(row,"Factor"+k),"score");
            }
        }
        if (i!=samples.size()) throw new IOException("Missing MOFA scores");
        String messages = Files.readString(log);
        if (!messages.contains("Converged")) warnings.add("Convergence unconfirmed. Check provider.log and model training statistics before using scores.");
        if (messages.toLowerCase(Locale.ROOT).contains("warning")) warnings.add("Review MOFA warnings in provider.log before interpreting factors.");
    }

    private static final String PROVIDER = """
            import csv,os,sys
            from importlib.metadata import version,PackageNotFoundError
            for name in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS"):
                os.environ[name] = "1"
            try:
                installed = version("mofapy2")
                if installed!="0.7.5":
                    print("Found mofapy2",installed)
                    sys.exit(3)
                import h5py,numpy as np
                from mofapy2.run.entry_point import entry_point
            except (ImportError,PackageNotFoundError) as e:
                print(e)
                sys.exit(3)

            with open("versions.txt","w",encoding="utf8") as f:
                print(sys.version,file=f)
                for k in ("mofapy2","numpy","scipy","scikit-learn","pandas","h5py"):
                    print(k,version(k),file=f)
            def read(name):
                with open(name,encoding="utf8",newline="") as f:
                    yield from csv.reader(f,delimiter="\\t")
            meta = list(read("samples.tsv"))[1:]
            ids = [x[0] for x in meta]
            matrix = read("selected.tsv")
            if next(matrix)[3:]!=ids:
                raise ValueError("Sample order changed")
            data,labels = {},{}
            for view,feature,sd,*xs in matrix:
                data.setdefault(view,[]).append([float(x) if x!="NA" else np.nan for x in xs])
                labels.setdefault(view,[]).append(feature)
            views = list(data)
            names = [[str(i+1)+":"+name for name in labels[v]] for i,v in enumerate(views)]
            run = entry_point()
            run.set_data_options(center_groups=True,scale_views=True,use_float32=True)
            run.set_data_matrix([[np.asarray(data[v]).T] for v in views],likelihoods=["gaussian"]*len(views),
                                views_names=views,groups_names=["group1"],samples_names=[ids],features_names=names)
            run.set_model_options(factors=5,ard_weights=True,ard_factors=False,
                                  spikeslab_factors=False,spikeslab_weights=False)
            run.set_train_options(iter=1000,weight_views=True,convergence_mode="slow",seed=int(sys.argv[1]))
            run.build()
            run.run()
            run.save("model.hdf5")

            factors = ["Factor"+str(i+1) for i in range(5)]
            def table(name,header,keys,values):
                if values.shape!=(len(keys),len(header)-len(keys[0])) or not np.isfinite(values).all():
                    raise ValueError("Invalid MOFA estimates in "+name)
                with open(name,"w",encoding="utf8",newline="") as f:
                    writer = csv.writer(f,delimiter="\\t")
                    writer.writerow(header)
                    for key,x in zip(keys,values):
                        writer.writerow([*key,*x.astype(float).tolist()])
            with h5py.File("model.hdf5","r") as f:
                if f["samples/group1"].asstr()[:].tolist()!=ids or f["views/views"].asstr()[:].tolist()!=views:
                    raise ValueError("Provider changed view or sample order")
                z = f["expectations/Z/group1"][:].T
                table("scores.tsv",["sample","condition","experiment"]+factors,meta,z)
                per = f["variance_explained/r2_per_factor/group1"][:]
                total = f["variance_explained/r2_total/group1"][:]
                table("variance.tsv",["view"]+factors+["total"],[[v] for v in views],np.column_stack((per,total)))
                keys,weights = [],[]
                for i,v in enumerate(views):
                    if f["features/"+v].asstr()[:].tolist()!=names[i]:
                        raise ValueError("Provider changed feature order")
                    keys.extend([[v,x] for x in labels[v]])
                    weights.append(f["expectations/W/"+v][:].T)
                table("weights.tsv",["view","feature"]+factors,keys,np.vstack(weights))
            """;
}
