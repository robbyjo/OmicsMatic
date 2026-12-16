/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** R046. Separate continuous self-binning fits for two ordered trajectories. */
final class OptBinningCli {
    private OptBinningCli() {}

    private static final String HELP = """
            optbinning pseudotime --reference FILE --query FILE --out NEW
              [--scale minmax|none] [--points N] [--python EXE] [--timeout 300]
              TSV inputs: cell, pseudotime. Fit each trajectory independently.
              Default Java model: continuous CART with target = normalized time.
              --python supplies an original OptBinning 1.1.0 runtime for both fits.
              --points writes the requested equally spaced interpolation grid.
              A trajectory with k splits has k+1 intervals. Review counts before alignment.
              SKIP3. Restore missing inputs or provider. FAIL2. Inspect WARNINGS.md,
              correct data or runtime and retry in a new directory. See docs/optbinning.md.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || Arrays.asList(args).contains("--help")) { out.print(HELP); return 0; }
        try {
            if (!args[0].equals("pseudotime")) throw new IllegalArgumentException("Use optbinning pseudotime");
            var opts = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),
                    Set.of("reference","query","out","scale","points","python","timeout"));
            return VariantScoreAnalysis.execute("optbinning","pseudotime",opts,out,err,
                    (dir,m,w) -> analyze(opts,dir,m,w));
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See optbinning --help.");
            return 2;
        }
    }

    private record Trajectory(String key, Pin pin, List<String> ids, double[] time, double min, double max) {}

    private static Trajectory read(Map<String,String> opts, String key, boolean normalize) throws IOException {
        Pin pin = input(opts,key);
        var values = new LinkedHashMap<String,Double>();
        try (var parser = open(pin.path(),"cell","pseudotime")) {
            for (var row : parser) {
                String id = field(row,"cell");
                double value = number(field(row,"pseudotime"),"pseudotime");
                if (values.putIfAbsent(id,value)!=null) throw new IOException("Duplicate cell ID in " + key);
            }
        }
        if (values.size()<2) throw new IOException("Supply two or more cells in " + key);
        double[] x = values.values().stream().mapToDouble(v -> v).toArray();
        var stat = Arrays.stream(x).summaryStatistics();
        double lo = stat.getMin(), hi = stat.getMax(), range = hi-lo;
        if (!(range>0 && Double.isFinite(range))) throw new IOException("Require a finite nonzero time range in " + key);
        if (normalize) {
            for (int i=0;i<x.length;i++) x[i] = (x[i]-lo)/range;
        } else if (lo<0 || hi>1) throw new IOException("Use --scale minmax for times outside [0,1]");
        return new Trajectory(key,pin,List.copyOf(values.keySet()),x,lo,hi);
    }

    private static void analyze(Map<String,String> opts, Path dir, Map<String,Object> m,
                                List<String> warnings) throws Exception {
        String scale = opts.getOrDefault("scale","minmax");
        if (!Set.of("minmax","none").contains(scale)) throw new IOException("Use --scale minmax or none");
        int points = opts.containsKey("points") ? positive(opts.get("points"),"points") : 0;
        if (points==1) throw new IOException("Supply at least two interpolation points");
        if (!opts.containsKey("python") && opts.containsKey("timeout")) throw new IOException("--timeout requires --python");
        var data = List.of(read(opts,"reference",scale.equals("minmax")),read(opts,"query",scale.equals("minmax")));
        var solution = new LinkedHashMap<String,double[]>();
        if (opts.containsKey("python")) {
            original(data,opts,dir,m,solution,warnings);
        } else {
            m.put("engine","Java continuous identity-target CART");
            for (var t : data) solution.put(t.key(),OptBinningTree.fit(t.time(),t.key(),warnings));
        }
        m.put("scale",scale);
        m.put("interpolation_points",points);
        try (var summary = output(dir,"summary.tsv","trajectory","cells","input_min","input_max","splits","intervals");
             var splits = output(dir,"splits.tsv","trajectory","boundary","pseudotime");
             var assignments = output(dir,"cells.tsv","trajectory","cell","pseudotime","interval");
             var bins = output(dir,"intervals.tsv","trajectory","interval","cells","mean_pseudotime")) {
            for (var t : data) {
                t.pin().check();
                m.put(t.key()+"_sha256",t.pin().sha256());
                double[] cuts = solution.get(t.key());
                if (cuts.length==0) warnings.add("WARNING. No splits in " + t.key() + ". Check pseudotime variation and cohort size.");
                int n = cuts.length+1;
                summary.printRecord(t.key(),t.time().length,t.min(),t.max(),cuts.length,n);
                for (int i=0;i<cuts.length;i++) splits.printRecord(t.key(),i+1,cuts[i]);
                int[] count = new int[n];
                double[] sum = new double[n];
                for (int i=0;i<t.time().length;i++) {
                    double v = t.time()[i];
                    int j = Arrays.binarySearch(cuts,v);
                    int group = j<0 ? ~j : j+1;
                    count[group]++;
                    sum[group] += v;
                    assignments.printRecord(t.key(),t.ids().get(i),v,group);
                }
                for (int i=0;i<n;i++) {
                    if (count[i]==0) throw new IOException("Empty interval in " + t.key());
                    bins.printRecord(t.key(),i,count[i],sum[i]/count[i]);
                }
            }
        }
        if (points>0) try (var grid = output(dir,"grid.tsv","point","pseudotime")) {
            for (int i=0;i<points;i++) grid.printRecord(i,(double)i/(points-1));
        }
    }

    private static final String SCRIPT = """
            import os, sys, platform
            from pathlib import Path
            os.environ["MPLCONFIGDIR"] = str(Path.cwd() / "matplotlib-cache")
            try:
                import numpy as np, sklearn, ortools, optbinning
                from optbinning import ContinuousOptimalBinning
            except (ImportError, OSError) as e:
                print("Provider unavailable:", e)
                sys.exit(3)
            if optbinning.__version__ != "1.1.0":
                print("Expected optbinning 1.1.0, found", optbinning.__version__)
                sys.exit(3)
            with open("fits.txt","w",encoding="utf-8") as out:
                print(platform.python_version(),np.__version__,sklearn.__version__,ortools.__version__,optbinning.__version__,file=out)
                for key in ("reference","query"):
                    x = np.loadtxt(key+".txt",dtype=np.float64)
                    fit = ContinuousOptimalBinning(name="pseudotime", dtype="numerical")
                    fit.fit(x,x)
                    if fit.status != "OPTIMAL":
                        raise RuntimeError("OptBinning "+key+" status "+fit.status)
                    print(key,*[float(v) for v in fit.splits],file=out)
            """;

    private static void original(List<Trajectory> data, Map<String,String> opts, Path dir, Map<String,Object> m,
                                 Map<String,double[]> result, List<String> warnings) throws Exception {
        Pin exe = input(opts,"python");
        int timeout = positive(opts.getOrDefault("timeout","300"),"timeout");
        Path tmp = Files.createDirectory(dir.resolve("provider"));
        for (var t : data) try (var writer = Files.newBufferedWriter(tmp.resolve(t.key()+".txt"))) {
            for (double x : t.time()) {
                writer.write(Double.toString(x));
                writer.newLine();
            }
        }
        Path script = tmp.resolve("fit.py"), log = dir.resolve("provider.log");
        Files.writeString(script,SCRIPT);
        int code = process(List.of(exe.path().toString(),"-I","-B","-X","utf8","fit.py"),log,tmp,timeout);
        exe.check();
        if (code==3) throw new VariantScoreAnalysis.Unavailable("Install optbinning==1.1.0 with its dependencies for the chosen Python. " + diagnostic(log));
        if (code!=0 || !Files.isRegularFile(tmp.resolve("fits.txt")))
            throw new IOException("Original OptBinning failed with exit " + code + ". Inspect Python and solver. " + diagnostic(log));
        var lines = Files.readAllLines(tmp.resolve("fits.txt"));
        if (lines.size()!=3) throw new IOException("Incomplete original fit");
        String[] meta = lines.get(0).split(" ");
        if (meta.length!=5 || !meta[4].equals("1.1.0")) throw new IOException("Unexpected provider metadata");
        m.put("engine","Original ContinuousOptimalBinning");
        m.put("python_sha256",exe.sha256());
        m.put("script_sha256",FollowupSupport.hash(script));
        int i = 0;
        for (String name : List.of("python","numpy","sklearn","ortools","optbinning")) m.put(name+"_version",meta[i++]);
        for (int j=0;j<data.size();j++) {
            String[] row = lines.get(j+1).split(" ");
            if (!row[0].equals(data.get(j).key()) || row.length>20) throw new IOException("Invalid trajectory fit");
            double[] cuts = new double[row.length-1];
            double prev = 0;
            for (int k=0;k<cuts.length;k++) {
                cuts[k] = number(row[k+1],"split");
                if (!(cuts[k]>prev && cuts[k]<1)) throw new IOException("Invalid or unordered split for " + row[0]);
                prev = cuts[k];
            }
            result.put(row[0],cuts);
        }
        if (Files.size(log)>0) warnings.add("WARNING. Review messages in provider.log before using the fitted splits.");
        FollowupSupport.removeTree(tmp);
    }
}
