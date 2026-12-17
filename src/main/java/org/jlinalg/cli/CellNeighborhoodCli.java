/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

import org.apache.commons.math3.distribution.TDistribution;
import org.apache.commons.math3.linear.*;
import org.apache.commons.math3.stat.inference.TTest;

/** Human spatial profiling in the R008 study and cited Neighborhood Coordination notebooks. */
final class CellNeighborhoodCli {
    private CellNeighborhoodCli() {}

    private static final String HELP = """
            cell-neighborhood fit --cells CELLS.tsv --python EXE [--timeout 900] --out NEW
            cell-neighborhood compare --frequencies F.tsv --groups G.tsv [--variance welch|pooled] --out NEW
            cell-neighborhood enrichment --assignments A.tsv --groups G.tsv --out NEW
              CELLS: image, cell, x, y, phenotype. Use at least 10 cells per image.
              Fit includes the focal cell, fits 10 clusters globally and uses scikit-learn 1.10.0.
              F: image, neighborhood, frequency. A: image, cell, phenotype, neighborhood.
              G: image, group (0 or 1). One independent sample per image.
              SKIP3. Restore missing input or install the specified runtime.
              FAIL2. Check sample identity, coordinates, frequencies and group support.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || List.of(args).contains("--help")) { out.print(HELP); return 0; }
        try {
            var allowed = switch (args[0]) {
                case "fit" -> Set.of("cells","python","timeout","out");
                case "compare" -> Set.of("frequencies","groups","variance","out");
                case "enrichment" -> Set.of("assignments","groups","out");
                default -> throw new IllegalArgumentException("Choose fit, compare or enrichment");
            };
            var opts = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),allowed);
            return VariantScoreAnalysis.execute("cell-neighborhood",args[0],opts,out,err,(dir,m,w) -> {
                if (args[0].equals("fit")) {
                    fit(opts,dir,m,w);
                    return;
                }
                Pin groups = input(opts,"groups");
                var group = new LinkedHashMap<String,Integer>();
                try (var rows = open(groups.path(),"image","group")) {
                    for (var r : rows) {
                        String g = field(r,"group");
                        if (!g.equals("0") && !g.equals("1")) throw new IOException("Encode group as 0 or 1");
                        if (group.putIfAbsent(field(r,"image"),Integer.valueOf(g)) != null)
                            throw new IOException("Give each independent sample exactly one image row");
                    }
                }
                for (int g : List.of(0,1))
                    if (Collections.frequency(group.values(),g)<2)
                        throw new IOException("Supply at least two independent images in each group");
                m.put("groups_sha256",groups.sha256());
                boolean compare = args[0].equals("compare");
                String kind = compare ? "frequencies" : "assignments";
                Pin data = input(opts,kind);
                m.put(kind+"_sha256",data.sha256());
                if (compare) {
                    String method = opts.getOrDefault("variance","welch");
                    if (!Set.of("welch","pooled").contains(method)) throw new IOException("Use welch or pooled");
                    m.put("variance",method);
                    compare(data.path(),dir,group,method,w);
                } else enrichment(data.path(),dir,group,w);
                groups.check();
                data.check();
            });
        } catch (Exception e) {
            err.println("FAIL2. " + e.getMessage() + ". See cell-neighborhood --help.");
            return 2;
        }
    }

    private static final int K = 10;
    // Keep identifiers and labels in Java. Only numeric data cross the process boundary.
    private static final String MODEL = """
            import sys
            try:
                import numpy as np
                import sklearn
                from sklearn.neighbors import NearestNeighbors
                from sklearn.cluster import MiniBatchKMeans
                from threadpoolctl import threadpool_limits
            except ImportError as ex:
                print(ex)
                sys.exit(3)
            if sklearn.__version__ != '1.10.0':
                print('Found scikit-learn', sklearn.__version__)
                sys.exit(3)
            d = np.loadtxt('points.txt', ndmin=2)
            ntypes = int(d[:,3].max()) + 1
            with threadpool_limits(limits=1):
                windows = np.empty((len(d), ntypes), dtype=np.float16)
                order = np.argsort(d[:,0], kind='stable')
                groups = np.split(order, np.flatnonzero(np.diff(d[order,0]))+1)
                for idx in groups:
                    xy = d[idx,1:3]
                    fit = NearestNeighbors(n_neighbors=min(20,len(idx))).fit(xy)
                    dist, ix = fit.kneighbors(xy)
                    ranked = np.take_along_axis(ix, dist.argsort(axis=1), axis=1)
                    labels = d[idx,3].astype(int)[ranked[:,:10]]
                    counts = np.zeros((len(idx),ntypes),dtype=int)
                    np.add.at(counts, (np.arange(len(idx))[:,None], labels), 1)
                    windows[idx] = counts
                model = MiniBatchKMeans(n_clusters=10,random_state=0)
                assigned = model.fit_predict(windows)
                np.savetxt('windows.txt', np.column_stack((assigned,windows)), fmt='%d')
                np.savetxt('centers.txt', model.cluster_centers_, fmt='%.17g')
                print(sklearn.__version__,np.__version__)
            """;

    private static void fit(Map<String,String> opts, Path dir, Map<String,Object> m,
                            List<String> warnings) throws Exception {
        Pin source = input(opts,"cells");
        var data = new SpatialProfiles(source);
        data.describe(m,source);
        int smallest = data.images.values().stream().mapToInt(List::size).min().orElseThrow();
        if (smallest < K) throw new IOException("Every image needs at least ten cells");
        if (smallest < 20) warnings.add("Used all available cells for candidate search in images below 20 cells. Each window still has ten cells.");
        if (data.types.size() < 2) throw new IOException("Provide multiple phenotypes");
        long size = (long)data.types.size()*data.cells.size();
        if (size > Integer.MAX_VALUE) throw new IOException("Check the number of distinct phenotypes");
        Map<String,Integer> index = new HashMap<>();
        double[] prior = new double[data.types.size()];
        Path points = dir.resolve("points.txt"), log = dir.resolve("backend.log");
        try (var writer = Files.newBufferedWriter(points)) {
            for (var c : data.cells) {
                int id = index.computeIfAbsent(c.image(), s -> index.size());
                writer.write(id + " " + c.x() + " " + c.y() + " " + c.type() + "\n");
                prior[c.type()]++;
            }
        }
        int seconds = positive(opts.getOrDefault("timeout","900"),"timeout");
        int code = process(List.of(FollowupSupport.required(opts,"python"),"-I","-B","-c",MODEL),log,dir,seconds);
        if (code == 3) throw new VariantScoreAnalysis.Unavailable("Install scikit-learn==1.10.0 with NumPy in the selected environment. " + diagnostic(log));
        if (code != 0) throw new IOException("Neighborhood fit exited " + code + ". " + diagnostic(log));
        m.put("sklearn_numpy",diagnostic(log));
        m.put("seed",0);
        m.put("window_size",K);
        m.put("clusters",K);
        Files.delete(points);
        Files.delete(log);
        int nt = data.types.size();
        for (int j=0; j<nt; j++) prior[j] /= data.cells.size();
        Path windows = dir.resolve("windows.txt"), centers = dir.resolve("centers.txt");
        var counts = new int[index.size()][K];
        try (var input = Files.newBufferedReader(windows);
             var labels = output(dir,"assignments.tsv","image","cell","phenotype","neighborhood");
             var win = output(dir,"windows.tsv","image","cell","phenotype","count")) {
            for (var c : data.cells) {
                String[] row = fields(input.readLine(),nt+1);
                int cluster = Integer.parseInt(row[0]);
                if (cluster<0 || cluster>=K) throw new IOException("Unexpected cluster ID");
                counts[index.get(c.image())][cluster]++;
                labels.printRecord(c.image(),c.id(),data.types.get(c.type()),cluster);
                int sum = 0;
                for (int j=0; j<nt; j++) {
                    int count = Integer.parseInt(row[j+1]);
                    if (count<0 || count>K) throw new IOException("Invalid cell count");
                    sum += count;
                    if (count>0) win.printRecord(c.image(),c.id(),data.types.get(j),count);
                }
                if (sum != K) throw new IOException("Window size mismatch");
            }
            if (input.readLine()!=null) throw new IOException("Excess windows");
        }
        boolean[] present = new boolean[K];
        try (var freq = output(dir,"frequencies.tsv","image","neighborhood","frequency")) {
            for (String image : data.images.keySet())
                for (int i=0; i<K; i++) {
                    int count = counts[index.get(image)][i];
                    if (count>0) present[i] = true;
                    freq.printRecord(image,i,(double)count/data.images.get(image).size());
                }
        }
        try (var input = Files.newBufferedReader(centers);
             var dst = output(dir,"centers.tsv","neighborhood","phenotype","center","log2_enrichment")) {
            for (int i=0; i<K; i++) {
                if (!present[i]) warnings.add("No cells assigned to cluster " + i + ". Review diversity and duplicated windows.");
                String[] row = fields(input.readLine(),nt);
                double[] center = new double[nt];
                double sum = 0;
                for (int j=0; j<nt; j++) {
                    center[j] = number(row[j],"center");
                    if (center[j]<0) throw new IOException("Negative centroid value");
                    sum += center[j] + prior[j];
                }
                if (Math.abs(sum-11)>1e-4) throw new IOException("Invalid centroid total");
                for (int j=0; j<nt; j++)
                    dst.printRecord(i,data.types.get(j),center[j],Math.log((center[j]+prior[j])/sum/prior[j])/Math.log(2));
            }
            if (input.readLine()!=null) throw new IOException("Excess centers");
        }
        Files.delete(windows);
        Files.delete(centers);
        source.check();
    }

    private static String[] fields(String line, int n) throws IOException {
        if (line == null) throw new IOException("Missing backend output");
        String[] parts = line.split(" ",-1);
        if (parts.length != n) throw new IOException("Wrong number of model columns");
        return parts;
    }

    private static void compare(Path file, Path dir, Map<String,Integer> group, String method,
                                List<String> warnings) throws IOException {
        var samples = new LinkedHashMap<String,Map<String,Double>>();
        var totals = new HashMap<String,Double>();
        try (var rows = open(file,"image","neighborhood","frequency")) {
            for (var r : rows) {
                String id = field(r,"image"), k = field(r,"neighborhood");
                double f = number(field(r,"frequency"),"frequency");
                if (!group.containsKey(id) || f<0 || f>1) throw new IOException("Check image and frequency at row " + r.getRecordNumber());
                if (samples.computeIfAbsent(k,t -> new HashMap<>()).putIfAbsent(id,f)!=null)
                    throw new IOException("Repeated image and neighborhood at row " + r.getRecordNumber());
                totals.merge(id,f,Double::sum);
            }
        }
        if (!totals.keySet().equals(group.keySet()) || totals.values().stream().anyMatch(f -> Math.abs(f-1)>1e-6))
            throw new IOException("Provide all neighborhoods with frequencies summing to one per image");
        int valid = 0;
        var test = new TTest();
        try (var dst = output(dir,"comparisons.tsv","neighborhood","n0","n1","mean0","mean1","pvalue","status")) {
            for (var entry : samples.entrySet()) {
                var values = entry.getValue();
                if (!values.keySet().equals(group.keySet()))
                    throw new IOException("Missing neighborhood rows. Include explicit zeros");
                double[] a = sample(values,group,0), b = sample(values,group,1);
                double p = method.equals("pooled") ? test.homoscedasticTTest(a,b) : test.tTest(a,b);
                if (Double.isFinite(p)) valid++;
                dst.printRecord(entry.getKey(),a.length,b.length,Arrays.stream(a).average().orElseThrow(),
                        Arrays.stream(b).average().orElseThrow(),Double.isFinite(p)? p : "NA",
                        Double.isFinite(p) ? "ok" : "undefined_variance");
            }
        }
        if (valid==0) throw new IOException("No estimable contrasts. Check within-group variation");
        if (valid<samples.size()) warnings.add("Undefined variance for some contrasts. Inspect status before interpretation.");
    }

    private static double[] sample(Map<String,Double> values, Map<String,Integer> group, int g) {
        return group.keySet().stream().filter(id -> group.get(id)==g).mapToDouble(values::get).toArray();
    }

    private record Observation(String image, String cell) {}
    private static final class Mix {
        final Map<String,Integer> count = new HashMap<>();
        int total;
        void add(String phenotype) {
            count.merge(phenotype,1,Integer::sum);
            total++;
        }
        double logFraction(String phenotype) {
            return Math.log(.001+count.getOrDefault(phenotype,0)/(double)total)/Math.log(2);
        }
    }

    private static void enrichment(Path file, Path dir, Map<String,Integer> group,
                                   List<String> warnings) throws IOException {
        var seen = new HashSet<Observation>();
        var byImage = new LinkedHashMap<String,Mix>();
        var byNeighborhood = new LinkedHashMap<String,Map<String,Mix>>();
        var types = new LinkedHashSet<String>();
        try (var rows = open(file,"image","cell","phenotype","neighborhood")) {
            for (var row : rows) {
                String id = field(row,"image"), k = field(row,"neighborhood"), t = field(row,"phenotype");
                if (!seen.add(new Observation(id,field(row,"cell"))) || !group.containsKey(id))
                    throw new IOException("Unknown image or duplicate cell at row " + row.getRecordNumber());
                types.add(t);
                byImage.computeIfAbsent(id,x -> new Mix()).add(t);
                byNeighborhood.computeIfAbsent(k,x -> new HashMap<>()).computeIfAbsent(id,x -> new Mix()).add(t);
            }
        }
        if (!byImage.keySet().equals(group.keySet())) throw new IOException("Match groups to all samples");
        int failed = 0, valid = 0;
        try (var dst = output(dir,"enrichment.tsv","neighborhood","phenotype","n","coefficient","pvalue","status")) {
            for (var entry : byNeighborhood.entrySet()) {
                var mix = entry.getValue();
                int n = mix.size();
                for (String t : types) {
                    double[][] design = new double[n][3];
                    double[] response = new double[n];
                    int i = 0;
                    for (String id : byImage.keySet()) {
                        if (!mix.containsKey(id)) continue;
                        design[i] = new double[]{byImage.get(id).logFraction(t),group.get(id),1};
                        response[i++] = mix.get(id).logFraction(t);
                    }
                    Estimate e = regress(design,response);
                    if (e == null) {
                        dst.printRecord(entry.getKey(),t,n,"NA","NA","not_estimable");
                        failed++;
                    } else {
                        dst.printRecord(entry.getKey(),t,n,e.coefficient,e.p,"ok");
                        valid++;
                    }
                }
            }
        }
        if (valid == 0) throw new IOException("No estimable models. Check sample size, group variation and design rank");
        if (failed>0) warnings.add(failed + " models were not estimable. Inspect n, group balance and overall frequencies.");
    }

    private record Estimate(double coefficient, double p) {}
    private static Estimate regress(double[][] design, double[] response) {
        int df = response.length-3;
        if (df<=0) return null;
        var x = new Array2DRowRealMatrix(design,false);
        var solver = new QRDecomposition(x,1e-10).getSolver();
        if (!solver.isNonSingular()) return null;
        var y = new ArrayRealVector(response,false);
        var beta = solver.solve(y);
        double error = x.operate(beta).subtract(y).getNorm();
        if (error <= 1e-12*Math.max(1,y.getNorm())) return null;
        double se = solver.getInverse().getRowVector(1).getNorm()*error/Math.sqrt(df);
        double effect = beta.getEntry(1);
        double p = 2*new TDistribution(df).cumulativeProbability(-Math.abs(effect/se));
        return Double.isFinite(p) ? new Estimate(effect,p) : null;
    }
}
