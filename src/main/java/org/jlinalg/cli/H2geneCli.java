/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Path;
import java.util.*;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** R037. Partition SuSiE posterior effects with aligned in-sample LD. */
final class H2geneCli {
    private H2geneCli() {}

    private static final String HELP = """
            h2gene partition --variants FILE --ld FILE --genes FILE --draws FILE --out NEW [--flank 10000]
              One locus per run. Supply aligned SuSiE draws and signed in-sample correlations.
              TSV variants: variant, position. TSV genes: gene, start, end (inclusive body).
              LD: variant, then a column per variant. Draws: draw, then a column per variant.
              Use --flank 0 for prepared intervals. Draws must be sampled effects, not PIPs.
              SKIP3. Restore missing inputs. FAIL2. Check LD, coordinates and sample alignment.
              Inspect WARNINGS.md and docs/gwas-models-family.md before interpreting results.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || Arrays.asList(args).contains("--help")) { out.print(HELP); return 0; }
        try {
            if (!args[0].equals("partition")) throw new IllegalArgumentException("Use h2gene partition");
            var opts = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),
                    Set.of("variants","ld","genes","draws","out","flank"));
            return VariantScoreAnalysis.execute("h2gene", "partition", opts, out, err,
                    (dir,m,w) -> partition(opts,dir,m,w));
        } catch (IllegalArgumentException e) {
            err.println("FAIL2. " + e.getMessage() + ". See h2gene --help.");
            return 2;
        }
    }

    private static final class Region {
        final int[] indices;
        double mean, m2, count, lastH;
        int lastCount;
        Region(int[] indices) { this.indices = indices; }

        void accept(double[] b, double[][] ld, int draw) throws IOException {
            double h = 0;
            int n = 0;
            for (int i : indices) if (b[i] != 0) {
                n++;
                double row = 0;
                for (int j : indices) row += ld[i][j] * b[j];
                h += b[i] * row;
            }
            if (!Double.isFinite(h) || h < -1e-10) throw new IOException("Invalid heritability. Check LD and draws");
            lastH = h;
            lastCount = n;
            double diff = h - mean;
            mean += diff / draw;
            m2 += diff * (h - mean);
            if (!Double.isFinite(m2)) throw new IOException("Overflow computing variance across draws");
            count += (n - count) / draw;
        }
    }

    private static void columns(List<String> header, String id, Set<String> names) throws IOException {
        if (!header.get(0).equals(id) || header.size()!=names.size()+1 || names.contains(id)
                || !header.containsAll(names)) throw new IOException("Expected " + id + " followed by every variant exactly once");
    }

    private static double[][] correlations(Path path, Map<String,Integer> index) throws IOException {
        int n = index.size();
        if (16L*n*n > Runtime.getRuntime().maxMemory()/2)
            throw new IOException("Insufficient heap for dense LD. Reduce locus size or increase -Xmx");
        double[][] ld = new double[n][];
        try (var t = open(path,"variant")) {
            columns(t.getHeaderNames(),"variant",index.keySet());
            for (var row : t) {
                Integer i = index.get(field(row,"variant"));
                if (i == null || ld[i] != null) throw new IOException("Unknown or duplicate LD row");
                ld[i] = new double[n];
                for (var e : index.entrySet()) {
                    int j = e.getValue();
                    double r = number(field(row,e.getKey()),"LD");
                    if (Math.abs(r)>1 || (i==j && r!=1)) throw new IOException("Expected signed correlations with unit diagonal");
                    ld[i][j] = r;
                }
            }
        }
        for (int i=0;i<n;i++) {
            if (ld[i]==null) throw new IOException("Missing LD row");
            for (int j=0;j<i;j++) if (ld[i][j]!=ld[j][i]) throw new IOException("Asymmetric LD");
        }
        // Cholesky with a tiny diagnostic ridge accepts rank-deficient LD.
        // The quadratic form below always uses the supplied, unmodified correlations.
        double[][] factor = new double[n][];
        for (int i=0;i<n;i++) {
            factor[i] = new double[i+1];
            for (int j=0;j<=i;j++) {
                double v = ld[i][j];
                for (int k=0;k<j;k++) v -= factor[i][k]*factor[j][k];
                if (i==j) {
                    if (!(v+1e-10>0)) throw new IOException("LD is not positive semidefinite");
                    factor[i][j] = Math.sqrt(v+1e-10);
                } else factor[i][j] = v/factor[j][j];
            }
        }
        return ld;
    }

    private static void partition(Map<String,String> opts, Path dir, Map<String,Object> manifest,
                                  List<String> warnings) throws IOException {
        int flank = Integer.parseInt(opts.getOrDefault("flank","10000"));
        if (flank<0) throw new IOException("Use nonnegative --flank");
        var inputs = new LinkedHashMap<String,Pin>();
        for (var key : List.of("variants","genes","ld","draws")) {
            Pin pin = input(opts,key);
            inputs.put(key,pin);
            manifest.put(key+"_sha256",pin.sha256());
        }
        var index = new LinkedHashMap<String,Integer>();
        var positions = new ArrayList<Integer>();
        try (var t = open(inputs.get("variants").path(),"variant","position")) {
            for (var row : t) {
                String id = field(row,"variant");
                if (index.putIfAbsent(id,index.size())!=null) throw new IOException("Duplicate variant " + id);
                positions.add(positive(field(row,"position"),"position"));
            }
        }
        if (index.isEmpty()) throw new IOException("Provide at least one variant");
        var regions = new LinkedHashMap<String,Region>();
        int empty = 0;
        try (var t = open(inputs.get("genes").path(),"gene","start","end")) {
            for (var row : t) {
                String gene = field(row,"gene");
                long start = positive(field(row,"start"),"start"), end = positive(field(row,"end"),"end");
                if (start>end) throw new IOException("Reversed interval for " + gene);
                int[] in = java.util.stream.IntStream.range(0,index.size())
                        .filter(i -> positions.get(i)>=start-flank && positions.get(i)<=end+flank).toArray();
                if (in.length==0) empty++;
                if (regions.putIfAbsent(gene,new Region(in))!=null) throw new IOException("Duplicate gene " + gene);
            }
        }
        if (regions.isEmpty()) throw new IOException("Provide at least one gene");
        if (empty>0) warnings.add("WARNING. " + empty + " empty gene intervals contribute zero by definition. Check assembly and flank.");
        var ld = correlations(inputs.get("ld").path(),index);
        var seen = new HashSet<String>();
        double[] b = new double[index.size()];
        try (var t = open(inputs.get("draws").path(),"draw");
             var table = output(dir,"samples.tsv","draw","gene","hsq","ncausal")) {
            columns(t.getHeaderNames(),"draw",index.keySet());
            for (var row : t) {
                String id = field(row,"draw");
                if (!seen.add(id)) throw new IOException("Duplicate draw " + id);
                for (var e : index.entrySet()) b[e.getValue()] = number(field(row,e.getKey()),"effect");
                for (var e : regions.entrySet()) {
                    Region r = e.getValue();
                    r.accept(b,ld,seen.size());
                    table.printRecord(id,e.getKey(),r.lastH,r.lastCount);
                }
            }
        }
        if (seen.size()<2) throw new IOException("Provide at least two posterior draws for the sample SD");
        try (var table = output(dir,"genes.tsv","gene","variants","H2GENE_ALL_MEAN","H2GENE_ALL_SD","H2GENE_Ncausal_MEAN")) {
            for (var e : regions.entrySet()) {
                Region r = e.getValue();
                table.printRecord(e.getKey(),r.indices.length,r.mean,Math.sqrt(r.m2/(seen.size()-1)),r.count);
            }
        }
        manifest.put("flank_bp",flank);
        manifest.put("posterior_draws",seen.size());
        for (Pin p : inputs.values()) p.check();
    }
}
