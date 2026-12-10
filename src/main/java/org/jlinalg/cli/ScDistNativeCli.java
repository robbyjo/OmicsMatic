/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import jdistlib.rng.MersenneTwister;
import java.io.*;
import java.nio.file.Path;
import java.util.*;

public final class ScDistNativeCli {
    private ScDistNativeCli() {}

    public static final String HELP = """
        scdist summarize-pcs --components components.tsv [--loadings loadings.tsv]
              [--truncate true|false] [--seed INTEGER] --out NEW
        Component columns: cluster, pc, beta, se, df. Supply fitted scDist PC effects,
        positive SE and denominator df, with PC positions 1 through d in each cluster.
        Optional loadings columns: cluster, gene, pc, loading. Every gene needs all fitted PCs.
        Returns empirical-Bayes posterior distances and intervals, summed/max F-null
        p-values, and the v1.1.5 squared-distance diagnostic. Java Monte Carlo uses
        10,000 posterior draws and 100,000 null draws with a reproducible independent stream.
        Use scdist fit-original to fit the upstream expression and mixed models.
        """;

    public static int run(String[] args, PrintStream out, PrintStream err) {
        if (Arrays.asList(args).contains("--help")) { out.print(HELP); return 0; }
        try {
            var opts = FollowupSupport.options(args, Set.of("components", "loadings", "truncate", "seed", "out"));
            return VariantScoreAnalysis.execute("scdist", "summarize-pcs", opts, out, err, (work, manifest, warnings) -> {
                Path path = Path.of(FollowupSupport.required(opts, "components"));
                String flag = opts.getOrDefault("truncate", "false");
                if (!flag.equals("true") && !flag.equals("false")) throw new IOException("Expected true or false for --truncate");
                boolean truncate = Boolean.parseBoolean(flag);
                int seed = Integer.parseInt(opts.getOrDefault("seed", "1"));
                var clusters = components(path);
                var random = new MersenneTwister(seed);
                var diagnostics = new TreeMap<String,Object>();
                try (var scores = VariantScoreAnalysis.output(work, "results.tsv", "cluster", "D.post.med", "D.post.lb",
                             "D.post.ub", "p.sum", "p.max", "D.hat", "D.se", "W", "W.max");
                     var priors = VariantScoreAnalysis.output(work, "priors.tsv", "cluster", "component", "weight", "a", "b")) {
                    for (var entry : clusters.entrySet()) {
                        String cluster = entry.getKey();
                        var details = new LinkedHashMap<String,Object>();
                        var fitted = ScDistNativeModel.summarize(entry.getValue(), truncate, random, details);
                        var obs = fitted.observed();
                        scores.printRecord(cluster, fitted.median(), fitted.lower(), fitted.upper(), fitted.pSum(),
                                fitted.pMax(), obs.squared(), obs.se(), obs.w(), obs.wMax());
                        for (int i=0; i<fitted.priorComponents().length; i++) {
                            var c = fitted.priorComponents()[i];
                            priors.printRecord(cluster,c.name(),fitted.priorWeights()[i],c.first(),c.second());
                        }
                        if (obs.varianceClipped()) warnings.add(cluster + ": the release's estimated variance of the squared distance was negative; D.se is zero.");
                        details.put("pc_count",entry.getValue().size());
                        diagnostics.put(cluster,details);
                    }
                }
                if (opts.containsKey("loadings")) {
                    Path file = Path.of(opts.get("loadings"));
                    project(file, clusters, work);
                    manifest.put("loadings_sha256",FollowupSupport.hash(file));
                }
                manifest.put("components_sha256", FollowupSupport.hash(path));
                manifest.put("upstream_version", "1.1.5");
                manifest.put("seed", seed);
                manifest.put("truncate", truncate);
                manifest.put("posterior_draws", ScDistNativeModel.POSTERIOR_DRAWS);
                manifest.put("null_draws", ScDistNativeModel.NULL_DRAWS);
                manifest.put("clusters",diagnostics);
                manifest.put("rng", "JDistlib Mersenne Twister; the stream starts at component inference and differs from the R full-fit stream");
            });
        } catch (Exception ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See scdist summarize-pcs --help.");
            return 2;
        }
    }

    private static SortedMap<String,List<ScDistNativeModel.Pc>> components(Path file) throws IOException {
        var result = new TreeMap<String,List<ScDistNativeModel.Pc>>();
        read(file,List.of("cluster","pc","beta","se","df"),v -> {
            String cluster = id(v[0]);
            int index = pc(v[1]);
            double beta = finite(v[2]), se = finite(v[3]);
            double df = v[4].equals("Inf") ? Double.POSITIVE_INFINITY : Double.parseDouble(v[4]);
            if (!(se>0 && df>0)) throw new IllegalArgumentException("SE and denominator df must be positive");
            result.computeIfAbsent(cluster,k -> new ArrayList<>()).add(new ScDistNativeModel.Pc(index,beta,se,df));
        });
        if (result.isEmpty()) throw new IOException("No fitted PC rows in " + file);
        for (var entry : result.entrySet()) {
            var values=entry.getValue();
            values.sort(Comparator.comparingInt(ScDistNativeModel.Pc::index));
            for (int i=0; i<values.size(); i++)
                if (values.get(i).index()!=i+1) throw new IOException("Expected unique PC indices 1 through d for cluster " + entry.getKey());
        }
        return result;
    }

    private record Gene(String cluster, String id) {}
    private static final class Projection {
        final BitSet used = new BitSet();
        double sum;
    }

    private static void project(Path file, Map<String,List<ScDistNativeModel.Pc>> clusters, Path work) throws IOException {
        var genes = new LinkedHashMap<Gene,Projection>();
        var seen = new HashSet<String>();
        read(file,List.of("cluster","gene","pc","loading"),v -> {
            String cluster=id(v[0]), gene=id(v[1]);
            var pcs=clusters.get(cluster);
            if (pcs==null) throw new IllegalArgumentException("Unknown cluster "+cluster);
            int index=pc(v[2])-1;
            if (index>=pcs.size()) throw new IllegalArgumentException("Unfitted PC for "+cluster);
            var projection=genes.computeIfAbsent(new Gene(cluster,gene),k -> new Projection());
            if (projection.used.get(index)) throw new IllegalArgumentException("Duplicate gene/PC loading for "+cluster+" / "+gene);
            projection.used.set(index);
            projection.sum += pcs.get(index).beta()*finite(v[3]);
            if (!Double.isFinite(projection.sum)) throw new IllegalArgumentException("Gene projection exceeds numerical range");
            seen.add(cluster);
        });
        if (!seen.containsAll(clusters.keySet())) throw new IOException("Supply gene loadings for every fitted cluster");
        try (var out = VariantScoreAnalysis.output(work,"genes.tsv","cluster","gene","beta.hat")) {
            for (var row : genes.entrySet()) {
                Gene gene=row.getKey();
                if (row.getValue().used.cardinality()!=clusters.get(gene.cluster).size())
                    throw new IOException("Missing PC loading for "+gene.cluster+" / "+gene.id);
                out.printRecord(gene.cluster,gene.id,row.getValue().sum);
            }
        }
    }

    private static String id(String s) {
        if (s.isBlank()) throw new IllegalArgumentException("Missing identifier");
        return s;
    }
    private static int pc(String input) {
        String s = input.startsWith("PC") ? input.substring(2) : input;
        int i = Integer.parseInt(s);
        if (i<1) throw new IllegalArgumentException("PC indices start at 1");
        return i;
    }
    private static double finite(String s) {
        double n=Double.parseDouble(s);
        if (!Double.isFinite(n)) throw new IllegalArgumentException("Expected a finite number, observed "+s);
        return n;
    }

    interface Row { void accept(String[] values); }
    static void read(Path path, List<String> names, Row row) throws IOException {
        try (var in=FollowupSupport.textReader(path)) {
            String line=in.readLine();
            if (line==null) throw new IOException("Empty table "+path);
            var h=DelimitedData.parse(line.replaceFirst("^\\uFEFF",""),'\t',1,path);
            if (new HashSet<>(h).size()!=h.size() || !h.containsAll(names)) throw new IOException("Expected unique headers including "+names+" in "+path);
            int[] cols=names.stream().mapToInt(h::indexOf).toArray();
            long n=1;
            while ((line=in.readLine())!=null) {
                n++;
                if (line.isBlank()) continue;
                var v=DelimitedData.parse(line,'\t',n,path);
                if (v.size()!=h.size()) throw new IOException("Wrong field count in "+path+" at line "+n);
                String[] fields=new String[cols.length];
                for (int i=0;i<cols.length;i++) fields[i]=v.get(cols[i]);
                try { row.accept(fields); }
                catch (IllegalArgumentException ex) { throw new IOException(path+", line "+n+": "+ex.getMessage(),ex); }
            }
        }
    }
}
