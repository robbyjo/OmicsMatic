/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;
import org.jlinalg.cli.AnalysisFileSupport.Pin;
import org.jlinalg.cli.SeuratWnnInput.Ranks;

/** Weighted nearest neighbors from two named reductions, following Seurat 5.6.0. */
final class SeuratWnn {
    private SeuratWnn() {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        var opts = FollowupSupport.options(args,Set.of("first","second","first-dims","second-dims",
                "first-knn","second-knn","k","range","l2","prune","sd-scale","smooth","out"));
        return VariantScoreAnalysis.execute("seurat-groups","wnn",opts,out,err,
                (dir,manifest,warnings) -> analyze(opts,dir,manifest,warnings));
    }

    private static void analyze(Map<String,String> opts, Path dir, Map<String,Object> manifest,
                                List<String> warnings) throws IOException {
        if (FollowupSupport.bool(opts,"smooth",false))
            throw new VariantScoreAnalysis.Unavailable("Seurat 5.6.0 smoothing failed its reference check."
                    + " Use --smooth false only if an unsmoothed analysis is intended");
        boolean l2 = FollowupSupport.bool(opts,"l2",true);
        double prune = FollowupSupport.number(opts,"prune",1./15);
        double scale = FollowupSupport.number(opts,"sd-scale",1);
        if (scale <= 0 || prune < 0 || prune > 1)
            throw new IOException("Use positive --sd-scale and --prune in [0,1]");
        boolean imported = opts.containsKey("first-knn");
        if (imported != opts.containsKey("second-knn"))
            throw new VariantScoreAnalysis.Unavailable("Supply both search tables or omit both for exact search");
        var pins = new LinkedHashMap<String,Pin>();
        var hashes = new LinkedHashMap<String,String>();
        for (String name : List.of("first","second","first-knn","second-knn")) {
            if (name.endsWith("-knn") && !imported) continue;
            Pin pin = AnalysisFileSupport.input(opts,name);
            for (var other : pins.values()) if (Files.isSameFile(pin.path(),other.path()))
                throw new IOException("Supply distinct input files for each reduction and search");
            pins.put(name,pin);
            hashes.put(name,pin.sha256());
        }
        manifest.put("input_sha256",hashes);
        var first = SeuratWnnInput.read(pins.get("first"),opts.get("first-dims"),l2);
        var second = SeuratWnnInput.read(pins.get("second"),opts.get("second-dims"),l2);
        if (!first.keySet().equals(second.keySet()))
            throw new IOException("Cell sets differ. Match exactly before running WNN.");
        List<String> ids = List.copyOf(first.keySet());
        if (!ids.equals(List.copyOf(second.keySet())))
            warnings.add("Reordered the second reduction by exact cell ID to match the first.");
        int n = ids.size();
        int k = FollowupSupport.integer(opts,"k",20,3,n-1);
        int range = FollowupSupport.integer(opts,"range",200,k+1,n);
        if (k >= n || range > n || k >= range)
            throw new IOException("Require 3 <= k < range <= cells. Set --k and --range for small inputs.");
        double[][] a = first.values().toArray(double[][]::new);
        double[][] b = ids.stream().map(second::get).toArray(double[][]::new);
        manifest.put("cells",n);
        manifest.put("dimensions",List.of(a[0].length,b[0].length));
        manifest.put("k",k);
        manifest.put("range",range);
        manifest.put("l2",l2);
        manifest.put("prune",prune);
        manifest.put("sd_scale",scale);
        manifest.put("search",imported ? "supplied" : "exact");
        warnings.add(imported
                ? "Verify provenance of both searches, coordinate selection and normalization."
                    + " The supplied weight and candidate ranks are used independently."
                : "Exact Euclidean search can differ from Seurat Annoy. To reproduce supplied searches,"
                    + " export both sets of ranks and provide --first-knn and --second-knn.");
        Modality x = prepare(a,pins.get("first-knn"),ids,k,range,scale);
        Modality y = prepare(b,pins.get("second-knn"),ids,k,range,scale);
        for (var pin : pins.values()) pin.check();
        int[][] selected = select(x,y,k,ids,dir);
        new SeuratWnnGraph(selected).write(dir,ids,prune,manifest);
    }

    private static Modality prepare(double[][] x, Pin file, List<String> ids, int k, int range, double scale)
            throws IOException {
        Ranks ranks = file == null ? SeuratWnnInput.exact(x,k,range)
                : SeuratWnnInput.imported(file,ids,x,k,range);
        double[] widths = new SeuratWnnGraph(ranks.within()).bandwidth(x,ranks.nearest(),scale,ids);
        return new Modality(x,ranks,widths);
    }

    static double distance(double[] a, double[] b) throws IOException {
        double sum = 0;
        for (int j=0; j<a.length; j++) {
            double d = a[j]-b[j];
            sum += d*d;
        }
        if (!Double.isFinite(sum)) throw new IOException("Coordinate distance overflow. Check the reductions.");
        return Math.sqrt(sum);
    }

    private record Modality(double[][] x, Ranks ranks, double[] sigma) {
        double affinity(int i,double[] other) throws IOException {
            double residual = Math.max(0,distance(x[i],other)-ranks.nearest()[i]);
            return Math.exp(-residual/sigma[i]);
        }

        // Predict in this embedding using neighbors selected within either modality.
        double predict(int i,int[] neighbors) throws IOException {
            double[] avg = new double[x[i].length];
            for (int r=1; r<neighbors.length; r++) {
                double[] v = x[neighbors[r]];
                for (int j=0; j<v.length; j++) avg[j] += v[j];
            }
            for (int j=0; j<avg.length; j++) avg[j] /= neighbors.length-1;
            return affinity(i,avg);
        }

        double score(int i,Modality other) throws IOException {
            double within = predict(i,ranks.within()[i]);
            double cross = predict(i,other.ranks.within()[i]);
            return Math.exp(Math.min(200,within/(cross+1e-4)));
        }
    }

    private record Candidate(int cell,double similarity) {}

    private static int[][] select(Modality x, Modality y, int k, List<String> ids, Path dir) throws IOException {
        int[][] selected = new int[ids.size()][k];
        try (var weights = VariantScoreAnalysis.output(dir,"weights.tsv","cell","first","second",
                    "nearest_first","nearest_second","sigma_first","sigma_second");
             var neighbors = VariantScoreAnalysis.output(dir,"neighbors.tsv","cell","rank","neighbor","distance")) {
            Set<Integer> union = new LinkedHashSet<>();
            var ranked = new ArrayList<Candidate>();
            for (int i=0; i<ids.size(); i++) {
                double u = x.score(i,y), v = y.score(i,x);
                double a = u/(u+v), b = v/(u+v);
                weights.printRecord(ids.get(i),a,b,x.ranks.nearest()[i],y.ranks.nearest()[i],x.sigma[i],y.sigma[i]);
                union.clear();
                for (int c : x.ranks.candidates()[i]) union.add(c);
                for (int c : y.ranks.candidates()[i]) union.add(c);
                ranked.clear();
                for (int c : union)
                    ranked.add(new Candidate(c,a*x.affinity(i,x.x[c])+b*y.affinity(i,y.x[c])));
                // Stable sort preserves first-then-second union order at equal similarity.
                ranked.sort(Comparator.comparingDouble(Candidate::similarity).reversed());
                for (int r=0; r<k; r++) {
                    Candidate hit = ranked.get(r);
                    double d = Math.sqrt(Math.max(0,(1-hit.similarity)/2));
                    selected[i][r] = hit.cell;
                    neighbors.printRecord(ids.get(i),r+1,ids.get(hit.cell),d);
                }
            }
        }
        return selected;
    }
}
