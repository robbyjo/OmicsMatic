/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Path;
import java.util.*;
import org.jlinalg.embedding.Leiden;
import static org.jlinalg.cli.FollowupSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** Weighted Leiden on a supplied graph or the existing cell-embed PCA graph convention. */
final class LeidenNativeCli {
    private LeidenNativeCli() {}

    static boolean requested(String[] args) {
        var list = Arrays.asList(args);
        return Collections.indexOfSubList(list,List.of("--engine","java")) >= 0
                && Collections.indexOfSubList(list,List.of("--method","leiden")) >= 0;
    }

    static int run(String[] args, PrintStream out, PrintStream err) {
        try {
            String[] local = Arrays.stream(args).filter(s -> !s.equals("--no-log") && !s.equals("--no-config"))
                    .toArray(String[]::new);
            var o = options(local,Set.of("method","engine","out","nodes","graph","matrix","neighbors","objective",
                    "resolution","resolution-sweep","split-ratio","seed","iterations","beta"));
            return VariantScoreAnalysis.execute("cell-embed","leiden",o,out,err,
                    (dir,manifest,warnings) -> analyze(o,dir,manifest,warnings));
        } catch (IllegalArgumentException e) {
            err.println("FAIL2. " + e.getMessage() + ". Check cell-embed --help.");
            return 2;
        }
    }

    private static void analyze(Map<String,String> o, Path dir, Map<String,Object> manifest,
                                List<String> warnings) throws IOException {
        String name = o.getOrDefault("objective","rb");
        if (!Set.of("rb","cpm").contains(name)) throw new IOException("Select --objective rb or cpm");
        Leiden.Objective objective = name.equals("rb") ? Leiden.Objective.RB : Leiden.Objective.CPM;
        boolean sweep = o.containsKey("resolution-sweep");
        if (sweep != o.containsKey("split-ratio")
                || sweep && (!name.equals("cpm") || o.containsKey("resolution") || !o.containsKey("graph")))
            throw new IOException("Use --resolution-sweep with --split-ratio and --objective cpm on a supplied graph, omitting --resolution");
        double threshold = number(o,"split-ratio",20);
        double beta = number(o,"beta",0.01);
        int iterations = integer(o,"iterations",2,-1,1000);
        if (threshold <= 0 || beta <= 0 || iterations == 0)
            throw new IOException("Use positive beta and split ratio. Set iterations to 1 through 1000 or -1 for stability");
        long seed = Long.parseLong(o.getOrDefault("seed","1"));
        Random rng = new Random(seed);
        String[] grid = sweep ? required(o,"resolution-sweep").split(",",-1)
                : new String[]{o.getOrDefault("resolution","1")};
        double[] resolutions = new double[grid.length];
        for (int i = 0; i < grid.length; i++) {
            double value = AnalysisFileSupport.number(grid[i],"resolution");
            if (value <= 0 || i > 0 && value <= resolutions[i-1])
                throw new IOException("Supply positive, strictly increasing resolution values");
            resolutions[i] = value;
        }

        if (sweep) warnings.add("WARNING. Stochastic optimization can change the first qualifying resolution. "
                + "Inspect sweep.tsv and compare seeds. For a leidenalg replay use the Python engine.");
        LeidenInput input = LeidenInput.read(o,manifest,warnings);
        int n = input.ids().size();
        manifest.put("engine","native Java weighted undirected Leiden");
        manifest.put("objective",name);
        manifest.put("seed",seed);
        manifest.put("beta",beta);
        manifest.put("iterations_requested",iterations);
        manifest.put("nodes",n);
        manifest.put("edges",input.edges().length);
        boolean[] used = new boolean[n];
        try (var edges = output(dir,"graph.tsv","source","target","weight")) {
            for (var e : input.edges()) {
                used[e.from()] = used[e.to()] = true;
                edges.printRecord(input.ids().get(e.from()),input.ids().get(e.to()),e.weight());
            }
        }
        int isolates = 0;
        for (boolean present : used) if (!present) isolates++;
        manifest.put("isolates",isolates);
        if (isolates > 0) warnings.add("WARNING. " + isolates + " isolated nodes remain singleton communities. "
                + "Check the supplied roster and edge coverage before interpreting the split.");

        int[] previous = null;
        // Sweep tables are diagnostics. Keep them in the transaction even if no split qualifies.
        Path diagnostics = dir.getParent();
        try (var trace = sweep ? output(diagnostics,"sweep.tsv","resolution","n_clusters","size_0","size_1","ratio","qualified") : null;
             var members = sweep ? output(diagnostics,"sweep-memberships.tsv","resolution","obs_id","cluster") : null;
             var quality = output(sweep ? diagnostics : dir,"quality.tsv","resolution","objective","quality",
                     "normalized_quality","n_clusters","iterations")) {
            for (double gamma : resolutions) {
                var fit = Leiden.fit(n,input.edges(),objective,gamma,iterations,beta,rng,previous);
                int[] sizes = fit.sizes();
                previous = fit.membership();
                quality.printRecord(gamma,name,fit.quality(),fit.normalizedQuality(),sizes.length,fit.iterations());
                if (sweep) {
                    int second = sizes.length > 1 ? sizes[1] : 0;
                    double ratio = second == 0 ? Double.POSITIVE_INFINITY : sizes[0]/(double)second;
                    boolean qualified = ratio < threshold;
                    trace.printRecord(gamma,sizes.length,sizes[0],second,second == 0 ? "" : ratio,qualified ? 1 : 0);
                    for (int i = 0; i < n; i++) members.printRecord(gamma,input.ids().get(i),previous[i]);
                    if (!qualified) continue;
                }
                manifest.put("selected_resolution",gamma);
                manifest.put("n_clusters",sizes.length);
                manifest.put("levels",fit.levels());
                manifest.put("last_pass_unchanged",fit.stable());
                if (!fit.stable()) warnings.add("WARNING. The last pass changed membership. "
                        + "Check sensitivity across seeds and repeat with --iterations -1 to test stability.");
                try (var results = output(dir,"results.tsv","obs_id","cluster")) {
                    for (int i = 0; i < n; i++) results.printRecord(input.ids().get(i),previous[i]);
                }
                return;
            }
        }
        throw new IOException("No split met the strict size-ratio cutoff. Inspect sweep.tsv and sweep-memberships.tsv. "
                + "Report no qualifying split or retry a justified grid in a new directory");
    }
}
