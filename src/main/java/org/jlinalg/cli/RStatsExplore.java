/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.*;
import java.util.*;

/** Runs fixed R stats calls on declared columns without evaluating user-supplied R code. */
final class RStatsExplore {
    private RStatsExplore() {}
    private static final Set<String> COMMON = Set.of("input","rscript","expected-version","timeout","out");
    private static final Map<String,Set<String>> OPERATIONS = Map.of(
            "cor-original", Set.of("x","y","method","alternative","exact","confidence"),
            "compare-original", Set.of("x","y","method","alternative","paired","exact","correct","confidence","mu"),
            "matrix-original", Set.of("columns","id-column","method","center","scale","clusters","seed",
                    "starts","factors","rotation","data-kind","observations","cor-method","use","linkage","distance"),
            "poly-original", Set.of("x","degree","at"),
            "spline-original", Set.of("x","y","at"),
            "growth-original", Set.of("x","y","gain-start","midpoint-start"));
    static final String HELP = """
            r-stats cor-original --input TABLE --x A --y B [--method pearson|spearman|kendall] --out NEW
            r-stats compare-original --input TABLE --x A --y B --method welch|pooled|wilcoxon --out NEW
              Use --method one-sample-t without --y for a single mean and confidence interval.
              For comparisons, --mu sets the null value (default 0).
              Optional: --alternative two.sided|less|greater --paired true|false (comparison only),
              --exact auto|true|false for rank tests, --correct true|false for Wilcoxon, --confidence 0.95.
            r-stats matrix-original --input TABLE --id-column ID --columns A,B --method pca|euclidean|kmeans|factor|correlation|hclust --out NEW
              PCA: --center true|false --scale true|false. K-means: --clusters K --seed SEED [--starts N].
              Hierarchical clustering: --linkage complete|average|ward.D2 and other stats::hclust linkages.
              Use --data-kind dissimilarity to supply an existing named, symmetric distance matrix.
              Factor analysis: --factors K [--rotation varimax|promax|none]. Covariance matrices require
              --data-kind covariance --observations N, with identifiers matching the column order.
            r-stats poly-original --input TABLE --x X --degree K [--at NEW_X] --out NEW
            r-stats spline-original --input TABLE --x KNOT --y VALUE --at COLUMN --out NEW
              Evaluate the monoH.FC interpolation at supplied positions. Use NA for unused cells.
            r-stats growth-original --input TABLE --x SCORE --y PERCENT --out NEW
              Fit the P004 logistic replication curve to one bin, using the supplied observations and anchors.
              Default starting gain is 0.1. The starting midpoint is 100 minus the mean observed percentage.
            The original operations accept --rscript PATH, --expected-version VERSION and --timeout SECONDS.
            """;

    static Set<String> options(String op) {
        var specific = OPERATIONS.get(op);
        if (specific == null) return null;
        var allowed = new HashSet<>(COMMON);
        allowed.addAll(specific);
        return allowed;
    }

    static void run(String op, Map<String,String> opts, Path out, Map<String,Object> manifest,
                    List<String> warnings) throws Exception {
        var input = AnalysisFileSupport.input(opts,"input");
        Path script = out.resolve("stats-worker.R");
        try {
            try (var source = RStatsExplore.class.getResourceAsStream("/org/jlinalg/rstats/explore.R")) {
                if (source == null) throw new IOException("Restore the complete JAR containing the R stats worker");
                Files.copy(source, script);
            }
            String exe = FollowupSupport.executable(opts.getOrDefault("rscript","Rscript"));
            var cmd = new ArrayList<>(List.of(exe,"--vanilla",script.toAbsolutePath().toString(),
                    op,input.path().toAbsolutePath().toString(),out.toAbsolutePath().toString()));
            for (var entry : new TreeMap<>(opts).entrySet()) {
                if (Set.of("out","input","rscript","timeout").contains(entry.getKey())) continue;
                cmd.add(entry.getKey());
                cmd.add(entry.getValue());
            }
            Path log = out.resolve("original.log");
            int rc = AnalysisFileSupport.process(cmd, log, out, FollowupSupport.integer(opts,"timeout",3600,1,604800));
            if (rc == 3) throw new VariantScoreAnalysis.Unavailable(AnalysisFileSupport.diagnostic(log));
            if (rc != 0) throw new IOException("R stats failed. " + AnalysisFileSupport.diagnostic(log));
            input.check();
            Path receipt = out.resolve("stats-version.txt");
            if (!Files.isRegularFile(receipt) || !Files.isRegularFile(out.resolve("results.tsv")))
                throw new IOException("Incomplete R stats output");
            manifest.put("stats_version",Files.readString(receipt).strip());
            manifest.put("input_sha256",input.sha256());
            Path notes = out.resolve("upstream-warnings.txt");
            if (Files.isRegularFile(notes)) warnings.addAll(Files.readAllLines(notes));
        } finally {
            Files.deleteIfExists(script);
        }
    }
}
