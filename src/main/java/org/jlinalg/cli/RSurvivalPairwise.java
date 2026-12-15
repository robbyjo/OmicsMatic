/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;
import jdistlib.ChiSquare;
import org.jlinalg.enrichment.FumaCelltypeAnalysis;

/** Pairwise survival comparisons as performed by survminer 0.4.9 in R018. */
final class RSurvivalPairwise {
    static final Set<String> OPTIONS = Set.of("input", "time", "event", "group", "rho", "adjust", "out");
    static final String HELP = """
            r-survival pairwise-logrank --input TSV[.gz] --time COLUMN --event COLUMN --group COLUMN --out NEW
              Refit the two-group log-rank test for each observed pair. Code event as 1 and censoring as 0.
              --rho 0 (log-rank) or 1 (Peto-Peto); default 0.
              --adjust BH (default), BY, fdr, holm, hochberg, hommel, bonferroni or none.
              pairs.tsv gives group sizes, event counts, chi-square, raw P and adjusted P.
            """;
    private RSurvivalPairwise() {}

    private record Comparison(String first, String second, int firstN, int secondN,
                              long firstEvents, long secondEvents, double statistic, double p) {}

    private static FumaCelltypeAnalysis.Correction correction(String name) throws IOException {
        return switch (name) {
            case "BH", "fdr" -> FumaCelltypeAnalysis.Correction.BH;
            case "BY" -> FumaCelltypeAnalysis.Correction.BY;
            case "holm" -> FumaCelltypeAnalysis.Correction.HOLM;
            case "hochberg" -> FumaCelltypeAnalysis.Correction.HOCHBERG;
            case "hommel" -> FumaCelltypeAnalysis.Correction.HOMMEL;
            case "bonferroni" -> FumaCelltypeAnalysis.Correction.BONFERRONI;
            case "none" -> FumaCelltypeAnalysis.Correction.NONE;
            default -> throw new IOException("Unknown P adjustment " + name + ". See r-survival --help");
        };
    }

    static void run(Map<String,String> options, Path out, Map<String,Object> manifest,
                    List<String> warnings) throws IOException {
        if (!options.containsKey("group")) throw new IOException("Supply a grouping column with --group");
        double rho = AnalysisFileSupport.number(options.getOrDefault("rho","0"), "rho");
        if (rho != 0 && rho != 1) throw new IOException("Use --rho 0 or 1 for source-supported pairwise comparisons");
        String adjustment = options.getOrDefault("adjust","BH");
        var method = correction(adjustment);
        var input = AnalysisFileSupport.input(options,"input");
        var subjects = RSurvivalNative.readSubjects(options,warnings);
        var groups = new TreeMap<String,List<RSurvivalNative.Subject>>();
        for (var row : subjects) groups.computeIfAbsent(row.group(), key -> new ArrayList<>()).add(row);
        var labels = new ArrayList<>(groups.keySet());
        if (labels.size() < 2) throw new IOException("At least two observed groups with survival records are required");

        var comparisons = new ArrayList<Comparison>();
        for (int i=0; i<labels.size()-1; i++) {
            var left = groups.get(labels.get(i));
            long leftEvents = left.stream().filter(RSurvivalNative.Subject::event).count();
            for (int j=i+1; j<labels.size(); j++) {
                var right = groups.get(labels.get(j));
                var pair = new ArrayList<RSurvivalNative.Subject>(left.size()+right.size());
                pair.addAll(left);
                pair.addAll(right);
                var fit = RSurvivalNative.logrank(pair,rho);
                // The wrapper uses the number of observed groups to select the chi-square tail.
                double p = ChiSquare.cumulative(fit.chisq(),fit.groups().size()-1,false,false);
                long rightEvents = right.stream().filter(RSurvivalNative.Subject::event).count();
                comparisons.add(new Comparison(labels.get(i),labels.get(j),left.size(),right.size(),
                        leftEvents,rightEvents,fit.chisq(),p));
            }
        }
        double[] raw = comparisons.stream().mapToDouble(Comparison::p).toArray();
        var limits = new FumaCelltypeAnalysis.Limits(1_000_000,1,Long.MAX_VALUE);
        double[] adjusted = FumaCelltypeAnalysis.adjust(raw,method,limits,() -> {});
        try (var table = VariantScoreAnalysis.output(out,"pairs.tsv","group_1","group_2","n_1","n_2",
                "events_1","events_2","chisq","df","p_value","adjusted_p")) {
            for (int i=0; i<comparisons.size(); i++) {
                var pair = comparisons.get(i);
                table.printRecord(pair.first(),pair.second(),pair.firstN(),pair.secondN(),pair.firstEvents(),
                        pair.secondEvents(),pair.statistic(),1,pair.p(),adjusted[i]);
            }
        }
        manifest.put("input_sha256",input.sha256());
        manifest.put("observed_groups",labels.size());
        manifest.put("comparisons",comparisons.size());
        manifest.put("adjust_method",adjustment);
        manifest.put("rho",rho);
        input.check();
    }
}
