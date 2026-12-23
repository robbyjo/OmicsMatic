/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;
import org.jlinalg.enrichment.GseaPlot;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** Draw a single term using the same ranked inputs and reported ES as an existing GSEA result. */
final class GseaPlotCli {
    private GseaPlotCli() {}

    static final String HELP = """
        enrichment-tools gseaplot --ranking FILE --memberships FILE --term ID --out NEW
          (--reported-es NUMBER | --results FILE [--condition NAME])
          [--by all|runningScore|preranked] [--title TEXT] [--exponent 1]
          Use TSV files. Ranking columns gene, statistic must be sorted descending.
          Membership columns are term, gene. Results use ID, enrichmentScore or term, enrichment_score.
          Supply the unnormalized enrichment score. The marker uses the first closest running score.
          See docs/literature/gseaplot.md for examples, study limits and recovery instructions.
        """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        var local = Arrays.stream(args).filter(v -> !v.equals("--no-config") && !v.equals("--no-log"))
                .toArray(String[]::new);
        var opts = FollowupSupport.options(local, Set.of("ranking", "memberships", "term", "reported-es",
                "results", "condition", "by", "title", "exponent", "out"));
        return VariantScoreAnalysis.execute("enrichment-tools", "gseaplot", opts, out, err,
                (dir, meta, warnings) -> plot(opts, dir, meta, warnings));
    }

    private static double reported(Map<String,String> opts, String term, Pin source) throws IOException {
        if (source == null) return number(opts.get("reported-es"), "reported ES");
        String condition = opts.get("condition");
        try (var table = open(source.path())) {
            var names = table.getHeaderNames();
            boolean upstream = names.containsAll(List.of("ID", "enrichmentScore"));
            if (upstream == names.containsAll(List.of("term", "enrichment_score")))
                throw new IOException("Supply exactly one results schema, ID/enrichmentScore or term/enrichment_score");
            if (condition != null && (!names.contains("condition") || condition.isBlank()))
                throw new IOException("--condition requires a condition column and a nonblank value");
            Double found = null;
            for (var row : table) {
                if (!term.equals(field(row, upstream ? "ID" : "term"))) continue;
                if (condition != null && !condition.equals(field(row, "condition"))) continue;
                if (found != null) throw new IOException("Ambiguous result. Select a unique term and condition");
                found = number(field(row, upstream ? "enrichmentScore" : "enrichment_score"), "reported ES");
            }
            if (found == null) throw new IOException("No result for this term and condition. Check exact identifiers");
            return found;
        }
    }

    private static void plot(Map<String,String> opts, Path dir, Map<String,Object> meta,
                             List<String> warnings) throws Exception {
        String term = FollowupSupport.required(opts, "term");
        String title = opts.getOrDefault("title", term);
        String by = opts.getOrDefault("by", "all");
        if (!Set.of("all", "runningScore", "preranked").contains(by))
            throw new IOException("Choose --by all, runningScore or preranked");
        if (opts.containsKey("reported-es") == opts.containsKey("results"))
            throw new IOException("Supply exactly one of --reported-es and --results");
        if (opts.containsKey("condition") && !opts.containsKey("results"))
            throw new IOException("--condition selects a row of --results");
        double exponent = FollowupSupport.number(opts, "exponent", 1);
        var files = new LinkedHashMap<String,Pin>();
        for (String key : List.of("ranking", "memberships", "results"))
            if (!key.equals("results") || opts.containsKey(key)) files.put(key, input(opts, key));
        files.forEach((key, pin) -> meta.put(key + "_sha256", pin.sha256()));
        double es = reported(opts, term, files.get("results"));
        if (Math.abs(es) > 1 + 1e-12)
            throw new IOException("Use the raw enrichment score in [-1,1]. Check whether you supplied a normalized score");
        List<String> genes = new ArrayList<>();
        List<Double> stats = new ArrayList<>();
        int ties = 0;
        try (var table = open(files.get("ranking").path(), "gene", "statistic")) {
            for (var row : table) {
                genes.add(field(row, "gene"));
                double v = number(field(row, "statistic"), "ranking statistic");
                if (!stats.isEmpty() && stats.get(stats.size() - 1) == v) ties++;
                stats.add(v);
            }
        }
        Set<String> members = new LinkedHashSet<>();
        int repeats = 0;
        try (var table = open(files.get("memberships").path(), "term", "gene")) {
            for (var row : table) {
                String key = field(row, "term"), gene = field(row, "gene");
                if (key.equals(term) && !members.add(gene)) repeats++;
            }
        }
        if (members.isEmpty()) throw new IOException("No matching memberships. Check --term and use the full gene set");
        for (var pin : files.values()) pin.check();
        var result = GseaPlot.calculate(genes, stats.stream().mapToDouble(Double::doubleValue).toArray(),
                members, exponent, es);
        int hits = (int) result.rows().stream().filter(GseaPlot.Row::hit).count();
        int outside = members.size() - hits;
        if (ties > 0) warnings.add("Preserved input order at " + ties + " tied steps. Use the original sorted ranking.");
        if (repeats > 0 || outside > 0)
            warnings.add("Intersection omitted " + outside + " unranked genes and " + repeats
                    + " repeated memberships. Check the annotation and identifiers.");
        if (Math.abs(es - result.score()) > 1e-8)
            warnings.add("Reported ES differs from the computed ES. The marker uses the nearest point to the reported ES."
                    + " Verify the ranking, gene set and exponent before interpretation.");
        meta.put("term", term);
        meta.put("by", by);
        meta.put("title", title);
        meta.put("exponent", exponent);
        meta.put("reported_es", es);
        meta.put("marker_rank", result.markerRank());
        meta.put("computed_es", result.score());
        meta.put("hits", hits);
        meta.put("tied_steps", ties);
        meta.put("duplicate_memberships", repeats);
        meta.put("unranked_memberships", outside);
        if (opts.containsKey("condition")) meta.put("condition", opts.get("condition"));
        String svg = GseaPlot.svg(result, title, by);
        try (var t = output(dir, "curve.tsv", "rank", "gene", "statistic", "hit", "runningScore", "ymin", "ymax")) {
            for (var row : result.rows())
                t.printRecord(row.rank(), row.gene(), row.metric(), row.hit(), row.runningScore(), row.ymin(), row.ymax());
        }
        try (var t = output(dir, "summary.tsv", "term", "ranked", "hits", "computed_es", "reported_es", "marker_rank")) {
            t.printRecord(term, genes.size(), hits, result.score(), es, result.markerRank());
        }
        Files.writeString(dir.resolve("plot.svg"), svg);
    }
}
