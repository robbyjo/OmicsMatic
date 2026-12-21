/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Path;
import java.util.*;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** Mean-rank tests on a declared gene universe, with explicit correction families. */
final class LimmaGeneSetCli {
    private LimmaGeneSetCli() {}

    static final String HELP = """
            limma-tools gene-set --statistics TSV --gene-sets TSV --out NEW
              --statistics starts with feature_id then one or more named numeric columns.
              --gene-sets has set_id and feature_id. Supply literal, unique member pairs.
              [--method rank|simulation|correlated] [--type auto|t|f]
              [--alternative mixed|up|down|either] [--family set|column|all|none]
              Rank is limma geneSetTest / wilcoxGST. Default mixed uses absolute scores.
              Select a family for BH. Default none leaves adjusted values unavailable.
              Simulation requires --seed INT and accepts --nsim N (default 9999).
              Correlated requires --correlation R --df POSITIVE|Inf for the rank helper.
              Check results.tsv and WARNINGS.md. SKIP3 missing input. FAIL2 fix data or options.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 1 || Arrays.asList(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        try {
            String[] flags = Arrays.stream(args, 1, args.length)
                    .filter(s -> !s.equals("--no-log") && !s.equals("--no-config")).toArray(String[]::new);
            var opts = FollowupSupport.options(flags, Set.of("statistics", "gene-sets", "out",
                    "method", "type", "alternative", "family", "seed", "nsim", "correlation", "df"));
            return VariantScoreAnalysis.execute("limma-tools", "gene-set", opts, out, err,
                    (dir, meta, warnings) -> analyse(opts, dir, meta, warnings));
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See limma-tools gene-set --help.");
            return 2;
        }
    }

    private record Row(String label, String set, String type, String alternative,
                       int selected, int other, LimmaRanks.Result result) {}

    private static void analyse(Map<String,String> opts, Path dir, Map<String,Object> meta,
                                List<String> warnings) throws IOException {
        String method = opts.getOrDefault("method", "rank");
        String type = opts.getOrDefault("type", "auto");
        String alt = opts.getOrDefault("alternative", "mixed");
        String family = opts.getOrDefault("family", "none");
        if (!Set.of("rank","simulation","correlated").contains(method))
            throw new IOException("Choose rank, simulation or correlated");
        if (!Set.of("set","column","all","none").contains(family))
            throw new IOException("Choose set, column, all or none for --family");
        meta.put("method", method);
        meta.put("type_requested", type);
        meta.put("alternative_requested", alt);
        meta.put("bh_family", family);
        double rho = 0, df = Double.POSITIVE_INFINITY;
        if (method.equals("correlated")) {
            rho = number(FollowupSupport.required(opts,"correlation"), "correlation");
            String degrees = FollowupSupport.required(opts,"df");
            if (!degrees.equals("Inf")) df = number(degrees, "degrees of freedom");
            if (Math.abs(rho) > 1 || df <= 0) throw new IOException("Check --correlation and --df");
            meta.put("correlation", rho);
            meta.put("df", degrees);
            warnings.add("Used rankSumTestWithCorrelation after the requested score transformation. "
                    + "Check the assumed correlation and degrees of freedom for every set.");
        } else if (opts.containsKey("correlation") || opts.containsKey("df")) {
            throw new IOException("Use --method correlated for explicit --correlation and --df");
        }
        LimmaSampling sampler = null;
        int nsim = 0;
        if (method.equals("simulation")) {
            int seed = Integer.parseInt(FollowupSupport.required(opts, "seed"));
            if (seed == Integer.MIN_VALUE) throw new IOException("Choose an R seed other than NA_integer_");
            nsim = positive(opts.getOrDefault("nsim", "9999"), "nsim");
            sampler = new LimmaSampling(seed);
            meta.put("seed", seed);
            meta.put("simulations", nsim);
            warnings.add("Monte Carlo estimates depend on draw count, seed, column and membership order. "
                    + "Check precision near tied means and increase --nsim if needed.");
        } else if (opts.containsKey("seed") || opts.containsKey("nsim")) {
            throw new IOException("Use --method simulation with --seed and optional --nsim");
        }

        var stats = input(opts,"statistics");
        var members = input(opts,"gene-sets");
        var panel = LimmaGeneSets.read(stats, members);
        var rows = new ArrayList<Row>();
        for (int j = 0; j < panel.labels().size(); j++) {
            String label = panel.labels().get(j);
            var x = panel.columns()[j];
            var kernel = new LimmaRanks(x, alt, type);
            double[] transformed = sampler == null ? null : kernel.transformed();
            for (var set : panel.sets().entrySet()) {
                var indices = set.getValue();
                var result = kernel.test(indices, rho, df);
                if (sampler != null) {
                    double p = sampler.test(transformed, indices, kernel.alternative().equals("either"), nsim);
                    String status = indices.length == x.length ? "FULL"
                            : result.status().startsWith("CONSTANT") ? "CONSTANT" : "OK";
                    double na = Double.NaN;
                    result = new LimmaRanks.Result(na, na, na, na, na, p, Math.log(p), status);
                }
                rows.add(new Row(label,set.getKey(),kernel.type(),kernel.alternative(),
                        indices.length,x.length-indices.length,result));
            }
        }
        double[] adjusted = adjust(rows, family);
        var statuses = new TreeMap<String,Integer>();
        try (var table = output(dir,"results.tsv","statistic_id","set_id","type","alternative",
                "n_selected","n_background","mean_rank","U","variance","less","greater",
                "p_value","log_p","bh","status")) {
            for (int i = 0; i < rows.size(); i++) {
                var r = rows.get(i);
                var t = r.result();
                statuses.merge(t.status(),1,Integer::sum);
                table.printRecord(r.label(), r.set(), r.type(), r.alternative(), r.selected(), r.other(),
                        write(t.meanRank()), write(t.u()), write(t.variance()), write(t.less()), write(t.greater()),
                        write(t.p()), write(t.logP()), write(adjusted[i]), t.status());
            }
        }
        stats.check();
        members.check();
        meta.put("statistics_sha256", stats.sha256());
        meta.put("gene_sets_sha256", members.sha256());
        meta.put("features", panel.columns()[0].length);
        meta.put("statistics_count", panel.columns().length);
        meta.put("sets", panel.sets().size());
        meta.put("status_counts", statuses);
        warnings.add("Review the feature universe, score direction and dependence before interpreting enrichment. "
                + "BH family is " + family + ". " + (family.equals("none")
                ? "No adjustment. Choose --family set, column or all before comparing multiple hypotheses."
                : "Check that each family covers the intended hypotheses."));
        if (statuses.keySet().stream().anyMatch(s -> s.contains("P_ABOVE_ONE")))
            warnings.add("P_ABOVE_ONE preserves limma's doubled tail above 1. Review the unmodified value "
                    + "and the BH family. Do not use it as a valid probability.");
        if (statuses.containsKey("UNDERFLOW"))
            warnings.add("UNDERFLOW means p_value rounded to zero. Use natural log_p for tail comparisons.");
        if (statuses.keySet().stream().anyMatch(s -> !Set.of("OK","P_ABOVE_ONE","UNDERFLOW").contains(s)))
            warnings.add("Check flagged rows for an empty complement, constant scores or invalid variance. "
                    + "Correct the panel or assumptions before use. NA has no numerical interpretation.");
    }

    private static String write(double x) {
        return Double.isNaN(x) ? "NA" : Double.toString(x);
    }

    /** R p.adjust(method="BH"). Preserve the original p column even when the doubled tail exceeds one. */
    private static double[] adjust(List<Row> rows, String family) {
        var groups = new LinkedHashMap<String,List<Integer>>();
        double[] result = new double[rows.size()];
        Arrays.fill(result, Double.NaN);
        if (family.equals("none")) return result;
        for (int i = 0; i < rows.size(); i++) {
            var row = rows.get(i);
            String name = switch (family) {
                case "column" -> row.label();
                case "set" -> row.set();
                default -> "all";
            };
            if (Double.isFinite(row.result().p()))
                groups.computeIfAbsent(name,k -> new ArrayList<>()).add(i);
        }
        for (var indices : groups.values()) {
            indices.sort(Comparator.comparingDouble(i -> rows.get(i).result().p()));
            int n = indices.size();
            double q = n == 1 ? Double.POSITIVE_INFINITY : 1;
            for (int j = n - 1; j >= 0; j--) {
                int index = indices.get(j);
                q = Math.min(q, ((double)n / (j+1)) * rows.get(index).result().p());
                result[index] = q;
            }
        }
        return result;
    }
}
