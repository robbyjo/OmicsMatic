/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.PeerGridRules.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** One complete association family in memory at a time. No filtering before BH. */
final class PeerGridTests implements AutoCloseable {
    private record Pair(String gene, String variant) {}
    private record Test(int df, double beta, double se, double p, String status) {}
    private final PeerGridCli.Job job;
    private final VariantScoreAnalysis.TableWriter writer;
    private final int[] grid, discoveries;
    private final List<Pair> order = new ArrayList<>();
    private final Set<Pair> distinct = new HashSet<>();
    private final List<Test> rows = new ArrayList<>();
    private final Map<String,Integer> issues = new TreeMap<>();
    private final String adjust, unit;
    private final boolean strict;
    private final double alpha;
    private int group;
    private boolean valid = true;

    PeerGridTests(PeerGridCli.Job job, PeerGridRules profile, int[] grid) throws IOException {
        this.job = job;
        this.grid = grid;
        discoveries = new int[grid.length];
        var opts = job.options();
        this.alpha = switch (profile) {
            case P212 -> 1e-5;
            case MAX, P104 -> number(FollowupSupport.required(opts,"alpha"),"alpha");
            default -> 0.05;
        };
        this.adjust = switch (profile) {
            case P019, P219 -> "bh";
            case P104, P203 -> "reported";
            case MAX -> FollowupSupport.required(opts,"adjust");
            default -> "none";
        };
        this.unit = switch (profile) {
            case P212, P219 -> "genes";
            case MAX, P104 -> FollowupSupport.required(opts,"unit");
            default -> "pairs";
        };
        strict = profile == P203 || profile == P104;
        if (!(alpha > 0 && alpha <= 1) || !Set.of("genes","pairs").contains(unit)
                || (profile == MAX && !Set.of("bh","none").contains(adjust)))
            throw new IOException("Use 0 < alpha <= 1, genes or pairs, and bh or none");
        job.manifest().put("adjustment",adjust);
        job.manifest().put("discovery_unit",unit);
        job.manifest().put("threshold",alpha);
        job.manifest().put("strict_threshold",strict);
        if (adjust.equals("reported")) job.warnings().add("Provide final adjusted values for the complete study family. " +
                "This command does not run permutations, mixed models or upstream adjustment.");
        if (profile == P219 || profile == P019)
            job.warnings().add("BH uses all supplied tests separately at each setting. Confirm the testing unit with the authors.");
        writer = output(job.dir(),"tests.tsv","factors","gene_id","variant_id","df","beta","se","p","adjusted","status");
    }

    void read(Path path) throws IOException {
        try (var table = open(path,"factors","gene_id","variant_id","p")) {
            for (var row : table) {
                String text = AnalysisFileSupport.field(row,"p");
                double p = number(text,"p");
                if (!(p >= 0 && p <= 1) || (p == 0 && new java.math.BigDecimal(text).signum() != 0))
                    throw new IOException("Check P or q values for range and underflow");
                add(integer(AnalysisFileSupport.field(row,"factors")), PeerGridCli.id(AnalysisFileSupport.field(row,"gene_id")),
                        PeerGridCli.id(AnalysisFileSupport.field(row,"variant_id")),0,Double.NaN,Double.NaN,p,"SUPPLIED");
            }
        }
    }

    void add(int k, String gene, String variant, int df, double beta, double se, double p, String status)
            throws IOException {
        if (k != grid[group]) {
            flush();
            group++;
            if (group >= grid.length || k != grid[group])
                throw new IOException("Supply tests sorted by the complete increasing factor grid");
        }
        var pair = new Pair(gene,variant);
        if (group == 0) {
            if (!distinct.add(pair)) throw new IOException("Duplicate gene and variant in one test family");
            order.add(pair);
        } else if (rows.size() >= order.size() || !pair.equals(order.get(rows.size())))
            throw new IOException("Use the same genes and variants in identical order at every factor count");
        if (!status.equals("OK") && !status.equals("SUPPLIED")) issues.merge(status,1,Integer::sum);
        if (!Double.isFinite(p)) valid = false;
        rows.add(new Test(df,beta,se,p,status));
    }

    private static Object field(double value) {
        return Double.isFinite(value) ? value : "NA";
    }

    private void flush() throws IOException {
        int size = rows.size();
        if (size == 0 || size != order.size()) throw new IOException("Incomplete test family");
        double[] adjusted = new double[size];
        for (int i=0; i<size; i++) adjusted[i] = rows.get(i).p();
        if (adjust.equals("bh")) {
            Integer[] sorted = new Integer[size];
            for (int i=0; i<size; i++) sorted[i] = i;
            Arrays.sort(sorted,Comparator.comparingDouble(i -> adjusted[i]));
            double bound = 1;
            for (int j=size-1; j>=0; j--) {
                int i = sorted[j];
                if (!Double.isFinite(adjusted[i])) continue;
                bound = Math.min(bound,adjusted[i]*size/(j+1));
                adjusted[i] = bound;
            }
        }
        var genes = new HashSet<String>();
        for (int i=0; i<size; i++) {
            var pair = order.get(i);
            Test t = rows.get(i);
            if (strict ? adjusted[i]<alpha : adjusted[i]<=alpha) {
                if (unit.equals("pairs") || genes.add(pair.gene())) discoveries[group]++;
            }
            writer.printRecord(grid[group],pair.gene(),pair.variant(),t.df()==0 ? "NA" : t.df(),
                    field(t.beta()),field(t.se()),field(t.p()),field(adjusted[i]),t.status());
        }
        rows.clear();
    }

    int[] finish() throws IOException {
        flush();
        if (group != grid.length-1) throw new IOException("Missing final settings. Restore the complete test grid");
        if (!issues.isEmpty()) job.warnings().add("Review exceptional tests " + issues +
                ". Underflow is recorded as zero. Missing tests withhold selection. Check coverage and collinearity.");
        job.manifest().put("tests_per_count",order.size());
        return discoveries;
    }

    boolean valid() { return valid; }
    public void close() throws IOException { writer.close(); }
}
