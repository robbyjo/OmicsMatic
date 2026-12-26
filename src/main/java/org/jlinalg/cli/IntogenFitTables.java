/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.NoSuchFileException;
import java.nio.file.Path;
import java.util.*;

/** IntOGen v2023 parser.py, qc/parser.py and qc/deviations.py, before method rejection. */
final class IntogenFitTables {
    private static final List<String> METHODS = IntogenTables.METHODS;
    // The workflow passes files in this order. Its matrices use the separate intogen_qc.cfg order.
    private static final List<String> WORKFLOW = List.of("oncodrivefml", "oncodriveclustl", "dndscv",
            "smregions", "cbase", "mutpanning", "hotmaps");
    private static final Map<String,List<String>> COLUMNS = Map.of(
            "oncodriveclustl", List.of("SYMBOL", "P_ANALYTICAL", "Q_ANALYTICAL"),
            "dndscv", List.of("gene_name", "pallsubs_cv", "qallsubs_cv"),
            "oncodrivefml", List.of("SYMBOL", "P_VALUE", "Q_VALUE"),
            "hotmaps", List.of("GENE", "Min p-value", "q-value"),
            "smregions", List.of("HUGO_SYMBOL", "P_VALUE", "Q_VALUE"),
            "cbase", List.of("gene", "p_pos", "q_pos"),
            "mutpanning", List.of("Name", "Significance", "FDR"));
    private static final int QC_DEPTH = 40;
    private static final Set<String> MISSING_SYMBOLS = Set.of("NA", "NaN", "nan", "N/A", "<NA>", "NULL",
            "null", "n/a", "None", "-NaN", "-nan", "#N/A", "#N/A N/A", "#NA", "-1.#IND", "-1.#QNAN",
            "1.#IND", "1.#QNAN");
    private record Observation(String gene, double p, double q) {}

    final Map<String,Map<String,Integer>> ballots = new LinkedHashMap<>();
    final double[] absolute = new double[METHODS.size()], relative = new double[METHODS.size()];
    final int[] rows = new int[METHODS.size()], finite = new int[METHODS.size()];

    private IntogenFitTables() {}

    static IntogenFitTables read(Map<String,String> options, Path out, Set<String> cgc,
                                 int top, List<String> warnings) throws IOException {
        if (top <= 0) throw new IOException("Supply a positive --top");
        var files = new LinkedHashMap<String,Path>();
        for (String method : WORKFLOW) {
            if (options.getOrDefault(method, "").isBlank())
                throw new NoSuchFileException("Supply --" + method + " with the original method table");
            files.put(method, IntogenCli.file(options, method));
        }
        var fit = new IntogenFitTables();
        var values = new LinkedHashMap<String,Observation[]>();
        for (var entry : files.entrySet())
            fit.accept(entry.getKey(), entry.getValue(), cgc, top, values, warnings);
        fit.write(out, values);
        return fit;
    }

    private void accept(String method, Path file, Set<String> cgc, int top,
                        Map<String,Observation[]> values, List<String> warnings) throws IOException {
        int m = METHODS.indexOf(method);
        var columns = COLUMNS.get(method);
        var qc = new ArrayList<Observation>();
        var triples = new LinkedHashSet<Observation>();
        int repeated = 0, missingQ = 0;
        try (var table = IntogenTables.open(file, columns)) {
            for (var row : table) {
                rows[m]++;
                if (!row.isConsistent())
                    throw new IOException(method + " row " + rows[m] + " has a different width from its header");
                String gene = row.get(columns.get(0));
                if (gene.isBlank() || MISSING_SYMBOLS.contains(gene))
                    throw new IOException(method + " row " + rows[m] + " requires an unambiguous gene symbol");
                double p = IntogenTables.numeric(row.get(columns.get(1)));
                double q = IntogenTables.numeric(row.get(columns.get(2)));
                if ((Double.isFinite(p) && (p < 0 || p > 1)) || q < 0 || (Double.isFinite(q) && q > 1))
                    throw new IOException(method + " row " + rows[m] + " has an invalid probability. Check P and Q values");
                // Equality and ordering of numeric zeros follow pandas, including in drop_duplicates.
                var hit = new Observation(gene, p == 0 ? 0 : p, q == 0 ? 0 : q);
                if (Double.isFinite(p)) qc.add(hit);
                if (!Double.isFinite(q)) missingQ++;
                if (q < 1) triples.add(hit);
                var matrix = values.computeIfAbsent(gene, ignored -> new Observation[METHODS.size()]);
                // Strict comparison deliberately keeps the first P on ties, even when that first P is NaN.
                if (matrix[m] != null) repeated++;
                if (matrix[m] == null || matrix[m].p > p) matrix[m] = hit;
            }
        }
        finite[m] = qc.size();
        if (rows[m] == 0)
            warnings.add(method + " has a header only. No votes and zero quality areas.");
        if (repeated > 0)
            warnings.add(method + " has " + repeated + " repeated gene rows. QC counts every finite P. "
                    + "Ballots rank distinct triples. The matrix changes only for a strictly smaller P.");
        if (rows[m] != finite[m] || missingQ != 0)
            warnings.add(method + " has " + (rows[m] - finite[m]) + " nonfinite P and " + missingQ
                    + " nonfinite Q values. QC uses finite P only. Ballot eligibility uses Q < 1 independently.");
        areas(method, m, qc, cgc);
        ballots.put(method, nominate(method, new ArrayList<>(triples), top));
    }

    private static Map<String,Integer> nominate(String method, List<Observation> ranked, int top) throws IOException {
        ranked.sort(Comparator.comparingDouble(Observation::q));
        if (ranked.size() > top && ranked.get(top - 1).q == ranked.get(top).q) {
            var boundary = ranked.get(top);
            for (var hit : ranked)
                if (hit.q == boundary.q && !hit.gene.equals(boundary.gene))
                    throw new IOException(method + " has a Q tie across the strict top " + top
                            + " cutoff. Verify the original parser order or supply author-resolved results");
        }
        var votes = new LinkedHashMap<String,Integer>();
        int rank = 0;
        for (int i = 0; i < Math.min(top, ranked.size()); i++) {
            var hit = ranked.get(i);
            if (i == 0 || hit.q > ranked.get(i - 1).q) rank++;
            // The original takes the first N triples, then keeps the last rank for each symbol.
            votes.put(hit.gene, rank);
        }
        return votes;
    }

    private void areas(String method, int m, List<Observation> qc, Set<String> cgc) throws IOException {
        qc.sort(Comparator.comparingDouble(Observation::p));
        int n = Math.min(QC_DEPTH, qc.size());
        int positive = 0;
        double area = 0, maximum = 0;
        for (int i = 0; i < n; i++) {
            var hit = qc.get(i);
            boolean member = cgc.contains(hit.gene);
            // Include the portion beyond row 40 when a tied block straddles that boundary.
            if (i == 0 || hit.p != qc.get(i - 1).p) {
                for (int j = i + 1; j < qc.size() && qc.get(j).p == hit.p; j++)
                    if (cgc.contains(qc.get(j).gene) != member)
                        throw new IOException(method + " has a P tie with mixed CGC membership affecting QC at row "
                                + (i + 1) + ". Supply full-precision results or run the original parser and optimizer");
            }
            if (member) positive++;
            double weight = weight(i);
            area += (positive / (double)(i + 1)) * weight;
            maximum += weight;
        }
        absolute[m] = area;
        // get_maximum_area(len(ranking)) sums positions 0 through n, inclusive.
        relative[m] = area / (maximum + weight(n));
    }

    private static double weight(int i) {
        return 1.0 / (Math.log(i + 2.0) / Math.log(2.0));
    }

    private static String number(double x) {
        if (Double.isNaN(x)) return "nan";
        if (Double.isInfinite(x)) return x > 0 ? "inf" : "-inf";
        return Double.toString(x);
    }

    private void write(Path out, Map<String,Observation[]> values) throws IOException {
        try (var writer = Files.newBufferedWriter(out.resolve("ballots.tsv"))) {
            writer.write("METHOD\tSYMBOL\tRANK\n");
            for (var entry : ballots.entrySet())
                for (var vote : entry.getValue().entrySet())
                    FollowupSupport.row(writer, new String[]{entry.getKey(), vote.getKey(), vote.getValue().toString()});
        }
        try (var writer = Files.newBufferedWriter(out.resolve("pvalues.tsv"))) {
            var fields = new String[1 + 2 * METHODS.size()];
            fields[0] = "SYMBOL";
            for (int i = 0; i < METHODS.size(); i++) {
                fields[1 + i] = "PVALUE_" + METHODS.get(i);
                fields[1 + METHODS.size() + i] = "QVALUE_" + METHODS.get(i);
            }
            FollowupSupport.row(writer, fields);
            for (var entry : values.entrySet()) {
                fields[0] = entry.getKey();
                for (int i = 0; i < METHODS.size(); i++) {
                    Observation hit = entry.getValue()[i];
                    fields[1 + i] = hit == null ? "" : number(hit.p);
                    fields[1 + METHODS.size() + i] = hit == null ? "" : number(hit.q);
                }
                FollowupSupport.row(writer, fields);
            }
        }
    }
}
