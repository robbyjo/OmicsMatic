/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;

/** R045's post-test intersection of independently adjusted, same-direction differential expression results. */
final class MastConcordance {
    static final Set<String> OPTIONS = Set.of("mast", "wilcoxon", "contrast", "out", "cell-types",
            "gene-column", "cell-type-column", "mast-effect", "mast-adjusted-p", "wilcoxon-effect", "wilcoxon-adjusted-p");
    static final String HELP = """
            mast concordance --mast TABLE3.tsv[.gz] --wilcoxon TABLE4.tsv[.gz] --contrast PTSD|MDD --out NEW
              Joins distinct Geneid,Celltype pairs. Both adjusted P values must be <0.01, and both log2
              fold changes must have the same sign and absolute value >log2(1.2). Use the same contrast
              orientation in both tables. Missing tests are reported. R045's seven canonical types:
              --cell-types EXN,IN,AST,OPC,OLG,MG,END (default: every supplied type).
              Defaults read the released <contrast> MAST log2FC/FDR and <contrast> Wilcox log2FC/FDR.
              Map other columns with --gene-column, --cell-type-column, --mast-effect, --mast-adjusted-p,
              --wilcoxon-effect, --wilcoxon-adjusted-p. Writes tests.tsv, concordant.tsv, summary.tsv.
            """;
    private static final double LOG2_FC_LIMIT = Math.log(1.2) / Math.log(2);
    private static final String[] RESULT_FIELDS = {"cell_type", "gene", "mast_log2fc", "mast_adjusted_p",
            "mast_decision", "wilcoxon_log2fc", "wilcoxon_adjusted_p", "wilcoxon_decision", "concordance"};
    private static final String[] SUMMARY_FIELDS = {"scope", "cell_type", "gene_cell_pairs", "mast_assessed",
            "wilcoxon_assessed", "both_assessed", "mast_significant_pairs", "mast_significant_genes",
            "wilcoxon_significant_pairs", "wilcoxon_significant_genes", "opposite_significant_pairs",
            "concordant_pairs", "concordant_genes", "concordant_up", "concordant_down"};

    private MastConcordance() {}

    private record Key(String cell, String gene) {}
    private record Test(double effect, double adjustedP) {
        boolean assessed() { return Double.isFinite(effect) && Double.isFinite(adjustedP); }
        boolean passes() { return assessed() && adjustedP < 0.01 && Math.abs(effect) > LOG2_FC_LIMIT; }
    }
    private static class Pair { Test mast, wilcoxon; }
    private static class Summary {
        int pairs, mastAssessed, wilcoxonAssessed, both, mastSignificant, wilcoxonSignificant, opposite, up, down;
        final Set<String> mastGenes = new HashSet<>(), wilcoxonGenes = new HashSet<>(), concordantGenes = new HashSet<>();

        void add(String gene, Pair pair, String decision) {
            pairs++;
            boolean mastComplete = pair.mast != null && pair.mast.assessed(), wilcoxonComplete = pair.wilcoxon != null && pair.wilcoxon.assessed();
            if (mastComplete) mastAssessed++;
            if (wilcoxonComplete) wilcoxonAssessed++;
            if (mastComplete && wilcoxonComplete) both++;
            if (mastComplete && pair.mast.passes()) { mastSignificant++; mastGenes.add(gene); }
            if (wilcoxonComplete && pair.wilcoxon.passes()) { wilcoxonSignificant++; wilcoxonGenes.add(gene); }
            if (decision.equals("CONCORDANT_UP")) { up++; concordantGenes.add(gene); }
            if (decision.equals("CONCORDANT_DOWN")) { down++; concordantGenes.add(gene); }
            if (decision.equals("OPPOSITE_SIGNIFICANT")) opposite++;
        }

        void write(VariantScoreAnalysis.TableWriter out, String scope, String cell) throws IOException {
            out.printRecord(scope, cell, pairs, mastAssessed, wilcoxonAssessed, both, mastSignificant, mastGenes.size(), wilcoxonSignificant, wilcoxonGenes.size(),
                    opposite, up + down, concordantGenes.size(), up, down);
        }
    }

    static void run(Map<String,String> options, Path out, Map<String,Object> manifest, List<String> warnings) throws IOException {
        String contrast = FollowupSupport.required(options, "contrast");
        var mast = PhmTables.input(options, "mast");
        var wilcoxon = PhmTables.input(options, "wilcoxon");
        Set<String> wanted = new LinkedHashSet<>();
        if (options.containsKey("cell-types")) {
            for (String value : options.get("cell-types").split(",", -1)) {
                if (value.isBlank() || !wanted.add(value)) throw new IOException("Choose distinct, nonempty --cell-types.");
            }
        }
        var pairs = new LinkedHashMap<Key,Pair>();
        read(mast.path(), contrast, true, options, wanted, pairs);
        read(wilcoxon.path(), contrast, false, options, wanted, pairs);
        if (pairs.isEmpty()) throw new IOException("Neither result table has rows for the requested cell types.");
        var byCell = new TreeMap<String,Summary>();
        var overall = new Summary();
        try (var tests = VariantScoreAnalysis.output(out, "tests.tsv", RESULT_FIELDS);
             var selected = VariantScoreAnalysis.output(out, "concordant.tsv", RESULT_FIELDS);
             var summary = VariantScoreAnalysis.output(out, "summary.tsv", SUMMARY_FIELDS)) {
            for (var entry : pairs.entrySet()) {
                Key k = entry.getKey();
                Pair pair = entry.getValue();
                String status = compare(pair);
                Object[] fields = {k.cell(), k.gene(), field(pair.mast, true), field(pair.mast, false), decision(pair.mast),
                        field(pair.wilcoxon, true), field(pair.wilcoxon, false), decision(pair.wilcoxon), status};
                tests.printRecord(fields);
                if (status.startsWith("CONCORDANT_")) selected.printRecord(fields);
                overall.add(k.gene(), pair, status);
                byCell.computeIfAbsent(k.cell(), ignored -> new Summary()).add(k.gene(), pair, status);
            }
            if (!byCell.keySet().containsAll(wanted)) {
                var absent = new TreeSet<>(wanted);
                absent.removeAll(byCell.keySet());
                throw new IOException("Requested cell types absent from both tables: " + absent);
            }
            overall.write(summary, "overall", "");
            for (var e : byCell.entrySet()) e.getValue().write(summary, "cell_type", e.getKey());
        }
        mast.check(); wilcoxon.check();
        manifest.put("mast_sha256", mast.sha256());
        manifest.put("wilcoxon_sha256", wilcoxon.sha256());
        manifest.put("contrast", contrast);
        manifest.put("adjusted_p_strict_upper", 0.01);
        manifest.put("absolute_log2fc_strict_lower", LOG2_FC_LIMIT);
        manifest.put("cell_types", List.copyOf(byCell.keySet()));
        if (overall.pairs > overall.both) warnings.add((overall.pairs - overall.both)
                + " gene/cell-type pairs lack complete results from both methods; see tests.tsv.");
    }

    private static void read(Path path, String contrast, boolean mast, Map<String,String> opts, Set<String> wanted,
                             Map<Key,Pair> pairs) throws IOException {
        String method = mast ? "mast" : "wilcoxon";
        String prefix = contrast + (mast ? " MAST " : " Wilcox ");
        String cell = opts.getOrDefault("cell-type-column", "Celltype"), gene = opts.getOrDefault("gene-column", "Geneid");
        String effect = opts.getOrDefault(method + "-effect", prefix + "log2FC");
        String p = opts.getOrDefault(method + "-adjusted-p", prefix + "FDR");
        if (new HashSet<>(List.of(cell, gene, effect, p)).size() != 4)
            throw new IOException("Use four different columns for " + method + ".");
        try (var table = PhmTables.open(path, cell, gene, effect, p)) {
            for (var row : table) {
                String label = PhmTables.field(row, cell);
                if (!wanted.isEmpty() && !wanted.contains(label)) continue;
                var key = new Key(label, PhmTables.field(row, gene));
                double adj = optional(row.get(p), p);
                if (adj < 0 || adj > 1) throw new IOException("Adjusted P outside [0,1] for " + key);
                var test = new Test(optional(row.get(effect), effect), adj);
                var pair = pairs.computeIfAbsent(key, ignored -> new Pair());
                if ((mast ? pair.mast : pair.wilcoxon) != null) throw new IOException("Duplicate " + method + " key: " + key);
                if (mast) pair.mast = test; else pair.wilcoxon = test;
            }
        }
    }

    private static double optional(String raw, String column) throws IOException {
        String v = raw.strip();
        if (v.isEmpty() || v.equals("NA") || v.equals("NaN")) return Double.NaN;
        return PhmTables.number(v, column);
    }

    private static Object field(Test test, boolean effect) {
        if (test == null) return "NA";
        double v = effect ? test.effect() : test.adjustedP();
        return Double.isNaN(v) ? "NA" : v;
    }

    private static String decision(Test test) {
        if (test == null) return "ABSENT";
        if (!test.assessed()) return "MISSING";
        return test.passes() ? "PASS" : "FAIL";
    }

    private static String compare(Pair pair) {
        if (pair.mast == null || pair.wilcoxon == null || !pair.mast.assessed() || !pair.wilcoxon.assessed())
            return "UNASSESSED";
        if (!pair.mast.passes() || !pair.wilcoxon.passes()) return "BELOW_THRESHOLD";
        if (Math.signum(pair.mast.effect()) != Math.signum(pair.wilcoxon.effect())) return "OPPOSITE_SIGNIFICANT";
        return pair.mast.effect() > 0 ? "CONCORDANT_UP" : "CONCORDANT_DOWN";
    }
}
