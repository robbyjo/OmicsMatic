/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;
import java.util.function.ObjDoubleConsumer;
import java.util.function.ToDoubleFunction;
import org.jlinalg.cli.VariantScoreAnalysis.TableWriter;
import org.jlinalg.meta.MetaAnalysis;
import org.jlinalg.meta.MetaAnalysisOptions;

/** Four-fold SNP intersection, rank combination and fixed-effect pooling in coTWAS. */
final class RStatsNative {
    static final Set<String> OPTIONS = Set.of("input", "out");
    static final String HELP = """
            r-stats pool-folds --input FOLDS.tsv[.gz] --out NEW
              Required: gene,fold,snp,beta,st_err,p_value. Optional: region.
              Supply the complete unpruned association list for each fold (1 to 4), with
              consistent allele orientation. Ranking uses every SNP in each fold before
              intersection. pooled.tsv reports meta_beta, meta_se, meta_p, the product
              of the four input P values and the rank of the four-rank product.
              excluded.tsv lists SNPs absent from one or more folds. NA statistics are
              retained. The result precedes genotype-based LD pruning and adjustment.
            """;
    private static final int FOLDS = 4;
    private record Group(String region, String gene) {}
    private record Fold(double beta, double se, double p) {}
    private static final class Snp {
        final String id;
        final Fold[] folds = new Fold[FOLDS];
        final double[] ranks = new double[FOLDS];
        double rankProduct = 1, pProduct = 1, rank;
        double beta = Double.NaN, se = Double.NaN, p = Double.NaN;
        Snp(String id) { this.id = id; }
    }
    private static final class Gene {
        final Map<String,Snp> snps = new LinkedHashMap<>();
        final List<List<Snp>> folds = List.of(new ArrayList<>(), new ArrayList<>(),
                new ArrayList<>(), new ArrayList<>());
    }
    private RStatsNative() {}

    static void run(Map<String,String> options, Path out, Map<String,Object> manifest, List<String> warnings)
            throws IOException {
        var input = AnalysisFileSupport.input(options, "input");
        Map<Group,Gene> groups = new LinkedHashMap<>();
        long rows = 0, missing = 0;
        try (var table = AnalysisFileSupport.open(input.path(), "gene", "fold", "snp", "beta", "st_err", "p_value")) {
            boolean hasRegion = table.getHeaderNames().contains("region");
            for (var row : table) {
                Group key = new Group(hasRegion ? AnalysisFileSupport.field(row, "region") : "", AnalysisFileSupport.field(row, "gene"));
                int fold = AnalysisFileSupport.positive(AnalysisFileSupport.field(row, "fold"), "fold");
                if (fold > FOLDS) throw new IOException("Expected fold 1, 2, 3 or 4 at row " + row.getRecordNumber());
                String id = AnalysisFileSupport.field(row, "snp");
                Gene group = groups.computeIfAbsent(key, k -> new Gene());
                Snp snp = group.snps.computeIfAbsent(id, Snp::new);
                if (snp.folds[fold - 1] != null)
                    throw new IOException("Duplicate SNP in fold " + fold + " for " + key + ": " + id);
                double beta = nullable(row.get("beta"), "beta"), se = nullable(row.get("st_err"), "st_err");
                double p = nullable(row.get("p_value"), "p_value");
                if (!Double.isNaN(se) && (se <= 0 || !Double.isFinite(1 / (se * se)) || !Double.isFinite(se * se)))
                    throw new IOException("Expected a positive st_err with finite positive precision at row " + row.getRecordNumber());
                if (p < 0 || p > 1) throw new IOException("p_value must be in [0,1] at row " + row.getRecordNumber());
                if (Double.isNaN(beta) || Double.isNaN(se) || Double.isNaN(p)) missing++;
                snp.folds[fold - 1] = new Fold(beta, se, p);
                group.folds.get(fold - 1).add(snp);
                rows++;
            }
        }
        if (rows == 0) throw new IOException("No fold associations in input.");
        int pooled = 0, excluded = 0;
        try (var results = VariantScoreAnalysis.output(out, "pooled.tsv", "region", "gene", "snp", "meta_beta",
                "meta_se", "meta_p", "new_rank", "new_pval", "rank_1", "rank_2", "rank_3", "rank_4");
             var absent = VariantScoreAnalysis.output(out, "excluded.tsv", "region", "gene", "snp", "missing_folds")) {
            for (var entry : groups.entrySet()) {
                int count = pool(entry.getKey(), entry.getValue(), results, absent);
                pooled += count;
                excluded += entry.getValue().snps.size() - count;
            }
        }
        input.check();
        manifest.put("input_sha256", input.sha256());
        manifest.put("input_rows", rows);
        manifest.put("region_gene_groups", groups.size());
        manifest.put("common_snps_across_groups", pooled);
        manifest.put("excluded_incomplete_snps", excluded);
        if (excluded > 0) warnings.add(excluded + " region–gene–SNP keys lack at least one fold. See excluded.tsv.");
        if (missing > 0) warnings.add(missing + " input rows contain missing statistics. Affected summaries keep NA.");
        warnings.add("The four coTWAS training sets overlap. The published fixed-effect calculation does not model their covariance. new_pval is a product of F-test P values.");
    }

    private static int pool(Group key, Gene group, TableWriter results, TableWriter absent) throws IOException {
        for (int f = 0; f < FOLDS; f++) {
            final int fold = f;
            rank(group.folds.get(fold), s -> s.folds[fold].p(), (s, r) -> s.ranks[fold] = r);
        }
        for (var snp : group.snps.values()) {
            var missing = new StringJoiner(",");
            for (int f = 0; f < FOLDS; f++) if (snp.folds[f] == null) missing.add(Integer.toString(f + 1));
            if (missing.length() > 0) absent.printRecord(key.region, key.gene, snp.id, missing.toString());
        }
        var common = new ArrayList<Snp>();
        for (var snp : group.folds.get(0)) {
            if (Arrays.asList(snp.folds).contains(null)) continue;
            for (int f = 0; f < FOLDS; f++) {
                snp.pProduct *= snp.folds[f].p();
                snp.rankProduct *= snp.ranks[f];
            }
            common.add(snp);
        }
        if (common.isEmpty()) return 0;
        rank(new ArrayList<>(common), s -> s.rankProduct, (s, r) -> s.rank = r);
        var validSE = common.stream().filter(s -> Arrays.stream(s.folds).noneMatch(f -> Double.isNaN(f.se()))).toList();
        if (!validSE.isEmpty()) fit(key, validSE);
        common.sort(Comparator.comparingDouble(s -> s.p));
        for (var snp : common) results.printRecord(key.region, key.gene, snp.id, printable(snp.beta),
                printable(snp.se), printable(snp.p), snp.rank, printable(snp.pProduct),
                snp.ranks[0], snp.ranks[1], snp.ranks[2], snp.ranks[3]);
        return common.size();
    }

    private static void fit(Group key, List<Snp> snps) throws IOException {
        var effects = new double[snps.size() * FOLDS];
        var errors = new double[effects.length];
        for (int i = 0; i < snps.size(); i++) for (int f = 0; f < FOLDS; f++) {
            Fold term = snps.get(i).folds[f];
            // The SE depends only on weights. Missing beta masks beta and P below.
            effects[FOLDS * i + f] = Double.isNaN(term.beta()) ? 0 : term.beta();
            errors[FOLDS * i + f] = term.se();
        }
        var model = MetaAnalysis.prepareBatch(effects, errors, snps.size(), FOLDS).fit(MetaAnalysisOptions.fixedEffect());
        double[] b = model.pooledEffectSizes(), se = model.standardErrors(), p = model.pValues();
        for (int i = 0; i < snps.size(); i++) {
            Snp snp = snps.get(i);
            if (!(se[i] > 0) || !Double.isFinite(b[i]) || !Double.isFinite(se[i]) || !Double.isFinite(p[i]))
                throw new IOException("Inverse-variance pooling exceeded numeric range for " + key + " SNP " + snp.id);
            snp.se = se[i];
            if (Arrays.stream(snp.folds).noneMatch(f -> Double.isNaN(f.beta()))) {
                snp.beta = b[i];
                snp.p = p[i];
            }
        }
    }

    /** R rank() defaults: average numeric ties, successive ranks for NAs in original order. */
    private static void rank(List<Snp> values, ToDoubleFunction<Snp> score, ObjDoubleConsumer<Snp> assign) {
        values.sort(Comparator.comparingDouble(score));
        for (int first = 0; first < values.size();) {
            int end = first + 1;
            double value = score.applyAsDouble(values.get(first));
            while (end < values.size() && score.applyAsDouble(values.get(end)) == value) end++;
            double average = (first + 1.0 + end) / 2;
            for (int i = first; i < end; i++) assign.accept(values.get(i), average);
            first = end;
        }
    }

    private static double nullable(String raw, String field) throws IOException {
        if (raw.isBlank() || raw.equals("NA") || raw.equals("NaN")) return Double.NaN;
        double value = AnalysisFileSupport.number(raw, field);
        return value == 0 ? 0 : value;
    }
    private static Object printable(double v) { return Double.isNaN(v) ? "NA" : v; }
}
