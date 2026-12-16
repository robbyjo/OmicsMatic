/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import java.util.Map;
import java.util.Set;
import jdistlib.Normal;
import org.apache.commons.csv.CSVRecord;
import org.jlinalg.meta.GwamaMath;

/** Published transformations of study-level LDSC estimates and GWAS test statistics. */
final class LdscStudyStatistics {
    private LdscStudyStatistics() {}

    static final Set<String> INTERCEPT = Set.of("input", "id-column", "chi-square-column",
            "beta-column", "se-column", "intercept", "policy", "out");
    static final Set<String> CONTRAST = Set.of("input", "weight-by-variants", "out");
    static final String HELP = """
            ldsc-tools intercept-adjust --input TABLE.tsv[.gz] --id-column SNP --intercept VALUE
              --policy as-estimated|inflate-only --chi-square-column CHISQ --out NEW
              Alternatively supply --beta-column BETA --se-column SE. Each row is a one-df test.
              Use the study's ancestry- and model-specific intercept. The inflate-only policy floors it at one.
            ldsc-tools h2-contrast --input TABLE.tsv[.gz] --out NEW [--weight-by-variants true]
              Required columns: trait,h2_a,se_a,h2_b,se_b. Estimates must use the same scale.
              Optional regional weighting requires variants_a,variants_b partitioning the analysis universe.
              Each region's estimate and SE are multiplied by its fraction of variants. Contrasts use
              the published R036 variance sum with zero covariance. Unweighted rows compare parent-specific estimates.
            """;

    static void intercept(Map<String,String> opts, Path out, Map<String,Object> manifest,
                          List<String> warnings) throws IOException {
        var input = PhmTables.input(opts, "input");
        String id = FollowupSupport.required(opts, "id-column");
        String policy = FollowupSupport.required(opts, "policy");
        if (!Set.of("as-estimated", "inflate-only").contains(policy))
            throw new IOException("Choose --policy as-estimated or inflate-only");
        double intercept = PhmTables.number(FollowupSupport.required(opts, "intercept"), "intercept");
        if (intercept <= 0) throw new IOException("Supply a strictly positive LDSC intercept");
        boolean floor = policy.equals("inflate-only");
        double applied = floor ? Math.max(1.0, intercept) : intercept;
        String chi = opts.get("chi-square-column"), beta = opts.get("beta-column"), se = opts.get("se-column");
        if (chi != null ? beta != null || se != null : beta == null || se == null)
            throw new IOException("Supply one chi-square column or both beta and SE columns");
        String[] required = chi == null ? new String[]{id,beta,se} : new String[]{id,chi};
        if (Set.copyOf(List.of(required)).size() != required.length)
            throw new IOException("Use separate identifier and statistic columns");
        long rows = 0, missing = 0;
        try (var table = PhmTables.open(input.path(), required);
             var results = VariantScoreAnalysis.output(out, "adjusted.tsv", "id", "beta", "se",
                     "chi_square", "adjusted_se", "adjusted_chi_square", "adjusted_p", "minus_log10_p")) {
            for (var row : table) {
                String key = identifier(row, id);
                double effect = chi == null ? value(row, beta) : Double.NaN;
                double error = chi == null ? value(row, se) : Double.NaN;
                if (!Double.isNaN(error) && error <= 0)
                    throw new IOException("Expected a positive standard error at row " + row.getRecordNumber());
                double correctedSe = Double.NaN, rawStat, correctedStat;
                if (chi == null) {
                    correctedSe = Double.isNaN(error) ? Double.NaN : floor
                            ? GwamaMath.inflateStandardError(error, intercept) : error * Math.sqrt(applied);
                    rawStat = squared(effect / error);
                    correctedStat = squared(effect / correctedSe);
                } else {
                    rawStat = value(row, chi);
                    if (rawStat < 0) throw new IOException("Expected a nonnegative chi-square at row " + row.getRecordNumber());
                    correctedStat = rawStat / applied;
                }
                double z = Math.sqrt(correctedStat);
                double logP = logTwoSided(z);
                results.printRecord(key, cell(effect), cell(error), cell(rawStat), cell(correctedSe),
                        cell(correctedStat), cell(Math.exp(logP)), cell(-logP / Math.log(10)));
                rows++;
                if (Double.isNaN(logP)) missing++;
            }
        }
        if (rows == 0) throw new IOException("The GWAS table contains no rows");
        input.check();
        if (missing > 0) warnings.add(missing + " incomplete tests retained with missing adjusted statistics.");
        manifest.put("input_sha256", input.sha256());
        manifest.put("estimated_intercept", intercept);
        manifest.put("applied_intercept", applied);
        manifest.put("policy", policy);
        manifest.put("rows", rows);
    }

    static void contrast(Map<String,String> opts, Path out, Map<String,Object> manifest,
                         List<String> warnings) throws IOException {
        var input = PhmTables.input(opts, "input");
        boolean weighted = FollowupSupport.bool(opts, "weight-by-variants", false);
        var required = new ArrayList<>(List.of("trait","h2_a","se_a","h2_b","se_b"));
        if (weighted) required.addAll(List.of("variants_a","variants_b"));
        long rows = 0, unresolved = 0, zeroSe = 0;
        try (var table = PhmTables.open(input.path(), required.toArray(String[]::new));
             var result = VariantScoreAnalysis.output(out, "contrasts.tsv", "trait", "h2_a", "se_a", "h2_b",
                     "se_b", "weight_a", "weight_b", "analysis_h2_a", "analysis_se_a", "analysis_h2_b",
                     "analysis_se_b", "difference", "se_difference", "z", "p", "minus_log10_p")) {
            for (var row : table) {
                String trait = identifier(row, "trait");
                double a = value(row, "h2_a"), b = value(row, "h2_b");
                double sa = value(row, "se_a"), sb = value(row, "se_b");
                if (sa < 0 || sb < 0) throw new IOException("Negative heritability standard error for " + trait);
                double wa = 1, wb = 1;
                if (weighted) {
                    long ca = count(row, "variants_a"), cb = count(row, "variants_b");
                    double total = (double) ca + cb;
                    wa = ca / total;
                    wb = cb / total;
                }
                double diff = wa * a - wb * b;
                double se = Math.hypot(wa * sa, wb * sb);
                double z = diff / se;
                if (se == 0) zeroSe++;
                double logP = logTwoSided(z);
                result.printRecord(trait, cell(a), cell(sa), cell(b), cell(sb), wa, wb, cell(wa*a),
                        cell(wa*sa), cell(wb*b), cell(wb*sb), cell(diff), cell(se), cell(z),
                        cell(Math.exp(logP)), cell(-logP / Math.log(10)));
                rows++;
                if (Double.isNaN(logP)) unresolved++;
            }
        }
        if (rows == 0) throw new IOException("The estimates table contains no rows");
        input.check();
        if (unresolved > 0) warnings.add(unresolved + " contrasts have an undefined test from missing values or 0/0.");
        if (zeroSe > 0) warnings.add(zeroSe + " contrasts have zero combined uncertainty. Inspect their infinite or undefined Z values.");
        manifest.put("input_sha256", input.sha256());
        manifest.put("weighted_by_variant_count", weighted);
        manifest.put("variance_convention", "sum of marginal variances, covariance set to zero as in R036");
        manifest.put("rows", rows);
    }

    private static String identifier(CSVRecord row, String column) throws IOException {
        if (!row.isConsistent()) throw new IOException("Unexpected field count at row " + row.getRecordNumber());
        String id = row.get(column);
        if (id.isBlank()) throw new IOException("Missing " + column + " at row " + row.getRecordNumber());
        return id;
    }

    private static double value(CSVRecord row, String column) throws IOException {
        String field = row.get(column).strip();
        return switch (field) {
            case "", ".", "NA", "NaN" -> Double.NaN;
            default -> PhmTables.number(field, column + " at row " + row.getRecordNumber());
        };
    }

    private static long count(CSVRecord row, String column) throws IOException {
        try {
            long n = Long.parseLong(row.get(column).strip());
            if (n > 0) return n;
        } catch (NumberFormatException ignored) {}
        throw new IOException("Expected a positive integer " + column + " at row " + row.getRecordNumber());
    }

    private static double logTwoSided(double z) {
        return Math.min(0, Math.log(2) + Normal.cumulative(-Math.abs(z), 0, 1, true, true));
    }

    private static double squared(double v) { return v * v; }
    private static Object cell(double v) { return Double.isNaN(v) ? "NA" : v; }
}
