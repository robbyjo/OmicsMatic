/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import jdistlib.Normal;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;
import java.util.Map;
import java.util.Set;

/** Applies the cited 2014 thresholded Wald test and reports the AJHG printed expression separately. */
final class MajiqtlThresholdCli {
    private MajiqtlThresholdCli() {}

    private static final String COUNT_HEADER = "junction_id\tchrom\tgene_start\tgene_end\tstrand\tcis_snps"
            + "\tdistance\tvariant_id\tvariant_chrom\tvariant_start\tvariant_end\tp_value\tbeta\tlead\tse\tstatistic_or_status";

    private static final String HELP = """
            majiqtl effect-threshold --input FILE --format table|count --threshold NUMBER --out NEW
            table: TSV header junction, variant, beta, se. count: a headerless, 16-field original
            beta-binomial association shard or combined count-mode associations.tsv. Use the fitted log-odds scale for the threshold.
            love2014_p is the capped two-sided normal Wald P value. ajhg_printed_expression is a
            diagnostic of the published formula. Read WARNINGS.md before interpreting the results.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || (args.length == 1 && Set.of("--help","-h","help").contains(args[0]))) {
            out.print(HELP);
            return 0;
        }
        try {
            var opts = FollowupSupport.options(args, Set.of("input","format","threshold","out"));
            return VariantScoreAnalysis.execute("majiqtl","effect-threshold",opts,out,err,
                    (dir,manifest,warnings) -> analyze(opts,dir,manifest,warnings));
        } catch (IllegalArgumentException e) {
            err.println("FAIL2. " + e.getMessage() + ". See majiqtl effect-threshold --help.");
            return 2;
        }
    }

    private static void analyze(Map<String,String> opts, Path dir, Map<String,Object> manifest,
                                List<String> warnings) throws Exception {
        String kind = FollowupSupport.required(opts,"format");
        if (!Set.of("count","table").contains(kind))
            throw new IllegalArgumentException("Choose --format table or count for beta-binomial model effects");
        double threshold = Double.parseDouble(FollowupSupport.required(opts,"threshold"));
        if (!Double.isFinite(threshold) || threshold < 0)
            throw new IllegalArgumentException("Supply a finite, nonnegative threshold on the coefficient scale");
        Path input = Path.of(FollowupSupport.required(opts,"input"));
        if (!Files.isRegularFile(input))
            throw new VariantScoreAnalysis.Unavailable("Restore the effect estimates and set --input");
        String hash = FollowupSupport.hash(input);
        int rows = 0, estimated = 0;
        boolean original = kind.equals("count");
        try (var reader = FollowupSupport.textReader(input);
             var writer = Files.newBufferedWriter(dir.resolve("effects.tsv"))) {
            if (!original && !"junction\tvariant\tbeta\tse".equals(reader.readLine()))
                throw new IllegalArgumentException("Expected TSV header junction, variant, beta, se");
            writer.write("input_row\tjunction\tvariant\tbeta\tse\tfit_status\tresult_status\tthreshold"
                    + "\tzero_null_wald_p\tlove2014_p\tajhg_printed_expression\n");
            String line;
            while ((line = reader.readLine()) != null) {
                if (line.isBlank()) continue;
                if (original && rows == 0 && line.equals(COUNT_HEADER)) {
                    Path settings = input.resolveSibling("settings.tsv");
                    if (Files.isRegularFile(settings) && Files.readAllLines(settings).contains("mode\tpsi"))
                        throw new IllegalArgumentException("The supplied association directory contains PSI fits. Supply count-mode coefficients");
                    continue;
                }
                rows++;
                String[] a = original ? line.strip().split("\\s+") : line.split("\t",-1);
                if (a.length != (original ? 16 : 4))
                    throw new IllegalArgumentException("Wrong field count for " + kind + " at data row " + rows);
                String junction = a[0], variant = a[original ? 7 : 1];
                if (junction.isBlank() || variant.isBlank())
                    throw new IllegalArgumentException("Missing junction or variant at data row " + rows);
                String betaText = a[original ? 12 : 2], seText = a[original ? 14 : 3];
                String fit = original ? a[15] : "provided";
                double beta = value(betaText, rows), se = value(seText, rows);
                String status = "estimated";
                if (original && value(fit,rows) != 1) status = "upstream_fit_unsuccessful";
                else if (!Double.isFinite(beta) || !Double.isFinite(se) || se <= 0) status = "unusable_beta_or_se";
                writer.write(rows + "\t" + junction + "\t" + variant + "\t" + betaText + "\t" + seText
                        + "\t" + fit + "\t" + status + "\t" + threshold);
                if (status.equals("estimated")) {
                    double zero = twoTails(Math.abs(beta)/se);
                    double beyond = twoTails((Math.abs(beta)-threshold)/se);
                    writer.write("\t" + zero + "\t" + Math.min(1,beyond) + "\t" + Math.max(1,beyond) + "\n");
                    estimated++;
                } else writer.write("\tNA\tNA\tNA\n");
            }
        }
        if (rows == 0) throw new IllegalArgumentException("No effect rows found");
        if (!hash.equals(FollowupSupport.hash(input))) throw new IllegalArgumentException("Input changed while reading");
        warnings.add("The AJHG equation prints max(1, two-sided tail), which is always at least 1. "
                + "Use ajhg_printed_expression only to inspect the discrepancy. love2014_p implements the cited "
                + "2014 capped Wald rule. The original public count model supplies a zero-null P value only.");
        if (rows > estimated) warnings.add((rows-estimated) + " rows lacked a usable successful estimate. "
                + "Review fit_status, beta and se; those rows retain NA test results.");
        manifest.put("input_sha256",hash);
        manifest.put("effect_threshold",threshold);
        manifest.put("input_rows",rows);
        manifest.put("estimated_rows",estimated);
        manifest.put("input_format",kind);
    }

    private static double value(String text, int row) {
        if (text.equalsIgnoreCase("NA") || text.equalsIgnoreCase("nan")) return Double.NaN;
        if (text.equalsIgnoreCase("inf")) return Double.POSITIVE_INFINITY;
        if (text.equalsIgnoreCase("-inf")) return Double.NEGATIVE_INFINITY;
        try { return Double.parseDouble(text); }
        catch (NumberFormatException e) { throw new IllegalArgumentException("Invalid numeric value at data row " + row); }
    }

    private static double twoTails(double z) {
        return 2 * Normal.cumulative(z,0,1,false,false);
    }
}
