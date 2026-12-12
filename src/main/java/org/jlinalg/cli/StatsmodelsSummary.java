/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.HashSet;
import java.util.Map;
import java.util.Set;
import org.jlinalg.stats.StatsmodelsInference;
import org.jlinalg.stats.StatsmodelsInference.Reference;

final class StatsmodelsSummary {
    static final String HELP = """
            statsmodels summary --input published.tsv[.gz] --out NEW
            Required columns: model, term, statistic, distribution (t or normal/z), df_resid (blank for normal).
            Optional columns: estimate and std_error. The 95% interval requires both.
            inference.tsv reports two-sided tail probabilities from the supplied statistics.
            """;
    private StatsmodelsSummary() {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        try {
            var options = FollowupSupport.options(Arrays.copyOfRange(args, 1, args.length), Set.of("input","out"));
            return VariantScoreAnalysis.execute("statsmodels","summary",options,out,err,(dir, manifest, warnings) -> {
                Path input = Path.of(FollowupSupport.required(options,"input"));
                int rows = 0, undefined = 0;
                try (var reader = FollowupSupport.textReader(input);
                     var writer = VariantScoreAnalysis.output(dir,"inference.tsv","model","term","distribution",
                             "df_resid","statistic","pvalue","estimate","std_error","ci_low","ci_high")) {
                    String first = reader.readLine();
                    if (first == null) throw new IOException("Missing summary header");
                    var header = Arrays.asList(first.split("\t",-1));
                    if (new HashSet<>(header).size() != header.size() || header.stream().anyMatch(String::isBlank)
                            || !header.containsAll(Set.of("model","term","statistic","distribution","df_resid"))) {
                        throw new IOException("Supply unique named columns including model, term, statistic, distribution and df_resid");
                    }
                    int model = header.indexOf("model"), term = header.indexOf("term"), stat = header.indexOf("statistic");
                    int distribution = header.indexOf("distribution"), df = header.indexOf("df_resid");
                    int estimate = header.indexOf("estimate"), se = header.indexOf("std_error");
                    String line;
                    while ((line = reader.readLine()) != null) {
                        String[] cells = line.split("\t",-1);
                        rows++;
                        if (cells.length != header.size() || cells[model].isBlank() || cells[term].isBlank()) {
                            throw new IOException("Invalid summary fields at line " + (rows + 1));
                        }
                        Reference ref = switch (cells[distribution]) {
                            case "t" -> Reference.STUDENT_T;
                            case "normal","z" -> Reference.NORMAL;
                            default -> throw new IOException("Unknown distribution at line " + (rows + 1));
                        };
                        double statistic = number(cells,stat,rows);
                        double degrees = ref == Reference.STUDENT_T ? number(cells,df,rows) : Double.NaN;
                        double p = StatsmodelsInference.probability(statistic,ref,degrees);
                        if (Double.isNaN(p)) undefined++;
                        double b = number(cells,estimate,rows), error = number(cells,se,rows);
                        if (error < 0) throw new IOException("Negative standard error at line " + (rows + 1));
                        boolean interval = Double.isFinite(b) && Double.isFinite(error)
                                && (ref == Reference.NORMAL || Double.isFinite(degrees) && degrees > 0);
                        double delta = interval ? error * StatsmodelsInference.critical95(ref,degrees) : Double.NaN;
                        writer.printRecord(cells[model],cells[term],ref == Reference.NORMAL ? "normal" : "t",
                                ref == Reference.STUDENT_T ? degrees : "",statistic,p,
                                Double.isNaN(b) ? "" : b,Double.isNaN(error) ? "" : error,
                                interval ? b-delta : "",interval ? b+delta : "");
                    }
                }
                if (rows == 0) throw new IOException("Supply at least one reported term");
                if (undefined > 0) warnings.add("Undefined p-values for " + undefined + " reported terms. "
                        + "Check for a missing statistic or a missing or nonpositive residual df for t inference.");
                manifest.put("input_sha256",FollowupSupport.hash(input));
                manifest.put("term_rows",rows);
                manifest.put("undefined_probability_rows",undefined);
                manifest.put("confidence_level",0.95);
            });
        } catch (RuntimeException e) {
            err.println("FAIL2. " + e.getMessage() + ". See statsmodels summary --help.");
            return 2;
        }
    }

    private static double number(String[] cells, int column, int row) throws IOException {
        if (column < 0) return Double.NaN;
        String value = cells[column].trim();
        if (value.isEmpty() || value.equalsIgnoreCase("NA") || value.equalsIgnoreCase("NaN")) return Double.NaN;
        if (value.equalsIgnoreCase("inf") || value.equalsIgnoreCase("+inf")) return Double.POSITIVE_INFINITY;
        if (value.equalsIgnoreCase("-inf")) return Double.NEGATIVE_INFINITY;
        try {
            return Double.parseDouble(value);
        } catch (NumberFormatException e) {
            throw new IOException("Invalid numerical summary at line " + (row + 1),e);
        }
    }
}
