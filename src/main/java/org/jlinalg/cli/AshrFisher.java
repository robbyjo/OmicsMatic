/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.HashSet;
import java.util.List;
import java.util.Map;
import org.jlinalg.genetics.FumaFisherExact;

/** Recreates the two Fisher effect inputs consumed by the P244 figure, plus the original two-sided test. */
final class AshrFisher {
    private AshrFisher() {}

    static void run(Map<String,String> opts,Path stage,Map<String,Object> details,List<String> warnings) throws Exception {
        int pseudo = FollowupSupport.integer(opts,"pseudocount",0,0,1);
        var settings = new FumaFisherExact.Options(pseudo,0.95,FumaFisherExact.Limits.defaults());
        Path input = Path.of(FollowupSupport.required(opts,"input"));
        var seen = new HashSet<String>();
        int boundary = 0;
        try (var reader = FollowupSupport.textReader(input);
             var effects = Files.newBufferedWriter(stage.resolve("effects.tsv"));
             var tests = Files.newBufferedWriter(stage.resolve("fisher.tsv"))) {
            var cols = AshrOriginalResults.header(reader,"id","top_in","top_out","background_in","background_out");
            effects.write("id\tbetahat\tsebetahat\n");
            tests.write("id\ttop_in\ttop_out\tbackground_in\tbackground_out\tfisher_p\tfisher_OR\tfisher_CI_lower\tfisher_CI_upper\tfisher_logOR\tfisher_logOR_SE\n");
            for (String line; (line = reader.readLine()) != null;) {
                if (line.isEmpty()) continue;
                var row = AshrOriginalResults.row(line,cols.size());
                String id = row[cols.get("id")];
                if (id.isBlank() || !seen.add(id)) throw new IOException("Require unique, nonempty count-table ID: " + id);
                long a = count(row[cols.get("top_in")],id);
                long b = count(row[cols.get("top_out")],id);
                long c = count(row[cols.get("background_in")],id);
                long d = count(row[cols.get("background_out")],id);
                // R fills matrix(c(a,b,c,d), nrow=2) columnwise.
                var result = FumaFisherExact.test(new FumaFisherExact.Counts(a,c,b,d),settings,() -> {});
                String logOdds = number(Math.log(result.oddsRatio()));
                String se = "NA";
                if (pseudo == 0 && Math.min(Math.min(a,b),Math.min(c,d)) == 0) boundary++;
                else se = number(Math.sqrt(1.0/(a+pseudo) + 1.0/(b+pseudo) + 1.0/(c+pseudo) + 1.0/(d+pseudo)));
                FollowupSupport.row(effects,new String[]{id,logOdds,se});
                FollowupSupport.row(tests,new String[]{id,Long.toString(a),Long.toString(b),Long.toString(c),Long.toString(d),
                        number(result.pValue()),number(result.oddsRatio()),number(result.lowerConfidence()),number(result.upperConfidence()),logOdds,se});
            }
        }
        if (seen.isEmpty()) throw new IOException("No count rows were supplied");
        if (boundary > 0) warnings.add(boundary + " table(s) contained a zero cell. P244 assigns NA to the log-odds SE and retains the conditional odds estimate. Inspect effects.tsv for missing SE and infinite effects.");
        details.put("tables",seen.size());
        details.put("pseudocount_per_cell",pseudo);
        details.put("zero_cell_missing_standard_errors",boundary);
        details.put("fisher_confidence_level",0.95);
    }
    private static long count(String text,String id) throws IOException {
        try {
            long n = Long.parseLong(text);
            if (n >= 0) return n;
        } catch (NumberFormatException ignored) { }
        throw new IOException("Expected a nonnegative integer count for " + id + ", found " + text);
    }
    private static String number(double v) {
        if (v == Double.POSITIVE_INFINITY) return "Inf";
        if (v == Double.NEGATIVE_INFINITY) return "-Inf";
        return Double.toString(v);
    }
}
