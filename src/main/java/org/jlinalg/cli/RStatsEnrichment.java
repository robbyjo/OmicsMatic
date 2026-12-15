/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;
import org.apache.commons.csv.CSVRecord;
import org.jlinalg.enrichment.FumaGeneSetEnrichment;
import org.jlinalg.enrichment.GseaStatistics;

/** Count-based enrichment and P-value correction in explicitly defined testing families. */
final class RStatsEnrichment {
    private RStatsEnrichment() {}
    static final Set<String> ENRICH = Set.of("input","out");
    static final Set<String> ADJUST = Set.of("input","method","out");
    static final String HELP = """
            r-stats enrich --input TABLE.tsv[.gz] --out NEW
              Columns: family,id,universe,selected,annotated,overlap. Tests use the inclusive upper
              hypergeometric tail, followed by BH and Bonferroni within each family.
            r-stats p-adjust --input TABLE.tsv[.gz] --method METHOD --out NEW
              Columns: family,id,p. Methods: BH/fdr, BY, bonferroni, holm, hochberg, hommel or none.
              Missing values retain their input positions and are excluded from the default family size.
            """;
    private record Test(String family, String id, double logP) {}

    static void run(String operation, Map<String,String> opts, Path out, Map<String,Object> manifest,
                    List<String> warnings) throws IOException {
        boolean enrich = operation.equals("enrich");
        var input = AnalysisFileSupport.input(opts, "input");
        var tests = new ArrayList<Test>();
        var groups = new LinkedHashMap<String,List<Integer>>();
        String[] columns = enrich ? new String[]{"family","id","universe","selected","annotated","overlap"}
                                  : new String[]{"family","id","p"};
        String method = enrich ? "BH" : FollowupSupport.required(opts, "method");
        var correction = correction(method);
        int missing = 0;
        try (var table = AnalysisFileSupport.open(input.path(), columns)) {
            for (var row : table) {
                if (!row.isConsistent() || row.get("family").isBlank() || row.get("id").isBlank())
                    throw new IOException("Missing identifier, family or field at row " + row.getRecordNumber());
                double logP = enrich ? overrepresentation(row) : probability(row.get("p"));
                var family = groups.computeIfAbsent(row.get("family"), k -> new ArrayList<>());
                if (Double.isNaN(logP)) missing++;
                else family.add(tests.size());
                tests.add(new Test(row.get("family"), row.get("id"), logP));
            }
        }
        if (tests.isEmpty()) throw new IOException("The test table contains no rows");
        input.check();
        double[] adjusted = new double[tests.size()], bonf = new double[tests.size()];
        Arrays.fill(adjusted, Double.NaN);
        for (var family : groups.values()) {
            if (family.isEmpty()) continue;
            double[] p = family.stream().mapToDouble(i -> tests.get(i).logP()).toArray();
            double[] q = correction == null ? p : FumaGeneSetEnrichment.adjustLog(p, correction, Long.MAX_VALUE);
            for (int j = 0; j < family.size(); j++) {
                int i = family.get(j);
                adjusted[i] = q[j];
                if (enrich) bonf[i] = Math.min(0, p[j] + Math.log(p.length));
            }
        }
        try (var result = VariantScoreAnalysis.output(out, enrich ? "enrichment.tsv" : "adjusted.tsv",
                enrich ? new String[]{"family","id","p","minus_log10_p","p_bh","minus_log10_bh","p_bonferroni","minus_log10_bonferroni"}
                       : new String[]{"family","id","p","p_adjusted","minus_log10_adjusted"})) {
            for (int i = 0; i < tests.size(); i++) {
                var t = tests.get(i);
                if (enrich) result.printRecord(t.family(),t.id(),cell(Math.exp(t.logP())),negLog(t.logP()),
                        cell(Math.exp(adjusted[i])),negLog(adjusted[i]),cell(Math.exp(bonf[i])),negLog(bonf[i]));
                else result.printRecord(t.family(),t.id(),cell(Math.exp(t.logP())),cell(Math.exp(adjusted[i])),negLog(adjusted[i]));
            }
        }
        if (missing > 0) warnings.add(missing + " missing P values retained and excluded from family sizes.");
        manifest.put("input_sha256", input.sha256());
        manifest.put("rows", tests.size());
        manifest.put("families", groups.size());
        manifest.put("correction", enrich ? "BH and Bonferroni" : method);
    }

    private static double probability(String field) throws IOException {
        String value = field.strip();
        if (Set.of("",".","NA","NaN").contains(value)) return Double.NaN;
        double p = AnalysisFileSupport.number(value,"p");
        if (p < 0 || p > 1) throw new IOException("Expected a P value between zero and one");
        return Math.log(p);
    }

    private static double overrepresentation(CSVRecord row) throws IOException {
        int n = count(row,"universe"), selected = count(row,"selected"), annotated = count(row,"annotated");
        int overlap = count(row,"overlap");
        if (n < 1 || selected > n || annotated > n || overlap > Math.min(selected,annotated)
                || overlap < (long) selected + annotated - n)
            throw new IOException("Incompatible set counts at row " + row.getRecordNumber());
        return overlap == 0 ? 0 : GseaStatistics.logHypergeometric(n, selected, annotated, overlap);
    }

    private static int count(CSVRecord row, String name) throws IOException {
        try {
            int value = Integer.parseInt(row.get(name).strip());
            if (value >= 0) return value;
        } catch (NumberFormatException ignored) {}
        throw new IOException("Expected nonnegative integer " + name + " at row " + row.getRecordNumber());
    }

    private static FumaGeneSetEnrichment.Adjustment correction(String name) throws IOException {
        return switch (name) {
            case "none" -> null;
            case "BH","fdr" -> FumaGeneSetEnrichment.Adjustment.BH;
            case "BY" -> FumaGeneSetEnrichment.Adjustment.BY;
            case "bonferroni" -> FumaGeneSetEnrichment.Adjustment.BONFERRONI;
            case "holm" -> FumaGeneSetEnrichment.Adjustment.HOLM;
            case "hochberg" -> FumaGeneSetEnrichment.Adjustment.SIMES_HOCHBERG;
            case "hommel" -> FumaGeneSetEnrichment.Adjustment.HOMMEL;
            default -> throw new IOException("Unknown adjustment " + name);
        };
    }

    private static Object cell(double x) { return Double.isNaN(x) ? "NA" : x; }
    private static Object negLog(double x) { return cell(-x / Math.log(10)); }
}
