/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.NoSuchFileException;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;
import jdistlib.T;

final class MatlabNonlinearIntervals {
    static final Set<String> OPTIONS = Set.of("fit","out","alpha");
    static final String HELP = """
            matlab coefci --fit FITNLM_OUTPUT_DIR --out NEW [--alpha 0.05]
              Recomputes original-scale coefficient intervals from saved standard errors and residual df.
            """;
    record Coefficient(String name, double value, double se) {}
    private MatlabNonlinearIntervals() {}

    static double alpha(Map<String,String> options) throws IOException {
        double alpha = Double.parseDouble(options.getOrDefault("alpha","0.05"));
        if (!(alpha > 0 && alpha < 1)) throw new IOException("--alpha must be strictly between 0 and 1");
        return alpha;
    }

    static double critical(double alpha, int df) {
        return df > 0 ? T.quantile(alpha/2,df,false,false) : Double.NaN;
    }

    static void write(Path dir, List<Coefficient> coefficients, double critical) throws IOException {
        try (var tab = VariantScoreAnalysis.output(dir,"coefficients.tsv","coefficient","estimate","se","lower","upper")) {
            for (var row : coefficients) {
                double margin = row.se * critical;
                tab.printRecord(row.name,row.value,number(row.se),number(row.value-margin),number(row.value+margin));
            }
        }
    }

    private static Object number(double value) { return Double.isFinite(value) ? value : "NA"; }

    static void run(Map<String,String> opts, Path dir, Map<String,Object> manifest, List<String> warnings) throws IOException {
        Path fit = Path.of(FollowupSupport.required(opts,"fit"));
        Path stats = fit.resolve("fit.tsv"), table = fit.resolve("coefficients.tsv");
        for (Path path : List.of(stats,table)) if (!Files.isRegularFile(path)) throw new NoSuchFileException(path.toString());
        int df, count;
        try (var parser = IntogenTables.open(stats,List.of("residual_df","coefficients"))) {
            var it = parser.iterator();
            if (!it.hasNext()) throw new IOException("Saved fit.tsv is empty");
            var row = it.next();
            df = Integer.parseInt(row.get("residual_df")); count = Integer.parseInt(row.get("coefficients"));
            if (df < 0 || count < 1 || it.hasNext()) throw new IOException("Invalid saved fit dimensions");
        }
        var coefficients = new ArrayList<Coefficient>();
        var seen = new HashSet<String>();
        try (var parser = IntogenTables.open(table,List.of("coefficient","estimate","se"))) {
            for (var row : parser) {
                double value = IntogenTables.numeric(row.get("estimate")), se = IntogenTables.numeric(row.get("se"));
                String label = row.get("coefficient");
                if (label.isBlank() || !seen.add(label) || !Double.isFinite(value) || se < 0 || Double.isInfinite(se))
                    throw new IOException("Invalid saved coefficient at row " + row.getRecordNumber());
                coefficients.add(new Coefficient(label,value,se));
            }
        }
        if (count != coefficients.size()) throw new IOException("Saved coefficient count differs from fit.tsv");
        if (df == 0 || coefficients.stream().anyMatch(r -> Double.isNaN(r.se)))
            warnings.add("Unestimable intervals remain missing. Review the fit warnings and residual degrees of freedom.");
        double alpha = alpha(opts);
        write(dir,coefficients,critical(alpha,df));
        manifest.put("alpha",alpha); manifest.put("residual_df",df); manifest.put("fit",fit.toString());
    }
}
