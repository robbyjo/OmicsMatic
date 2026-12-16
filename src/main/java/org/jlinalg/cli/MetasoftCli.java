/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedWriter;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.StringTokenizer;
import org.jlinalg.meta.MetaAnalysis;
import org.jlinalg.meta.MetaAnalysisOptions;
import org.jlinalg.meta.TauSquaredEstimator;

final class MetasoftCli {
    private static final String HELP = """
            metasoft analyze --input EFFECTS.txt[.gz] --out NEW [--pvalue-table HanEskinPvalueTable.txt]
              Supply headerless variant IDs followed by harmonized beta and positive SE for each independent study.
              Code a missing study as NA NA. Binary-trait effects must be log odds ratios on the same effect allele.
              results.tsv reports inverse-variance FE, DerSimonian–Laird RE, Cochran Q, I² (%), tau² and RE2.
              For 2–50 contributing studies the calibrated RE2 P requires the authors' unmodified 2.0.1 table.
            metasoft analyze-original --input EFFECTS.txt --jar Metasoft.jar --pvalue-table HanEskinPvalueTable.txt --out NEW
            """;
    private static final String HEADER =
            "RSID\tNUM_STUDY\tPVALUE_FE\tBETA_FE\tSTD_FE\tPVALUE_RE\tBETA_RE\tSTD_RE\tPVALUE_RE2\tSTAT1_RE2\tSTAT2_RE2\tI_SQUARE\tQ\tPVALUE_Q\tTAU_SQUARE\n";
    private static final MetaAnalysisOptions DL = MetaAnalysisOptions.builder()
            .tauSquaredEstimator(TauSquaredEstimator.DERSIMONIAN_LAIRD).build();

    private MetasoftCli() {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length > 0 && args[0].equals("analyze-original")) return MetasoftOriginal.run(args, out, err);
        if (args.length == 0 || Arrays.asList(args).contains("--help") || Arrays.asList(args).contains("-h")) {
            out.print(HELP);
            return 0;
        }
        if (!args[0].equals("analyze")) {
            err.println("FAIL2. Unknown METASOFT operation. See metasoft --help.");
            return 2;
        }
        try {
            var options = FollowupSupport.options(Arrays.copyOfRange(args, 1, args.length),
                    Set.of("input", "out", "pvalue-table"));
            return VariantScoreAnalysis.execute("METASOFT", "analyze", options, out, err,
                    (work, manifest, warnings) -> analyze(options, work, manifest, warnings));
        } catch (Exception ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See metasoft analyze --help.");
            return 2;
        }
    }

    private record Row(String id, double[] beta, double[] se, int contributors, int partialMissing) {
        static Row parse(String line, long number) throws IOException {
            var tokens = new StringTokenizer(line);
            String id = tokens.nextToken();
            int fields = tokens.countTokens();
            if (fields < 2 || fields % 2 != 0)
                throw new IOException("Line " + number + " requires one marker ID and complete beta/SE column pairs");
            int studies = fields / 2, count = 0, partial = 0;
            double[] beta = new double[studies], se = new double[studies];
            for (int s = 0; s < studies; s++) {
                String b = tokens.nextToken(), e = tokens.nextToken();
                boolean bMissing = missing(b), eMissing = missing(e);
                if (bMissing || eMissing) {
                    if (bMissing != eMissing) partial++;
                    beta[s] = se[s] = Double.NaN;
                    continue;
                }
                try {
                    beta[s] = Double.parseDouble(b);
                    se[s] = Double.parseDouble(e);
                } catch (NumberFormatException ex) {
                    throw new IOException("Invalid beta or SE at line " + number + ", study " + (s + 1), ex);
                }
                if (!Double.isFinite(beta[s]) || !Double.isFinite(se[s]) || se[s] <= 0)
                    throw new IOException("Expected a finite beta and positive finite SE at line " + number + ", study " + (s + 1));
                count++;
            }
            return new Row(id, beta, se, count, partial);
        }

        private static boolean missing(String field) { return field.equals("NA") || field.equals("N/A"); }
    }

    private static void analyze(Map<String,String> options, Path work, Map<String,Object> manifest,
                                List<String> warnings) throws IOException {
        Path input = Path.of(FollowupSupport.required(options, "input"));
        MetasoftRe2.Calibration table = null;
        if (options.containsKey("pvalue-table")) {
            table = MetasoftRe2.Calibration.load(Path.of(options.get("pvalue-table")));
            manifest.put("pvalue_table_sha256", MetasoftRe2.TABLE_SHA256);
        }
        long rows = 0, insufficient = 0, uncalibrated = 0, partial = 0;
        try (var in = FollowupSupport.textReader(input);
             var out = Files.newBufferedWriter(work.resolve("results.tsv"))) {
            out.write(HEADER);
            var batch = new ArrayList<Row>();
            long lineNumber = 0;
            for (String line; (line = in.readLine()) != null;) {
                lineNumber++;
                line = line.strip();
                if (line.isEmpty() || line.startsWith("#")) continue;
                Row row = Row.parse(line, lineNumber);
                int width = row.beta.length;
                if (!batch.isEmpty() && (batch.get(0).beta.length != width || batch.size() >= 2048
                        || (long)(batch.size() + 1) * width > 65536)) {
                    write(batch, table, out);
                    batch.clear();
                }
                batch.add(row);
                rows++;
                if (row.contributors < 2) insufficient++;
                else if (row.contributors <= 50 && table == null) uncalibrated++;
                partial += row.partialMissing;
            }
            if (rows == 0) throw new IOException("No marker rows in input");
            if (!batch.isEmpty()) write(batch, table, out);
        }
        manifest.put("rows", rows);
        manifest.put("meta_analyzed_rows", rows - insufficient);
        manifest.put("insufficient_study_rows", insufficient);
        manifest.put("partial_missing_pairs", partial);
        manifest.put("rows_missing_re2_calibration", uncalibrated);
        if (insufficient > 0) warnings.add(insufficient + " rows have fewer than two contributing studies. "
                + "Pooled columns are NA. Supply at least two harmonized effects to estimate them.");
        if (partial > 0) warnings.add(partial + " study pairs have a missing beta or SE. "
                + "METASOFT excludes the entire pair. Check the original summary file for the missing value.");
        if (uncalibrated > 0) warnings.add("PVALUE_RE2 is NA for " + uncalibrated + " rows. "
                + "Rerun with --pvalue-table pointing to the authors' original HanEskinPvalueTable.txt.");
    }

    private static void write(List<Row> rows, MetasoftRe2.Calibration table, BufferedWriter out) throws IOException {
        int width = rows.get(0).beta.length, n = rows.size();
        double[] betas = new double[Math.multiplyExact(n, width)], errors = new double[betas.length];
        for (int i = 0; i < n; i++) {
            System.arraycopy(rows.get(i).beta, 0, betas, i * width, width);
            System.arraycopy(rows.get(i).se, 0, errors, i * width, width);
        }
        var prepared = MetaAnalysis.prepareBatch(betas, errors, n, width, 2);
        var fixed = prepared.fit(MetaAnalysisOptions.fixedEffect());
        var random = prepared.fit(DL);
        double[][] columns = {
            fixed.pValues(), fixed.pooledEffectSizes(), fixed.standardErrors(),
            random.pValues(), random.pooledEffectSizes(), random.standardErrors(),
            new double[n], new double[n], new double[n],
            fixed.iSquared(), fixed.cochranQ(), fixed.cochranQPValues(), random.tauSquared()
        };
        for (int i = 0; i < n; i++) {
            Row row = rows.get(i);
            out.write(row.id);
            out.write('\t');
            out.write(Integer.toString(row.contributors));
            if (row.contributors >= 2) {
                MetasoftRe2.Result re2 = MetasoftRe2.fit(row.beta, row.se, row.contributors,
                        columns[1][i], columns[12][i], table);
                columns[6][i] = re2.pValue();
                columns[7][i] = re2.meanComponent();
                columns[8][i] = re2.heterogeneityComponent();
            }
            for (int c = 0; c < columns.length; c++) {
                out.write('\t');
                if (row.contributors < 2 || (c == 6 && Double.isNaN(columns[c][i])))
                    out.write("NA");
                else {
                    if (!Double.isFinite(columns[c][i])) throw new IOException("Numerical range exceeded for " + row.id
                            + ". Check units and the precision of the contributing study effects and standard errors");
                    out.write(Double.toString(columns[c][i]));
                }
            }
            out.write('\n');
        }
    }
}
