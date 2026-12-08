/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;

final class Re2cCli {
    private Re2cCli() {}
    static final String HELP = """
        re2c lin-sullivan --input FILE [--correlation MATRIX] --out NEW
          Input rows are variant beta1 se1 beta2 se2 ... in common effect-allele orientation.
          Use NA NA for a missing study. Optional header begins rsID, SNP, marker, variant, variant_id or id.
          MATRIX is a headerless square correlation of sampling errors in the same study order.
          Omitting MATRIX assumes independent studies. At least two observed studies are required.
          results.tsv includes full-precision beta, variance, SE, Z, P and generalized Cochran Q.
        re2c overlap-correlation --studies FILE --overlap FILE --out NEW
          Whitespace headers: study cases controls, and study1 study2 shared_cases shared_controls.
          Supply each pair once, including zero overlap. Assumes concordant case/control classification.
          correlation.tsv is ready for --correlation. study-order.tsv records the matrix order.
        """ + Re2cOriginal.HELP;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || Set.of("help", "-h", "--help").contains(args[0])) { out.print(HELP); return 0; }
        String op = args[0];
        String[] rest = Arrays.copyOfRange(args, 1, args.length);
        if (op.equals("original")) return Re2cOriginal.run(op, rest, out, err);
        try {
            Set<String> keys = switch (op) {
                case "lin-sullivan" -> Set.of("input", "correlation", "out");
                case "overlap-correlation" -> Set.of("studies", "overlap", "out");
                default -> throw new IllegalArgumentException("Unknown RE2C operation " + op);
            };
            var options = FollowupSupport.options(rest, keys);
            return VariantScoreAnalysis.execute("re2c", op, options, out, err, (work, metadata, warnings) -> {
                if (op.equals("overlap-correlation")) Re2cOverlap.run(options, work, metadata);
                else pool(options, work, metadata, warnings);
            });
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See re2c --help."); return 2;
        }
    }

    private static void pool(Map<String,String> options, Path work, Map<String,Object> metadata,
            List<String> warnings) throws Exception {
        Path input = ExpansionHunterCli.input(options, "input", metadata);
        double[][] matrix = options.containsKey("correlation")
                ? Re2cCorrelation.read(ExpansionHunterCli.input(options, "correlation", metadata)) : null;
        metadata.put("sampling_correlation", matrix == null ? "identity" : "supplied in input study order");
        metadata.put("reference", "RE2C v1.06 LS_R; unrounded variance and standard error");
        if (matrix == null) warnings.add("Independent studies assumed. For shared samples, supply their sampling-error correlation using --correlation.");
        long analyzed = 0, excluded = 0, lineNumber = 0;
        int width = 0;
        boolean first = true;
        Re2cCorrelation model = null;
        try (var reader = FollowupSupport.textReader(input);
             var results = VariantScoreAnalysis.output(work, "results.tsv", "variant","studies","beta","variance","se","z","p","q","q_df","q_p");
             var omissions = VariantScoreAnalysis.output(work, "excluded.tsv", "line","variant","studies","reason")) {
            String line;
            while ((line = reader.readLine()) != null) {
                lineNumber++;
                if (line.isBlank()) continue;
                String[] cells = line.strip().split("\\s+");
                if (first) {
                    first = false;
                    if (cells.length < 5 || cells.length % 2 != 1)
                        throw new IOException("Expected variant ID and at least two beta/SE pairs on line " + lineNumber);
                    width = cells.length;
                    int n = (width - 1) / 2;
                    if (matrix == null) {
                        matrix = new double[n][n];
                        for (int i = 0; i < n; i++) matrix[i][i] = 1;
                    }
                    if (matrix.length != n) throw new IOException("Input study count differs from correlation matrix");
                    model = new Re2cCorrelation(matrix);
                    if (header(cells)) continue;
                }
                if (cells.length != width) throw new IOException("Inconsistent study columns on line " + lineNumber);
                int n = matrix.length;
                double[] effects = new double[n], errors = new double[n];
                BitSet available = new BitSet(n);
                for (int i = 0; i < n; i++) {
                    String b = cells[2*i+1], s = cells[2*i+2];
                    if (missing(b) && missing(s)) continue;
                    try {
                        effects[i] = Double.parseDouble(b); errors[i] = Double.parseDouble(s);
                        if (!Double.isFinite(effects[i]) || !(errors[i] > 0) || !Double.isFinite(errors[i]))
                            throw new NumberFormatException();
                    } catch (NumberFormatException ex) {
                        throw new IOException("Line " + lineNumber + ", study " + (i+1) + ": supply finite beta and positive SE or NA NA");
                    }
                    available.set(i);
                }
                int k = available.cardinality();
                if (k < 2) {
                    omissions.printRecord(lineNumber, cells[0], k, "fewer_than_two_studies");
                    excluded++; continue;
                }
                var fit = model.fit(effects, errors, available);
                results.printRecord(cells[0], k, fit.beta(), fit.variance(), fit.se(), fit.z(), fit.p(),
                        fit.q(), k-1, fit.qP());
                analyzed++;
            }
        }
        metadata.put("analyzed_rows", analyzed);
        metadata.put("insufficient_study_rows", excluded);
        if (analyzed + excluded == 0) throw new IOException("Input contains no variant rows");
        if (excluded > 0) warnings.add(excluded + " variant rows had fewer than two observed studies and were excluded. See excluded.tsv.");
    }

    private static boolean missing(String field) { return field.equals("NA") || field.equals("."); }

    static boolean header(String[] cells) {
        if (!Set.of("rsid","snp","marker","variant","variant_id","id").contains(cells[0].toLowerCase(Locale.ROOT))) return false;
        for (int i = 1; i < cells.length; i++) {
            if (missing(cells[i])) return false;
            try { Double.parseDouble(cells[i]); return false; }
            catch (NumberFormatException ignored) { /* a column label */ }
        }
        return true;
    }
}
