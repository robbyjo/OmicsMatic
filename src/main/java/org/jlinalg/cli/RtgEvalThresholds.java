/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedReader;
import java.io.IOException;
import java.io.InputStreamReader;
import java.math.BigDecimal;
import java.math.MathContext;
import java.math.RoundingMode;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.LinkOption;
import java.nio.file.Path;
import java.nio.file.StandardOpenOption;
import java.util.regex.Pattern;
import java.util.zip.GZIPInputStream;

/** P247, locityper-bench/combine_vcfevals.py process_file, completed RTG directories only. */
final class RtgEvalThresholds {
    private static final String HEADER = "locus\ttool\tsample\ttype\ttotal_base\ttotal_call\tthreshold\tscore"
            + "\ttp_base\tfp\ttp_call\tfn\tprecision\trecall\tf1\n";
    private static final Pattern TAG = Pattern.compile("[A-Za-z0-9_+-]+");
    private static final int[] THRESHOLDS = {0, 1, 10};
    private static final MathContext PRECISION = new MathContext(10, RoundingMode.HALF_EVEN);

    private RtgEvalThresholds() {}

    static void write(Path eval, Path outputFile, String locus, String tool, String sample) throws IOException {
        for (String tag : new String[]{locus, tool, sample}) {
            if (tag == null || !TAG.matcher(tag).matches())
                throw new IOException("RTG locus, tool and sample must each match [A-Za-z0-9_+-]+");
        }
        if (!Files.isDirectory(eval, LinkOption.NOFOLLOW_LINKS))
            throw new IOException("Expected a completed RTG vcfeval directory");
        required(eval, "done");
        String prefix = locus + "\t" + tool + "\t" + sample + "\t";
        StringBuilder table = new StringBuilder(HEADER);
        append(required(eval, "snp_roc.tsv.gz"), prefix + "snps", table);
        append(required(eval, "non_snp_roc.tsv.gz"), prefix + "indels", table);
        append(required(eval, "weighted_roc.tsv.gz"), prefix + "all", table);
        Files.writeString(outputFile, table, StandardOpenOption.CREATE_NEW);
    }

    private static Path required(Path eval, String name) throws IOException {
        Path file = eval.resolve(name);
        if (!Files.isRegularFile(file, LinkOption.NOFOLLOW_LINKS))
            throw new IOException("Incomplete RTG vcfeval directory. Expected a regular file named " + name);
        return file;
    }

    private static void append(Path file, String prefix, StringBuilder table) throws IOException {
        // ROC 1.1 may repeat the global totals in each file. ROC 1.2 reports selection-specific
        // totals. Keep the numbers in each file and never infer them from the weighted curve.
        long baseline = -1, calls = -1;
        double[][] rows = new double[THRESHOLDS.length][];
        long line = 0;
        try (var input = Files.newInputStream(file);
             var gzip = new GZIPInputStream(input);
             var reader = new BufferedReader(new InputStreamReader(gzip, StandardCharsets.UTF_8))) {
            for (String s; (s = reader.readLine()) != null;) {
                ++line;
                if (s.startsWith("#total baseline variants:")) {
                    baseline = Long.parseLong(s.substring(s.indexOf(':') + 1).strip());
                } else if (s.startsWith("#total call variants:")) {
                    calls = Long.parseLong(s.substring(s.indexOf(':') + 1).strip());
                } else if (!s.startsWith("#") && !s.isBlank()) {
                    String[] fields = s.strip().split("\\s+");
                    // 3.8.4 SNP and non-SNP curves can omit FN and the three metrics.
                    if (fields.length < 4 || fields.length > 8)
                        throw new IOException("Invalid RTG ROC column count in " + file.getFileName() + " line " + line);
                    double[] row = new double[fields.length];
                    for (int j = 0; j < fields.length; ++j)
                        row[j] = j == 0 && fields[j].equals("None") ? Double.POSITIVE_INFINITY
                                : Double.parseDouble(fields[j]);
                    // Compare the unrounded score. The last qualifying row in file order wins.
                    for (int i = 0; i < THRESHOLDS.length; ++i)
                        if (row[0] >= THRESHOLDS[i]) rows[i] = row;
                }
            }
        } catch (NumberFormatException e) {
            throw new IOException("Invalid RTG ROC number in " + file.getFileName() + " line " + line, e);
        }
        if (baseline < 0 || calls < 0)
            throw new IOException("Missing or negative RTG variant totals in " + file.getFileName());
        for (int i = 0; i < THRESHOLDS.length; ++i) {
            table.append(prefix).append('\t').append(baseline).append('\t').append(calls)
                    .append('\t').append(THRESHOLDS[i]);
            double[] row = rows[i];
            if (row == null) {
                table.append("\tNA\t0\t0\t0\t").append(baseline).append("\tNA\tNA\tNA");
            } else {
                for (int j = 0; j < 8; ++j)
                    table.append('\t').append(j < row.length ? format(row[j]) : "NA");
            }
            table.append('\n');
        }
    }

    // Python float format .10g rounds the binary value before choosing decimal or scientific notation.
    private static String format(double value) {
        if (Double.isNaN(value)) return "nan";
        if (Double.isInfinite(value)) return value < 0 ? "-inf" : "inf";
        if (value == 0) return Double.compare(value, 0) < 0 ? "-0" : "0";
        BigDecimal rounded = new BigDecimal(value, PRECISION).stripTrailingZeros();
        int exponent = rounded.precision() - rounded.scale() - 1;
        if (exponent >= -4 && exponent < PRECISION.getPrecision()) return rounded.toPlainString();
        return rounded.scaleByPowerOfTen(-exponent).toPlainString() + (exponent < 0 ? "e-" : "e+")
                + (Math.abs(exponent) < 10 ? "0" : "") + Math.abs(exponent);
    }
}
