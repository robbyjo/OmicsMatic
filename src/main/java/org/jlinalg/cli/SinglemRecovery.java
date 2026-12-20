/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.math.BigInteger;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;

/** P054 community recovery. Each sample pools both domain counts before division. */
final class SinglemRecovery {
    private SinglemRecovery() {}

    private static final class Counts {
        int domains;
        BigInteger found = BigInteger.ZERO, missing = BigInteger.ZERO;
    }

    private static IOException invalid(long line) {
        return new IOException("Invalid bin-only appraisal at line " + line
                + ". Check domains, integer counts and percent_binned rounded to one decimal.");
    }

    private static BigInteger count(String value, long line) throws IOException {
        if (value.length() > 309 || !value.matches("[0-9]+")) throw invalid(line);
        return new BigInteger(value);
    }

    static long calculate(Path file, Path out, List<String> warnings) throws IOException {
        var samples = new LinkedHashMap<String, Counts>();
        Set<String> summaries = new HashSet<>();
        try (var input = FollowupSupport.textReader(file)) {
            if (!"sample\tdomain\tnum_binned\tnum_not_found\tpercent_binned".equals(input.readLine()))
                throw new IOException("Use the SingleM bin-only appraisal.tsv header.");
            long line = 1;
            for (String row; (row = input.readLine()) != null;) {
                line++;
                String[] f = row.split("\t", -1);
                if (f.length != 5 || f[0].isBlank() || !f[0].equals(f[0].strip())
                        || f[0].chars().anyMatch(Character::isISOControl)) throw invalid(line);
                int bit = switch (f[1]) {
                    case "d__Archaea" -> 1;
                    case "d__Bacteria" -> 2;
                    default -> throw invalid(line);
                };
                boolean summary = f[0].equals("average") || f[0].equals("total");
                if (summary && !summaries.add(f[0] + f[1])) throw invalid(line);
                if (f[0].equals("average")) {
                    for (int i = 2; i <= 4; i++)
                        if (!f[i].equals("nan") && (!f[i].matches("[0-9]{1,309}\\.[0-9]")
                                || !Double.isFinite(Double.parseDouble(f[i]))
                                || (i == 4 && Double.parseDouble(f[i]) > 100))) throw invalid(line);
                    continue;
                }
                BigInteger found = count(f[2], line), missing = count(f[3], line);
                if (!SinglemAppraise.percent(found, missing).equals(f[4])) throw invalid(line);
                if (summary) continue;
                Counts c = samples.computeIfAbsent(f[0], x -> new Counts());
                if ((c.domains & bit) != 0) throw new IOException("Duplicate sample and domain at line " + line);
                c.domains |= bit;
                c.found = c.found.add(found);
                c.missing = c.missing.add(missing);
            }
        }

        double[] values = new double[samples.size()];
        int n = 0;
        double mean = 0, squares = 0;
        try (var writer = Files.newBufferedWriter(out.resolve("recovery.tsv"))) {
            writer.write("sample\ttotal_num_binned\ttotal_num_not_found\ttotal\tprokaryotic_cov\n");
            for (var entry : samples.entrySet()) {
                Counts c = entry.getValue();
                if (c.domains != 3) throw new IOException("Supply both domains for sample " + entry.getKey());
                BigInteger total = c.found.add(c.missing);
                double value = Double.NaN;
                if (total.signum() > 0) {
                    value = 100 * c.found.doubleValue() / total.doubleValue();
                    if (!Double.isFinite(value) || !Double.isFinite(total.doubleValue()))
                        throw new IOException("Coverage overflow. Check sample " + entry.getKey());
                    values[n++] = value;
                    double difference = value - mean;
                    mean += difference / n;
                    squares += difference * (value - mean);
                }
                writer.write(entry.getKey() + "\t" + c.found + "\t" + c.missing + "\t" + total + "\t" + value + "\n");
            }
        }
        int zero = values.length - n;
        if (zero > 0) warnings.add(zero + " samples had zero total coverage. Their percentages are NaN and excluded "
                + "from the summary. Review recovery.tsv before using these results.");
        Arrays.sort(values, 0, n);
        double median = n == 0 ? Double.NaN : (values[(n - 1) / 2] + values[n / 2]) / 2;
        Files.writeString(out.resolve("summary.tsv"), "metric\tvalue\nsamples\t" + samples.size()
                + "\nestimable_samples\t" + n + "\nzero_coverage\t" + zero
                + "\nmean_percent\t" + (n == 0 ? Double.NaN : mean) + "\nmedian_percent\t" + median
                + "\nsd_percent\t" + (n < 2 ? Double.NaN : Math.sqrt(squares / (n - 1))) + "\n");
        return n;
    }
}
