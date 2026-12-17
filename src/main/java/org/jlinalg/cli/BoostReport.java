/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.UncheckedIOException;
import java.math.BigDecimal;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.HashSet;
import java.util.List;
import java.util.Map;
import org.apache.commons.csv.CSVFormat;
import org.apache.commons.csv.CSVRecord;
import static java.nio.file.StandardOpenOption.CREATE_NEW;

/** Internal consistency of P083's single-label classification reports, exported without support. */
final class BoostReport {
    private BoostReport() {}

    private static final double TOLERANCE = 1e-12;
    private static final CSVFormat CSV = CSVFormat.DEFAULT.builder().setIgnoreEmptyLines(false).get();
    private static final List<String> HEADER = List.of("", "precision", "recall", "f1-score");
    private static final List<String> SUMMARY = List.of("accuracy", "macro avg", "weighted avg");
    private record Scores(double precision, double recall, double f1) {}

    static void evaluate(Path input, Path dir, Map<String,Object> meta, List<String> warnings)
            throws IOException {
        var labels = new HashSet<String>();
        double precision = 0, recall = 0, f1 = 0;
        var summary = new Scores[SUMMARY.size()];
        int next = 0;
        try (var reader = Files.newBufferedReader(input); var parser = CSV.parse(reader)) {
            var rows = parser.iterator();
            if (!rows.hasNext() || !rows.next().toList().equals(HEADER))
                throw new IOException("Use the CSV header ,precision,recall,f1-score with an unnamed label column");
            while (rows.hasNext()) {
                CSVRecord row = rows.next();
                if (row.size() != HEADER.size())
                    throw new IOException("Expected four columns at record " + row.getRecordNumber());
                String label = row.get(0);
                Scores scores = new Scores(score(row, 1), score(row, 2), score(row, 3));
                if (SUMMARY.contains(label) || next > 0) {
                    if (next == summary.length || !label.equals(SUMMARY.get(next)))
                        throw new IOException("End the CSV with accuracy, macro avg and weighted avg in that order");
                    summary[next++] = scores;
                    continue;
                }
                if (label.isBlank() || label.chars().anyMatch(Character::isISOControl) || !labels.add(label))
                    throw new IOException("Expected a distinct nonblank class label at record " + row.getRecordNumber());
                double p = scores.precision(), r = scores.recall();
                if ((p == 0) != (r == 0))
                    throw new IOException("Inconsistent zero precision and recall at record " + row.getRecordNumber());
                double low = Math.min(p, r), high = Math.max(p, r);
                double harmonic = high == 0 ? 0 : 2 * low / (1 + low / high);
                check(scores.f1(), harmonic, "class F1 at record " + row.getRecordNumber());
                precision += p;
                recall += r;
                f1 += harmonic;
            }
        } catch (UncheckedIOException ex) {
            throw ex.getCause();
        }
        int count = labels.size();
        if (count < 2 || next != summary.length)
            throw new IOException("Supply at least two classes followed by accuracy, macro avg and weighted avg");
        precision /= count;
        recall /= count;
        f1 /= count;
        Scores macro = summary[1], weighted = summary[2];
        check(macro.precision(), precision, "macro precision");
        check(macro.recall(), recall, "macro recall");
        check(macro.f1(), f1, "macro F1");
        // Pandas broadcasts the scalar accuracy across all three columns of the transposed report.
        double accuracy = summary[0].precision();
        check(summary[0].recall(), accuracy, "accuracy row");
        check(summary[0].f1(), accuracy, "accuracy row");
        check(weighted.recall(), accuracy, "weighted recall versus accuracy");

        try (var writer = Files.newBufferedWriter(dir.resolve("summary.tsv"), CREATE_NEW);
             var out = CSVFormat.TDF.builder().setRecordSeparator('\n').get().print(writer)) {
            out.printRecord("classes", "macro_precision", "macro_recall", "macro_f1", "reported_accuracy",
                    "reported_weighted_precision", "reported_weighted_recall", "reported_weighted_f1");
            out.printRecord(count, precision, recall, f1, accuracy,
                    weighted.precision(), weighted.recall(), weighted.f1());
        }
        meta.put("classes", count);
        meta.put("absolute_tolerance", TOLERANCE);
        meta.put("support_available", false);
        warnings.add("This report omits class support. Only class F1, macro averages and consistency of "
                + "accuracy with weighted recall were checked. Supply observed and predicted labels to verify "
                + "counts, per-class precision and recall, accuracy and weighted scores independently.");
    }

    private static double score(CSVRecord row, int column) throws IOException {
        try {
            BigDecimal value = new BigDecimal(row.get(column));
            double result = value.doubleValue();
            if (value.signum() >= 0 && value.compareTo(BigDecimal.ONE) <= 0
                    && (result != 0 || value.signum() == 0)
                    && (result != 1 || value.compareTo(BigDecimal.ONE) == 0))
                return result;
        } catch (NumberFormatException ignored) {
            // Give the same location and remedy for malformed and out-of-range scores.
        }
        throw new IOException("Expected a decimal " + HEADER.get(column)
                + " in [0,1] at record " + row.getRecordNumber());
    }

    private static void check(double reported, double expected, String field) throws IOException {
        if (Math.abs(reported - expected) > TOLERANCE)
            throw new IOException("Inconsistent " + field + ". Use full-precision scores and zero for undefined ratios");
    }
}
