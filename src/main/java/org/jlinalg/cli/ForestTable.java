/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.math.BigDecimal;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPInputStream;
import org.apache.commons.csv.CSVFormat;
import org.apache.commons.csv.CSVRecord;
import static java.nio.file.StandardOpenOption.CREATE_NEW;

/** Keep identifiers and labels in Java. The R worker receives only aliases and numeric columns. */
final class ForestTable {
    record Data(List<String> ids, List<String> responses, List<String> external,
                List<String> features, List<String> levels) {
        Data {
            ids = List.copyOf(ids);
            responses = List.copyOf(responses);
            external = List.copyOf(external);
            features = List.copyOf(features);
            levels = List.copyOf(levels);
        }
    }

    // Do not silently trim distinct identifiers or skip empty observations.
    private static final CSVFormat TSV = CSVFormat.TDF.builder().setHeader().setSkipHeaderRecord(true)
            .setIgnoreSurroundingSpaces(false).setIgnoreEmptyLines(false).get();
    private static final int MAX_CLASSES = 32;

    private final boolean classification;
    private final List<String> ids = new ArrayList<>();
    private final List<String> responses = new ArrayList<>();
    private final List<String> external = new ArrayList<>();
    private final Set<String> seen = new HashSet<>();
    private final Map<String,Integer> classes = new LinkedHashMap<>();
    private final int[] counts = new int[MAX_CLASSES];
    private final DoubleSummaryStatistics outcomes = new DoubleSummaryStatistics();
    private List<String> features;

    private ForestTable(boolean classification) {
        this.classification = classification;
    }

    static Data prepare(Path train, Path predict, Path dir, boolean classification) throws IOException {
        var table = new ForestTable(classification);
        Path training = dir.resolve("train.tsv"), prediction = dir.resolve("predict.tsv");
        boolean wroteTrain = false, wrotePredict = false, complete = false;
        try {
            try (var out = Files.newBufferedWriter(training, CREATE_NEW)) {
                wroteTrain = true;
                table.write(train, out, true);
                table.checkTraining();
            }
            if (predict != null) {
                try (var out = Files.newBufferedWriter(prediction, CREATE_NEW)) {
                    wrotePredict = true;
                    table.write(predict, out, false);
                    if (table.external.isEmpty()) throw new IOException("Supply at least one prediction row");
                }
            }
            var result = new Data(table.ids, table.responses, table.external, table.features,
                    List.copyOf(table.classes.keySet()));
            complete = true;
            return result;
        } finally {
            if (!complete) {
                if (wrotePredict) Files.deleteIfExists(prediction);
                if (wroteTrain) Files.deleteIfExists(training);
            }
        }
    }

    private void write(Path source, BufferedWriter out, boolean training) throws IOException {
        try (var raw = Files.newInputStream(source);
             var reader = new BufferedReader(new InputStreamReader(
                     source.toString().endsWith(".gz") ? new GZIPInputStream(raw) : raw,
                     StandardCharsets.UTF_8.newDecoder()));
             var table = TSV.parse(reader)) {
            columns(table.getHeaderNames(), training);
            out.write(training ? "id\tresponse" : "id");
            for (int i = 1; i <= features.size(); i++) out.write("\tX" + i);
            out.write('\n');
            List<String> order = training ? ids : external;
            for (var row : table) {
                if (!row.isConsistent())
                    throw new IOException("Check field count in " + source + " at data row " + row.getRecordNumber());
                String id = row.get(0);
                if (invalid(id) || !seen.add(id))
                    throw new IOException("Use unique nonblank ids across both tables. Check " + source
                            + " at data row " + row.getRecordNumber());
                order.add(id);
                out.write((training ? "R" : "E") + order.size());
                if (training) {
                    out.write('\t');
                    out.write(response(row));
                }
                for (String name : features) {
                    String value = row.get(name);
                    numeric(value, name, row.getRecordNumber());
                    out.write('\t');
                    out.write(value);
                }
                out.write('\n');
            }
        } catch (UncheckedIOException ex) {
            throw new IOException("Check UTF-8 encoding and TSV quoting in " + source, ex.getCause());
        } catch (IllegalArgumentException ex) {
            throw new IOException("Check column names and fields in " + source, ex);
        }
    }

    private void columns(List<String> header, boolean training) throws IOException {
        if (header.stream().anyMatch(ForestTable::invalid) || new HashSet<>(header).size() != header.size())
            throw new IOException("Supply unique nonblank column names without control characters");
        if (training) {
            if (header.size() < 3 || !header.get(0).equals("id") || !header.get(1).equals("response"))
                throw new IOException("Start the training table with id, response and at least one numeric predictor");
            features = List.copyOf(header.subList(2, header.size()));
        } else if (header.size() != features.size() + 1 || !header.get(0).equals("id")
                || !new HashSet<>(header).containsAll(features)) {
            throw new IOException("Start the prediction table with id and include exactly the training predictors");
        }
    }

    private static boolean invalid(String value) {
        return value.isBlank() || value.codePoints().anyMatch(c -> Character.isISOControl(c)
                || c == 0x2028 || c == 0x2029);
    }

    private static double numeric(String token, String name, long row) throws IOException {
        try {
            double value = Double.parseDouble(token);
            BigDecimal decimal = new BigDecimal(token);
            if (Double.isFinite(value) && (value != 0 || decimal.signum() == 0)) return value;
        } catch (NumberFormatException ignored) {}
        throw new IOException("Supply a finite decimal within double range in " + name + " at data row " + row);
    }

    private String response(CSVRecord row) throws IOException {
        String value = row.get(1);
        if (invalid(value) || value.strip().equals("NA"))
            throw new IOException("Missing or invalid response at data row " + row.getRecordNumber());
        responses.add(value);
        if (!classification) {
            outcomes.accept(numeric(value, "response", row.getRecordNumber()));
            return value;
        }
        int index = classes.computeIfAbsent(value, key -> classes.size());
        if (index >= MAX_CLASSES) throw new IOException("Use at most " + MAX_CLASSES + " response classes");
        counts[index]++;
        return "C" + (index + 1);
    }

    private void checkTraining() throws IOException {
        if (ids.size() < 4) throw new IOException("Supply at least four training observations");
        if (classification) {
            if (classes.size() < 2) throw new IOException("Supply at least two response classes");
            for (int i = 0; i < classes.size(); i++)
                if (counts[i] < 2) throw new IOException("Supply at least two observations in each response class");
        } else if (!(outcomes.getMin() < outcomes.getMax())) {
            throw new IOException("Use varying numeric regression responses");
        }
    }
}
