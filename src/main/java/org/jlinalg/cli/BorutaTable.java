/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPInputStream;
import org.apache.commons.csv.CSVFormat;
import org.apache.commons.csv.CSVParser;
import static java.nio.file.StandardOpenOption.CREATE_NEW;

/** Project requested columns before checking complete cases, as in P168. */
final class BorutaTable {
    private BorutaTable() {}

    private static final CSVFormat TSV = CSVFormat.TDF.builder().setRecordSeparator("\n")
            .setIgnoreSurroundingSpaces(false).setIgnoreEmptyLines(false).get();
    private static final CSVFormat INPUT = TSV.builder().setHeader().setSkipHeaderRecord(true).get();

    private static CSVParser parse(Path path, InputStream raw) throws IOException {
        var stream = path.toString().endsWith(".gz") ? new GZIPInputStream(raw) : raw;
        return INPUT.parse(new BufferedReader(new InputStreamReader(stream, StandardCharsets.UTF_8.newDecoder())));
    }

    private static boolean invalid(String name) {
        return name.isBlank() || name.codePoints().anyMatch(c -> Character.isISOControl(c)
                || c == 0x2028 || c == 0x2029);
    }

    static List<String> names(Path source) throws IOException {
        var requested = new LinkedHashSet<String>();
        try (var raw = Files.newInputStream(source); var rows = parse(source, raw)) {
            if (!rows.getHeaderNames().equals(List.of("feature")))
                throw new IOException("Use one column headed feature in " + source);
            for (var row : rows) {
                String name = row.get(0);
                if (!row.isConsistent() || invalid(name) || name.equals("id") || name.equals("response")
                        || !requested.add(name))
                    throw new IOException("Supply one unique predictor name per row in " + source
                            + ". Check data row " + row.getRecordNumber());
            }
        } catch (UncheckedIOException | IllegalArgumentException e) {
            throw new IOException("Check UTF-8 encoding, header and TSV quoting in " + source, e);
        }
        if (requested.isEmpty()) throw new IOException("Supply at least one feature in " + source);
        return List.copyOf(requested);
    }

    static ForestTable.Data prepare(Path train, Path featureList, Path temp, Path dir, boolean classification,
                                    boolean omit, List<String> warnings) throws IOException {
        if (featureList == null && !omit) return ForestTable.prepare(train, null, temp, classification);
        var requested = featureList == null ? null : names(featureList);
        var dropped = new ArrayList<String>();
        Path projected = Files.createTempFile(temp, "projected-", ".tsv");
        try {
            project(train, requested, projected, omit, dropped, warnings);
            var data = ForestTable.prepare(projected, null, temp, classification);
            if (omit) {
                try (var out = TSV.print(Files.newBufferedWriter(dir.resolve("omitted.tsv"), CREATE_NEW))) {
                    out.printRecord("id");
                    for (String id : dropped) out.printRecord(id);
                }
                if (!dropped.isEmpty())
                    warnings.add("Omitted " + dropped.size() + " rows with missing response or selected predictors. "
                            + "Check omitted.tsv and verify the retained sample before interpretation.");
            }
            return data;
        } finally {
            Files.deleteIfExists(projected);
        }
    }

    private static List<String> select(List<String> header, List<String> requested, List<String> warnings)
            throws IOException {
        var available = new HashSet<>(header);
        if (header.size() < 3 || !header.get(0).equals("id") || !header.get(1).equals("response")
                || header.size() != available.size() || header.stream().anyMatch(BorutaTable::invalid))
            throw new IOException("Start the table with id, response and unique nonblank predictor names");
        if (requested == null) return header;
        var selected = new ArrayList<>(header.subList(0, 2));
        var absent = new ArrayList<String>();
        for (String name : requested) {
            if (available.contains(name)) selected.add(name);
            else absent.add(name);
        }
        if (!absent.isEmpty())
            warnings.add("Requested features absent from the input were excluded. Check the feature list for "
                    + String.join(", ", absent) + ".");
        if (selected.size() == 2) throw new IOException("No requested feature matches a training predictor");
        return selected;
    }

    private static boolean missing(String value) {
        String token = value.strip();
        return token.isEmpty() || token.equals("NA") || token.equals("NaN");
    }

    private static void project(Path train, List<String> requested, Path projected, boolean omit,
                                List<String> dropped, List<String> warnings) throws IOException {
        try (var raw = Files.newInputStream(train);
             var table = parse(train, raw);
             var out = TSV.print(Files.newBufferedWriter(projected))) {
            var columns = select(table.getHeaderNames(), requested, warnings);
            out.printRecord(columns);
            var ids = new HashSet<String>();
            var values = new String[columns.size()];
            for (var row : table) {
                if (!row.isConsistent())
                    throw new IOException("Check training field count at data row " + row.getRecordNumber());
                String id = row.get(0);
                if (invalid(id) || !ids.add(id))
                    throw new IOException("Use unique nonblank ids including omitted rows. Check data row "
                            + row.getRecordNumber());
                values[0] = id;
                boolean drop = false;
                for (int j = 1; j < columns.size(); j++) {
                    values[j] = row.get(columns.get(j));
                    if (omit && missing(values[j])) {
                        drop = true;
                        break;
                    }
                }
                if (drop) dropped.add(id);
                else out.printRecord((Object[]) values);
            }
        } catch (UncheckedIOException | IllegalArgumentException e) {
            throw new IOException("Check UTF-8 encoding, header and TSV quoting in " + train, e);
        }
    }
}
