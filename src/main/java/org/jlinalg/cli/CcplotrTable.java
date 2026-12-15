/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import org.apache.commons.csv.CSVFormat;
import org.apache.commons.csv.CSVParser;
import org.apache.commons.csv.CSVRecord;
import org.apache.commons.csv.DuplicateHeaderMode;

/** Header-indexed UTF-8 interaction and expression tables, including quoted fields and gzip inputs. */
final class CcplotrTable {
    private CcplotrTable() {}

    static CSVParser open(Path path, String... required) throws IOException {
        var reader = GwasE2gTsv.open(path);
        try {
            var parser = CSVFormat.RFC4180.builder().setDelimiter('\t').setHeader()
                    .setSkipHeaderRecord(true).setIgnoreEmptyLines(true)
                    .setDuplicateHeaderMode(DuplicateHeaderMode.DISALLOW).get().parse(reader);
            for (String name : required) {
                if (!parser.getHeaderNames().contains(name)) throw new IOException(path + " needs column '" + name + "'");
            }
            return parser;
        } catch (IOException | RuntimeException e) {
            reader.close();
            throw e;
        }
    }

    static void checkWidth(CSVRecord row) throws IOException {
        if (!row.isConsistent()) throw new IOException("Wrong number of TSV fields on data row " + row.getRecordNumber());
    }

    static boolean missing(String text) {
        return text.isEmpty() || text.equals("NA") || text.equals("NaN");
    }

    static double number(CSVRecord row, String name) throws IOException {
        String token = row.get(name).strip();
        if (missing(token)) return Double.NaN;
        try {
            double value = Double.parseDouble(token);
            if (Double.isFinite(value)) return value;
        } catch (NumberFormatException ignored) {}
        throw new IOException("Expected a finite number or NA in '" + name + "' on data row " + row.getRecordNumber());
    }

    static void checkLabel(String name) throws IOException {
        if (missing(name) || name.contains("|") || name.chars().anyMatch(Character::isISOControl))
            throw new IOException("Use nonempty cell and gene names without pipe delimiters or control characters");
    }
}
