/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashSet;
import java.util.List;
import org.apache.commons.csv.CSVFormat;

/** Shared input for native operations, including quoted tables exported by prior runs. */
final class PheatmapMatrix {
    static ComplexHeatmapNative.Frame read(Path path) throws IOException {
        var format = CSVFormat.TDF.builder().setIgnoreSurroundingSpaces(false).get();
        try (var reader = IntogenTables.reader(path); var csv = format.parse(reader)) {
            var it = csv.iterator();
            if (!it.hasNext()) throw new IOException("Missing matrix header");
            var header = it.next().toList();
            if (header.size() < 2) throw new IOException("A matrix requires a row ID column and named data columns");
            var names = List.copyOf(header.subList(1,header.size()));
            if (names.stream().anyMatch(String::isBlank) || new HashSet<>(names).size() != names.size())
                throw new IOException("Column names must be unique and nonblank");
            var ids = new ArrayList<String>();
            var seen = new HashSet<String>();
            var rows = new ArrayList<String[]>();
            while (it.hasNext()) {
                var row = it.next();
                if (row.size() != header.size() || row.get(0).isBlank() || !seen.add(row.get(0)))
                    throw new IOException("Check field count and unique nonblank ID in matrix record " + row.getRecordNumber());
                ids.add(row.get(0));
                rows.add(row.toList().toArray(String[]::new));
            }
            if (ids.isEmpty()) throw new IOException("Supply at least one data row");
            return new ComplexHeatmapNative.Frame(header.get(0),names,ids,rows);
        }
    }
    private PheatmapMatrix() {}
}
