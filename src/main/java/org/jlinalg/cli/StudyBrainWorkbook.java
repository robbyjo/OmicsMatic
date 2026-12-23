/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** Raw source fields from P183. Keep spreadsheet strings, including NA, at their published precision. */
final class StudyBrainWorkbook {
    private StudyBrainWorkbook() {}

    static final String SHA = "eaf581e1bedb4e451610a9d96a235564b80e2b92d73e47f98589b06a9d033e70";

    static void run(Path input, Path dir, List<String> warnings) throws IOException {
        var pin = AnalysisFileSupport.Pin.read(input);
        if (!SHA.equals(pin.sha256()))
            throw new IOException("SHA-256 mismatch. Restore the original P183 mmc2.xlsx workbook from PMC12824624.");
        StudyBrainCounts audit = new StudyBrainCounts();
        try (var book = new DeepRipeWorkbook(input)) {
            var s4 = read(book, "Table S4", 141, 15, dir, "s4.tsv");
            var s5 = read(book, "Table S5", 7767, 15, dir, "s5.tsv");
            var s6 = read(book, "Table S6", 10, 25, dir, "s6.tsv");
            pin.check();
            audit.run(s4, s5, s6, dir, warnings);
        }
        pin.check();
    }

    private static List<String[]> read(DeepRipeWorkbook book, String name, int expected, int width,
                                       Path dir, String file) throws IOException {
        var rows = new ArrayList<String[]>(expected + 2);
        book.rows(name, (row, cells) -> {
            if (row != rows.size() + 1 || row > expected + 2)
                throw new IOException("Unexpected row order at " + name + "!" + row);
            if (row > 1 && (cells.size() < width || cells.subList(width, cells.size()).stream().anyMatch(v -> !v.isEmpty())))
                throw new IOException("Unexpected columns at " + name + "!" + row);
            rows.add(cells.subList(0, Math.min(width, cells.size())).toArray(String[]::new));
        });
        if (rows.size() != expected + 2 || !"trait_name".equals(rows.get(1)[0]))
            throw new IOException("Incomplete P183 worksheet " + name);
        var data = rows.subList(2, rows.size());
        try (var out = output(dir, file, rows.get(1))) {
            for (var row : data) out.printRecord((Object[]) row);
        }
        return data;
    }
}
