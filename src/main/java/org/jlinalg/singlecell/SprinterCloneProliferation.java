/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.singlecell;

import java.io.BufferedReader;
import java.io.BufferedWriter;
import java.io.IOException;
import java.io.InputStreamReader;
import java.io.OutputStream;
import java.io.OutputStreamWriter;
import java.nio.charset.StandardCharsets;
import java.nio.file.AtomicMoveNotSupportedException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.StandardCopyOption;
import java.util.Arrays;
import java.util.Comparator;
import java.util.HashSet;
import java.util.List;
import java.util.Locale;
import java.util.TreeMap;
import java.util.zip.GZIPInputStream;
import java.util.zip.GZIPOutputStream;

/**
 * Observed clone proliferation fractions from existing single-cell phase annotations,
 * following the definitions in Extended Data Figures 9 and 10 of doi:10.1038/s41588-024-01989-z.
 * Cell-cycle inference and uncertainty resampling are separate analyses.
 */
public final class SprinterCloneProliferation {
    private SprinterCloneProliferation() {}

    public record Summary(long inputCells, long includedCells, long unassignedCells,
                          long unclassifiedCells, int groups) {}

    private record Group(String sample, String cloneId) {}
    private record Cell(String sample, String id) {}
    private static final class Counts {
        long g1, s, g2;
    }

    /**
     * Summarize one row per cell. Explicit column names override defaults. Null names
     * select the published P079 or SPRINTER output schema. The single-sample fallback
     * uses a blank SAMPLE field. Clone and cell IDs are preserved as text.
     * Missing clone takes precedence in exclusion counts. A missing or unresolved
     * phase on an assigned cell is excluded from the numerator and denominator.
     */
    public static Summary summarize(Path input, Path output, String sampleColumn, String cellColumn,
                                    String cloneColumn, String phaseColumn) throws IOException {
        if (Files.exists(output) && Files.isSameFile(input, output)) {
            throw new IOException("Select a clone summary output different from the annotation input.");
        }
        var counts = new TreeMap<Group, Counts>(Comparator.comparing(Group::sample).thenComparing(Group::cloneId));
        var seen = new HashSet<Cell>();
        long included = 0, unassigned = 0, unclassified = 0;
        try (var file = Files.newInputStream(input);
             var reader = new BufferedReader(new InputStreamReader(isGzip(input) ? new GZIPInputStream(file) : file,
                     StandardCharsets.UTF_8))) {
            String header = reader.readLine();
            if (header == null) throw new IOException("Empty annotation input. Provide a header and one row per cell.");
            var columns = Arrays.asList(header.replaceFirst("^\uFEFF", "").split("\t", -1));
            if (new HashSet<>(columns).size() != columns.size()) throw new IOException("Duplicate annotation column name.");
            int sample = column(columns, sampleColumn, true, "SAMPLE", "TUMOUR");
            int cell = column(columns, cellColumn, false, "CELL");
            int clone = column(columns, cloneColumn, false, "PREDICTED_CLONE", "SPRINTER_CLONE", "MERGED_CLONE");
            int phase = column(columns, phaseColumn, false, "PREDICTED_PHASE", "SPRINTER_PHASE");
            if (new HashSet<>(List.of(sample, cell, clone, phase)).size() != 4) {
                throw new IOException("Select separate sample, cell, clone and phase columns.");
            }
            long lineNumber = 1;
            String line;
            while ((line = reader.readLine()) != null) {
                lineNumber++;
                String[] row = line.split("\t", -1);
                if (row.length != columns.size()) throw new IOException("Wrong number of columns on line " + lineNumber);
                String sampleId = sample < 0 ? "" : row[sample];
                if (sample >= 0 && missing(sampleId)) throw new IOException("Missing sample ID on line " + lineNumber);
                if (missing(row[cell])) throw new IOException("Missing cell ID on line " + lineNumber);
                if (!seen.add(new Cell(sampleId, row[cell]))) {
                    throw new IOException("Duplicate cell ID within sample on line " + lineNumber + ": " + row[cell]);
                }
                if (missing(row[clone])) {
                    unassigned++;
                    continue;
                }
                String label = row[phase];
                if (missing(label) || label.equals("G1_G2")) {
                    unclassified++;
                    continue;
                }
                var group = counts.computeIfAbsent(new Group(sampleId, row[clone]), key -> new Counts());
                switch (label) {
                    case "G1" -> group.g1++;
                    case "S" -> group.s++;
                    case "G2" -> group.g2++;
                    default -> throw new IOException("Unrecognized cell-cycle phase on line " + lineNumber + ": " + label);
                }
                included++;
            }
        }
        if (seen.isEmpty()) throw new IOException("Annotation input contains a header and zero cells.");
        Path destination = output.toAbsolutePath();
        Path staging = Files.createTempFile(destination.getParent(), ".sprinter-clone-", ".tmp");
        try {
            try (var file = Files.newOutputStream(staging);
                 OutputStream stream = isGzip(destination) ? new GZIPOutputStream(file) : file;
                 var writer = new BufferedWriter(new OutputStreamWriter(stream, StandardCharsets.UTF_8))) {
                writer.write("SAMPLE\tCLONE\tN_CELLS\tN_G1\tN_S\tN_G2\tS_FRACTION\tG2_FRACTION\tS_G2_FRACTION\tG2_S_RATIO\n");
                for (var entry : counts.entrySet()) {
                    var group = entry.getKey();
                    var n = entry.getValue();
                    long total = n.g1 + n.s + n.g2;
                    writer.write(String.join("\t", group.sample(), group.cloneId(), Long.toString(total),
                            Long.toString(n.g1), Long.toString(n.s), Long.toString(n.g2),
                            Double.toString((double) n.s / total), Double.toString((double) n.g2 / total),
                            Double.toString((double) (n.s + n.g2) / total), Double.toString((double) n.g2 / n.s)));
                    writer.write('\n');
                }
            }
            try {
                Files.move(staging, destination, StandardCopyOption.ATOMIC_MOVE, StandardCopyOption.REPLACE_EXISTING);
            } catch (AtomicMoveNotSupportedException e) {
                Files.move(staging, destination, StandardCopyOption.REPLACE_EXISTING);
            }
        } finally {
            Files.deleteIfExists(staging);
        }
        return new Summary(seen.size(), included, unassigned, unclassified, counts.size());
    }

    private static int column(List<String> columns, String requested, boolean optional, String... aliases)
            throws IOException {
        String[] candidates = requested == null ? aliases : new String[] {requested};
        int found = -1;
        for (String name : candidates) {
            int index = columns.indexOf(name);
            if (index >= 0) {
                if (found >= 0) throw new IOException("Select a column explicitly; both " + columns.get(found)
                        + " and " + name + " are present.");
                found = index;
            }
        }
        if (found < 0 && (requested != null || !optional)) {
            throw new IOException("Missing annotation column. Expected " + String.join(" or ", candidates));
        }
        return found;
    }

    private static boolean missing(String value) {
        return value.isBlank() || value.equals("NA") || value.equalsIgnoreCase("NaN");
    }

    private static boolean isGzip(Path file) {
        return file.getFileName().toString().toLowerCase(Locale.ROOT).endsWith(".gz");
    }
}
