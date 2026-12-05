/* Copyright (C) 2026 JLinAlg contributors
 * SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.sequence;

import java.io.BufferedReader;
import java.io.BufferedWriter;
import java.io.IOException;
import java.io.InputStream;
import java.io.InputStreamReader;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import java.util.regex.Pattern;
import java.util.zip.GZIPInputStream;

/** Matrix method of Biostrings::reverseComplement, with the TSV dimension labels retained. */
public final class BiostringsMotif {
    private BiostringsMotif() { }

    private static final Pattern NUMBER = Pattern.compile(
            "[+-]?(?:[0-9]+(?:\\.[0-9]*)?|\\.[0-9]+)(?:[eE][+-]?[0-9]+)?|NA|NaN|[+-]?Inf(?:inity)?");

    /** Shape of the numeric matrix, excluding its row and column labels. */
    public record Summary(int rows, int columns) { }

    /**
     * Reverse the data vector of a numeric R matrix and restore its dimension names.
     * Every row keeps its original label, including when the input base order is unusual.
     * Values retain their original numeric spelling. A .gz suffix denotes gzip input.
     * @param matrix UTF-8 TSV with one header and the row label in the first field
     * @param output destination for the plain UTF-8 TSV (can be an empty staging file)
     * @return the input and output shape
     * @throws IOException if the matrix is malformed or a file operation fails
     */
    public static Summary reverseComplement(Path matrix, Path output) throws IOException {
        if (Files.exists(output) && Files.isSameFile(matrix, output)) {
            throw new IOException("Choose a matrix output different from the input.");
        }
        String header;
        int columns;
        List<String[]> rows = new ArrayList<>();
        try (InputStream raw = Files.newInputStream(matrix);
             InputStream input = matrix.getFileName().toString().endsWith(".gz") ? new GZIPInputStream(raw) : raw;
             BufferedReader reader = new BufferedReader(new InputStreamReader(input, StandardCharsets.UTF_8.newDecoder()))) {
            header = reader.readLine();
            if (header == null) throw new IOException("Supply a matrix TSV with a header row.");
            columns = header.split("\t", -1).length - 1;
            String line;
            while ((line = reader.readLine()) != null) {
                String[] row = line.split("\t", -1);
                int lineNumber = rows.size() + 2;
                if (row.length != columns + 1) {
                    throw new IOException("Matrix line " + lineNumber + " must contain a row label and "
                            + columns + " numeric fields.");
                }
                for (int j = 1; j < row.length; j++) {
                    if (!NUMBER.matcher(row[j]).matches()) {
                        throw new IOException("Supply a number or NA at matrix line " + lineNumber + ", field " + (j + 1) + ".");
                    }
                }
                rows.add(row);
            }
        }
        try (BufferedWriter writer = Files.newBufferedWriter(output, StandardCharsets.UTF_8)) {
            writer.write(header);
            writer.write('\n');
            for (int i = 0; i < rows.size(); i++) {
                writer.write(rows.get(i)[0]);
                String[] opposite = rows.get(rows.size() - 1 - i);
                for (int j = columns; j >= 1; j--) {
                    writer.write('\t');
                    writer.write(opposite[j]);
                }
                writer.write('\n');
            }
        }
        return new Summary(rows.size(), columns);
    }
}
