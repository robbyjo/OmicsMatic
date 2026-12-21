/* Copyright (C) 2026 JLinAlg contributors
 * SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Collections;
import java.util.HashMap;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.StringTokenizer;
import java.util.regex.Pattern;

/** Reads a REGENIE step-1 LOCO file in the caller's eligible sample order. */
final class RegenieLoco {
    private RegenieLoco() {}

    private static final Pattern DECIMAL = Pattern.compile(
            "[+-]?(?:[0-9]++(?:\\.[0-9]*+)?|\\.[0-9]++)(?:[Ee][+-]?[0-9]++)?");

    /** Keys are exact upstream FID_IID tokens. The caller checks pair identity and chromosome coverage. */
    static Map<Integer, double[]> read(Path path, List<String> keys) throws IOException {
        if (keys.isEmpty()) throw new IOException("LOCO selection requires eligible samples");
        var rows = new LinkedHashMap<Integer, double[]>();
        var decimal = DECIMAL.matcher("");
        try (var reader = Files.newBufferedReader(path)) {
            int[] destination = projection(reader.readLine(), keys);
            int lineNumber = 1;
            for (String line; (line = reader.readLine()) != null;) {
                lineNumber++;
                var fields = new StringTokenizer(line);
                if (!fields.hasMoreTokens()) throw new IOException("Empty LOCO row at line " + lineNumber);
                String label = fields.nextToken();
                if (!label.matches("[1-9]|1[0-9]|2[0-3]"))
                    throw new IOException("Expected LOCO chromosome 1 through 23 at line " + lineNumber);
                int chromosome = Integer.parseInt(label);
                if (rows.containsKey(chromosome))
                    throw new IOException("Duplicate LOCO chromosome " + chromosome);
                double[] values = new double[keys.size()];
                for (int col = 0; col < destination.length; col++) {
                    if (!fields.hasMoreTokens()) throw new IOException("Short LOCO row at line " + lineNumber);
                    String token = fields.nextToken();
                    int target = destination[col];
                    if (token.equals("NA")) {
                        if (target >= 0) throw new IOException("Missing eligible LOCO prediction at line "
                                + lineNumber + ", column " + (col + 2));
                        continue;
                    }
                    double value = decimal.reset(token).matches() ? Double.parseDouble(token) : Double.NaN;
                    if (!Double.isFinite(value)) throw new IOException("Invalid LOCO prediction at line "
                            + lineNumber + ", column " + (col + 2));
                    if (target >= 0) values[target] = value;
                }
                if (fields.hasMoreTokens()) throw new IOException("Long LOCO row at line " + lineNumber);
                rows.put(chromosome, values);
            }
        }
        if (rows.isEmpty()) throw new IOException("LOCO file has no chromosome predictions");
        return Collections.unmodifiableMap(rows);
    }

    // Build the column permutation once. Only this int array survives header processing.
    private static int[] projection(String header, List<String> keys) throws IOException {
        if (header == null) throw new IOException("Empty LOCO file");
        var fields = new StringTokenizer(header);
        if (!fields.hasMoreTokens() || !fields.nextToken().equals("FID_IID"))
            throw new IOException("LOCO header must begin with FID_IID");
        var index = new HashMap<String, Integer>();
        int next = 0;
        for (String key : keys) {
            if (key == null || key.isBlank() || index.put(key, next++) != null)
                throw new IOException("Missing or duplicate eligible LOCO key");
        }
        int[] destination = new int[fields.countTokens()];
        int matched = 0;
        for (int col = 0; col < destination.length; col++) {
            // A negative value marks a header token already seen, including unselected IDs.
            Integer position = index.put(fields.nextToken(), -1);
            if (position != null && position < 0)
                throw new IOException("Duplicate LOCO sample at column " + (col + 2));
            destination[col] = position == null ? -1 : position;
            if (position != null) matched++;
        }
        if (matched != keys.size())
            throw new IOException("LOCO header omits " + (keys.size() - matched) + " eligible samples");
        return destination;
    }
}
