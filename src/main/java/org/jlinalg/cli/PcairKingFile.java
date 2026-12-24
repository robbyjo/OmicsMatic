/* Copyright (C) 2026 JLinAlg contributors
 * SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.attribute.BasicFileAttributes;
import java.util.Arrays;
import java.util.Comparator;
import java.util.HashMap;
import java.util.List;
import java.util.regex.Pattern;
import org.jlinalg.genetics.GeneticPrincipalComponents.SampleId;

/**
 * Complete within-family KING --kinship report for the P130 PC-AiR workflow.
 * Follows GENESIS 2.42.0 R/makeSparseMatrix.R, kingToMatrix(estimator="Kinship"),
 * with C collation. A missing pair is never interpreted as an observed zero.
 */
final class PcairKingFile {
    private PcairKingFile() { }

    private static final String HEADER = "FID\tID1\tID2\tN_SNP\tZ0\tPhi\tHetHet\tIBS0\tKinship\tError";
    private static final int LINE_BYTES = 16_384;
    private static final long FILE_BYTES = 128L << 20;
    private static final Pattern COUNT = Pattern.compile("[1-9][0-9]*");
    private static final Pattern NUMBER = Pattern.compile(
            "[+-]?([0-9]+(?:\\.[0-9]*)?|\\.[0-9]+)(?:[Ee][+-]?[0-9]+)?");

    /** Both axes of values follow FAM. order maps a source matrix position to its FAM index. */
    record Matrix(double[][] values, int[] order) { }

    static Matrix load(Path file, List<SampleId> samples) throws IOException {
        if (file == null || samples == null || samples.size() < 2 || samples.size() > 1_000)
            throw new IOException("Provide a KING .kin report and 2 through 1,000 FAM samples");
        var attributes = Files.readAttributes(file, BasicFileAttributes.class);
        if (!attributes.isRegularFile() || attributes.size() > FILE_BYTES)
            throw new IOException("Supply a regular KING .kin report of at most 128 MiB");

        int n = samples.size();
        var index = new HashMap<String, Integer>();
        for (int i = 0; i < n; i++) {
            SampleId sample = samples.get(i);
            if (sample == null) throw new IOException("Missing FAM identity for KING");
            String iid = sample.individualId();
            // The original character reader treats unquoted NA as missing and parses quoted fields.
            if (iid.equals("NA") || iid.indexOf('"') >= 0 || index.put(iid, i) != null)
                throw new IOException("KING conversion requires unique, unambiguous IIDs across the full FAM");
        }

        int required = n * (n - 1) / 2;
        int pairs = 0;
        boolean[] first = new boolean[n];
        double[][] values = new double[n][n];
        for (int i = 0; i < n; i++) {
            Arrays.fill(values[i], Double.NaN);
            values[i][i] = 0.5;
        }
        try (var input = PlinkGlmInputs.limited(file, FILE_BYTES)) {
            if (!HEADER.equals(PlinkGlmInputs.line(input, LINE_BYTES)))
                throw new IOException("Expected the ten-column KING .kin TSV header with Kinship and Error");
            for (String line; (line = PlinkGlmInputs.line(input, LINE_BYTES)) != null;) {
                String[] row = line.split("\t", -1);
                if (row.length != 10) throw new IOException("Expected ten fields per KING .kin record");
                Integer i = index.get(row[1]), j = index.get(row[2]);
                if (i == null || j == null) throw new IOException("Unknown KING .kin IID. Match the complete FAM");
                if (i.equals(j)) throw new IOException("Unexpected self pair in KING .kin");
                if (!samples.get(i).familyId().equals(row[0]) || !samples.get(j).familyId().equals(row[0]))
                    throw new IOException("KING .kin FID disagrees with a FAM participant in this pair");
                if (!Double.isNaN(values[i][j])) throw new IOException("Repeated unordered pair in KING .kin");
                if (!COUNT.matcher(row[3]).matches() || row[3].length() > 10
                        || Long.parseLong(row[3]) > Integer.MAX_VALUE)
                    throw new IOException("Expected positive N_SNP in KING .kin");
                for (int k = 4; k < row.length; k++) {
                    double value = number(row[k]);
                    if (k == 8) {
                        values[i][j] = values[j][i] = value;
                        if (value != 0) first[i] = true;
                    }
                }
                pairs++;
            }
        }
        if (pairs != required)
            throw new IOException("Incomplete KING .kin report. Supply all " + required
                    + " unordered pairs including zero estimates, or provide complete matrices");
        return new Matrix(values, sourceOrder(samples, values, first));
    }

    private static double number(String field) throws IOException {
        var match = NUMBER.matcher(field);
        if (!match.matches()) throw new IOException("Expected finite decimal KING .kin statistics");
        double value = GenesisInputs.finite(field);
        if (value == 0 && !match.group(1).chars().allMatch(c -> c == '0' || c == '.'))
            throw new IOException("KING .kin statistic underflows double precision");
        return value;
    }

    private static int[] sourceOrder(List<SampleId> samples, double[][] values, boolean[] first) {
        int n = samples.size();
        byte[][] keys = new byte[n][];
        Integer[] ids = new Integer[n];
        for (int i = 0; i < n; i++) {
            ids[i] = i;
            keys[i] = samples.get(i).individualId().getBytes(StandardCharsets.UTF_8);
        }
        Arrays.sort(ids, (a, b) -> Arrays.compareUnsigned(keys[a], keys[b]));

        // setkey(ID1, ID2) precedes igraph construction. Each component first appears
        // at its smallest ID1 among nonzero edges. Negative edges also connect samples.
        int[] group = new int[n];
        Arrays.fill(group, n);
        int[] queue = new int[n];
        int groups = 0;
        for (int start : ids) {
            if (!first[start] || group[start] != n) continue;
            int size = 1;
            queue[0] = start;
            group[start] = groups;
            for (int p = 0; p < size; p++) {
                int i = queue[p];
                for (int j = 0; j < n; j++) {
                    if (group[j] == n && values[i][j] != 0) {
                        group[j] = groups;
                        queue[size++] = j;
                    }
                }
            }
            groups++;
        }
        // Stable sorting retains acast's IID order inside blocks. GENESIS appends
        // the isolated samples in keyed IID order after all nontrivial blocks.
        Arrays.sort(ids, Comparator.comparingInt(i -> group[i]));
        return Arrays.stream(ids).mapToInt(Integer::intValue).toArray();
    }
}
