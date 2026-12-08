/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;

final class Re2cOverlap {
    private Re2cOverlap() {}
    private record Study(String id, long cases, long controls) {}

    static void run(Map<String,String> options, Path work, Map<String,Object> metadata) throws Exception {
        var studies = new ArrayList<Study>();
        var index = new HashMap<String,Integer>();
        Path totals = ExpansionHunterCli.input(options, "studies", metadata);
        try (var reader = FollowupSupport.textReader(totals)) {
            header(reader, "study cases controls");
            String line;
            while ((line = reader.readLine()) != null) {
                if (line.isBlank()) continue;
                String[] cells = fields(line, 3);
                Study study = new Study(cells[0], count(cells[1]), count(cells[2]));
                if (study.cases == 0 || study.controls == 0) throw new IOException("Each study needs cases and controls");
                if (index.putIfAbsent(study.id, studies.size()) != null) throw new IOException("Duplicate study " + study.id);
                studies.add(study);
            }
        }
        int n = studies.size();
        if (n < 2) throw new IOException("Supply totals for at least two studies");
        double[][] matrix = new double[n][n];
        for (int i = 0; i < n; i++) {
            Arrays.fill(matrix[i], Double.NaN);
            matrix[i][i] = 1;
        }
        Path overlaps = ExpansionHunterCli.input(options, "overlap", metadata);
        try (var reader = FollowupSupport.textReader(overlaps)) {
            header(reader, "study1 study2 shared_cases shared_controls");
            String line;
            while ((line = reader.readLine()) != null) {
                if (line.isBlank()) continue;
                String[] cells = fields(line, 4);
                Integer i = index.get(cells[0]), j = index.get(cells[1]);
                if (i == null || j == null || i.equals(j)) throw new IOException("Expected a pair of distinct declared studies: " + line);
                if (!Double.isNaN(matrix[i][j])) throw new IOException("Duplicate pair " + cells[0] + " " + cells[1]);
                Study a = studies.get(i), b = studies.get(j);
                long sharedCases = count(cells[2]), sharedControls = count(cells[3]);
                if (sharedCases > Math.min(a.cases,b.cases) || sharedControls > Math.min(a.controls,b.controls))
                    throw new IOException("Shared counts exceed a study total for " + a.id + " and " + b.id);
                double odds = Math.sqrt(((double)a.cases / a.controls) * ((double)b.cases / b.controls));
                double denominator = Math.sqrt(((double)a.cases + a.controls) * ((double)b.cases + b.controls));
                matrix[i][j] = matrix[j][i] = (sharedControls * odds + sharedCases / odds) / denominator;
            }
        }
        for (int i = 0; i < n; i++) for (int j = 0; j < i; j++)
            if (Double.isNaN(matrix[i][j])) throw new IOException("Missing pair " + studies.get(j).id + " " + studies.get(i).id + ". Supply zero counts if independent");
        new Re2cCorrelation(matrix);
        try (var writer = Files.newBufferedWriter(work.resolve("correlation.tsv"));
             var order = VariantScoreAnalysis.output(work, "study-order.tsv", "index","study","cases","controls")) {
            for (int i = 0; i < n; i++) {
                for (int j = 0; j < n; j++) {
                    if (j > 0) writer.write('\t');
                    writer.write(Double.toString(matrix[i][j]));
                }
                writer.write('\n');
                Study study = studies.get(i);
                order.printRecord(i+1, study.id, study.cases, study.controls);
            }
        }
        metadata.put("studies_count", n);
        metadata.put("model", "Lin-Sullivan concordant shared cases and shared controls, RE2C v1.06 R/LS-cor.R");
    }

    private static void header(BufferedReader reader, String expected) throws IOException {
        String line = reader.readLine();
        if (line == null || !String.join(" ", line.strip().split("\\s+")).equals(expected))
            throw new IOException("Expected header " + expected);
    }

    private static String[] fields(String line, int width) throws IOException {
        String[] cells = line.strip().split("\\s+");
        if (cells.length != width) throw new IOException("Expected " + width + " fields: " + line);
        return cells;
    }

    private static long count(String value) throws IOException {
        try {
            long n = Long.parseLong(value);
            if (n >= 0 && n <= (1L << 53)) return n;
        } catch (NumberFormatException ignored) { /* report field and constraint below */ }
        throw new IOException("Expected an exact nonnegative integer count: " + value);
    }
}
