/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.jlinalg.genetics.ScdrsScores;

/** P035 adjusts across cell types and gene lists within each dataset and region. */
final class EwceStudyAdjustment {
    private static final String KEYS = "stage\tdataset\tregion\tcell_class\tcell_type\tfactor";
    private record Family(String stage, String dataset, String region) {
        String fields() { return String.join("\t", stage, dataset, region); }
    }
    private record Cell(String cellClass, String cellType) { }
    private record Row(Cell cell, String factor) { }
    private EwceStudyAdjustment() { }

    static void run(Map<String,String> opts, Path dir, Map<String,Object> manifest) throws IOException {
        Path input = Path.of(FollowupSupport.required(opts, "input"));
        Map<Family,Map<Row,Double>> groups = new LinkedHashMap<>();
        try (var reader = FollowupSupport.textReader(input)) {
            if (!(KEYS + "\tp").equals(reader.readLine()))
                throw new IllegalArgumentException("Expected tab-separated columns " + KEYS + "\tp");
            String line;
            int number = 1;
            while ((line = reader.readLine()) != null) {
                number++;
                String[] fields = line.split("\t", -1);
                if (fields.length != 7 || Arrays.stream(fields).anyMatch(String::isBlank))
                    throw new IllegalArgumentException("Incomplete row at line " + number);
                double p = Double.parseDouble(fields[6]);
                if (!Double.isFinite(p) || p < 0 || p > 1)
                    throw new IllegalArgumentException("Expected a finite raw probability at line " + number);
                var family = new Family(fields[0], fields[1], fields[2]);
                var row = new Row(new Cell(fields[3],fields[4]),fields[5]);
                if (groups.computeIfAbsent(family, key -> new LinkedHashMap<>()).putIfAbsent(row, p) != null)
                    throw new IllegalArgumentException("Duplicate cell type and factor at line " + number);
            }
        }
        if (groups.isEmpty()) throw new IllegalArgumentException("No results to adjust");
        try (var out = Files.newBufferedWriter(dir.resolve("adjusted.tsv"));
             var summary = Files.newBufferedWriter(dir.resolve("families.tsv"))) {
            out.write(KEYS + "\tfdr\n");
            summary.write("stage\tdataset\tregion\tcell_types\tfactors\ttests\n");
            for (var entry : groups.entrySet()) {
                String key = entry.getKey().fields();
                var rows = entry.getValue();
                long cells = rows.keySet().stream().map(Row::cell).distinct().count();
                long factors = rows.keySet().stream().map(Row::factor).distinct().count();
                if (rows.size() != cells * factors)
                    throw new IllegalArgumentException("Incomplete cell-type by factor family in " + key.replace('\t','/'));
                double[] q = ScdrsScores.benjaminiHochberg(rows.values().stream().mapToDouble(Double::doubleValue).toArray());
                int i = 0;
                for (var row : rows.keySet()) {
                    out.write(key + "\t" + row.cell.cellClass + "\t" + row.cell.cellType + "\t" + row.factor + "\t" + q[i++] + "\n");
                }
                summary.write(key + "\t" + cells + "\t" + factors + "\t" + rows.size() + "\n");
            }
        }
        manifest.put("testing_families", groups.size());
        manifest.put("adjustment", "Benjamini-Hochberg across supplied cell types and factors within each stage, dataset and region");
        manifest.put("analysis_status", "completed");
        Files.writeString(dir.resolve("analysis-status.json"), "{\"status\":\"completed\"}\n");
    }
}
