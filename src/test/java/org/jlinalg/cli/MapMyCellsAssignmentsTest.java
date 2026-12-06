/* Copyright (C) 2026 JLinAlg contributors. SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class MapMyCellsAssignmentsTest {
    @TempDir Path dir;
    private static final String TREE = """
        {"hierarchy":["CL","SC"],"hierarchy_mapper":{"CL":"class","SC":"subclass"},
         "CL":{"A":["a"],"B":["b"]},"SC":{"a":[],"b":[]},
         "name_mapper":{"CL":{"A":{"name":"Alpha"}},"SC":{"a":{"name":"Alpha one","alias":"104"}}}}
        """;
    private static final String CELL = """
        {"cell_id":"x","SC":{"assignment":"a","directly_assigned":true,"bootstrapping_probability":0.6,
         "aggregate_probability":0.4,"avg_correlation":-0.1,"runner_up_assignment":[],
         "runner_up_probability":[],"runner_up_correlation":[]},
         "CL":{"assignment":"A","directly_assigned":false,"bootstrapping_probability":0.4,
         "aggregate_probability":0.4,"avg_correlation":0.2,"runner_up_assignment":["B"],
         "runner_up_probability":[0.6],"runner_up_correlation":[0.1]}}
        """;

    private Path input(String cells) throws IOException {
        return Files.writeString(dir.resolve("extended.json"), "{\"results\":[" + cells + "],\"taxonomy_tree\":" + TREE + "}");
    }
    private int run(Path file) {
        try (var log = new PrintStream(new ByteArrayOutputStream())) {
            return MapMyCellsAssignments.run(new String[]{"summarize","--input",file.toString(),"--out",dir.resolve("out").toString()},log,log);
        }
    }
    @Test void preservesHierarchyConfidenceAndRunnersEvenWhenInferred() throws Exception {
        Path json = input(CELL + "," + CELL.replace("\"x\"", "\"y\""));
        assertEquals(0,run(json));
        var rows = Files.readAllLines(dir.resolve("out/assignments.tsv"));
        assertEquals(5, rows.size());
        assertEquals("x\tCL\tclass\tA\tAlpha\t\t0.4\t0.4\t0.2\tfalse",rows.get(1));
        assertEquals("x\tSC\tsubclass\ta\tAlpha one\t104\t0.6\t0.4\t-0.1\ttrue",rows.get(2));
        assertEquals("x\tCL\t1\tB\t0.6\t0.1",Files.readAllLines(dir.resolve("out/runners-up.tsv")).get(1));
        assertEquals("CL\tclass\tA\tAlpha\t\t2\t0\t2\t0.4\t0.4\t0.2",Files.readAllLines(dir.resolve("out/level-summary.tsv")).get(1));
        assertEquals(2,run(json)); // existing publication survives
        assertEquals(rows,Files.readAllLines(dir.resolve("out/assignments.tsv")));
    }
    @Test void malformedParentProducesActionableFailureWithoutPartialOutput() throws Exception {
        assertEquals(2,run(input(CELL.replace("\"assignment\":\"a\"","\"assignment\":\"b\""))));
        assertTrue(Files.readString(dir.resolve("out/WARNINGS.md")).contains("taxonomy path"));
        assertFalse(Files.exists(dir.resolve("out/assignments.tsv")));
    }
    @Test void duplicateCellIdIsRejected() throws Exception {
        assertEquals(2,run(input(CELL+","+CELL)));
        assertTrue(Files.readString(dir.resolve("out/WARNINGS.md")).contains("Duplicate cell_id"));
        assertFalse(Files.exists(dir.resolve("out/level-summary.tsv")));
    }
    @Test void missingFileSkips() {
        assertEquals(3,run(dir.resolve("unavailable.json")));
    }
}
