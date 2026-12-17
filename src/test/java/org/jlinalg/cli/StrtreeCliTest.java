/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

final class StrtreeCliTest {
    @TempDir Path dir;
    private static final String SQUARE = ring("A",0,0,0,4,0,4,4,0,4);
    private static final String HOLE = ring("A",1,1,1,1,3,3,3,3,1);
    private static final String OTHER = ring("B",0,3,0,8,0,8,3,3,3);
    private static final String PROBES = "s\tm1\tG\t1\t2\ns\tm2\tG\t2\t2\ns\tm3\tG\t3.5\t1.1\n"
            +"s\tm4\tG\t4\t0\ns\tm5\tG\t0.5\t0.5\ns\tm6\tG\t7\t1\n";

    private static String ring(String cell, int ring, int... points) {
        StringBuilder b = new StringBuilder();
        for (int j=0; j<points.length; j+=2)
            b.append("s\t").append(cell).append('\t').append(ring).append('\t').append(points[j])
                    .append('\t').append(points[j+1]).append('\n');
        return b.toString();
    }

    private Path run(int code, String polygons, String records, String... more) throws Exception {
        Path cells = dir.resolve("cells.tsv"), points = dir.resolve("points.tsv"), out = dir.resolve("out");
        if (polygons!=null) Files.writeString(cells,"section\tcell\tring\tx\ty\n"+polygons);
        Files.writeString(points,"section\tmolecule\tgene\tx\ty\n"+records);
        var args = new ArrayList<>(List.of("assign","--cells",cells.toString(),"--molecules",points.toString(),
                "--out",out.toString()));
        args.addAll(List.of(more));
        var bytes = new ByteArrayOutputStream();
        try (var log = new PrintStream(bytes)) {
            assertEquals(code,StrtreeCli.run(args.toArray(String[]::new),log,log),bytes::toString);
        }
        assertTrue(Files.isRegularFile(out.resolve("analysis-status.json")));
        if (code != 0) {
            String tag = code == 2 ? "FAIL2" : "SKIP3";
            assertTrue(bytes.toString().contains(tag));
            assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains(tag));
            try (var files = Files.list(out)) {
                assertFalse(files.anyMatch(p -> p.toString().endsWith(".tsv")));
            }
        }
        return out;
    }

    @Test void strictBoundariesAndAmbiguity() throws Exception {
        Path out = run(0,SQUARE+HOLE+OTHER,PROBES);
        var rows = Files.readAllLines(out.resolve("assignments.tsv"));
        assertEquals(List.of("boundary_excluded","outside","ambiguous","boundary_excluded","assigned","assigned"),
                rows.stream().skip(1).map(s -> s.split("\t")[4]).toList());
        assertEquals(1,Files.readAllLines(out.resolve("counts.tsv")).size());
    }

    @Test void boundaryMatchesRetainAllCandidates() throws Exception {
        Path out = run(0,SQUARE+HOLE+OTHER,PROBES,"--predicate","covered_by");
        var rows = Files.readAllLines(out.resolve("assignments.tsv"));
        assertEquals("s\tm1\tG\t1\tassigned\tA",rows.get(1));
        assertEquals("s\tm4\tG\t2\tambiguous\t",rows.get(4));
        assertEquals(2,Files.readAllLines(out.resolve("hits.tsv")).stream().filter(s -> s.startsWith("s\tm4\t")).count());
    }

    @Test void filterAfterAssignmentUsesMoleculesNotDistinctGenes() throws Exception {
        String polygons = SQUARE+SQUARE.replace("s\t","t\t");
        StringBuilder records = new StringBuilder();
        for (String section : List.of("s","t"))
            for (int i=0; i<(section.equals("s") ? 4 : 5); i++)
                records.append(section).append("\tm").append(i).append("\tG\t1\t1\n");
        Path out = run(0,polygons,records.toString());
        assertEquals(List.of("section\tcell\tassigned\tretained","s\tA\t4\tfalse","t\tA\t5\ttrue"),
                Files.readAllLines(out.resolve("cells.tsv")));
        assertEquals(List.of("section\tcell\tgene\tcount","t\tA\tG\t5"),Files.readAllLines(out.resolve("counts.tsv")));
    }

    @Test void missingInput() throws Exception { run(3,null,PROBES); }
    @Test void crossing() throws Exception { run(2,ring("A",0,0,0,4,4,0,4,4,0),PROBES); }
    @Test void strayHole() throws Exception { run(2,SQUARE+ring("A",1,2,2,4,1,5,2),PROBES); }
    @Test void nestedHoles() throws Exception { run(2,SQUARE+HOLE+ring("A",2,1,1,3,1,2,3),PROBES); }
    @Test void duplicatePoint() throws Exception { run(2,SQUARE,PROBES+PROBES); }
    @Test void unknownSection() throws Exception { run(2,SQUARE,"z\tm1\tG\t1\t1\n"); }
    @Test void nonfinite() throws Exception { run(2,SQUARE,"s\tm1\tG\t1\tNaN\n"); }
}
