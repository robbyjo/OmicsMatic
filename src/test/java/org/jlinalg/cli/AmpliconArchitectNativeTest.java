package org.jlinalg.cli;

import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;
import java.util.Map;
import java.util.zip.GZIPOutputStream;
import static org.junit.jupiter.api.Assertions.*;

class AmpliconArchitectNativeTest {
    @TempDir Path root;

    private Path put(String file, String body) throws IOException {
        Path path = root.resolve(file);
        if (file.endsWith(".gz")) {
            try (var out = new GZIPOutputStream(Files.newOutputStream(path))) {
                out.write(body.getBytes(StandardCharsets.UTF_8));
            }
        } else Files.writeString(path,body);
        return path;
    }

    @Test void retainsDirectedEdgesLexicalSupportAndOriginalAmplifiedLengthWeighting() throws Exception {
        Path graph = put("graph.txt.gz","SequenceEdge: fields\nsequence\tchr1:0-\tchr1:10+\t2.5\t4.0\t10\t11\n"
                + "sequence\tchr1:20+\tchr1:11-\t2.49\n"
                + "BreakpointEdge: fields\nsource\tchr1:-1-->chr1:0-\t0\t0.0001\tNone\tNone\n"
                + "concordant\tchr1:10+->chr1:11-\t4\n"
                + "breakpoint\tchr1:0-->chr1:20+\t3\t8\t-2\tAC\n"
                + "discordant\tchr1:10+->chr2:20-\t2\t6\t0\t\n"
                + "discordant\tchr1:0-->chr1:0-\t1\n"
                + "discordant\tchr1:20+->chr1:20+\t1\n"
                + "discordant\tchr1:20+->chr1:20-\t1\n");
        Path out = Files.createDirectory(root.resolve("out"));
        var m = AmpliconArchitectNative.run("inspect",Map.of("graph",graph.toString()),out);
        assertEquals(10L,m.get("AmplifiedIntervalSize"));
        assertEquals(25.0 / 11, (double)m.get("AverageAmplifiedCopyCount"));
        assertEquals("2\tchr1\t20\t11\t+\t-\t2.49\t\t\t\t10", Files.readAllLines(out.resolve("sequence-edges.tsv")).get(2));
        List<String> edges = Files.readAllLines(out.resolve("breakpoint-edges.tsv"));
        assertEquals("1\tsource\tchr1\t-1\t-\tchr1\t0\t-\t0\t0.0001\tNone\tNone\tsource",edges.get(1));
        assertEquals("3\tbreakpoint\tchr1\t0\t-\tchr1\t20\t+\t3\t8\t-2\tAC\teverted",edges.get(3));
        assertEquals(List.of("source","concordant","everted","discordant","reverse","forward","everted"),
                edges.stream().skip(1).map(line->line.substring(line.lastIndexOf('\t')+1)).toList());
    }

    @Test void countsRepeatedSegmentsAndRetainsBothSourceStepsInInputOrder() throws Exception {
        Path cycles = put("cycles","Interval 1 chr1 10 30\nList of cycle segments\nSegment 1 chr1 10 12\n"
                + "Segment 2 chr1 30 30\nCycle=9;Copy_count=8.50;Segments=0+,1-,2+,1+,0-\n"
                + "Cycle=2;Copy_count=0.5;Segments=2-\n");
        Path out = Files.createDirectory(root.resolve("walks"));
        var m = AmpliconArchitectNative.run("inspect",Map.of("cycles",cycles.toString()),out);
        assertEquals(21L,m.get("TotalIntervalSize"));
        assertEquals(1,m.get("open_walks"));
        assertEquals(1,m.get("closed_walks"));
        assertEquals(List.of("9\t8.50\topen\t5\t3\t2\t7","2\t0.5\tclosed\t1\t1\t1\t1"),
                Files.readAllLines(out.resolve("walks.tsv")).subList(1,3));
        assertEquals(List.of("9\t1\t0\t+\t\t\t\t0","9\t2\t1\t-\tchr1\t12\t10\t3","9\t3\t2\t+\tchr1\t30\t30\t1",
                "9\t4\t1\t+\tchr1\t10\t12\t3","9\t5\t0\t-\t\t\t\t0","2\t1\t2\t-\tchr1\t30\t30\t1"),
                Files.readAllLines(out.resolve("walk-steps.tsv")).subList(1,7));
    }

    @Test void countsEndpointsAsHalfOpenSingleBasesAndKeepsEachJunctionOnce() throws Exception {
        Path graph = put("edges","source\tchr1:-1-->chr1:0-\t1\nconcordant\tchr1:9+->chr1:10-\t1\n"
                + "discordant\tchr1:0-->chr1:10+\t2\nbreakpoint\tchr1:5+->chr2:10-\t1\n"
                + "discordant\tchr1:10+->chr1:10+\t1\n");
        Path bed = put("motif.bed.gz","track name=x\nchr1\t0\t5\nchr1\t0\t5\nchr1\t10\t15\nchr2\t9\t10\n");
        Path out = Files.createDirectory(root.resolve("overlap"));
        var m = AmpliconArchitectNative.run("junction-overlap",Map.of("graph",graph.toString(),"repeats",bed.toString()),out);
        assertEquals(3,m.get("tested_junctions"));
        assertEquals(2,m.get("either_end"));
        assertEquals(2,m.get("both_ends"));
        assertEquals(List.of("3\tdiscordant\tchr1\t0\t-\tchr1\t10\t+\t2\t1\ttrue\ttrue",
                "4\tbreakpoint\tchr1\t5\t+\tchr2\t10\t-\t0\t0\tfalse\tfalse",
                "5\tdiscordant\tchr1\t10\t+\tchr1\t10\t+\t1\t1\ttrue\ttrue"),
                Files.readAllLines(out.resolve("junction-overlaps.tsv")).subList(1,4));
    }

    @Test void diagnosesDanglingWalksInvalidGeometryAndEmptyOrNonOverlappingReferences() throws Exception {
        Path out = Files.createDirectory(root.resolve("invalid"));
        Path graph = put("g","sequence chr1:0- chr1:0+ 1\n");
        var m = AmpliconArchitectNative.run("inspect",Map.of("graph",graph.toString()),out);
        assertEquals(2.0,m.get("AverageAmplifiedCopyCount"));
        var cycles = put("c","Segment 1 chr1 5 6\nCycle=1;Copy_count=1;Segments=2+\n");
        assertThrows(IOException.class,()->AmpliconArchitectNative.run("inspect",Map.of("cycles",cycles.toString()),out));
        var bad = put("bad","concordant chr1:10+->chr2:11- 1\n");
        assertThrows(IOException.class,()->AmpliconArchitectNative.run("inspect",Map.of("graph",bad.toString()),out));
        var junction = put("j","discordant chr1:15+->chr1:5- 1\n");
        var bed = put("annotations","1\t5\t6\n");
        var overlap = AmpliconArchitectNative.run("junction-overlap",Map.of("graph",junction.toString(),"repeats",bed.toString()),out);
        assertEquals(1,((List<?>)overlap.get("warnings")).size());
        assertThrows(IOException.class,()->AmpliconArchitectNative.run("inspect",Map.of(),out));
    }
}
