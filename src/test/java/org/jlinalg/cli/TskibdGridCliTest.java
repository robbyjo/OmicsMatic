/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import java.util.zip.GZIPOutputStream;

import static org.junit.jupiter.api.Assertions.*;

final class TskibdGridCliTest {
    @TempDir Path root;

    private int run(Path segments, Path map, Path out, String... extra) {
        var args = new ArrayList<>(List.of("count-grid", "--segments", segments.toString(),
                "--map", map.toString(), "--out", out.toString()));
        args.addAll(List.of(extra));
        try (var log = new PrintStream(new ByteArrayOutputStream())) {
            return TskibdGridCli.run(args.toArray(String[]::new), log, log);
        }
    }

    @Test void closedIntervalsPreserveUnsortedRepeatedGridAndDropZeroPositions() throws Exception {
        Path input = root.resolve("raw.ibd.gz");
        try (var out = new GZIPOutputStream(Files.newOutputStream(input))) {
            out.write(("Id1\tId2\tStart\tEnd\tAncestor\tTmrca\tHasMutation\n"
                    + "0\t1\t0\t10\t9\t1.5\t0\n0\t2\t10\t20\t9\t1.5\t0\n"
                    + "0\t1\t10\t10\t9\t1.5\t0\n0\t2\t8\t2\t9\t1.5\t0\n")
                    .getBytes(StandardCharsets.UTF_8));
        }
        Path map = root.resolve("grid.tsv");
        Files.writeString(map, "chrom\tbp\tcm\n1\t10\t1\n1\t21\t2.1\n1\t0\t0\n"
                + "1\t10\t1.0\n1\t9.5\t0.95\n1\t20\t2\n");
        Path out = root.resolve("out");
        assertEquals(0, run(input, map, out));
        assertEquals(List.of("BPWINDOW\tCMWINDOW\tCOUNT", "10\t1\t3", "0\t0\t1",
                "10\t1.0\t3", "9.5\t0.95\t1", "20\t2\t1"), Files.readAllLines(out.resolve("counts.tsv")));
    }

    @Test void acceptsSelectedEndpointNamesAndRecordsEmptyCoverage() throws Exception {
        Path map = root.resolve("grid");
        Files.writeString(map, "cm\tbp\n0.01\t1\n");
        Path input = root.resolve("data");
        Files.writeString(input, "right\tleft\n5\t3\n");
        Path out = root.resolve("out");
        assertEquals(0, run(input, map, out, "--start-column", "left", "--end-column", "right"));
        assertEquals(List.of("BPWINDOW\tCMWINDOW\tCOUNT"), Files.readAllLines(out.resolve("counts.tsv")));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("No focal position"));
    }

    @Test void rejectsMixedChromosomesAndMalformedSegmentsWithoutCounts() throws Exception {
        Path map = root.resolve("grid");
        Files.writeString(map, "chrom\tcm\tbp\n1\t0\t0\n2\t0\t0\n");
        Path input = root.resolve("segs");
        Files.writeString(input, "Start\tEnd\n1\t3\n3\tNaN\n");
        Path mixed = root.resolve("mixed");
        assertEquals(2, run(input, map, mixed));
        assertTrue(Files.readString(mixed.resolve("WARNINGS.md")).contains("multiple chromosomes"));
        Files.writeString(map, "cm\tbp\n0\t1\n");
        Path bad = root.resolve("bad");
        assertEquals(2, run(input, map, bad));
        assertFalse(Files.exists(bad.resolve("counts.tsv")));
        assertTrue(Files.readString(bad.resolve("WARNINGS.md")).contains("line 3"));
    }

    @Test void missingSourceProducesActionableSkip() throws Exception {
        Path out = root.resolve("out");
        assertEquals(3, run(root.resolve("missing-tracts"), root.resolve("missing-map"), out));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("SKIP3"));
        assertFalse(Files.exists(out.resolve("counts.tsv")));
    }
}
