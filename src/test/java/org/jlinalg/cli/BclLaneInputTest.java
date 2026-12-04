/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.samtools.util.BlockCompressedOutputStream;
import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.zip.GZIPInputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class BclLaneInputTest {
    @TempDir Path dir;

    private static void littleInt(DataOutputStream out, int value) throws IOException {
        out.writeInt(Integer.reverseBytes(value));
    }

    private Path fixture() throws IOException {
        Path run = dir.resolve("run");
        Path lane = Files.createDirectories(run.resolve("Data/Intensities/BaseCalls/L001"));
        Path positions = Files.createDirectories(run.resolve("Data/Intensities/L001")).resolve("s_1.locs");
        Files.writeString(run.resolve("RunInfo.xml"), """
                <RunInfo><Run Number="1"><Instrument>NS</Instrument><Flowcell>F</Flowcell><Reads>
                <Read Number="1" NumCycles="1" IsIndexedRead="N"/>
                <Read Number="2" NumCycles="1" IsIndexedRead="Y"/>
                <Read Number="3" NumCycles="1" IsIndexedRead="N"/>
                </Reads><FlowcellLayout LaneCount="1" SurfaceCount="1" SwathCount="1" TileCount="3"/></Run></RunInfo>
                """);
        Files.writeString(dir.resolve("sheet.csv"), "[Data]\nSample_ID,index\nsample,A\n");
        try (var out = new DataOutputStream(Files.newOutputStream(lane.resolve("s_1.bci")))) {
            for (int n : new int[]{12103, 2, 12102, 0, 12101, 2}) littleInt(out, n);
        }
        try (var out = new DataOutputStream(Files.newOutputStream(lane.resolve("s_1.filter")))) {
            littleInt(out, 0); littleInt(out, 3); littleInt(out, 4);
            out.write(new byte[]{1, 0, 1, 1});
        }
        try (var out = new DataOutputStream(Files.newOutputStream(positions))) {
            littleInt(out, 1); littleInt(out, Float.floatToIntBits(1)); littleInt(out, 4);
            for (int n = 0; n < 8; n++) littleInt(out, Float.floatToIntBits(n));
        }
        int[][] calls = {{120,121,122,123}, {120,120,121,120}, {123,122,121,0}};
        for (int i = 0; i < calls.length; i++) {
            Path path = lane.resolve(String.format(java.util.Locale.ROOT, "%04d.bcl.bgzf", i + 1));
            try (var out = new DataOutputStream(new BlockCompressedOutputStream(path.toFile()))) {
                littleInt(out, 4);
                for (int base : calls[i]) out.writeByte(base);
            }
        }
        return run;
    }

    private int run(Path root, String output, String... more) {
        var args = new java.util.ArrayList<>(java.util.List.of("--run", root.toString(), "--sample-sheet",
                dir.resolve("sheet.csv").toString(), "--out", dir.resolve(output).toString(), "--mismatches", "0"));
        args.addAll(java.util.List.of(more));
        return BclFastqCli.run(args.toArray(String[]::new), System.out, System.err);
    }

    private String fastq(String result) throws IOException {
        try (var in = new GZIPInputStream(Files.newInputStream(dir.resolve(result)))) {
            return new String(in.readAllBytes(), StandardCharsets.US_ASCII);
        }
    }

    @Test void convertsPhysicalTileOrderAndSkipsOtherTilesWithoutLosingPositions() throws Exception {
        Path root = fixture();
        assertEquals(0, run(root, "all"));
        String first = "@NS:1:F:1:12103:1000:1010 2:N:0:A\nT\n+\n?\n";
        String last = "@NS:1:F:1:12101:1060:1070 2:N:0:A\nN\n+\n#\n";
        String sample = "results/sample_S1_L001_R2_001.fastq.gz";
        assertEquals(first + last, fastq("all/" + sample));
        assertEquals(0, run(root, "subset", "--tiles", "12101"));
        assertEquals(last, fastq("subset/" + sample));
        assertEquals("@NS:1:F:1:12101:1040:1050 1:N:0:C\nG\n+\n?\n",
                fastq("subset/results/Undetermined_S0_L001_R1_001.fastq.gz"));
        assertTrue(Files.readString(dir.resolve("all/results/tiles.tsv")).contains("1\t12102\t0\t0\t0\t0\tmeasured"));
        assertEquals(0, run(root, "first", "--tiles", "12103"));
        assertEquals(first, fastq("first/" + sample));
    }

    @Test void rejectsDamagedLaneEvenWhenOnlyTheFirstTileWasRequested() throws Exception {
        Path root = fixture();
        Path lane = root.resolve("Data/Intensities/BaseCalls/L001");
        try (var out = new DataOutputStream(new BlockCompressedOutputStream(lane.resolve("0002.bcl.bgzf").toFile()))) {
            littleInt(out, 4); out.write(new byte[]{120,120,120});
        }
        assertEquals(2, run(root, "bad", "--tiles", "12103"));
        assertFalse(Files.exists(dir.resolve("bad/results")));
        assertTrue(Files.isRegularFile(dir.resolve("bad/WARNINGS.md")));
        try (var out = new DataOutputStream(Files.newOutputStream(lane.resolve("s_1.bci"), StandardOpenOption.APPEND))) {
            littleInt(out, 12101); littleInt(out, 0);
        }
        assertEquals(2, run(root, "duplicate"));
        assertTrue(Files.readString(dir.resolve("duplicate/WARNINGS.md")).contains("duplicate BCI"));
    }
}
