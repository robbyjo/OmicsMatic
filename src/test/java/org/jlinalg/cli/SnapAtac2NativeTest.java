/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class SnapAtac2NativeTest {
    @TempDir Path dir;

    private Path run(String name, String fragments, String gff, String... settings) throws IOException {
        var inputs = new HashMap<String,Path>();
        for (var e : Map.of("fragments", fragments, "chrom-sizes", "chrM\t50\nchr1\t2500\nchrUn2\t27\n",
                "annotation", gff).entrySet())
            inputs.put(e.getKey(), Files.writeString(dir.resolve(name + e.getKey()), e.getValue()));
        var options = new HashMap<>(Map.of("min-fragments", "0", "min-tsse", "0"));
        for (int i=0;i<settings.length;i+=2) options.put(settings[i], settings[i+1]);
        Path result = dir.resolve(name);
        SnapAtac2Native.run(options, inputs, result);
        return result;
    }

    private static String text(Path p) throws IOException {
        try (var in = FollowupSupport.textReader(p)) { return String.join("\n", in.lines().toList()) + "\n"; }
    }

    @Test void bothEditionsProduceSourceQcAxesAndDifferentDefaultTileExclusions() throws IOException {
        String fr = "chr1\t700\t702\tB\t1\nchr1\t100\t101\tA\t3\nchrM\t2\t12\tA\t1\n";
        String gff = "chr1\ts\ttranscript\t101\t400\t.\t+\t.\tID=a\n";
        for (String edition : List.of("2.4.0","1.99.99.3")) {
            var p = run("v"+edition,fr,gff,"version",edition,"bin-size","500");
            var a = text(p.resolve("qc.tsv")).lines().skip(1).findFirst().orElseThrow().split("\t");
            assertArrayEquals(new String[]{"A","1"}, Arrays.copyOf(a,2));
            assertEquals(2.0 / 11 / 0.1, Double.parseDouble(a[2]));
            assertEquals(0.5, Double.parseDouble(a[3]));
            assertEquals(0.5, Double.parseDouble(a[4]));
            assertEquals("true",a[5]);
            boolean old = edition.equals("1.99.99.3");
            assertEquals("barcode\nA\nB\n", text(p.resolve("tile-barcodes.tsv")));
            String matrix = text(p.resolve("tiles.mtx.gz"));
            assertEquals("%%MatrixMarket matrix coordinate integer general\n" +
                    (old ? "2 7 3\n1 1 2\n1 6 2\n2 2 2\n" : "2 6 2\n1 1 2\n2 2 2\n"), matrix);
            assertEquals("barcode\tlength_bp\tfragment_rows\nA\t1\t1\nA\t10\t1\nB\t2\t1\n",text(p.resolve("fragment-sizes.tsv.gz")));
        }
    }

    @Test void duplicateTranscriptsCollapseOnlyOnSameStrandAndBoundaryAveragesAreClipped() throws IOException {
        String fr = "chr1\t0\t1\tA\t1\n";
        String plus = "chr1\ts\ttranscript\t1\t1\t.\t+\t.\tID=a\n";
        String minus = "chr1\ts\ttranscript\t1\t1\t.\t-\t.\tID=b\n";
        var f = run("floor",fr,plus+plus+minus+"chr1\ts\texon\t1\t1\t.\t+\t.\tID=c\n");
        // Forward insertion reaches index zero; reverse at the same locus reaches index 2000.
        double expected = (2.0 / 6.0) / (2.0 / 200 + 0.1);
        assertEquals(expected, Double.parseDouble(text(f.resolve("qc.tsv")).lines().skip(1).findFirst().orElseThrow().split("\t")[2]));
    }

    @Test void currentSingleEndsAndMissingCountUseExactSourceConventions() throws IOException {
        String fr = "chr1\t490\t520\tA\t.\t+\nchr1\t490\t520\tA\t2\t-\nchr1\t490\t520\tA\n";
        var f = run("single",fr,"# no transcripts\n","bin-size","500","exclude-chroms","chrUn*,chrM");
        assertTrue(text(f.resolve("tiles.mtx.gz")).contains("1 6 2\n1 1 2\n1 2 2\n"));
        assertEquals("barcode\tlength_bp\tfragment_rows\nA\t30\t1\n",text(f.resolve("fragment-sizes.tsv.gz")));
        assertTrue(text(f.resolve("qc.tsv")).contains("A\t3\t0.0\t0.25\t0.0\ttrue"));
        assertThrows(IOException.class, () -> run("missingOld",fr,"# no transcripts\n","version","1.99.99.3"));
    }

    @Test void thresholdEqualityEitherPassAndZeroSurvivorsHaveExplicitStatus() throws IOException {
        String fr = "chrM\t10\t11\tA\t2\n";
        var both = run("both",fr,"# none\n","min-fragments","1","min-tsse","0");
        assertTrue(text(both.resolve("qc.tsv")).endsWith("A\t0\t0.0\t0.5\t1.0\tfalse\n"));
        assertTrue(text(both.resolve("run.json")).contains("\"status\":\"unreportable\""));
        var either = run("either",fr,"# none\n","min-fragments","1","min-tsse","0","qc-rule","either-pass");
        assertTrue(text(either.resolve("qc.tsv")).endsWith("A\t0\t0.0\t0.5\t1.0\ttrue\n"));
    }

    @Test void highCollisionByteOverflowChangesTilesOnly() throws IOException {
        var f = run("overflow","chr1\t35\t36\tA\t1\n".repeat(129),"# no transcripts\n","bin-size","500");
        assertTrue(text(f.resolve("tiles.mtx.gz")).endsWith("1 6 1\n1 1 2\n"));
        assertTrue(text(f.resolve("qc.tsv")).contains("A\t129\t"));
        assertTrue(text(f.resolve("run.json")).contains("256 calls"));
    }

    @Test void legacyBedScoreUsesItsOriginalInclusiveRange() throws IOException {
        var f = run("limit", "chr1\t35\t36\tA\t1000\n", "# none\n", "version", "1.99.99.3");
        assertTrue(text(f.resolve("qc.tsv")).contains("0.999"));
        for (int count : List.of(0, 1001)) assertThrows(IOException.class,
                () -> run("invalid"+count, "chr1\t35\t36\tA\t"+count+"\n", "# none\n", "version","1.99.99.3"));
    }

    @Test void invalidInputsExposeContext() {
        assertThrows(IOException.class, () -> run("negative","chr1\t22\t21\tX\t1\n","# none\n"));
        assertThrows(IOException.class, () -> run("badStrand","chr1\t21\t22\tX\t1\tbad\n","# none\n"));
        assertThrows(IOException.class, () -> run("badAnno","chr1\t21\t22\tX\t1\n","chr1\tx\ttranscript\t0\t4\t.\t+\t.\tID=x\n"));
    }
}
