/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.awt.image.BufferedImage;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import javax.imageio.ImageIO;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class CellposeCliTest {
    @TempDir Path dir;

    private Path plane(String name, int width, int... pixels) throws Exception {
        var image = new BufferedImage(width, pixels.length / width, BufferedImage.TYPE_USHORT_GRAY);
        image.getRaster().setSamples(0, 0, width, image.getHeight(), 0, pixels);
        Path path = dir.resolve(name + ".tif");
        assertTrue(ImageIO.write(image, "TIFF", path.toFile()));
        return path;
    }

    private int run(String op, String output, String... flags) {
        var args = new ArrayList<>(List.of("cellpose", op, "--out", dir.resolve(output).toString(),"--no-log","--no-config"));
        args.addAll(List.of(flags));
        try (var stream = new PrintStream(new ByteArrayOutputStream())) {
            return JLinAlgCli.run(args.toArray(String[]::new), stream, stream);
        }
    }

    @Test void augmentingPathAndSparseIdsPreserveAllMatches() throws Exception {
        Path a = plane("ref",7,500,500,500,500,500,900,900);
        Path b = plane("pred",7,40,40,40,70,70,40,40);
        assertEquals(0,run("compare","result","--reference",a.toString(),"--prediction",b.toString(),"--thresholds","0.4,0.42,0.5"));
        var rows = Files.readAllLines(dir.resolve("result/scores.tsv"));
        assertEquals("0.4\t2\t2\t2\t0\t0\t1.0",rows.get(1));
        assertEquals("0.42\t2\t2\t1\t1\t1\t0.3333333333333333",rows.get(2));
        assertEquals("0.5\t2\t2\t0\t2\t2\t0.0",rows.get(3));
        assertTrue(Files.readString(dir.resolve("result/matches.tsv")).contains("0.4\t500\t70\t"));
        assertFalse(Files.exists(dir.resolve("result.log")));
    }

    @Test void emptyMasksWarnAndDoNotInventAP() throws Exception {
        Path empty = plane("empty",2,0,0,0,0);
        assertEquals(0,run("compare","result","--reference",empty.toString(),"--prediction",empty.toString()));
        assertTrue(Files.readString(dir.resolve("result/scores.tsv")).contains("\tNaN"));
        assertTrue(Files.readString(dir.resolve("result/WARNINGS.md")).contains("undefined"));
    }

    @Test void sourceCoordinatesAndBoundedExpansionSurviveTiffRoundTrip() throws Exception {
        Path a = plane("ref",3,0,500,0,900,0,0);
        assertEquals(0,run("expand-labels","expanded","--labels",a.toString(),"--distance","1"));
        assertArrayEquals(new int[]{900,500,500,900,900,0},
                CellProfilerTiff.read(dir.resolve("expanded/expanded.tif"), 1).labels());
    }

    @Test void nativeExpansionAgreesWithExhaustiveNearestSeed() {
        for (int mask = 0; mask < 512; mask++) {
            var labels = new int[9];
            for (int i=0;i<9;i++) if ((mask & (1<<i)) != 0) labels[i]=10+i;
            for (double radius : new double[]{0,1,1.415,3}) {
                int[] expected = labels.clone(), actual = labels.clone();
                for (int i=0;i<9;i++) {
                    int best = Integer.MAX_VALUE;
                    for (int sx=0;sx<3;sx++) for (int sy=0;sy<3;sy++) {
                        int id=labels[3*sy+sx], dx=i%3-sx, dy=i/3-sy, dist=dx*dx+dy*dy;
                        if (id!=0 && dist<best && dist<=radius*radius) { best=dist; expected[i]=id; }
                    }
                }
                CellposeLabelExpansion.expand(actual,3,3,radius);
                assertArrayEquals(expected,actual);
            }
        }
    }

    @Test void includesExactIrrationalRadiusAndExcludesItsPredecessor() {
        int[] original = new int[12];
        original[0] = 42;
        int[] inclusive = original.clone(), smaller = original.clone();
        CellposeLabelExpansion.expand(inclusive, 4, 3, Math.sqrt(13));
        CellposeLabelExpansion.expand(smaller, 4, 3, Math.nextDown(Math.sqrt(13)));
        assertEquals(42, inclusive[11]);
        assertEquals(0, smaller[11]);
    }

    @Test void badGeometryAndUnavailableRuntimeProduceActionableStatus() throws Exception {
        Path a = plane("a",1,1,0), b = plane("b",2,1,0);
        assertEquals(2,run("compare","bad","--reference",a.toString(),"--prediction",b.toString()));
        assertTrue(Files.readString(dir.resolve("bad/WARNINGS.md")).contains("pixel grid"));
        assertFalse(Files.exists(dir.resolve("bad/scores.tsv")));
        assertEquals(3,run("segment-original","skip","--image",a.toString(),"--weights",b.toString(),
                "--expected-major","3","--model","nuclei","--diameter","17","--python",dir.resolve("missing-python").toString()));
        assertTrue(Files.readString(dir.resolve("skip/WARNINGS.md")).contains("--python"));
        assertFalse(Files.exists(dir.resolve("skip/masks.tif")));
    }

    @Test void checksWeightDigestBeforeInference() throws Exception {
        Path p = plane("a",1,1);
        assertEquals(2,run("segment-original","digest","--image",p.toString(),"--weights",p.toString(),
                "--weights-sha256","0".repeat(64),"--expected-major","3","--model","nuclei","--diameter","17"));
        assertTrue(Files.readString(dir.resolve("digest/WARNINGS.md")).contains("SHA-256"));
        assertFalse(Files.exists(dir.resolve("digest/runtime.json")));
    }
}
