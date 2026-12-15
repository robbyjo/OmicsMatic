/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.LinkedHashMap;
import java.util.List;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class CcplotrNativeTest {
    @TempDir Path dir;

    private Path input(String name, String content) throws Exception {
        return Files.writeString(dir.resolve(name), content);
    }

    private int run(String... args) throws Exception {
        try (var stream = new PrintStream(new ByteArrayOutputStream())) {
            return CcplotrCli.run(args, stream, stream);
        }
    }

    @Test void preparesBidirectionalScoresInAuthorOrderAndReformatsAverageLabels() throws Exception {
        var score = input("scores", "gene_a\tgene_b\tA_EC|B\tB|A_EC\nL\tR\t10\t2\n\tR\t9\t8\nM\tN\tNA\t3\nX\tY\t0\t-1\n");
        var means = input("means", "gene\tRNA.A.EC\tRNA.B\nL\t0.5\t0.3\nR\t1\t2\nX\t9\t9\n");
        var out = dir.resolve("prepared");
        assertEquals(0, run("prepare", "--scores", score.toString(), "--sender", "A_EC", "--receiver", "B",
                "--averages", means.toString(), "--out", out.toString()));
        assertEquals(List.of("source\ttarget\tligand\treceptor\tscore", "A_EC\tB\tL\tR\t10.0",
                "B\tA_EC\tL\tR\t2.0", "B\tA_EC\tM\tN\t3.0"), Files.readAllLines(out.resolve("interactions.tsv")));
        assertEquals(List.of("gene\tcell_type\tmean_exp", "L\tA_EC\t0.5", "L\tB\t0.3",
                "R\tA_EC\t1.0", "R\tB\t2.0"), Files.readAllLines(out.resolve("expression.tsv")));
    }

    @Test void selectionPreservesDirectionAndAllBoundaryTies() throws Exception {
        var file = input("interactions", "target\treceptor\tscore\tsource\tligand\nB\tR\t1\tA\tL\nB\tR\t2\tA\tM\nA\tQ\t1\tB\tN\nB\tS\tNA\tA\tP\n");
        var manifest = new LinkedHashMap<String,Object>();
        var chosen = CcplotrNative.select(file, 2, manifest);
        assertEquals(List.of(2L, 1L, 3L), chosen.stream().map(CcplotrLayout.Input::row).toList());
        assertEquals(1L, manifest.get("missing_scores"));
        assertThrows(java.io.IOException.class, () -> CcplotrNative.select(file, 4, manifest));
    }

    @Test void joinsOnlySelectedExpressionRowsAndWarnsForUnmatchedSector() throws Exception {
        var scores = input("scores", "source\ttarget\tligand\treceptor\tscore\nA\tB\tL\tR\t2\nB\tA\tR\tQ\t1\n");
        var means = input("means", "gene\tcell_type\tmean_exp\nL\tA\t2\nR\tB\t0.25\nunused\tA\tNA\nunused\tA\tNA\n");
        var out = dir.resolve("result");
        assertEquals(0, run("circos", "--interactions", scores.toString(), "--expression", means.toString(),
                "--palette", "PuRd", "--out", out.toString()));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("1 plotted cell-gene"));
        assertTrue(Files.readString(out.resolve("sectors.tsv")).contains("A|Q"));
        assertEquals(3, Files.readAllLines(out.resolve("chords.tsv")).size());
        var svg = javax.xml.parsers.DocumentBuilderFactory.newInstance().newDocumentBuilder().parse(out.resolve("circos.svg").toFile());
        assertEquals("svg", svg.getDocumentElement().getTagName());
    }

    @Test void malformedExpressionFailsAtomicallyAndMissingInputSkips() throws Exception {
        var scores = input("scores", "source\ttarget\tligand\treceptor\tscore\nA\tB\tL\tR\t2\n");
        var dup = input("dup", "gene\tcell_type\tmean_exp\nL\tA\t2\nL\tA\t0\n");
        var failure = dir.resolve("bad");
        assertEquals(2, run("circos", "--interactions", scores.toString(), "--expression", dup.toString(), "--out", failure.toString()));
        assertTrue(Files.readString(failure.resolve("WARNINGS.md")).contains("Duplicate matched"));
        assertFalse(Files.exists(failure.resolve("circos.svg")));
        var skipped = dir.resolve("skipped");
        assertEquals(3, run("circos", "--interactions", scores.toString(), "--expression", dir.resolve("lost").toString(), "--out", skipped.toString()));
        assertTrue(Files.readString(skipped.resolve("WARNINGS.md")).contains("--expression"));
        assertFalse(Files.exists(skipped.resolve("chords.tsv")));
    }

    @Test void breakCountsMatchRAndHandleDegenerateRounding() throws Exception {
        assertEquals(List.of(0., 2., 4., 6., 8., 10.), CcplotrColors.breaks(.01, 9.99));
        assertEquals(List.of(-2., -1., 0., 1., 2., 3.), CcplotrColors.breaks(-1.4, 2.8));
        assertThrows(java.io.IOException.class, () -> CcplotrColors.breaks(1, 1));
        var stops = CcplotrColors.stops("PuRd", 3);
        assertEquals(List.of("#E7E1EF", "#C994C7", "#DD1C77"), stops);
        assertEquals(stops.get(1), CcplotrColors.interpolate(1, List.of(0., 1., 2.), stops));
        assertThrows(java.io.IOException.class, () -> CcplotrColors.stops("missing", 5));
    }
}
