/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;

import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class BretigeaCliTest {
    @TempDir Path dir;

    private static final String EXP = "gene\ts1\ts2\ts3\nA\t1\t2\t3\nB\t2\t4\t6\nC\t0\t0\t0\n";
    private static final String PANEL = "markers\tcell\nmissing\tneu\nC\tneu\nB\tneu\nA\tneu\nC\tneu\n";

    private Path invoke(int code, String expression, String panel, String... options) throws Exception {
        Path output = dir.resolve(UUID.randomUUID().toString());
        var args = new ArrayList<>(List.of("score", "--input", dir.resolve("exp").toString(),
                "--markers", dir.resolve("panel").toString(), "--out", output.toString()));
        if (expression != null) Files.writeString(dir.resolve("exp"), expression);
        Files.writeString(dir.resolve("panel"), panel);
        args.addAll(List.of(options));
        var log = new ByteArrayOutputStream();
        try (var stream = new PrintStream(log)) {
            assertEquals(code, BretigeaCli.run(args.toArray(String[]::new), stream, stream), log::toString);
        }
        assertTrue(Files.readString(output.resolve("analysis-status.json")).contains("\"exit_code\":" + code));
        if (code != 0) {
            String tag = code == 3 ? "SKIP3" : "FAIL2";
            assertTrue(log.toString().contains(tag));
            assertTrue(Files.readString(output.resolve("WARNINGS.md")).contains(tag));
            for (String file : List.of("scores.tsv", "selection.tsv", "correlations.tsv"))
                assertFalse(Files.exists(output.resolve(file)));
        }
        return output;
    }

    @Test void bothVariantsMatchAnalyticRankOneAndPcAlignment() throws Exception {
        var pcs = Files.writeString(dir.resolve("pcs"), "sample\tPC1\ns3\t1\ns1\t3\ns2\t2\n");
        Path out = invoke(0, EXP, PANEL, "--nmarker", "2", "--pcs", pcs.toString());
        var scores = Files.readAllLines(out.resolve("scores.tsv"));
        assertEquals("sample\tneu\tneu_unscaled", scores.get(0));
        for (int i = 1; i <= 3; i++) {
            var fields = scores.get(i).split("\t");
            assertEquals("s" + i, fields[0]);
            assertEquals((i - 2) / Math.sqrt(2), Double.parseDouble(fields[1]), 1e-12);
            assertEquals(i / Math.sqrt(14), Double.parseDouble(fields[2]), 1e-12);
        }
        assertEquals(List.of("absent", "no_positive", "selected", "selected", "past_limit"),
                Files.readAllLines(out.resolve("selection.tsv")).stream().skip(1)
                        .map(s -> s.split("\t")[3]).toList());
        for (String line : Files.readAllLines(out.resolve("correlations.tsv")).subList(1, 3))
            assertEquals(-1, Double.parseDouble(line.split("\t")[2]), 1e-12);
        assertFalse(Files.exists(out.resolve("WARNINGS.md")));
    }

    @Test void prcompCentersEvenWithoutScaleAndIncludesSingularValue() throws Exception {
        Path out = invoke(0, EXP, PANEL, "--method", "PCA", "--scale", "false");
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("neu used 2 of 50"));
        var scores = Files.readAllLines(out.resolve("scores.tsv"));
        assertEquals("sample\tneu", scores.get(0));
        assertEquals(-Math.sqrt(5), Double.parseDouble(scores.get(1).split("\t")[1]), 1e-12);
        assertEquals(Math.sqrt(5), Double.parseDouble(scores.get(3).split("\t")[1]), 1e-12);
    }

    @Test void invalidDataAndMismatchedSamplesFailAtomically() throws Exception {
        invoke(2, EXP.replace("1\t2\t3", "NaN\t2\t3"), PANEL);
        invoke(2, EXP.replace("B\t", "A\t"), PANEL);
        invoke(2, EXP.replace("s3", "s1"), PANEL);
        invoke(2, EXP, PANEL + "A\tast\n");
        invoke(2, EXP, PANEL, "--scale", "maybe");
        var pcs = Files.writeString(dir.resolve("pcs"), "sample\tPC1\ns1\t1\ns2\t2\ns4\t3\n");
        invoke(2, EXP, PANEL, "--pcs", pcs.toString());
    }

    @Test void rejectUnidentifiableComponents() throws Exception {
        invoke(2, "gene\ts1\ts2\nA\t1\t1\nB\t2\t2\n", PANEL);
        invoke(2, "gene\ts1\ts2\nA\t1\t0\nB\t0\t1\n", PANEL, "--scale", "false");
        invoke(2, "gene\ts1\ts2\nA\t1\t0\nB\t0\t1\n", PANEL, "--scale", "true");
    }

    @Test void missingInputsSkip() throws Exception {
        invoke(3, null, PANEL);
        invoke(3, EXP, PANEL, "--pcs", dir.resolve("absent").toString());
    }
}
