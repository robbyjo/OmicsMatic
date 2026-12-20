/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;

import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class AndromedaScoresTest {
    @TempDir Path root;
    private static final String HEADER =
            "case_id\tn\tk\tneutral_mass\tnonlabel_modifications\tmissed_cleavages\tconsecutive\n";

    private Path run(int code, String data) throws IOException {
        Path input = root.resolve("ranks.tsv");
        Path out = root.resolve("out");
        if (data != null) Files.writeString(input, HEADER + data);
        var messages = new ByteArrayOutputStream();
        try (var stream = new PrintStream(messages)) {
            int actual = MaxQuantTmtCli.run(new String[]{"score","--ranks",input.toString(),"--out",out.toString(),
                    "--no-log","--no-config"}, stream, stream);
            assertEquals(code, actual, messages.toString());
        }
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("Licensed search skipped"));
        if (code != 0) {
            assertFalse(Files.exists(out.resolve("best.tsv")));
            assertFalse(Files.exists(out.resolve("ranks.tsv")));
            assertTrue(messages.toString().contains(code == 3 ? "SKIP3" : "FAIL2"));
        }
        return out;
    }

    @Test void binomialIncludesObservedCount() {
        assertEquals(-10*Math.log10(0.0199), AndromedaScores.raw(2,1,1), 1e-12);
        assertEquals(-10*Math.log10(0.0396), AndromedaScores.raw(2,1,2), 1e-12);
        assertEquals(0, AndromedaScores.raw(0,0,2), 0);
        assertEquals(-10*Math.log10(0.5), AndromedaScores.raw(1,1,51), 1e-12);
        assertEquals(4000, AndromedaScores.raw(200,200,1), 1e-10);
        assertThrows(IllegalArgumentException.class, () -> AndromedaScores.raw(0,1,1));
        assertThrows(IllegalArgumentException.class, () -> AndromedaScores.raw(5,1,0));
    }

    @Test void calibrationUsesNeutralMassAndExcludesLabels() {
        assertEquals(0, AndromedaScores.adjustment(800,0,0,false), 1e-12);
        assertEquals(12, AndromedaScores.adjustment(1300,0,0,false), 1e-12);
        assertEquals(-29.9, AndromedaScores.adjustment(600,1,1,true), 1e-12);
        assertEquals(-40.9, AndromedaScores.adjustment(600,1,1,false), 1e-12);
        assertEquals(-81, AndromedaScores.adjustment(600,6,2,true), 1e-12);
        assertEquals(-100, AndromedaScores.adjustment(600,8,3,true), 1e-12);
        assertThrows(IllegalArgumentException.class, () -> AndromedaScores.adjustment(0,0,0,false));
    }

    @Test void excludeFirstRankUnlessOnlyOneAndFloorBestAtZero() throws IOException {
        Path d = run(0,"pair\t2,2\t1,1\t800\t0\t0\tfalse\nsingle\t2\t1\t800\t0\t0\tfalse\n"
                + "low\t2,2\t1,1\t600\t4\t2\tfalse\n");
        var best = Files.readAllLines(d.resolve("best.tsv"));
        assertEquals(14.0230481407,Double.parseDouble(best.get(1).split("\t")[1]),1e-9);
        assertEquals(17.0114692359,Double.parseDouble(best.get(2).split("\t")[1]),1e-9);
        assertTrue(best.get(3).startsWith("low\t0.0\t\t"));
        assertTrue(Files.readAllLines(d.resolve("ranks.tsv")).get(1).contains("\tfalse\t"));
    }

    @Test void rejectsPartialRankSequenceWithoutPublishingEarlierCases() throws IOException {
        run(2,"ok\t2\t1\t800\t0\t0\tfalse\nbroken\t2,2\t1\t800\t0\t0\tfalse\n");
    }
    @Test void rejectImpossibleCount() throws IOException { run(2,"bad\t2\t3\t800\t0\t0\tfalse\n"); }
    @Test void rejectDuplicateId() throws IOException { run(2,"dup\t1\t0\t800\t0\t0\tfalse\n".repeat(2)); }
    @Test void rejectNonBoolean() throws IOException { run(2,"bad\t1\t1\t800\t0\t1\t1\n"); }
    @Test void missingIsSkipped() throws IOException { run(3,null); }
    @Test void noRowsIsNotAScore() throws IOException {
        assertTrue(Files.readString(run(0,"").resolve("analysis-status.json")).contains("NO_RESULT"));
    }
}
