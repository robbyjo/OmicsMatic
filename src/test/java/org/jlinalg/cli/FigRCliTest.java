/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.stream.*;
import org.junit.jupiter.api.*;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;
import static org.junit.jupiter.api.Assertions.*;

final class FigRCliTest {
    @TempDir Path root;
    private final ByteArrayOutputStream log = new ByteArrayOutputStream();
    private Path out;
    private static final String HEAD = "\tc3\tc1\tc4\tc2\n";
    private static final String MATCHES = "peak_id" + IntStream.rangeClosed(1, 100)
            .mapToObj(i -> "\tbg" + i).collect(Collectors.joining()) + "\n";
    private static final String DRAWS = "\tb1\tb2".repeat(50) + "\n";

    private void write(String name, String rows) throws IOException {
        Files.writeString(root.resolve(name), rows);
    }

    @BeforeEach void prepare() throws IOException {
        out = root.resolve("out");
        write("rna", "gene_id" + HEAD + "g\t0\t-0\t2\t8\n");
        write("atac", "peak_id" + HEAD + "t\t0\t0\t1\t7\nb1\t1\t2\t3\t4\nb2\t4\t3\t2\t1\n");
        write("pairs", "gene_id\tpeak_id\ng\tt\ng\tb2\n");
        write("background", MATCHES + "b2" + DRAWS + "t" + DRAWS);
    }

    private int run(String... extra) {
        var args = new ArrayList<>(List.of("score", "--out", out.toString()));
        for (String name : List.of("atac", "rna", "pairs", "background")) {
            args.add("--" + name);
            args.add(root.resolve(name).toString());
        }
        args.addAll(List.of(extra));
        return FigRCli.run(args.toArray(String[]::new), new PrintStream(log), new PrintStream(log));
    }

    private void fails(int code, String diagnostic) throws IOException {
        assertEquals(code, run(), log.toString());
        String warnings = Files.readString(out.resolve("WARNINGS.md"));
        assertTrue(warnings.contains(diagnostic), warnings);
        assertTrue(log.toString().contains(code == 2 ? "FAIL2" : "SKIP3"));
        assertFalse(Files.exists(out.resolve("scores.tsv")));
    }

    @Test void tiedRanksNegativeAssociationsAndRepeatedBackgrounds() throws IOException {
        assertEquals(0, run(), log.toString());
        var rows = Files.readAllLines(out.resolve("scores.tsv"));
        assertEquals(3, rows.size());
        String[] pos = rows.get(1).split("\t"), neg = rows.get(2).split("\t");
        assertEquals("t", pos[1]);
        assertEquals(1, Double.parseDouble(pos[2]), 1e-14);
        assertEquals(Math.sqrt(90d / 99), Double.parseDouble(pos[3]), 1e-14);
        assertEquals(0, Double.parseDouble(pos[4]), 1e-14);
        assertEquals(-Math.sqrt(0.9), Double.parseDouble(neg[2]), 1e-14);
        assertTrue(Double.parseDouble(neg[5]) > 0.5);
        assertTrue(Double.parseDouble(pos[5]) < 0.5);
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("multiple-testing"));
        assertEquals(2, run());
        assertEquals(rows, Files.readAllLines(out.resolve("scores.tsv")));
    }

    @Test void zeroSdUsesRStepFunctionIncludingEquality() throws IOException {
        String fixed = "\tb1".repeat(100) + "\n";
        write("background", MATCHES + "b1" + fixed + "b2" + fixed);
        write("pairs", "gene_id\tpeak_id\ng\tb1\ng\tb2\n");
        assertEquals(0, run(), log.toString());
        var rows = Files.readAllLines(out.resolve("scores.tsv"));
        assertEquals(0, Double.parseDouble(rows.get(1).split("\t")[3]));
        assertEquals(0, Double.parseDouble(rows.get(1).split("\t")[5]));
        assertEquals(1, Double.parseDouble(rows.get(2).split("\t")[5]));
        assertTrue(log.toString().contains("zero background SD"));
    }

    @Test void constantTargetPreservesNA() throws IOException {
        write("atac", "peak_id" + HEAD + "t\t1\t1\t1\t1\nb1\t1\t2\t3\t4\nb2\t4\t3\t2\t1\n");
        assertEquals(0, run(), log.toString());
        var cells = Files.readAllLines(out.resolve("scores.tsv")).get(1).split("\t");
        assertEquals("NA", cells[2]);
        assertEquals("NA", cells[5]);
        assertTrue(log.toString().contains("constant"));
    }

    @Test void undefinedBackgroundStopsTransaction() throws IOException {
        write("rna", "gene_id" + HEAD + "g\t2\t2\t2\t2\n");
        fails(2, "Undefined background");
    }

    @Test void lateMissingPairLeavesNoPartialResults() throws IOException {
        write("pairs", "gene_id\tpeak_id\ng\tt\ng\tb1\n");
        fails(2, "background row");
    }

    @Test void missingPrerequisiteSkips() throws IOException {
        Files.delete(root.resolve("background"));
        fails(3, "Restore");
    }

    @ParameterizedTest @ValueSource(strings = {"NaN", "Infinity", "bad", ""})
    void invalidValue(String value) throws IOException {
        write("rna", "gene_id" + HEAD + "g\t1\t2\t" + value + "\t4\n");
        fails(2, "finite");
    }

    @Test void misalignedCellsFail() throws IOException {
        write("rna", "gene_id\tc1\tc3\tc4\tc2\ng\t1\t2\t3\t4\n");
        fails(2, "cell IDs");
    }

    @Test void repeatedRowIDFails() throws IOException {
        write("rna", "gene_id" + HEAD + "g\t1\t2\t3\t4\ng\t5\t6\t7\t8\n");
        fails(2, "Duplicate gene_id");
    }

    @Test void duplicateCellFails() throws IOException {
        write("rna", "gene_id\tc3\tc1\tc3\tc2\ng\t1\t2\t3\t4\n");
        fails(2, "unique");
    }

    @Test void paddedCellCannotSilentlyChangeIdentity() throws IOException {
        write("rna", "gene_id\tc3 \tc1\tc4\tc2\ng\t1\t2\t3\t4\n");
        fails(2, "surrounding");
    }

    @Test void duplicateMatchFails() throws IOException {
        write("background", MATCHES + "t" + DRAWS + "t" + DRAWS);
        fails(2, "Duplicate background");
    }

    @Test void raggedMatrixFails() throws IOException {
        write("rna", "gene_id" + HEAD + "g\t1\t2\t3\n");
        fails(2, "inconsistent");
    }

    @Test void missingDrawFails() throws IOException {
        write("background", MATCHES + "t\tb1\tb2\n");
        fails(2, "inconsistent");
    }

    @Test void reorderedDrawHeadersFail() throws IOException {
        write("background", MATCHES.replace("bg100", "bg0") + "t" + DRAWS);
        fails(2, "bg100");
    }

    @Test void unknownDrawFails() throws IOException {
        write("background", MATCHES + "t" + DRAWS.replace("b1", "unknown"));
        fails(2, "background ATAC");
    }

    @Test void duplicateOptionRejected() {
        assertEquals(2, run("--atac", "other"));
        assertTrue(log.toString().contains("Duplicate option"));
        assertFalse(Files.exists(out));
    }
}
