/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class ItalkCliTest {
    @TempDir Path dir;
    private static final String DB = "Pair.Name\tLigand.ApprovedSymbol\tLigand.Name"
            + "\tReceptor.ApprovedSymbol\tReceptor.Name\tClassification\n";
    private static final String PAIRS = "ligand\treceptor\n";
    private static final String MEAN = "gene\texprs\tcell_type\n";
    private static final String DEG = "gene\tlogFC\tq.value\tcell_type\n";
    private static final String MEAN_RESULT = "ligand\treceptor\tcell_from_mean_exprs\tcell_from"
            + "\tcell_to_mean_exprs\tcell_to\tcomm_type";
    private static final String DEG_RESULT = "ligand\treceptor\tcell_from_logFC\tcell_from_q.value"
            + "\tcell_from\tcell_to_logFC\tcell_to_q.value\tcell_to\tcomm_type";

    private static String pair(String ligand, String receptor, String kind) {
        return ligand + "_" + receptor + "\t" + ligand + "\tSender\t" + receptor + "\tReceiver\t" + kind + "\n";
    }

    private String file(String contents) throws IOException {
        return Files.writeString(Files.createTempFile(dir, "input-", ".tsv"), contents).toString();
    }

    private Path run(int expected, String... options) throws IOException {
        Path out = dir.resolve(UUID.randomUUID().toString());
        var args = new ArrayList<>(List.of(options));
        args.addAll(List.of("--out", out.toString()));
        var log = new ByteArrayOutputStream();
        try (var stream = new PrintStream(log, true, StandardCharsets.UTF_8)) {
            int code = ItalkCli.run(args.toArray(String[]::new), stream, stream);
            assertEquals(expected, code, () -> log.toString(StandardCharsets.UTF_8));
        }
        if (expected != 0) {
            String marker = expected == 3 ? "SKIP3" : "FAIL2";
            assertTrue(log.toString(StandardCharsets.UTF_8).contains(marker));
            assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains(marker));
            assertTrue(Files.readString(out.resolve("analysis-status.json")).contains("\"exit_code\":" + expected));
            try (var products = Files.walk(out)) {
                assertFalse(products.anyMatch(p -> p.toString().endsWith(".tsv")));
            }
        }
        return out;
    }

    private static void checkTable(Path path, String header, String... expected) throws IOException {
        var lines = Files.readAllLines(path);
        assertEquals(expected.length + 1, lines.size(), lines::toString);
        assertEquals(header, lines.get(0));
        for (int i = 0; i < expected.length; i++) {
            String[] want = expected[i].split("\t", -1);
            String[] got = lines.get(i + 1).split("\t", -1);
            assertEquals(want.length, got.length);
            for (int j = 0; j < want.length; j++) {
                if (want[j].matches("-?[0-9]+(\\.[0-9]+)?"))
                    assertEquals(Double.parseDouble(want[j]), Double.parseDouble(got[j]), 1e-12, lines.get(i + 1));
                else assertEquals(want[j], got[j], lines.get(i + 1));
            }
        }
    }

    @Test void standaloneReferenceKeepsFirstOccurrencesAndOmitsMissingSymbols() throws IOException {
        String db = DB + pair("Z", "R", "other") + pair("A", "NA", "checkpoint")
                + pair("B", "Q", "growth factor") + pair("Z", "R", "cytokine");
        Path out = run(0, "reference", "--database", file(db));
        checkTable(out.resolve("interactions.tsv"), PAIRS.strip(), "Z\tR", "B\tQ");
        assertFalse(Files.readString(out.resolve("WARNINGS.md")).isBlank());
    }

    @Test void studyOrderIncludesRepeatsAndUnmatchedPairsAndPanelRequiresBothEnds() throws IOException {
        String db = DB + pair("X", "Y", "other") + pair("B", "Q", "growth factor")
                + pair("X", "Y", "checkpoint") + pair("X", "Y", "checkpoint");
        Path out = run(0, "reference", "--database", file(db),
                "--study", file(PAIRS + "Y\tX\nX\tY\nB\tQ\nX\tY\n"),
                "--panel", file("gene\nX\nY\nB\n"));
        checkTable(out.resolve("interactions.tsv"), PAIRS.strip(), "Y\tX", "X\tY", "X\tY");
        checkTable(out.resolve("audit.tsv"), "row\tligand\treceptor\titalk_rows\tclasses\tretained",
                "1\tY\tX\t0\t\t1", "2\tX\tY\t3\tcheckpoint|other\t1",
                "3\tB\tQ\t1\tgrowth factor\t0", "4\tX\tY\t3\tcheckpoint|other\t1");
    }

    @Test void referenceSkipsMissingFilesOrEmptySelectionsAndRejectsInvalidData() throws IOException {
        String db = DB + pair("X", "Y", "other");
        run(3, "reference", "--database", dir.resolve("absent.tsv").toString());
        run(3, "reference", "--database", file(db), "--panel", file("gene\nX\n"));
        run(2, "reference", "--database", file(db), "--panel", file("gene\nX\nY\nX\n"));
        run(2, "reference", "--database", file(db + pair("B", "Q", "unknown")));
        run(2, "reference", "--database", file(db.replace("Ligand.ApprovedSymbol", "wrong")));
    }

    @Test void topUsesCeilingAndOriginalColumnOrderAcrossTies() throws IOException {
        String raw = "cell_type\tZ\tA\tB\nLate\t2\t2\t4\nEarly\t0\t2\t1\nLate\t4\t4\t8\n";
        Path out = run(0, "top", "--input", file(raw), "--stat", "mean", "--percent", "50");
        checkTable(out.resolve("genes.tsv"), MEAN.strip(),
                "B\t6\tLate", "Z\t3\tLate", "A\t2\tEarly", "B\t1\tEarly");
    }

    @Test void medianUsesBothCentralValuesForEvenGroupsAndOneForOddGroups() throws IOException {
        String raw = "cell_type\tX\tY\nU\t2\t1\nV\t0\t2\nV\t99\t2\nU\t4\t3\nV\t1\t2\n";
        Path out = run(0, "top", "--input", file(raw), "--stat", "median", "--percent", "50");
        checkTable(out.resolve("genes.tsv"), MEAN.strip(), "X\t3\tU", "Y\t2\tV");
    }

    @Test void topRejectsInvalidPercentOrNonFiniteData() throws IOException {
        String raw = "cell_type\tX\tY\nA\t2\t5\n";
        for (String percent : List.of("-1", "101"))
            run(2, "top", "--input", file(raw), "--percent", percent);
        for (String value : List.of("NaN", "Infinity", "bad"))
            run(2, "top", "--input", file(raw + "B\t1\t" + value + "\n"));
    }

    @Test void meanMatchesInDatabaseAndCellOrderWithWholeRowNumericDeduplication() throws IOException {
        String db = DB + pair("Z", "W", "cytokine") + pair("X", "Y", "cytokine")
                + pair("X", "Y", "cytokine") + pair("W", "Z", "other");
        String input = MEAN + "X\t2\tV\nX\t2.0\tV\nX\t3\tV\nX\t4\tU\n"
                + "Y\t1\tT\nY\t6\tS\nZ\t5\tV\nW\t9\tT\n";
        Path out = run(0, "find", "--database", file(db), "--input", file(input),
                "--kind", "mean", "--class", "cytokine");
        checkTable(out.resolve("matches.tsv"), MEAN_RESULT,
                "Z\tW\t5\tV\t9\tT\tcytokine",
                "X\tY\t2\tV\t1\tT\tcytokine", "X\tY\t2\tV\t6\tS\tcytokine",
                "X\tY\t3\tV\t1\tT\tcytokine", "X\tY\t3\tV\t6\tS\tcytokine",
                "X\tY\t4\tU\t1\tT\tcytokine", "X\tY\t4\tU\t6\tS\tcytokine");
    }

    @Test void twoInputsRunBothDirectionsWithoutWithinTableMatches() throws IOException {
        String db = DB + pair("X", "Y", "growth factor");
        Path out = run(0, "find", "--database", file(db),
                "--input", file(MEAN + "X\t1\tZ\nY\t2\tZ\n"),
                "--other", file(MEAN + "X\t3\tA\nY\t4\tA\n"),
                "--kind", "mean", "--class", "growth factor");
        checkTable(out.resolve("matches.tsv"), MEAN_RESULT,
                "X\tY\t1\tZ\t4\tA\tgrowth factor", "X\tY\t3\tA\t2\tZ\tgrowth factor");
    }

    @Test void degDropsOnlyDoubleSentinelAndKeepsDistinctAdjustedValues() throws IOException {
        String db = DB + pair("X", "Y", "checkpoint");
        String input = DEG + "X\t0.0001\t0.1\tA\nX\t-2\t0.2\tB\nX\t-2.0\t0.20\tB\nX\t-2\t0.3\tB\n";
        Path out = run(0, "find", "--database", file(db), "--input", file(input),
                "--other", file(DEG + "Y\t0.0001\t0.9\tC\nY\t0\t0.1\tD\n"),
                "--kind", "deg", "--class", "checkpoint");
        checkTable(out.resolve("matches.tsv"), DEG_RESULT,
                "X\tY\t0.0001\t0.1\tA\t0\t0.1\tD\tcheckpoint",
                "X\tY\t-2\t0.2\tB\t0.0001\t0.9\tC\tcheckpoint",
                "X\tY\t-2\t0.2\tB\t0\t0.1\tD\tcheckpoint",
                "X\tY\t-2\t0.3\tB\t0.0001\t0.9\tC\tcheckpoint",
                "X\tY\t-2\t0.3\tB\t0\t0.1\tD\tcheckpoint");
    }

    @Test void validNoMatchesWarnButInvalidQValuesFail() throws IOException {
        String db = file(DB + pair("X", "Y", "other"));
        Path out = run(0, "find", "--database", db, "--input", file(MEAN + "Z\t2\tA\n"),
                "--kind", "mean", "--class", "other");
        checkTable(out.resolve("matches.tsv"), MEAN_RESULT);
        assertFalse(Files.readString(out.resolve("WARNINGS.md")).isBlank());
        for (String q : List.of("-0.01", "1.01", "NaN"))
            run(2, "find", "--database", db, "--input", file(DEG + "X\t1\t0.5\tA\nY\t1\t" + q + "\tB\n"),
                    "--kind", "deg", "--class", "other");
    }
}
