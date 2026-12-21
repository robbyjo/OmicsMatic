/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedReader;
import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import java.util.Locale;
import java.util.Map;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import static java.nio.charset.StandardCharsets.UTF_8;
import static org.junit.jupiter.api.Assertions.*;

class DellyTilesTest {
    @TempDir Path dir;
    private int attempt;
    private static final String EVENTS = "tumor_id\tCHROM1\tPOS1\tCHROM2\tPOS2";
    private static final String HEADER = "CHROM1\tSTART1\tEND1\tCHROM2\tSTART2\tEND2\tn";
    private static final String FIRST = "chr1\t1\t5000000";
    private static final String NEXT = "chr1\t5000001\t10000000";
    private static final String LAST_X = "chrX\t155000001\t156040895";
    private static final String LAST_Y = "chrY\t55000001\t57227415";
    private static final String DIAGONAL = FIRST + "\t" + FIRST;
    private static final String ADJACENT = FIRST + "\t" + NEXT;
    private static final String SEX = LAST_X + "\t" + LAST_Y;

    private String run(int expected, String... options) {
        List<String> args = new ArrayList<>(List.of("p042-tiles"));
        args.addAll(List.of(options));
        ByteArrayOutputStream bytes = new ByteArrayOutputStream();
        try (PrintStream stream = new PrintStream(bytes, true, UTF_8)) {
            int status = DellyCli.run(args.toArray(String[]::new), stream, stream);
            assertEquals(expected, status, () -> args + "\n" + bytes.toString(UTF_8));
        }
        return bytes.toString(UTF_8);
    }

    private Path table(String text) throws IOException {
        return Files.writeString(dir.resolve("table-" + ++attempt + ".tsv"), text + "\n");
    }

    private void rejected(String flag, String text) throws IOException {
        Path input = table(text);
        Path out = dir.resolve("rejected-" + attempt);
        run(2, flag, input.toString(), "--out", out.toString());
        assertFalse(Files.exists(out.resolve("df_sv_tiles.tsv")), text);
        assertFalse(Files.exists(out.resolve("orientation.tsv")), text);
    }

    private void plots(Path out) throws IOException {
        for (String name : List.of("autosomes.svg", "chr8-chr11.svg", "chr17-chr20.svg")) {
            String svg = Files.readString(out.resolve(name));
            assertTrue(svg.contains("<svg") && svg.contains("</svg>"), name);
        }
    }

    private static List<String> hg38Tiles() {
        int[] lengths = {248956422, 242193529, 198295559, 190214555, 181538259, 170805979,
                159345973, 145138636, 138394717, 133797422, 135086622, 133275309,
                114364328, 107043718, 101991189, 90338345, 83257441, 80373285,
                58617616, 64444167, 46709983, 50818468, 156040895, 57227415};
        List<String> tiles = new ArrayList<>();
        for (int i = 0; i < lengths.length; i++) {
            String chr = i == 22 ? "chrX" : i == 23 ? "chrY" : "chr" + (i + 1);
            for (int start = 1; start <= lengths[i]; start += 5_000_000)
                tiles.add(chr + "\t" + start + "\t" + Math.min(lengths[i], start + 4_999_999));
        }
        return tiles;
    }

    @Test void distinctTumorsPerDirectionWithExcludedEndsAndCompleteTriangle() throws IOException {
        Path input = table(EVENTS + "\textra\n" + String.join("\n",
                "A\tchr1\t1\tchr1\t5000001\tdup",
                "A\tchr1\t1\tchr1\t5000001\tdup",
                "A\tchr1\t5000001\tchr1\t1\treverse",
                "B\tchr1\t4999999\tchr1\t9999999\tforward",
                "C\tchr1\t2\tchr1\t5000002\tforward",
                "D\tchr1\t9000000\tchr1\t9\treverse",
                "A\tchr1\t1\tchr1\t2\tdiagonal",
                "A\tchr1\t2\tchr1\t1\tdiagonal",
                "B\tchr1\t3\tchr1\t1\tdiagonal",
                "A\tchrY\t57227414\tchrX\t156040894\tterminal",
                "E\tchr1\t5000000\tchr1\t1\tfirst-end",
                "F\tchr1\t1\tchr1\t10000000\tsecond-end",
                "G\tchrX\t156040895\tchrY\t55000001\tclipped-end",
                "H\tchr1\t5000000\tchrY\t57227415\tboth-ends"));
        Path out = dir.resolve("grid");
        run(0, "--input", input.toString(), "--out", out.toString());
        String warnings = Files.readString(out.resolve("WARNINGS.md")).toLowerCase(Locale.ROOT);
        assertTrue(warnings.contains("end") || warnings.contains("boundar"), warnings);

        List<String> orientation = Files.readAllLines(out.resolve("orientation.tsv"));
        assertEquals(HEADER + "\tn1\tn2\tunique_tumors\tboth_directions\tevents", orientation.get(0));
        assertEquals(4, orientation.size());
        assertTrue(orientation.contains(DIAGONAL + "\t2\t2\t2\t2\t0\t3"), orientation::toString);
        assertTrue(orientation.contains(ADJACENT + "\t5\t3\t2\t4\t1\t6"), orientation::toString);
        assertTrue(orientation.contains(SEX + "\t1\t0\t1\t1\t0\t1"), orientation::toString);

        Map<String, Integer> counts = Map.of(DIAGONAL, 2, ADJACENT, 5, SEX, 1);
        List<String> tiles = hg38Tiles();
        assertEquals(631, tiles.size());
        try (BufferedReader rows = Files.newBufferedReader(out.resolve("df_sv_tiles.tsv"))) {
            assertEquals(HEADER, rows.readLine());
            for (int i = 0; i < tiles.size(); i++) {
                for (int j = i; j < tiles.size(); j++) {
                    String pair = tiles.get(i) + "\t" + tiles.get(j);
                    assertEquals(pair + "\t" + counts.getOrDefault(pair, 0), rows.readLine());
                }
            }
            assertNull(rows.readLine());
        }
        plots(out);
    }

    @Test void sparseReleasedCountsRemainSparseWithoutInventingOrientation() throws IOException {
        List<String> expected = List.of(HEADER, ADJACENT + "\t17",
                "chr8\t1\t5000000\tchr11\t1\t5000000\t3",
                "chr17\t1\t5000000\tchr20\t1\t5000000\t9", SEX + "\t1");
        Path input = table(String.join("\n", expected));
        Path out = dir.resolve("released");
        run(0, "--counts", input.toString(), "--out", out.toString());
        try (BufferedReader rows = Files.newBufferedReader(out.resolve("df_sv_tiles.tsv"))) {
            for (String line : expected) assertEquals(line, rows.readLine());
            assertNull(rows.readLine());
        }
        assertFalse(Files.exists(out.resolve("orientation.tsv")));
        plots(out);
    }

    @Test void rejectsMissingFieldsUnknownContigsAndInvalidPositions() throws IOException {
        rejected("--input", "CHROM1\tPOS1\tCHROM2\tPOS2\nchr1\t1\tchr2\t1");
        rejected("--input", "tumor_id\tCHROM1\tPOS1\tCHROM2\nA\tchr1\t1\tchr2");
        for (String row : List.of(
                "\tchr1\t1\tchr2\t1",
                "A\tchrM\t1\tchr2\t1",
                "A\tchr1\t1\tchr23\t1",
                "A\tchr1\t0\tchr2\t1",
                "A\tchr1\t1\tchr2\t-1",
                "A\tchr1\t1.5\tchr2\t1",
                "A\tchr1\t248956423\tchr2\t1",
                "A\tchr1\t1\tchrY\t57227416",
                "A\tchrX\t4294967297\tchr2\t1"))
            rejected("--input", EVENTS + "\n" + row);
    }

    @Test void rejectsNoncanonicalAndRepeatedTilePairsAndInvalidCounts() throws IOException {
        for (String row : List.of(
                NEXT + "\t" + FIRST + "\t1",
                LAST_Y + "\t" + LAST_X + "\t1",
                FIRST + "\tchrM\t1\t5000000\t1",
                FIRST + "\tchr1\t5000002\t10000000\t1",
                FIRST + "\tchr1\t5000001\t9999999\t1",
                LAST_X + "\tchrY\t55000001\t60000000\t1",
                ADJACENT + "\t-1",
                ADJACENT + "\t1.5",
                ADJACENT + "\t1\n" + ADJACENT + "\t2"))
            rejected("--counts", HEADER + "\n" + row);
        rejected("--counts", HEADER + "\tother\n" + ADJACENT + "\t1\tx");
        rejected("--counts", HEADER.replace("START1", "start1") + "\n" + ADJACENT + "\t1");
    }

    @Test void acceptsHelpAndRejectsAmbiguousOrUnknownOptions() throws IOException {
        String help = run(0, "--help");
        assertTrue(help.contains("--input") && help.contains("--counts"), help);
        String input = table(EVENTS + "\nT\tchr8\t1\tchr11\t1").toString();
        String counts = table(HEADER + "\n" + ADJACENT + "\t4").toString();
        run(2, "--out", dir.resolve("neither").toString());
        run(2, "--input", input, "--counts", counts, "--out", dir.resolve("both").toString());
        run(2, "--counts", counts, "--size", "1000", "--out", dir.resolve("unknown").toString());
    }

    @Test void missingFilesAreSkippedWithoutPublishingCounts() {
        for (String flag : List.of("--input", "--counts")) {
            Path out = dir.resolve("missing" + flag);
            run(3, flag, dir.resolve("absent.tsv").toString(), "--out", out.toString());
            assertFalse(Files.exists(out.resolve("df_sv_tiles.tsv")));
            assertFalse(Files.exists(out.resolve("orientation.tsv")));
        }
    }
}
