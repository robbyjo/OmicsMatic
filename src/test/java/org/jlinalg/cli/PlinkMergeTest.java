/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class PlinkMergeTest {
    @TempDir Path dir;
    private int trial;
    private static final String FAM = """
            z s 0 0 1 -9
            b t 0 0 2 -9
            a s 0 0 2 -9
            c v 0 0 1 -9
            """;
    private static final String BIM = """
            1 m0 0 10 A G
            1 m1 0 20 A G
            1 m2 0 30 A G
            1 m3 0 40 A G
            """;
    private static final String MARKER = "1 m0 0 10 A G\n";

    // Independent hard-coded BED fixtures. Low bits first, codes 0=AA, 1=missing, 2=AG, 3=GG.
    private static byte[] bed(int... rows) {
        byte[] result = new byte[rows.length + 3];
        result[0] = 0x6c;
        result[1] = 0x1b;
        result[2] = 1;
        for (int i = 0; i < rows.length; i++) result[i+3] = (byte) rows[i];
        return result;
    }

    private void trio(String name, String bim, String fam, int... rows) throws IOException {
        Files.writeString(dir.resolve(name + ".bim"), bim);
        Files.writeString(dir.resolve(name + ".fam"), fam);
        Files.write(dir.resolve(name + ".bed"), bed(rows));
    }

    private Path merge(int mode, int code) throws IOException {
        Path out = dir.resolve("case" + ++trial);
        var log = new ByteArrayOutputStream();
        try (var stream = new PrintStream(log)) {
            String[] args = {"--task", "merge", "--bfile", dir.resolve("old").toString(),
                    "--bmerge", dir.resolve("new").toString(), "--merge-mode", Integer.toString(mode),
                    "--genome-build", "GRCh38", "--out", out.toString()};
            assertEquals(code, PlinkToolsCli.run(args, stream, stream), log::toString);
        }
        if (code != 0) {
            String marker = code == 3 ? "SKIP3" : "FAIL2";
            assertTrue(log.toString().contains(marker), log::toString);
            assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains(marker), log::toString);
        }
        if (code != 0 || mode >= 6)
            for (String extension : List.of("bed", "bim", "fam"))
                assertFalse(Files.exists(out.resolve("merged." + extension)), extension);
        return out;
    }

    private static List<String> records(Path path) throws IOException {
        return Files.readAllLines(path).stream().map(s -> s.strip().replaceAll("\\s+", " ")).toList();
    }

    private void allPairs() throws IOException {
        // Old call varies by marker, new call by sample. All 16 ordered pairs occur exactly once.
        trio("old", BIM, FAM, 0x00, 0x55, 0xaa, 0xff);
        trio("new", BIM, FAM, 0xe4, 0xe4, 0xe4, 0xe4);
    }

    @Test void allOrderedCallPairsAcrossFiveWriteModes() throws IOException {
        allPairs();
        byte[][] expected = {
                bed(0x50, 0xe4, 0x69, 0xdd), // fill missing calls, set conflicting nonmissing pairs to missing
                bed(0x00, 0xe4, 0xaa, 0xff), // fill missing old calls only
                bed(0xe0, 0xe4, 0xe8, 0xec), // prefer nonmissing new calls
                bed(0x00, 0x55, 0xaa, 0xff), // retain old, including missing
                bed(0xe4, 0xe4, 0xe4, 0xe4)  // take new, including missing
        };
        for (int mode = 1; mode <= 5; mode++) {
            Path out = merge(mode, 0);
            assertArrayEquals(expected[mode-1], Files.readAllBytes(out.resolve("merged.bed")), "mode " + mode);
            assertEquals(FAM.lines().toList(), records(out.resolve("merged.fam")));
            assertEquals(BIM.lines().toList(), records(out.resolve("merged.bim")));
        }
        assertArrayEquals(expected[3], Files.readAllBytes(dir.resolve("old.bed")));
        assertArrayEquals(expected[4], Files.readAllBytes(dir.resolve("new.bed")));
    }

    private static Map<String,String> differences(Path out) throws IOException {
        List<String> rows = Files.readAllLines(out.resolve("differences.tsv"));
        assertEquals("SNP\tFID\tIID\tNEW\tOLD", rows.get(0));
        Map<String,String> result = new HashMap<>();
        for (String row : rows.subList(1, rows.size())) {
            String[] f = row.split("\t", -1);
            assertEquals(5, f.length, row);
            String key = String.join(" ", f[0], f[1], f[2]);
            assertNull(result.put(key, f[3] + " " + f[4]), row);
        }
        return result;
    }

    @Test void differenceModesSeparateMissingFromNonmissingAndUseBothSampleIds() throws IOException {
        allPairs();
        String[] sample = {"z s", "b t", "a s", "c v"};
        String[] call = {"A/A", "0/0", "A/G", "G/G"};
        for (int mode : List.of(6, 7)) {
            Map<String,String> expected = new HashMap<>();
            for (int old = 0; old < 4; old++)
                for (int next = 0; next < 4; next++)
                    if (old != next && (mode == 6 || (old != 1 && next != 1)))
                        expected.put("m" + old + " " + sample[next], call[next] + " " + call[old]);
            assertEquals(mode == 6 ? 12 : 6, expected.size());
            assertEquals(expected, differences(merge(mode, 0)));
        }
    }

    @Test void sortsUnionByPositionPreservesPanelOrderAndReorientsSwappedCalls() throws IOException {
        // The new panel reorders the two shared samples and adds a third family with IID s.
        String other = "c v 0 0 1 -9\nx s 0 0 2 -9\nz s 0 0 1 -9\n";
        String first = "1 first 0 5 C T\n", last = "2 last 0 20 G A\n";
        trio("old", MARKER + last, FAM, 0xb4, 0xe4);
        trio("new", first + "1 m0 0 10 G A\n", other, 0x38, 0x32);
        Path out = merge(1, 0);
        assertEquals((FAM + "x s 0 0 2 -9\n").lines().toList(), records(out.resolve("merged.fam")));
        assertEquals((first + MARKER + last).lines().toList(), records(out.resolve("merged.bim")));
        // Left-only and right-only positions are missing outside their own sample sets.
        assertArrayEquals(bed(0x17, 0x02, 0xb4, 0x03, 0xe4, 0x01),
                Files.readAllBytes(out.resolve("merged.bed")));
        assertTrue(differences(merge(6, 0)).isEmpty());
    }

    @Test void reportsOnlyActualDiscordanceAfterAlleleSwap() throws IOException {
        trio("old", MARKER, FAM, 0xe4);
        // G/G, missing, A/G, G/G in the reversed G A panel.
        trio("new", "1 m0 0 10 G A\n", FAM, 0x24);
        assertEquals(Map.of("m0 z s", "G/G A/A"), differences(merge(7, 0)));
        assertArrayEquals(bed(0xe5), Files.readAllBytes(merge(1, 0).resolve("merged.bed")));
    }

    @Test void rejectsIncompatiblePositionChromosomeOrAllelesEvenForReports() throws IOException {
        trio("old", MARKER, FAM, 0xe4);
        for (String variant : List.of("1 m0 0 11 A G", "2 m0 0 10 A G",
                "1 m0 0 10 C G", "1 m0 0 10 T C")) {
            trio("new", variant + "\n", FAM, 0xe4);
            merge(1, 2);
            merge(7, 2);
        }
    }

    @Test void rejectsDuplicateVariantAndDuplicateFamilyIndividualPairInEitherInput() throws IOException {
        for (String panel : List.of("old", "new")) {
            trio("old", MARKER, FAM, 0xe4);
            trio("new", MARKER, FAM, 0xe4);
            trio(panel, MARKER + "1 m0 0 20 A G\n", FAM, 0xe4, 0xe4);
            merge(1, 2);
            trio(panel, MARKER, FAM.replace("a s", "z s"), 0xe4);
            merge(1, 2);
        }
    }

    @Test void rejectsTruncatedOrNonMarkerMajorBedAndInvalidModes() throws IOException {
        allPairs();
        merge(0, 2);
        merge(8, 2);
        Files.write(dir.resolve("new.bed"), bed(0xe4, 0xe4, 0xe4));
        merge(1, 2);
        byte[] wrongLayout = bed(0xe4, 0xe4, 0xe4, 0xe4);
        wrongLayout[2] = 0;
        Files.write(dir.resolve("new.bed"), wrongLayout);
        merge(1, 2);
    }

    @Test void missingFilesSkipRatherThanYieldPartiallyMergedGenotypes() throws IOException {
        for (String name : List.of("old.fam", "new.bim", "new.bed")) {
            allPairs();
            Files.delete(dir.resolve(name));
            merge(1, 3);
        }
    }

    @Test void sharedMarkerSelectionKeepsAllSamplesAndChecksConflicts() throws IOException {
        trio("old", MARKER + "1 left 0 20 A C\n", FAM, 0xe4, 0x00);
        trio("new", MARKER + "1 right 0 30 T C\n", FAM, 0xff, 0xff);
        Path out = dir.resolve("only-shared");
        String[] args = {"--task", "merge", "--markers", "shared", "--genome-build", "GRCh37",
                "--bfile", dir.resolve("old").toString(), "--bmerge", dir.resolve("new").toString(),
                "--out", out.toString()};
        var log = new ByteArrayOutputStream();
        try (var stream = new PrintStream(log)) {
            assertEquals(0, PlinkToolsCli.run(args, stream, stream), log::toString);
        }
        assertEquals(MARKER.lines().toList(), records(out.resolve("merged.bim")));
        assertEquals(FAM.lines().toList(), records(out.resolve("merged.fam")));
        assertArrayEquals(bed(0xdd), Files.readAllBytes(out.resolve("merged.bed")));
        List<String> summary = records(out.resolve("merge.tsv"));
        assertTrue(summary.containsAll(List.of("overlapping_cells 4", "one_missing 1", "variants_union 3",
                "variants_written 1", "nonmissing_pairs 3", "discordant_nonmissing 2", "missing_output_genotypes 2")));
        assertTrue(log.toString().contains("disagree"));
    }

    @Test void comparisonUsesSampleKeysEvenWhenTheFirstPanelIsUnsorted() throws IOException {
        trio("old", MARKER, FAM, 0x00);
        trio("new", MARKER, "a s 0 0 2 -9\nz s 0 0 1 -9\n", 0x0c);
        assertEquals(Map.of("m0 z s", "G/G A/A"), differences(merge(6, 0)));
        assertEquals(Map.of("m0 z s", "G/G A/A"), differences(merge(7, 0)));
    }

    @Test void noCommonSubjectsDoesNotImplyConcordance() throws IOException {
        trio("old", MARKER, FAM, 0xe4);
        trio("new", MARKER, "x nonoverlap 0 0 1 -9\n", 0x02);
        var out = merge(7, 0);
        assertTrue(differences(out).isEmpty());
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("No shared nonmissing calls"));
    }

    @Test void refusesAmbiguousMetadataOrNonzeroPadding() throws IOException {
        trio("old", MARKER, FAM, 0xe4);
        for (String s : List.of("1 . 0 10 A G", "1 u 0 20 G G", "1 u 0 20 A 0", "1 u 0 20 G .",
                "23 u 0 20 A G", "1 u 0 0 C T")) {
            trio("new", s + "\n", FAM, 0xe4);
            merge(1, 2);
        }
        trio("new", MARKER, "a s 0 0 2 -9\n", 0x80);
        merge(1, 2);
    }
}
