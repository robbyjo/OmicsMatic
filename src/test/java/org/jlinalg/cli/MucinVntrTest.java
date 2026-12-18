/* Copyright (C) 2026 JLinAlg contributors
 * SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;

import java.io.IOException;
import java.io.StringWriter;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.security.MessageDigest;
import java.util.HexFormat;
import java.util.Map;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class MucinVntrTest {
    @TempDir Path temp;
    private static final String A = "A".repeat(30);
    private static final String C = "C".repeat(30);
    private static final String PAL = "AT".repeat(15);
    private static final String WORDS = "id\tword\nc\t" + C + "\na\t" + "aaa ".repeat(10)
            + "\npal\t" + PAL + "\nac\t" + "AC".repeat(15) + "\nag\t" + "AG".repeat(15) + "\n";
    private static final String GROUPS = "id\tgroup\nh\tH3\nn\tnon-H3\n";
    private static final String FASTA = ">h\n" + A + "\n>n\n" + C + "\n";

    private Path input(String file, String contents) throws IOException {
        return Files.writeString(temp.resolve(file), contents);
    }

    @Test void normalizesBeforeHashingAndRejectsAnUnrelatedFiveWordPanel() throws Exception {
        Path words = input("words.tsv", WORDS);
        String sorted = String.join("\n", A, "AC".repeat(15), "AG".repeat(15), PAL, C) + "\n";
        String hash = HexFormat.of().formatHex(MessageDigest.getInstance("SHA-256")
                .digest(sorted.getBytes(StandardCharsets.US_ASCII)));
        assertEquals(hash, MucinVntr.digest(MucinVntr.readWords(words)));
        Path fasta = input("tracts.fa", FASTA);
        Path groups = input("groups.tsv", GROUPS);
        IOException ex = assertThrows(IOException.class, () -> MucinVntr.analyze(words, fasta, groups, temp));
        assertTrue(ex.getMessage().contains("differs from P235 Note S1"));
        assertFalse(Files.exists(temp.resolve("sequences.tsv")));
        assertFalse(Files.exists(temp.resolve("summary.tsv")));
    }

    @Test void rejectsTruncationDuplicateWordsBadBasesExtraFieldsAndDuplicateIds() {
        for (String bad : new String[] {
                WORDS.replace(C, C.substring(0, 24)), WORDS.replace(C, A), WORDS.replace(C, "N".repeat(30)),
                WORDS.replace(C, C + "G"), WORDS.replace("ag\t", "ac\t"), WORDS.replace("c\t" + C, "c\t" + C + "\t1"),
                WORDS.replace("word", "words"), WORDS + "extra\t" + "G".repeat(30) + "\n", WORDS.substring(0, WORDS.indexOf("ag\t"))
        }) {
            assertThrows(IOException.class, () -> MucinVntr.readWords(input("bad.tsv", bad)), bad);
        }
    }

    @Test void countsOverlapsAcrossLinesAndUsesRecordDenominatorsForEachGroup() throws IOException {
        var panel = MucinVntr.readWords(input("words.tsv", WORDS));
        Path groups = input("groups.tsv", GROUPS + "j\tH3\nk\tH3\nm\tnon-H3\n");
        Path fasta = temp.resolve("tracts.fa.gz");
        try (var stream = new GZIPOutputStream(Files.newOutputStream(fasta))) {
            String data = ">h description\na\n" + A + "\n>j\n" + PAL + "AT\n>k\n" + "g".repeat(31)
                    + "\n>n\n" + C + "\n>m\n" + "T".repeat(30);
            stream.write(data.getBytes(StandardCharsets.US_ASCII));
        }
        var rows = new StringWriter();
        var result = MucinVntr.scan(panel, fasta, groups, rows);
        var lines = rows.toString().lines().toList();
        assertEquals(26, lines.size());
        assertTrue(lines.contains("h\tH3\ta\t31\t2\t2\t0\t2\t1"));
        assertTrue(lines.contains("k\tH3\tc\t31\t2\t0\t2\t2\t1"));
        assertTrue(lines.contains("j\tH3\tpal\t32\t3\t2\t0\t2\t1")); // one count per palindromic start
        assertTrue(lines.contains("m\tnon-H3\ta\t30\t1\t0\t1\t1\t1"));
        assertTrue(lines.contains("n\tnon-H3\tpal\t30\t1\t0\t0\t0\t0"));
        assertEquals("3\t1\t2\t0.3333333333333333", result.get("a").h3.tsv());
        assertEquals("2\t1\t1\t0.5", result.get("a").other.tsv());
        assertEquals("FALSE", result.get("a").exclusive());
        assertEquals("TRUE", result.get("pal").exclusive());
        assertEquals("NOT_OBSERVED", result.get("ag").exclusive());
    }

    @Test void positiveInControlsAloneIsNotH3Exclusive() throws IOException {
        var result = MucinVntr.scan(Map.of("c", C), input("tracts.fa", FASTA),
                input("groups.tsv", GROUPS), new StringWriter());
        assertEquals("FALSE", result.get("c").exclusive());
    }

    @Test void rejectsMissingDenominatorsUnknownGroupsAndDuplicateOrUnmatchedIds() throws IOException {
        Path fasta = input("tracts.fa", FASTA);
        for (String bad : new String[] {
                GROUPS.replace("non-H3", "H3"), GROUPS.replace("non-H3", "unknown"),
                GROUPS.replace("h\tH3", "h\tnon-H3"),
                GROUPS + "h\tH3\n", GROUPS + "missing\tH3\n", GROUPS.replace("n\tnon-H3", "z\tnon-H3")
        }) {
            assertThrows(IOException.class, () -> MucinVntr.scan(Map.of("a", A), fasta,
                    input("groups.tsv", bad), new StringWriter()), bad);
        }
    }

    @Test void rejectsUncallableTractsOrMalformedFastaInsteadOfScoringThemAbsent() throws IOException {
        Path groups = input("groups.tsv", GROUPS);
        for (String bad : new String[] {
                "", FASTA.replace(A, ""), FASTA.replace(A, A.substring(1)), FASTA.replace(A, "N" + A),
                FASTA.replace(">h", ">"), "A\n" + FASTA, FASTA + ">h copy\n" + A + "\n", FASTA.replace(">n", ">x")
        }) {
            assertThrows(IOException.class, () -> MucinVntr.scan(Map.of("a", A),
                    input("tracts.fa", bad), groups, new StringWriter()), bad);
        }
    }
}
