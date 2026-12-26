/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import java.util.Map;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class IntogenMutPanningMaskTest {
    @TempDir Path root;
    private static final String HEADER = "psLayout version 3\n\n--------\n";
    private static final String A = "A".repeat(25);
    private static final String ONE = "Skin_:G_alt_1;-12,12;4;1,123,0";
    private static final String TWO = "Skin_:H_alt_1;-12,12;4;X,456,2";
    private final List<String> warnings = new ArrayList<>();

    private static String fasta(String id, String dna) {
        return ">" + id + "\n" + dna + "\n";
    }

    private static String hit(String id) {
        return "25\t0\t0\t0\t0\t0\t0\t0\t+\t" + id
                + "\t25\t0\t25\tchr1\t1000\t100\t125\t1\t25,\t0,\t100,\t" + A + ",\t" + A + ",\n";
    }

    private Map<String, Object> run(String query, String pslx, boolean uniform) throws IOException {
        return IntogenMutPanningMask.run(Files.writeString(root.resolve("Query.fa"), query),
                Files.writeString(root.resolve("OutputBLAT.txt"), pslx), "Skin", uniform, root, warnings);
    }

    @Test void selectsGroupAndModelInQueryOrderWithFirstNameAndOneMaskPerQuery() throws IOException {
        String other = ONE.replace("Skin_", "Other_");
        String uniform = ONE.replace("Skin_", "Skin_Uniform");
        String ref = ONE.replace("_alt_", "_ref_");
        String records = fasta(ONE, A) + fasta(TWO, A) + fasta(ONE, "C".repeat(25))
                + fasta(other, A) + fasta(uniform, A) + fasta(ref, A);
        var summary = run(records, HEADER + hit(TWO) + hit(other) + hit(uniform)
                + hit(ONE) + hit(ONE) + hit(ref), false);
        assertEquals(2L, summary.get("queries"));
        assertEquals(3L, summary.get("alignments"));
        assertEquals(2, summary.get("masked"));
        assertEquals("G\t1\t123\t0\nH\tX\t456\t2\n", Files.readString(root.resolve("masked.tsv")));
        assertTrue(warnings.get(0).contains("first"));
    }

    @Test void reverseComplementHandlesPartialQueryOffsetInUniformModel() throws IOException {
        String id = "Skin_Uniform:REV_alt_2;-14,13;5;Y,90,1";
        // Forward [2,27) in a 28 bp query starts at 1 on the reverse strand.
        String reverse = "t".repeat(24) + "g";
        String row = "25\t0\t0\t0\t0\t0\t0\t0\t-\t" + id
                + "\t28\t2\t27\tchrX\t100\t3\t28\t1\t25,\t1,\t3,\t" + reverse + ",\t" + reverse + ",\n";
        run(fasta(ONE, A) + fasta(id, "GGC" + "A".repeat(24) + "T"), HEADER + hit(ONE) + row, true);
        assertEquals("REV\tY\t90\t1\n", Files.readString(root.resolve("masked.tsv")));
        assertTrue(warnings.isEmpty());
    }

    @Test void excludesTwentyFourBreakAtHotspotAndMultipleBlocks() throws IOException {
        String id = "Skin_:K_alt_1;-25,25;4;2,501,0";
        String longDna = "A".repeat(51);
        String broken = A + "G" + A;
        String shortRun = "24\t0\t0\t0\t0\t0\t0\t0\t+\t" + ONE
                + "\t25\t1\t25\tchr1\t100\t0\t24\t1\t24,\t1,\t0,\t"
                + A.substring(1) + ",\t" + A.substring(1) + ",\n";
        String mismatch = "50\t1\t0\t0\t0\t0\t0\t0\t+\t" + id
                + "\t51\t0\t51\tchr1\t100\t0\t51\t1\t51,\t0,\t0,\t" + longDna + ",\t" + broken + ",\n";
        String sequences = A + ",A" + A + ",";
        String multi = "51\t0\t0\t0\t0\t0\t1\t2\t+\t" + id
                + "\t51\t0\t51\tchr1\t100\t0\t53\t2\t25,26,\t0,25,\t0,27,\t"
                + sequences + "\t" + sequences + "\n";
        run(fasta(ONE, A) + fasta(id, longDna) + fasta(TWO, A), HEADER + shortRun + mismatch + multi, false);
        assertEquals("", Files.readString(root.resolve("masked.tsv")));
        assertTrue(warnings.stream().anyMatch(s -> s.contains("no BLAT rows")));
    }

    @Test void rejectsStaleSequenceEvenWithMatchingNameAndLength() {
        String changed = "A".repeat(12) + "C" + "A".repeat(12);
        for (String strand : List.of("+", "-")) {
            String row = hit(ONE).replace("\t+\t", "\t" + strand + "\t");
            String alignment = strand.equals("-") ? row.replace(A, "T".repeat(25)) : row;
            assertTrue(assertThrows(IOException.class, () ->
                    run(fasta(ONE, changed), HEADER + alignment, false)).getMessage().contains("query DNA"));
        }
        assertFalse(Files.exists(root.resolve("masked.tsv")));
    }

    @Test void rejectsInvalidOrUnrelatedEvidenceBeforeWriting() {
        String records = fasta(ONE, A);
        for (String pslx : List.of("", hit(ONE), HEADER, HEADER + hit(TWO),
                HEADER + hit(ONE) + "incomplete\n", HEADER + hit(ONE).replace("25,", "24,"),
                HEADER + hit(ONE).replace("100,", "300,"), HEADER + hit(ONE).replace("\t+\t", "\t?\t"))) {
            assertThrows(IOException.class, () -> run(records, pslx, false));
        }
        assertThrows(IOException.class, () -> run(records, HEADER + hit(ONE), true));
        assertThrows(IOException.class, () -> run(fasta(ONE, "AAA"), HEADER + hit(ONE), false));
        assertThrows(IOException.class, () -> run(">" + ONE + "\n", HEADER + hit(ONE), false));
        assertFalse(Files.exists(root.resolve("masked.tsv")));
    }
}
