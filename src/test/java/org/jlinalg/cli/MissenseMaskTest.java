/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.math.BigDecimal;
import java.nio.file.*;
import java.util.*;
import org.jlinalg.genetics.MissenseMask;
import org.jlinalg.genetics.MissenseMask.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.jlinalg.genetics.MissenseMask.State.*;
import static org.junit.jupiter.api.Assertions.*;

class MissenseMaskTest {
    @TempDir Path temp;

    @Test void exactBoundaryExceedsDoublePrecision() {
        var lower = new BigDecimal("0.00999999999999999999999999");
        var higher = new BigDecimal("0.01000000000000000000000001");
        assertEquals(lower.doubleValue(), higher.doubleValue());
        assertEquals(YES, Profile.P127_META.eligible(0, lower, null));
        assertEquals(NO, Profile.P152_METHODS.eligible(0, higher, null));
        assertEquals(UNKNOWN, Profile.P152_METHODS.eligible(0, null, 1L));
        assertEquals(YES, Profile.P152_METHODS.eligible(4, null, 1L));
        assertEquals(UNKNOWN, Profile.P152_METHODS.eligible(4, lower, null));
        assertThrows(IllegalArgumentException.class, () -> Profile.P152_METHODS.eligible(4, null, 0L));
    }

    @Test void unknownsCanStillSettleSomeVotes() {
        var mask = new MissenseMask(Set.of("missense_variant"), true, YES, UNKNOWN, NO, UNKNOWN, UNKNOWN);
        assertEquals(CallClass.SOME, mask.classification());
        assertEquals(NO, mask.member(Group.FIVE));
        assertEquals(NO, mask.member(Group.ALL));
        assertEquals(YES, mask.member(Group.ANY));
        assertEquals(NO, NO.and(UNKNOWN));
        assertEquals(UNKNOWN, UNKNOWN.and(YES));
    }

    @Test void compoundLossTakesPrecedenceOverMissense() {
        for (String term : List.of("start_lost", "stop_lost", "stop_gained", "splice_donor_variant",
                "splice_acceptor_variant", "frameshift_variant")) {
            var mask = new MissenseMask(Set.of(term, "missense_variant"), false, YES, YES, YES, YES, YES);
            assertEquals(CallClass.PLOF, mask.classification());
            assertEquals(YES, mask.member(Group.PLOF_ANY));
            assertEquals(NO, mask.member(Group.ANY));
            assertEquals(NO, mask.member(Group.ALL));
            assertEquals(NO, mask.zero());
        }
    }

    private static final String HEADER = "genome_build chrom pos ref alt gene transcript consequence "
            + "SIFT_pred Polyphen2_HDIV_pred Polyphen2_HVAR_pred LRT_pred MutationTaster_pred aaf alt_count\n";
    private static final String ROW = "GRCh38 chr2 100 G A GN T.2 missense_variant 1 1 1 . 1 . 1\n";
    private static final String SELECTION = "CHROM POS REF ALT Gene Feature Consequence decision\n";
    private static final String MATCH = "chr2 100 G A GN T.2 missense_variant SELECTED\n";

    private Path invoke(int code, String rows, String selection) throws Exception {
        Path in = Files.writeString(temp.resolve("input.tsv"), (HEADER + rows).replace(' ', '\t'));
        Path out = temp.resolve(UUID.randomUUID().toString());
        var args = new ArrayList<>(List.of("five", "--profile", "p152-methods", "--calls", "binary",
                "--build", "GRCh38", "--order", "position", "--input", in.toString(), "--out", out.toString()));
        if (selection != null) {
            Path selected = Files.writeString(temp.resolve("selected.tsv"), (SELECTION + selection).replace(' ', '\t'));
            args.addAll(List.of("--selected", selected.toString()));
        }
        try (var log = new PrintStream(OutputStream.nullOutputStream())) {
            assertEquals(code, MissenseVotes.run(args.toArray(String[]::new), log, log));
        }
        assertEquals(code == 0, Files.exists(out.resolve("counts.tsv")));
        return out;
    }

    @Test void verifyExactOrderedSelectionAndGeneBounds() throws Exception {
        Path out = invoke(0, ROW, MATCH);
        String counts = Files.readString(out.resolve("counts.tsv"));
        assertTrue(counts.contains("GN\tSINGLETON\tfive\t0\t1\t1\n"));
        assertTrue(counts.contains("GN\tSINGLETON\tany\t1\t1\t0\n"));
        assertTrue(counts.contains("GN\tLE_0.01\tany\t0\t1\t1\n"));
        for (String s : List.of("", MATCH + MATCH, MATCH.replace("SELECTED", "TIED"),
                MATCH.replace("T.2", "T"), MATCH.replace("G A", "A G"), MATCH.replace("GN", "X")))
            invoke(2, ROW, s);
    }

    @Test void rejectMisalignedOrUnsupportedInput() throws Exception {
        invoke(3, "", null);
        for (String s : List.of(ROW.replace("T.2", "T;S"), ROW.replace("1 . 1", "1;1 . 1"),
                ROW.replace("missense_variant", "missense"), ROW.replace("chr2", "chr23"),
                ROW.replace("G A", "A A"), ROW.replace("G A", "A T,G"),
                ROW.replace("1 . 1\n", "1 0 1\n"), ROW + ROW.replace("chr2", "2"),
                ROW + ROW.replace("100", "99"), ROW + ROW.replace("GN", "GN2").replace("1 . 1\n", "1 . 2\n"),
                ROW + ROW.replace("chr2", "chr3").replace("GN", "GN2") + ROW.replace("100", "101")))
            invoke(2, s, null);
    }
}
