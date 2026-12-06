/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;
import java.util.function.LongToIntFunction;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import static org.junit.jupiter.api.Assertions.*;

class YakTrioEvalTest {
    @TempDir Path dir;

    private static long hash(String kmer) {
        long[] found = new long[1];
        YakKmers.scan(kmer, kmer.length(), (end, hash) -> found[0] = hash);
        return found[0];
    }

    private static LongToIntFunction parents(int k) {
        long p = hash("A".repeat(k)), m = hash("C".repeat(k));
        assertNotEquals(p, m);
        return h -> h == p ? 2 : h == m ? 8 : -1;
    }

    private Path fasta(String text) throws IOException {
        return Files.writeString(dir.resolve("assembly.fa"), text);
    }

    private static List<String> records(Path report) throws IOException {
        return Files.readAllLines(report).stream().filter(line -> !line.startsWith("C")).toList();
    }

    @Test void streakBoundariesVoteCountsSwitchCoordinatesAndOriginalHeaders() throws Exception {
        Path input = fasta(">mixed annotation\nAAANNCCCNNCNNAA\n>short\nC\n");
        Path report = dir.resolve("report");
        var t = YakTrioEval.evaluate(input, 1, 2, true, true, parents(1), report);
        assertEquals(new YakTrioEval.Totals(2, 1, 2, 7, 3, 8, 5, 3), t);
        assertEquals(List.of("E\tmixed\t8\t1\t2", "F\tmixed\t1\t0\t4\t1", "E\tmixed\t15\t2\t1",
                "F\tmixed\t2\t5\t9\t1", "F\tmixed\t1\t13\t16\t1",
                "S\tmixed\t5\t3\t3\t1\t1\t2\t15", "S\tshort\t0\t0\t0\t0\t0\t0\t1",
                "W\t2\t7\t0.285714", "H\t3\t8\t0.375000", "N\t5\t3\t0.375000"), records(report));
        assertEquals("C\tS  seqName     #patKmer  #patKmer  #pat-pat  #pat-mat  #mat-pat  #mat-mat  seqLen",
                Files.readAllLines(report).get(0));
        assertThrows(IOException.class, () -> YakTrioEval.evaluate(input, 1, 2, false, false, parents(1), report));
    }

    @Test void nonoverlappingVotesAndSameParentFragmentsAcrossUnknownSequence() throws Exception {
        Path report = dir.resolve("report");
        YakTrioEval.evaluate(fasta(">gapped\nAAAAAANNNAAAA\n>maternal\nCCCC\n"), 3, 2, false, true, parents(3), report);
        assertEquals(List.of("F\tgapped\t1\t0\t14\t2", "F\tmaternal\t2\t0\t5\t1",
                "S\tgapped\t3\t0\t2\t0\t0\t0\t13", "S\tmaternal\t0\t1\t0\t0\t0\t0\t4",
                "W\t0\t2\t0.000000", "H\t0\t3\t0.000000", "N\t3\t1\t0.250000"), records(report));
    }

    @Test void tiesAndMissingVotesRemainDistinctFromSingleVotes() throws Exception {
        Path report = dir.resolve("report");
        Path input = fasta(">one-pat\nAAAA\n>one-mat\nCCCC\n>none\nNNNN\n");
        var t = YakTrioEval.evaluate(input, 3, 2, false, false, parents(3), report);
        assertEquals(new YakTrioEval.Totals(3, 0, 0, 0, 0, 0, 1, 1), t);
        assertEquals(List.of("S\tone-pat\t1\t0\t0\t0\t0\t0\t4", "S\tone-mat\t0\t1\t0\t0\t0\t0\t4",
                "S\tnone\t0\t0\t0\t0\t0\t0\t4", "W\t0\t0\t-nan", "H\t0\t0\t-nan", "N\t1\t1\t0.500000"), records(report));
        for (int flag : new int[]{-1, 0, 1, 4, 5, 6, 9, 10}) {
            Path ambiguous = dir.resolve("ambiguous-" + flag);
            var noVotes = YakTrioEval.evaluate(input, 3, 1, true, true, h -> flag, ambiguous);
            assertEquals(0, noVotes.paternal() + noVotes.maternal());
            assertEquals("N\t0\t0\t-nan", records(ambiguous).get(5));
        }
    }

    @Test void sequenceBatchOrderingAndIndependentErrorAndFragmentSwitches() throws Exception {
        Path input = fasta(">a\nAACCAA\n>b\nCCAA\n");
        Path batched = dir.resolve("batched"), unbatched = dir.resolve("unbatched");
        YakTrioEval.evaluate(input, 1, 2, true, false, parents(1), batched, 6);
        YakTrioEval.evaluate(input, 1, 2, true, false, parents(1), unbatched);
        assertEquals("S\ta\t4\t2\t2\t1\t1\t1\t6", records(batched).get(2));
        assertEquals("E\tb\t4\t2\t1", records(unbatched).get(2));
        assertTrue(records(unbatched).stream().noneMatch(s -> s.startsWith("F")));
        assertEquals(records(batched).subList(5, 8), records(unbatched).subList(5, 8));
        try (var files = Files.list(dir)) {
            assertTrue(files.noneMatch(f -> f.getFileName().toString().startsWith(".yak-sequence-summaries-")));
        }
    }

    @Test void cPrintfHalfEvenTiesAndRoundedBinaryValue() {
        assertEquals("0.007812", YakTrioEval.rate(1, 128));
        assertEquals("0.023438", YakTrioEval.rate(3, 128));
        assertEquals("0.166667", YakTrioEval.rate(1, 6));
        assertEquals("-nan", YakTrioEval.rate(0, 0));
    }
}
