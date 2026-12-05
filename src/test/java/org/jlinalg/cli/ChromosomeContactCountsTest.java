/* Copyright (C) 2026 JLinAlg contributors
 * SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

final class ChromosomeContactCountsTest {
    @TempDir Path dir;

    @Test void countsEachCisContactOnceAndBothTransEndsAcrossGzipMembers() throws Exception {
        Path pairs = dir.resolve("contacts.pairs.gz");
        try (var bytes = Files.newOutputStream(pairs)) {
            for (String member : new String[] {
                    "#columns: readID chr1 pos1 chr2 pos2 strand1 strand2\nr1\tchr1\t1\tchr1\t1\t+\t-\n",
                    "r2\tchr1\t1\tchrX\t2\t+\t-\nr3\tchrX\t7\tchr1\t2\t-\t+\n" }) {
                var gz = new GZIPOutputStream(bytes);
                gz.write(member.getBytes(StandardCharsets.UTF_8));
                gz.finish();
            }
        }
        var out = new ByteArrayOutputStream();
        var err = new ByteArrayOutputStream();
        assertEquals(0, HicProToolsCli.run(new String[]{"--chromosome-counts", pairs.toString()},
                new PrintStream(out), new PrintStream(err)), err.toString());
        assertEquals("chrom\tcis_count\ttrans_count\ttrans_first\ttrans_second\n"
                + "chr1\t1\t2\t1\t1\nchrX\t0\t2\t1\t1\n", out.toString().replace("\r\n", "\n"));
    }

    @Test void countsSymmetricMatrixWithOneBasedBinBoundaries() throws Exception {
        Path pairs = dir.resolve("binned.pairs");
        Files.writeString(pairs, "r1\tc1\t1\tc1\t10\t+\t-\n"
                + "r2\tc1\t10\tc1\t11\t+\t-\n"
                + "r3\tc1\t11\tc1\t20\t+\t-\n"
                + "r4\tc2\t10\tc1\t11\t+\t-\n");
        var out = new ByteArrayOutputStream();
        var err = new ByteArrayOutputStream();
        var flags = new String[]{"--chromosome-counts", pairs.toString(), "--bin-size", "10"};
        assertEquals(0, HicProToolsCli.run(flags, new PrintStream(out), new PrintStream(err)), err.toString());
        assertEquals("chrom\tcis_count\ttrans_count\ttrans_first\ttrans_second\tcis_diagonal_contacts\tcis_matrix_row_sum\n"
                + "c1\t3\t1\t0\t1\t2\t4\nc2\t0\t1\t1\t0\t0\t0\n", out.toString().replace("\r\n", "\n"));
        for (String invalid : new String[]{"0", "-2", "1.5"}) {
            flags[3] = invalid;
            out.reset();
            assertEquals(2, HicProToolsCli.run(flags, new PrintStream(out), new PrintStream(err)));
            assertEquals(0, out.size());
        }
    }

    @Test void rejectsInvalidOrUnsupportedInputsBeforePrintingAnyCounts() throws Exception {
        Path pairs = dir.resolve("invalid.pairs");
        String good = "r1\tc1\t1\tc2\t2\t+\t-\n";
        for (String text : new String[] {"", good + "short\n", good + "r2\t!\t0\tc2\t2\t-\t+\n",
                "#columns: readID chr1 chr2 pos1 pos2 strand1 strand2\n" + good,
                good + "r2\tc1\t1\tc2\t9223372036854775808\t-\t+\n"}) {
            Files.writeString(pairs, text);
            var out = new ByteArrayOutputStream();
            var err = new ByteArrayOutputStream();
            assertEquals(2, HicProToolsCli.run(new String[]{"--chromosome-counts", pairs.toString()},
                    new PrintStream(out), new PrintStream(err)));
            assertEquals(0, out.size());
            assertTrue(err.toString().contains("Check the input path"));
        }
    }
}
