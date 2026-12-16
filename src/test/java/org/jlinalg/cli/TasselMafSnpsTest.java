/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class TasselMafSnpsTest {
    @TempDir Path temp;
    private final ByteArrayOutputStream messages = new ByteArrayOutputStream();

    private int run(Path maf, String out) {
        try (var log = new PrintStream(messages)) {
            return TasselMafSnps.run(new String[]{"maf-snps", "--maf", maf.toString(), "--out", temp.resolve(out).toString()}, log, log);
        }
    }

    @Test void reportsReferenceCoordinatesAcrossGapsAndKeepsReverseQueryText() throws Exception {
        String input = """
                ##maf version=1
                a score=5
                s chr1A 100 8 + 200 ac-gtacna
                s line1 30 9 - 160 acaggacna
                q line1 999999999

                a score=6
                s chr1A 105 3 + 200 ACA
                s line2 80 3 + 200 ATA
                """;
        Path path = temp.resolve("in.maf.gz");
        try (var gzip = new GZIPOutputStream(Files.newOutputStream(path))) {
            gzip.write(input.getBytes(StandardCharsets.UTF_8));
        }
        assertEquals(0, run(path, "ok"), messages.toString());
        assertEquals(List.of("block\treference\tposition_1based\tref\talt\tquery\tquery_strand",
                        "1\tchr1A\t104\tT\tG\tline1\t-", "2\tchr1A\t107\tC\tT\tline2\t+"),
                Files.readAllLines(temp.resolve("ok/snps.tsv")));
        assertEquals("2\t1\t12\t1\t1\t8\t2\t2\t0", Files.readAllLines(temp.resolve("ok/summary.tsv")).get(1));
    }

    @Test void excludesComplexChangesAndDoesNotBridgeBlocks() throws Exception {
        Path file = temp.resolve("edge.maf");
        Files.writeString(file, """
                a score=1
                s ref 0 6 + 12 AACAAT
                s qry 0 6 + 21 CACCAT
                a score=2
                s ref 6 6 + 12 ACGNGA
                s qry 6 6 + 21 ACANGA
                a score=3
                s ref 0 6 + 12 AACCAA
                s qry 0 6 + 21 AATGAA
                """);
        assertEquals(0, run(file,"bounds"), messages.toString());
        assertEquals(List.of("block\treference\tposition_1based\tref\talt\tquery\tquery_strand",
                    "1\tref\t4\tA\tC\tqry\t+"),Files.readAllLines(temp.resolve("bounds/snps.tsv")));
    }

    @Test void preservesLargePositionsAndRepeatVisitsToTheSameLocus() throws Exception {
        Path file = temp.resolve("multi.maf");
        String block = "a score=1\ns chr 3000000000 3 + 4000000000 ACA\ns query 0 3 + 3 ATA\n";
        Files.writeString(file,block+block);
        assertEquals(0,run(file,"repeat"),messages.toString());
        var rows=Files.readAllLines(temp.resolve("repeat/snps.tsv"));
        assertEquals("1\tchr\t3000000002\tC\tT\tquery\t+",rows.get(1));
        assertEquals("2\tchr\t3000000002\tC\tT\tquery\t+",rows.get(2));
    }

    @Test void malformedBlocksDoNotAdmitPartialResults() throws Exception {
        String valid = "a score=1\ns r 0 3 + 3 ACA\ns q 0 3 + 3 ATA\n";
        List<String> invalid = List.of("s third 0 3 + 3 TTT\n", "a score=3\ns r 0 3 + 3 ACA\n",
                "a\ns r 0 3 + 3 ACA\ns q 0 3 + 3 A-TA\n",
                "a\ns r 1 3 + 3 AAA\ns q 0 3 + 3 AAA\n",
                "a\ns r 0 2 + 2 A-C\ns q 0 2 + 2 T-G\n",
                "a\ns r 0 3 - 3 ACA\ns q 0 3 + 3 ATA\n");
        for (int i=0; i<invalid.size(); i++) {
            var path=temp.resolve("bad"+i+".maf");
            Files.writeString(path,valid+invalid.get(i));
            assertEquals(2,run(path,"bad"+i),messages.toString());
            assertFalse(Files.exists(temp.resolve("bad"+i+"/snps.tsv")));
            assertTrue(Files.isRegularFile(temp.resolve("bad"+i+"/WARNINGS.md")));
        }
    }

    @Test void missingInputIsAnActionableSkip() {
        assertEquals(3,run(temp.resolve("absent.maf"),"missing"),messages.toString());
        assertTrue(messages.toString().contains("SKIP3"));
    }
}
