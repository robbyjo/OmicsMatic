/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;
import java.util.Map;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class MashMapSummaryTest {
    @TempDir Path dir;

    private Path file(String name, String content) throws IOException {
        return Files.writeString(dir.resolve(name), content);
    }

    private static String paf(String query, int length, int qs, int qe, String strand,
                              String target, int ts, int te, int block) {
        // A below-threshold estimate can pass the original upper-bound test.
        return query + "\t" + length + "\t" + qs + "\t" + qe + "\t" + strand + "\t"
                + target + "\t40\t" + ts + "\t" + te + "\t2\t" + block + "\t12\tid:f:0.94\tkc:f:1.01";
    }

    @Test void distinguishesBlockSpanAndUnionWhileKeepingTiesAndUnmappedRows() throws IOException {
        Path queries = file("q.fa", ">z desc\r\n" + "n".repeat(20) + "\r\n>u\nRYn\n>a\tmore\nNNNN\nNNNNNN");
        Path targets = file("r.fa", ">ty\n" + "N".repeat(40) + "\n>tx\n" + "N".repeat(40)
                + "\n>tz\n" + "N".repeat(40) + "\n");
        String first = paf("z",20,10,16,"-","ty",28,34,6);
        Path input = file("m.paf", String.join("\n",
                paf("z",20,1,18,"+","tx",16,34,18), first,
                paf("a",10,0,10,"+","tx",30,39,10),
                paf("z",20,0,5,"+","tz",0,4,5),
                paf("z",20,0,6,"+","ty",0,6,6), first,
                paf("a",10,5,10,"-","tx",30,39,10)));
        assertEquals(2, MashMapSummary.summarize(input, queries, targets, dir));
        var byQuery = Files.readAllLines(dir.resolve("queries.tsv"));
        assertEquals(List.of(
                "query\tquery_length\trecords\tduplicate_records\tmapped_targets\tbest_block_bp\ttop_count\tstatus",
                "z\t20\t5\t1\t3\t18\t2\tTIED", "u\t3\t0\t0\t0\t0\t0\tUNMAPPED",
                "a\t10\t2\t0\t1\t20\t1\tUNIQUE"), byQuery);
        var scores = Files.readAllLines(dir.resolve("scores.tsv"));
        assertEquals(List.of(
                "z\tty\t3\t1\t18\t18\t18\t12\t12\t0\t1\t1\t1\t0\t0",
                "z\ttx\t1\t0\t18\t17\t18\t17\t18\t0\t1\t0\t1\t1\t1",
                "z\ttz\t1\t0\t5\t5\t4\t5\t4\t0\t0\t0\t0\t0\t0",
                "a\ttx\t2\t0\t20\t15\t18\t10\t9\t1\t1\t1\t1\t1\t1"),
                scores.subList(1, scores.size()));
        assertEquals(15, scores.get(0).split("\t").length);
    }

    @Test void emptyPafHasOneStatusPerQueryAndNoArtificialHit() throws IOException {
        assertEquals(0, MashMapSummary.summarize(file("empty.paf", ""), file("q.fa", ">q\nN\n"),
                file("t.fa", ">t\nN\n"), dir));
        assertEquals(1, Files.readAllLines(dir.resolve("scores.tsv")).size());
        assertEquals("q\t1\t0\t0\t0\t0\t0\tUNMAPPED",
                Files.readAllLines(dir.resolve("queries.tsv")).get(1));
    }

    @Test void unsortedIntervalsUnionByAxisAndExactDuplicatesIncludeTags() throws IOException {
        String row = paf("q",20,5,10,"+","t",9,16,7);
        Path input = file("m.paf", String.join("\r\n", row,
                row.replace("0.94","0.941"),
                paf("q",20,2,8,"-","t",10,14,6),
                paf("q",20,0,5,"+","t",16,21,5),
                paf("q",20,17,20,"-","t",39,39,3) + "\tjc:f:4e-2"));
        assertEquals(1, MashMapSummary.summarize(input, Map.of("q",20L), Map.of("t",40L), dir));
        assertEquals("q\tt\t5\t0\t28\t24\t23\t13\t12\t0\t1\t1\t1\t1\t1",
                Files.readAllLines(dir.resolve("scores.tsv")).get(1));
    }

    @Test void incompatibleRowsFailBeforeCreatingOutputs() throws IOException {
        String row = paf("q",20,1,8,"+","t",2,9,7);
        for (String bad : List.of("", "q 20 1 7 + t 40 2 8 94", row.replace("q\t20", "z\t20"),
                row.replace("q\t20", "q\t21"), row.replace("t\t40", "t\t38"),
                row.replace("\t+\t", "\t?\t"), row.replace("\t8\t+", "\t0\t+"),
                row.replace("\t8\t+", "\t21\t+"), row.replace("\t8\t+", "\t1\t+"),
                row.replace("\t2\t9\t", "\t2\t41\t"), row.replace("\t2\t9\t", "\t2\t2\t"),
                row.replace("\t7\t12\t", "\t6\t12\t"), row.replace("\t7\t12\t", "\t7\t256\t"),
                row.replace("\t7\t12\t", "\t7\t-1\t"), row.replace("0.94", "94"),
                row.replace("kc:f:1.01", "kc:f:NaN"), row.replace("id:f", "id:i"), row + "\tstray")) {
            Path input = file("bad.paf", row + "\n" + bad + "\n");
            IOException error = assertThrows(IOException.class, () ->
                    MashMapSummary.summarize(input, Map.of("q",20L), Map.of("t",40L), dir), bad);
            assertTrue(error.getMessage().contains("row 2"), error::getMessage);
            assertFalse(Files.exists(dir.resolve("queries.tsv")));
            assertFalse(Files.exists(dir.resolve("scores.tsv")));
        }
    }

    @Test void rejectsEmptyDuplicateAndNonDnaRecordsAndReadsLongUnwrappedSequences() throws IOException {
        for (String text : List.of("", ">x\n", ">\nN\n", "> x\nN\n", ">x\nA\n>x more\nN\n",
                "N\n", ">x\nN\n>y", ">x\nA G\n", ">x\nACG!\n", ">x\n>y\nN\n")) {
            assertThrows(IOException.class, () -> MashMapSummary.fastaLengths(file("q.fa", text)), text);
        }
        Path sequence = file("big.fa", ">long descriptive header\n" + "N".repeat(140_000));
        assertEquals(Map.of("long",140_000L), MashMapSummary.fastaLengths(sequence));
    }

    @Test void preservesExistingFilesAndRollsBackFirstWriter() throws IOException {
        Path input = file("empty.paf", "");
        Path existing = file("queries.tsv", "retain\n");
        assertThrows(IOException.class, () ->
                MashMapSummary.summarize(input, Map.of("q",20L), Map.of("t",40L), dir));
        assertEquals("retain\n", Files.readString(existing));
        assertFalse(Files.exists(dir.resolve("scores.tsv")));
    }

    @Test void cumulativeLengthsUseLongAndRejectArithmeticOverflow() throws IOException {
        String row = paf("q",20,0,10,"+","t",0,10,10).replace("\t10\t12\t", "\t2000000000\t12\t");
        Path input = file("m.paf", row + "\n" + row);
        assertEquals(1, MashMapSummary.summarize(input, Map.of("q",20L), Map.of("t",40L), dir));
        assertEquals("q\t20\t2\t1\t1\t4000000000\t1\tUNIQUE",
                Files.readAllLines(dir.resolve("queries.tsv")).get(1));
        String huge = row.replace("2000000000", Long.toString(Long.MAX_VALUE));
        Path other = Files.createDirectory(dir.resolve("other"));
        Path overflow = file("bad.paf", huge + "\n" + huge);
        assertThrows(IOException.class, () ->
                MashMapSummary.summarize(overflow, Map.of("q",20L), Map.of("t",40L), other));
        assertFalse(Files.exists(other.resolve("queries.tsv")));
    }
}
