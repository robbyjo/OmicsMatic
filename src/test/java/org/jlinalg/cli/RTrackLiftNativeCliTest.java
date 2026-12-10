/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class RTrackLiftNativeCliTest {
    @TempDir Path dir;
    static final String HEADER = "id\tchrom\tstart\tend\tstrand\tlabel\n";
    static final String REVERSE = "chain 1 chr1 100 + 0 12 chr2 100 - 10 25 1\n4 2 5\n6\n\n";

    private Path lift(String name, String chains, String ranges, String... extra) throws IOException {
        var chain = Files.writeString(dir.resolve(name+".chain"),chains);
        var input = Files.writeString(dir.resolve(name+".tsv"),HEADER+ranges);
        var out = dir.resolve(name);
        var args = new ArrayList<>(List.of("ranges","--chain",chain.toString(),"--input",input.toString(),"--out",out.toString()));
        args.addAll(List.of(extra));
        try (var sink = new PrintStream(OutputStream.nullOutputStream())) {
            assertEquals(0,RTrackLiftNativeCli.run(args.toArray(String[]::new),sink,sink));
        }
        return out;
    }

    @Test void clipsAndReflectsEachBlockAndKeepsGapRecordsAndMetadata() throws IOException {
        var out=lift("split",REVERSE,"dup\tchr1\t2\t9\t+\tx\ndup\tchr1\t5\t6\t-\ty\n"
                +"missing\tother\t1\t2\t*\tz\npoint\tchr1\t12\t12\t-\tNA\n");
        var rows=Files.readAllLines(out.resolve("ranges.tsv"));
        assertEquals(List.of("1\tdup\t1\tchr2\t87\t89\t-\tx","1\tdup\t2\tchr2\t79\t81\t-\tx",
                            "4\tpoint\t1\tchr2\t76\t76\t+\tNA"),rows.subList(1,rows.size()));
        assertEquals(List.of("input_row\tid\tmappings","1\tdup\t2","2\tdup\t0","3\tmissing\t0","4\tpoint\t1"),
                     Files.readAllLines(out.resolve("counts.tsv")));
    }

    @Test void widthZeroOnlyMapsInInteriorAndEmptyInputKeepsHeaders() throws IOException {
        var out=lift("zero",REVERSE,"a\tchr1\t1\t0\t*\tstart\nb\tchr1\t2\t1\t*\tinside\nc\tchr1\t5\t4\t*\tend\n");
        assertEquals(List.of("input_row\tid\tmappings","1\ta\t0","2\tb\t1","3\tc\t0"),
                     Files.readAllLines(out.resolve("counts.tsv")));
        assertEquals("2\tb\t1\tchr2\t90\t89\t*\tinside",Files.readAllLines(out.resolve("ranges.tsv")).get(1));
        assertEquals(1,Files.readAllLines(lift("empty",REVERSE,"").resolve("counts.tsv")).size());
    }

    @Test void usesSourceDependentFindOverlapsOrderAndDoesNotDeduplicate() throws IOException {
        String a="chain 3 x 40 + 3 12 A 20 + 0 9 8\n9\n\n";
        String b="chain 1 x 40 + 0 18 B 20 + 0 18 19\n18\n\n";
        String c="chain 2 x 40 + 0 18 C 20 + 0 18 21\n18\n\n";
        String q="p\tx\t5\t5\t*\tkey\n";
        var few=Files.readAllLines(lift("few",a+b+c,q).resolve("ranges.tsv"));
        var many=Files.readAllLines(lift("many",a+b+c,q.repeat(3)).resolve("ranges.tsv"));
        assertEquals(List.of("A","B","C"),few.subList(1,4).stream().map(s->s.split("\t")[3]).toList());
        assertEquals(List.of("B","C","A"),many.subList(1,4).stream().map(s->s.split("\t")[3]).toList());
        assertEquals(10,many.size());
    }

    @Test void negativeSourceAndDestinationAndExclusionOnEitherName() throws IOException {
        String chains="chain 1 x_alt 40 - 0 4 t 20 + 3 7 1\n4\n\n"
                     +"chain 1 x 40 - 0 4 t_alt 20 - 3 7 2\n4\n\n";
        String rows="p\tx_alt\t37\t37\t+\ta\np\tx\t40\t40\t-\tb\n";
        assertEquals(1,Files.readAllLines(lift("default",chains,rows).resolve("ranges.tsv")).size());
        var joined=Files.readAllLines(lift("keep",chains,rows,"--exclude","none").resolve("ranges.tsv"));
        assertEquals("1\tp\t1\tt\t7\t7\t-\ta",joined.get(1));
        assertEquals("2\tp\t1\tt_alt\t17\t17\t-\tb",joined.get(2));
    }

    @Test void malformedChainsAndCoordinatesReturnDiagnosticsWithoutPartialTables() throws IOException {
        var chain=Files.writeString(dir.resolve("bad.chain"),"chain 1 x 40 + 0 8 y 40 + 0 8 1\n7\n\n");
        var input=Files.writeString(dir.resolve("bad.tsv"),HEADER+"q\tx\t8\t3\t+\terror\n");
        try (var sink = new PrintStream(OutputStream.nullOutputStream())) {
            var args=new String[]{"ranges","--chain",chain.toString(),"--input",input.toString(),"--out",dir.resolve("bad-chain").toString()};
            assertEquals(2,RTrackLiftNativeCli.run(args,sink,sink));
            assertFalse(Files.exists(dir.resolve("bad-chain/ranges.tsv")));
            Files.writeString(chain,REVERSE);
            args[6]=dir.resolve("bad-query").toString();
            assertEquals(2,RTrackLiftNativeCli.run(args,sink,sink));
            assertFalse(Files.exists(dir.resolve("bad-query/counts.tsv")));
        }
    }
}
