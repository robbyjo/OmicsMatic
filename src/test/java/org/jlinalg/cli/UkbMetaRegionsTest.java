/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.*;
import java.util.*;
import static org.junit.jupiter.api.Assertions.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class UkbMetaRegionsTest {
    @TempDir Path dir;
    private static final String HEADER="trait\tchrom\tpos\tid\tp\n";
    private final List<String> warnings=new ArrayList<>();
    private final Map<String,Object> meta=new HashMap<>();

    private Path run(String body) throws Exception {
        var source=Files.writeString(Files.createTempFile(dir,"meta",".tsv"),HEADER+body.replace(' ','\t'));
        var out=Files.createTempDirectory(dir,"loci");
        UkbMetaRegions.run(Map.of("input",source.toString()),out,meta,warnings);
        assertEquals(FollowupSupport.hash(source),meta.get("input_sha256"));
        return out;
    }

    private static List<String> read(Path out,String file) throws IOException {
        return Files.readAllLines(out.resolve(file+".tsv")).stream().skip(1).map(s->s.replace('\t',' ')).toList();
    }

    @Test void transitiveOverlapsClosedEndpointsAndTraitIsolation() throws Exception {
        var out=run("B 2 5 v 1e-10\nA Y 7 y 2e-9\nA 10 1 x 5e-8\nA 2 2000001 c 1e-12\n"
                +"A 2 1000001 b 5e-8\nA X 1 w 5e-8\nA 2 1 a 1e-9\nA 2 3000002 d 4e-9\n"
                +"A 2 2500000 excluded 5.0000000000000001e-8\n");
        assertEquals(List.of("A 2 0 2500001 2000001 c 1e-12 3 0",
                "A 2 2500002 3500002 3000002 d 4e-9 1 0","A 10 0 500001 1 x 5e-8 1 0",
                "A X 0 500001 1 w 5e-8 1 0","A Y 0 500007 7 y 2e-9 1 0",
                "B 2 0 500005 5 v 1e-10 1 0"),read(out,"loci"));
        assertEquals("9 8 1 6 0 0 0 0",read(out,"summary").get(0));
        assertEquals("A 2 0 2500001 1 a 1e-9 2000001 c 1e-12 MEMBER",read(out,"members").get(0));
    }

    @Test void significantMhcCentersUseFixedBoundsAndMergeFlanks() throws Exception {
        var out=run("A 6 34000000 end 2e-12\nA 6 25500000 start 3e-10\nB 6 28500000 mid 3e-9\n"
                +"B 6 25000000 left 1e-14\nB 6 34500000 right 3e-12\nC 6 25499999 out 2e-10\n"
                +"C 6 34000001 outside 3e-10\n");
        assertEquals(List.of("A 6 25500000 34000000 34000000 end 2e-12 2 1",
                "B 6 24500000 35000000 25000000 left 1e-14 3 1",
                "C 6 24999999 25999999 25499999 out 2e-10 1 0",
                "C 6 33500001 34500001 34000001 outside 3e-10 1 0"),read(out,"loci"));
        assertEquals("7 7 0 4 0 0 0 2",read(out,"summary").get(0));
    }

    @Test void exactOrderingAndAuditableTieBreaks() throws Exception {
        var out=run("A 1 1 y 1e-1000\nA 1 3 z 1.250e-25903\nA 1 3 a 1.25E-25903\n"
                +"A 1 4 A 125e-25905\nB X 1 id 0\n");
        assertEquals("A 1 0 500004 3 a 1.25E-25903 4 0",read(out,"loci").get(0));
        assertEquals("5 5 0 2 1 2 1 0",read(out,"summary").get(0));
        var audit=read(out,"members");
        assertTrue(audit.get(1).endsWith("3 a 1.25E-25903 SENTINEL"));
        assertTrue(audit.get(2).endsWith("3 a 1.25E-25903 TIED"));
        assertTrue(audit.get(3).endsWith("3 a 1.25E-25903 TIED"));
        assertTrue(warnings.stream().anyMatch(s->s.contains("zero P")));
        assertTrue(warnings.stream().anyMatch(s->s.contains("tied minima")));
    }

    @Test void distinguishEmptyMalformedAndNoHits() throws Exception {
        var out=run("A 1 1 id 1\nA 1 2 y 0.04\n");
        assertTrue(read(out,"loci").isEmpty());
        assertTrue(read(out,"members").isEmpty());
        assertEquals("2 0 2 0 0 0 0 0",read(out,"summary").get(0));
        assertTrue(warnings.stream().anyMatch(s->s.contains("NO_RESULT")));
        for (String bad : List.of("", "A 1 1 a -1\n","B 1 1 x NaN\n","A 1 1 a 1.1\n","A 01 3 a 1\n",
                "A 23 3 a 1\n","A 1 0 a 1\n","A 1 9223372036854775807 b 1e-12\n","B 1 2  1e-9\n",
                "A 1 1 a 2e-12\nA 1 1 a 1e-9\n"))
            assertThrows(IOException.class,()->run(bad),bad);
    }
}
