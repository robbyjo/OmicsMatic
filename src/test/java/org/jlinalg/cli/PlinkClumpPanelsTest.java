/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class PlinkClumpPanelsTest {
    @TempDir Path tmp;

    private Path put(String file, String text) throws IOException {
        return Files.writeString(tmp.resolve(file),text);
    }

    private Path run(int expected, String input, String... args) throws IOException {
        Path dest = tmp.resolve("out");
        List<String> opts = new ArrayList<>(List.of(args));
        opts.addAll(List.of("--input",put("hits.tsv",input).toString(),"--out",dest.toString()));
        var bytes = new ByteArrayOutputStream();
        try (var log = new PrintStream(bytes)) {
            assertEquals(expected,PlinkClumpCli.run(opts.toArray(String[]::new),log,log),bytes::toString);
        }
        if (expected != 0) {
            assertTrue(bytes.toString().contains("FAIL2"),bytes::toString);
            assertFalse(Files.exists(dest.resolve("clumped.tsv")));
            assertFalse(Files.exists(dest.resolve("ld-evidence.tsv")));
        }
        return dest;
    }

    private String fixture() throws IOException {
        put("ref.bim","1 a 0 20 A C\n1 b 0 50 T G\n");
        var fam = new StringBuilder();
        for (int i=1; i<=8; i++) fam.append("f i").append(i).append(" 0 0 1 -9\n");
        put("ref.fam",fam.toString());
        // The markers segregate independently in the first four founders and match in the rest.
        Files.write(tmp.resolve("ref.bed"),new byte[]{0x6c,0x1b,1,-16,-16,-52,-16});
        put("left","f i1\nf i2\nf i3\nf i4\n");
        put("right","f i5\nf i6\nf i7\nf i8\n");
        return put("panels.tsv","panel\tbfile\tkeep\tpairs\none\tref\tleft\tNA\ntwo\tref\tright\tNA\n").toString();
    }

    @Test void separateFounderSelections() throws IOException {
        Path dest = run(0,"SNP\tP\nb\t1e-7\na\t1e-12\n","--ld-panels",fixture(),"--r2","0.8");
        List<String> rows = Files.readAllLines(dest.resolve("clumped.tsv"));
        assertEquals(2,rows.size());
        assertEquals("a",rows.get(1).split("\t")[2]);
        assertEquals("1",rows.get(1).split("\t")[5]);
        List<String> data = Files.readAllLines(dest.resolve("ld-evidence.tsv"));
        assertEquals(List.of("0.8\ta\tb\tone\t0.0\tfalse\tfalse","0.8\ta\tb\ttwo\t1.0\ttrue\ttrue"),
                data.subList(1,data.size()));
    }

    @Test void cannotSelectSamplesTwice() throws IOException {
        run(2,"SNP\tP\na\t1e-12\n","--ld-panels",fixture(),"--keep",tmp.resolve("right").toString());
    }

    @Test void caseAloneDoesNotMakeTwoAlleles() throws IOException {
        String manifest = fixture();
        put("ref.bim","1 a 0 20 A a\n1 b 0 50 T G\n");
        run(2,"SNP\tP\na\t1e-12\n","--ld-panels",manifest);
    }

    @Test void mergeTransitivelyBeforePaddingAndPreserveExactGap() throws IOException {
        Path dest = run(0,"trait\tchr\tpos\tid\nx\t1\t2000098\tc\nx\t1\t100\ta\n"
                + "x\t1\t3000098\td\nx\t1\t1000099\tb\n","leads","--scope","trait",
                "--genome-build","GRCh37","--metric","preselected","--merge-bp","1000000",
                "--gap","lt","--locus-pad-bp","500000","--locus-min-bp","0");
        List<String> rows = Files.readAllLines(dest.resolve("loci.tsv"));
        assertEquals(3,rows.size());
        assertTrue(rows.get(1).contains("\t1\t0\t2500098\tNA\t"),rows::toString);
        assertTrue(rows.get(2).contains("\t1\t2500098\t3500098\tNA\t"),rows::toString);
        assertEquals(5,Files.readAllLines(dest.resolve("membership.tsv")).size());
    }

    @Test void preselectionCannotAlsoRank() throws IOException {
        run(2,"trait\tchr\tpos\tid\nx\t1\t100\ta\n","leads","--scope","trait",
                "--genome-build","GRCh37","--metric","preselected","--cutoff","5e-8");
    }
}
