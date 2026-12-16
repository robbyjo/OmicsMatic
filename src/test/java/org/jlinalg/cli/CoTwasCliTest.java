/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class CoTwasCliTest {
    @TempDir Path dir;
    private final ByteArrayOutputStream messages = new ByteArrayOutputStream();

    private int run(String dest, String... extra) {
        var args = new java.util.ArrayList<>(java.util.List.of("--samples", dir.resolve("samples").toString(),
                "--input", dir.resolve("pred").toString(), "--out", dir.resolve(dest).toString()));
        args.addAll(java.util.List.of(extra));
        var log = new PrintStream(messages);
        return CoTwasCli.run(args.toArray(String[]::new), log, log);
    }

    private void fixture() throws IOException {
        StringBuilder s = new StringBuilder("site\tid\tDx\tSex\n");
        StringBuilder p = new StringBuilder("tissue\tgene\tsite\tid\tC\tE\tM\tI\n");
        for (String site : new String[]{"A","B"}) {
            for (int i=0; i<32; i++) {
                int x = (i/8)%2;
                s.append(site+"\t"+i+"\t"+(i%8 < 2+4*x ? 2 : 1)+"\t"+(i/16)+"\n");
                p.append("T\tG\t"+site+"\t"+i+"\t"+x+"\t.\t.\t"+(site.equals("A") ? x : ".")+"\n");
            }
        }
        Files.writeString(dir.resolve("samples"),s);
        Files.writeString(dir.resolve("pred"),p);
        Files.writeString(dir.resolve("weights"),"tissue\tgene\tmodel\tintercept\tC\tE\tM\tI\nT\tG\tCI\t3\t0.3\t.\t.\t0.7\n");
    }

    @Test void knownOddsAcrossMultimodalAndUnimodalSites() throws Exception {
        fixture();
        assertEquals(0, run("ok","--models",dir.resolve("weights").toString(),"--min-sites","2"),messages::toString);
        String[] pooled = Files.readAllLines(dir.resolve("ok/meta.tsv")).get(1).split("\t");
        assertEquals("PASS",pooled[18]);
        assertEquals(Math.log(9), Double.parseDouble(pooled[6]),1e-8);
        assertEquals(Math.sqrt(1.0/3),Double.parseDouble(pooled[7]),1e-5);
        assertEquals(1,Double.parseDouble(pooled[11]),1e-7);
        assertEquals(0, run("default","--models",dir.resolve("weights").toString()));
        assertTrue(Files.readString(dir.resolve("default/meta.tsv")).contains("TOO_FEW_SITES"));
        assertTrue(Files.exists(dir.resolve("default/WARNINGS.md")));
    }

    @Test void missingPrerequisitesAndDuplicateSamplesPublishNoResults() throws Exception {
        assertEquals(3,run("missing"));
        fixture();
        assertEquals(3,run("weightsMissing"));
        assertTrue(Files.readString(dir.resolve("weightsMissing/WARNINGS.md")).contains("SKIP3"));
        Files.writeString(dir.resolve("samples"),"B\t0\t1\t1\n",StandardOpenOption.APPEND);
        assertEquals(2,run("duplicate"));
        assertTrue(Files.readString(dir.resolve("duplicate/WARNINGS.md")).contains("FAIL2"));
        for (String name : new String[]{"missing","weightsMissing","duplicate"}) {
            assertFalse(Files.exists(dir.resolve(name+"/sites.tsv")));
            assertFalse(Files.exists(dir.resolve(name+"/meta.tsv")));
        }
    }

    @Test void rejectSeparationAndCollinearity() {
        var design = new CoTwasFit.Design(new double[]{1,0,1,0,1,0,1,0},
                new double[][]{{0,0,1,1,1,1,0,0}});
        assertThrows(IllegalArgumentException.class,()->design.fit(new double[]{1,0,1,0,1,0,1,0}));
        assertThrows(IllegalArgumentException.class,()->design.fit(new double[]{0,0,1,1,1,1,0,0}));
    }
}
