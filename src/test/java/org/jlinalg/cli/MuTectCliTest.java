/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;
import static org.junit.jupiter.api.Assertions.*;

class MuTectCliTest {
    @TempDir Path temp;
    private static final String PANEL = "id quality ref_plus ref_minus alt_plus alt_minus other_plus other_minus "
            + "amplicons below15 nonsynonymous in_1000g common_dbsnp142 low_quality_region universal_with_controls "
            + "noisy_sample gnomad_excluded visual_excluded\n";
    private static final String OK = " 20 16 1 0 0 0 0 0 0 0\n";
    private static final String EXAMPLE = "x 35 49 49 1 1 0 0";
    private static final String BENCH = "depth fraction reported\n";

    private void check(String op, String text, int code) throws IOException {
        Path src = temp.resolve("source.tsv.gz");
        if (text != null) {
            try (var gz = new GZIPOutputStream(Files.newOutputStream(src))) {
                gz.write(text.replace(' ','\t').getBytes(StandardCharsets.UTF_8));
            }
        }
        var log = new ByteArrayOutputStream();
        try (var stream = new PrintStream(log)) {
            assertEquals(code, MuTectCli.run(new String[]{op,"--input",src.toString(),
                    "--out",temp.resolve("out").toString()},stream,stream), log::toString);
        }
        assertEquals(code==0,Files.exists(temp.resolve("out/"+op+".tsv")));
        assertEquals(code==0,Files.exists(temp.resolve("out/summary.tsv")));
        if (code != 0) {
            var name = code == 2 ? "FAIL2" : "SKIP3";
            assertTrue(log.toString().contains(name));
            assertTrue(read("WARNINGS.md").contains(name));
        }
    }

    private String read(String name) throws IOException {
        return Files.readString(temp.resolve("out").resolve(name)).replace("\r\n","\n");
    }
    private String[] row() throws IOException { return read("panel.tsv").lines().toList().get(1).split("\t"); }

    @Test void multibin() throws Exception {
        check("panel",PANEL+"s 20,30 10,20 30,31 1,2 1,1 0,1 1,2"+OK,0);
        String[] r = row();
        assertEquals(100,Integer.parseInt(r[1]));
        assertEquals(.05,Double.parseDouble(r[3]),1e-16);
        double a = (1-.05)*.99+.05*.01/3;
        double b = .05*.99+(1-.05)*.01/3;
        double c = (1-.05)*.999+.05*.001/3;
        double d = .05*.999+(1-.05)*.001/3;
        double alt = Math.pow(a,40)*b*b*Math.pow(c,51)*d*d*d;
        double ref = Math.pow(.99,40)*Math.pow(.01/3,2)*Math.pow(.999,51)*Math.pow(.001/3,3);
        assertEquals(Math.log10(alt/ref),Double.parseDouble(r[4]),1e-12);
    }

    @Test void coverageBoundary() throws Exception {
        check("panel",PANEL+EXAMPLE+OK.replace("20 16","20 17"),0);
        assertEquals("gene_not_evaluable",row()[5]);
    }
    @Test void fractionEquality() throws Exception {
        check("panel",PANEL+EXAMPLE+OK,0);
        assertEquals("retained_for_review",row()[5]);
        assertEquals(.02,Double.parseDouble(row()[3]));
        assertTrue(Double.parseDouble(row()[4])<6.3);
    }
    @Test void depthEquality() throws Exception {
        check("panel",PANEL+"x 35 6 7 1 1 0 0"+OK,0);
        assertEquals("retained_for_review",row()[5]);
    }
    @Test void depthBelow() throws Exception {
        check("panel",PANEL+"x 35 6 6 1 1 0 0"+OK,0);
        assertEquals("depth",row()[6]);
    }
    @Test void oneDirection() throws Exception {
        check("panel",PANEL+"x 35 13 0 2 0 0 1"+OK,0);
        assertEquals("one_direction",row()[6]);
    }
    @Test void onlyOneDirectionAvailable() throws Exception {
        check("panel",PANEL+"x 35 13 0 2 0 0 0"+OK,0);
        assertEquals("retained_for_review",row()[5]);
    }
    @Test void belowFraction() throws Exception {
        check("panel",PANEL+"x 35 49 49 1 1 1 0"+OK,0);
        assertEquals("fraction",row()[6]);
    }
    @Test void otherOnly() throws Exception {
        check("panel",PANEL+"x 35 0 0 0 0 13 4"+OK,0);
        assertEquals(0,Double.parseDouble(row()[4]));
        assertEquals("fraction",row()[6]);
    }
    @Test void allSupport() throws Exception {
        check("panel",PANEL+"x 30 0 0 10 10 0 0"+OK,0);
        assertEquals(20*Math.log10(2997),Double.parseDouble(row()[4]),1e-12);
    }
    @Test void unknown() throws Exception {
        check("panel",PANEL+EXAMPLE+" 1 0 1 0 0 0 0 0 NA NA\n",0);
        assertEquals("incomplete",row()[5]);
        assertEquals("gnomad_excluded,visual_excluded",row()[7]);
        assertTrue(read("WARNINGS.md").contains("unresolved"));
    }
    @Test void exclusions() throws Exception {
        check("panel",PANEL+EXAMPLE+" 1 0 0 NA 1 1 1 1 1 1\n",0);
        assertEquals("excluded",row()[5]);
        assertTrue(row()[6].contains("synonymous,common_dbsnp142"));
        assertEquals("in_1000g",row()[7]);
    }
    @Test void publishedCell() throws Exception {
        check("benchmark",BENCH+"10 .01 0.000117277824266538\n500 .01 0.569266045726117\n",0);
        assertTrue(read("summary.tsv").contains("uniform_matches\t2"));
        assertTrue(read("summary.tsv").contains("worst_case_matches\t0"));
        assertTrue(read("WARNINGS.md").contains("worst-case"));
    }
    @Test void alteredCell() throws Exception {
        check("benchmark",BENCH+"10 .1 0.7\n",0);
        assertTrue(read("summary.tsv").contains("uniform_matches\t0"));
        assertTrue(read("WARNINGS.md").contains("uniform"));
    }
    @Test void missing() throws Exception { check("panel",null,3); }
    @Test void empty() throws Exception { check("panel",PANEL,2); }
    @Test void duplicate() throws Exception { check("panel",PANEL+EXAMPLE+OK+EXAMPLE+OK,2); }
    @Test void duplicateCell() throws Exception { check("benchmark",BENCH+"10 .1 .5\n10 .10 .2\n",2); }
    @Test void unknownFlag() throws Exception { check("panel",PANEL+EXAMPLE+" 1 0 x 1 1 1 1 0 NA NA\n",2); }
    @Test void invalidGeneTotals() throws Exception { check("panel",PANEL+EXAMPLE+OK.replace("20 16","20 21"),2); }
    @ParameterizedTest @ValueSource(strings={"10 .01 1.1","15 .10 .4","510 .1 .2","20 .101 .2","10 .3 NaN"})
    void invalidBenchmark(String row) throws Exception { check("benchmark",BENCH+row+"\n",2); }
    @ParameterizedTest @ValueSource(strings={"x 35 0 0 0 0 0 0","x 35 1 0 2 -1 1 0","x 0 1 1 1 1 1 1",
            "x 94 1 1 1 1 1 1","x 35,20 1 1 2 3 4 5","x 20,20 1,1 1,1 0,0 0,0 0,0 0,0","NA 30 1 2 3 4 5 6"})
    void invalidPanel(String row) throws Exception { check("panel",PANEL+row+OK,2); }
}
