/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class ScentCliTest {
    @TempDir Path temp;
    private static final String DRAW_HEADER = "cell_type\tgene\tpeak\tbeta\treplicate\tboot_beta\n";
    private static final String CELLS = "cell\tcell_type\tnUMI\tnMito\nc2\tA\t14\t4\nc1\tA\t10\t0\n";
    private static final String RNA = "gene\tc1\tc2\ng\t2\t3\n";
    private static final String ATAC = "peak\tc2\tc1\np\t0\t4\n";
    private static final String PAIRS = "cell_type\tgene\tpeak\nA\tg\tp\n";

    private Path file(String name, String data) throws IOException {
        return Files.writeString(temp.resolve(name),data);
    }

    private Path run(int status,String... args) throws Exception {
        var dest = temp.resolve("out");
        var cmd = new ArrayList<>(List.of(args));
        cmd.addAll(List.of("--out",dest.toString()));
        var err = new ByteArrayOutputStream();
        assertEquals(status,ScentCli.run(cmd.toArray(String[]::new),System.out,new PrintStream(err)),err.toString());
        if (status != 0) {
            assertTrue(err.toString().contains(status == 3 ? "SKIP3" : "FAIL2"));
            assertTrue(Files.exists(dest.resolve("WARNINGS.md")));
            assertFalse(Files.exists(dest.resolve("scores.tsv")));
            assertFalse(Files.exists(dest.resolve("provider")));
        }
        return dest;
    }

    private void fit(int code, String cells, String rna, String atac, String pairs) throws Exception {
        run(code, "fit","--cells",file("meta",cells).toString(),"--rna",file("x",rna).toString(),
                "--atac",file("a",atac).toString(),"--pairs",file("pairs",pairs).toString(),
                "--rscript",temp.resolve("missing").toString());
    }

    @Test void finiteResolutionAndTails() {
        assertEquals(.02,ScentCli.basic(100,0));
        assertEquals(.02,ScentCli.basic(100,100));
        assertEquals(.4,ScentCli.basic(100,20));
        assertEquals(.4,ScentCli.basic(100,80));
        assertEquals(1,ScentCli.basic(500,250));
        assertThrows(IllegalArgumentException.class,()->ScentCli.basic(1,1));
    }

    @Test void nativeRescoreTiesNegativeSignsAndFamilies() throws Exception {
        var body = new StringBuilder(DRAW_HEADER);
        for (int i = 1; i <= 20; i++) {
            body.append("A\tg\tp1\t-1\t").append(i).append("\t-3\n");
            // Four exact zeros in 2*beta-draw count toward the lower tail.
            body.append("A\tg\tp2\t0\t").append(i).append(i <= 4 ? "\t0\n" : "\t-1\n");
            body.append("B\tg\tp1\t1\t").append(i).append("\t0\n");
        }
        var out = run(0,"score","--draws",file("draws",body.toString()).toString());
        var lines = Files.readAllLines(out.resolve("scores.tsv"));
        assertEquals(4,lines.size());
        assertArrayEquals(new String[]{"A","g","p1","-1.0","NA","NA","NA","20","0.1","-1.0","0.2","2"},
                lines.get(1).split("\t"));
        assertEquals(.4,Double.parseDouble(lines.get(2).split("\t")[8]));
        assertTrue(Double.parseDouble(lines.get(2).split("\t")[9]) > 0);
        assertEquals(.1,Double.parseDouble(lines.get(3).split("\t")[10]));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("Wald"));
    }

    @Test void rejectGaps() throws Exception {
        run(2,"score","--draws",file("draws",DRAW_HEADER+"A\tg\tp\t1\t2\t0\n").toString());
    }
    @Test void rejectChangedObservation() throws Exception {
        run(2,"score","--draws",file("draws",DRAW_HEADER+"A\tg\tp\t1\t1\t0\nA\tg\tp\t2\t2\t0\n").toString());
    }
    @Test void rejectInfinite() throws Exception {
        run(2,"score","--draws",file("draws",DRAW_HEADER+"A\tg\tp\t1\t1\tInfinity\n").toString());
    }
    @Test void rejectSingleDraw() throws Exception {
        run(2,"score","--draws",file("draws",DRAW_HEADER+"A\tg\tp\t1\t1\t0\n").toString());
    }
    @Test void missingDraws() throws Exception {
        run(3,"score","--draws",temp.resolve("no-file").toString());
    }
    @Test void reorderedIdsPassUntilMissingRuntime() throws Exception { fit(3,CELLS,RNA,ATAC,PAIRS); }
    @Test void unknownType() throws Exception { fit(2,CELLS,RNA,ATAC,PAIRS.replace("A\t","B\t")); }
    @Test void unknownFeature() throws Exception { fit(2,CELLS,RNA,ATAC,PAIRS.replace("\tg\t","\tbad\t")); }
    @Test void duplicatePair() throws Exception { fit(2,CELLS,RNA,ATAC,PAIRS+"A\tg\tp\n"); }
    @Test void duplicateFeature() throws Exception { fit(2,CELLS,RNA+"g\t2\t1\n",ATAC,PAIRS); }
    @Test void duplicateCell() throws Exception { fit(2,CELLS+"c1\tB\t10\t1\n",RNA,ATAC,PAIRS); }
    @Test void invalidMitochondrial() throws Exception { fit(2,CELLS.replace("14\t4","14\t15"),RNA,ATAC,PAIRS); }
    @Test void invalidCoverage() throws Exception { fit(2,CELLS,RNA.replace("2\t3","12\t3"),ATAC,PAIRS); }
    @Test void nonInteger() throws Exception { fit(2,CELLS,RNA,ATAC.replace("\t4\n","\t0.5\n"),PAIRS); }
    @Test void cellSetMismatch() throws Exception { fit(2,CELLS,RNA.replace("c1","c3"),ATAC,PAIRS); }
    @Test void invalidLimit() throws Exception { run(2,"fit","--max-resamples","1000"); }
}
