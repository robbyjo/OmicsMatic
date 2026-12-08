/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.IOException;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class TissueEvaluateTest {
    @TempDir Path dir;
    private static final String HEADER="cell\tgene\tfold\talpha\tobserved\tpredicted\tuncertainty\tlower\tupper\n";

    private List<String> run(String rows) throws Exception {
        Path input=Files.writeString(dir.resolve("intervals.tsv"),HEADER+rows);
        var warnings=new ArrayList<String>();
        TissueEvaluate.run(Map.of("intervals",input.toString()),dir,new HashMap<>(),warnings);
        return warnings;
    }

    @Test void reproducesStrictSourceMaskAndFoldWeightedArea() throws Exception {
        String a="x\tg1\tone\tA\t1\t1\t1\t0\t2\n"
                +"y\tg1\tone\tA\t0\t1\t1\t-1\t1\n"
                +"x\tg2\ttwo\tA\t1\t1\t2\t1\t3\n"
                +"y\tg2\ttwo\tA\t2\t1\t1\tNA\t3\n";
        assertFalse(run(a.replace("\tA\t","\t0.1\t")
                +a.replace("\tA\t","\t0.5\t")).isEmpty());
        var rows=Files.readAllLines(dir.resolve("coverage.tsv"));
        String weighted=rows.stream().filter(s->s.startsWith("0.1\t0.9\toverall\tfold_weighted\t")).findFirst().orElseThrow();
        assertArrayEquals(new String[]{"4","3","1","0.5","1","2","2.0"},Arrays.copyOfRange(weighted.split("\t"),4,11));
        assertTrue(rows.stream().anyMatch(s->s.contains("overall\tpooled\t4\t3\t1\t0.3333333333333333")));
        String area=Files.readAllLines(dir.resolve("calibration-error.tsv")).stream()
                .filter(s->s.startsWith("overall\tfold_weighted\t")).findFirst().orElseThrow();
        assertEquals(0.08,Double.parseDouble(area.split("\t")[4]),1e-14);
    }

    @Test void admitsInfiniteBoundsAndRecordsEmptyFolds() throws Exception {
        run("x\ta\tone\t0.1\t1\t1\t1\t-inf\tinf\nx\tb\ttwo\t0.1\t1\t0\t1\t0\t2\n");
        var rows=Files.readAllLines(dir.resolve("coverage.tsv"));
        assertTrue(rows.stream().anyMatch(s->s.contains("overall\tfold_weighted\t2\t1\t1\tNA\t0\t0\tNA")));
        assertTrue(rows.stream().anyMatch(s->s.contains("gene\ta\t1\t1\t1\t1.0\t0\t0\tNA")));
    }

    @Test void rejectsDuplicateOrInconsistentFoldKeysAndAlphaAxes() {
        String row="x\ta\tone\t0.1\t1\t1\t1\t0\t2\n";
        assertThrows(IOException.class,()->run(row+row));
        assertThrows(IOException.class,()->run(row+row.replace("\tone\t","\ttwo\t")));
        assertThrows(IOException.class,()->run(row+row.replace("x\t","y\t").replace("0.1","0.2")));
        assertThrows(IOException.class,()->run(row.replace("\t0\t2\n","\t3\t2\n")));
    }
}
