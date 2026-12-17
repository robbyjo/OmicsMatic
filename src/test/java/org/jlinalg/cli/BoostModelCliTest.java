/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class BoostModelCliTest {
    @TempDir Path tmp;
    private static final String DATA="id\tresponse\ta\tb\ns1\tX\t1\t4\ns2\tX\t2\t3\ns3\tY\t1\t2\ns4\tY\t2\t1\n";
    private Path run(int code,String mode,String data,String... args) throws Exception {
        var dir=tmp.resolve(UUID.randomUUID().toString());
        var in=tmp.resolve(UUID.randomUUID()+".tsv");
        if (data!=null) Files.writeString(in,data);
        var opts=new ArrayList<>(List.of(mode,"--input",in.toString(),"--out",dir.toString()));
        opts.addAll(List.of(args));
        var log=new ByteArrayOutputStream();
        var stream=new PrintStream(log);
        assertEquals(code,BoostModelCli.run(opts.toArray(String[]::new),stream,stream),log.toString());
        if (code!=0) {
            assertTrue(log.toString().contains(code==2?"FAIL2":"SKIP3"));
            try (var paths=Files.list(dir)) {
                assertEquals(Set.of("WARNINGS.md","manifest.yaml","analysis-status.json"),
                        new HashSet<>(paths.map(p->p.getFileName().toString()).toList()));
            }
        }
        return dir;
    }
    @Test void missingRuntimeOrDataSkipsWithRemedy() throws Exception {
        run(3,"fit",null);
        for (String split:List.of("sklearn","native"))
            run(3,"fit",DATA,"--positive","Y","--split",split,"--python",tmp.resolve("absent").toString());
    }
    @Test void requiresExplicitLabelsAndRatio() throws Exception {
        run(2,"balanced",DATA,"--positive","X");
        run(2,"fit",DATA);
        run(2,"fit",DATA,"--positive","z");
        run(2,"tune",DATA+"s5\tX\t0\t0\n","--positive","X");
    }
    @Test void rejectsInfeasiblePlans() throws Exception {
        run(2,"balanced",DATA,"--positive","X","--ratio","2","--folds","2");
        run(2,"fit",DATA,"--positive","Y","--test-fraction","1");
        run(2,"fit",DATA,"--positive","Y","--split","missing");
        run(2,"fit",DATA,"--positive","Y","--trees","0");
    }
    @Test void positiveIsSecondRegardlessOfInputOrder() throws Exception {
        var d=new ForestTable.Data(List.of(),List.of(),List.of(),List.of(),List.of("y","x"));
        assertEquals(List.of("x","y"),BoostModelCli.levels(d,"y"));
    }
    @Test void checksBothPartitionsAndPreservesOrder() throws Exception {
        int[] y={1,1,0,0};
        var split=BoostModelCli.checkedSplit(List.of("3,0","1,2"),y,2,.5);
        assertArrayEquals(new int[]{3,0},split.train());
        for (var rows:List.of(List.of("0,1","2,3"),List.of("0,2","1,2"),List.of("0,3","2,4"),
                List.of("0,2,3","1"),List.of("0,1,2,3")))
            assertThrows(IOException.class,()->BoostModelCli.checkedSplit(rows,y,2,.5));
    }
    @Test void reportNeedsNoPython() throws Exception {
        var result=run(0,"report",",precision,recall,f1-score\nA,1,1,1\nB,1,1,1\naccuracy,1,1,1\nmacro avg,1,1,1\nweighted avg,1,1,1\n");
        assertTrue(Files.exists(result.resolve("summary.tsv")));
        assertTrue(Files.exists(result.resolve("WARNINGS.md")));
    }
}
