/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class ForestResultsTest {
    @TempDir Path tmp;
    private final ForestTable.Data data=new ForestTable.Data(List.of("a","b","c","d"),List.of("A","A","B","B"),
            List.of("first","second"),List.of("z","t"),List.of("A","B"));
    private final ForestModelCli.Request request=new ForestModelCli.Request(4,2,"rf",100,List.of(1),3,2,true,
            List.of(new ForestResampling.Split(0,42,List.of(),List.of(1,2))));
    private Path predictions(String rows) throws Exception {
        Files.writeString(tmp.resolve("predictions.tsv"),"run\tid\tC1\tC2\n"+rows);
        Path dir=Files.createTempDirectory(tmp,"result");
        ForestResults.predictions(tmp,dir,request,data,Map.of("positive","B","threshold","0.99"),new ArrayList<>());
        return dir;
    }
    @Test void exactDecimalVoteBoundaries() throws Exception {
        assertTrue(ForestResults.above(1,100,ForestResults.voteCutoff("0.99999999999999999",100)));
        assertFalse(ForestResults.above(1,100,ForestResults.voteCutoff("1",100)));
        assertTrue(ForestResults.above(1.0/3,3,ForestResults.voteCutoff("0.3333333333333333",3)));
        assertFalse(ForestResults.above(1.0/3,3,ForestResults.voteCutoff("0.3333333333333334",3)));
        for (String p:List.of("1.00000000000000001","-1e-400","NaN","0x1.0p0"))
            assertThrows(IOException.class,()->ForestResults.voteCutoff(p,3));
    }
    @Test void strictTargetCutoff() throws Exception {
        Path d=predictions("0\tE1\t0.01\t0.99\n0\tE2\t0\t1\n");
        var r=Files.readAllLines(d.resolve("predictions.tsv"));
        assertEquals("0\tfirst\t\tB\tfalse",r.get(1));
        assertEquals("0\tsecond\t\tB\ttrue",r.get(2));
        assertFalse(Files.exists(d.resolve("metrics.tsv")));
    }
    @Test void rejectsWrongOrderOrCardinality() {
        for (var rows:List.of("0\tE2\t0.5\t0.5\n0\tE1\t0.3\t0.7\n","0\tE1\t0.4\t0.6\n",
                "0\tE1\t0\t1\n0\tE2\t0\t1\n0\tE3\t0\t1\n","1\tE1\t0.1\t0.9\n0\tE2\t0.3\t0.7\n"))
            assertThrows(IOException.class,()->predictions(rows));
    }
    @Test void rejectsImpossibleVoteCounts() {
        for (String x:List.of(".1\t.2",".309\t.691","0\tNaN","1.2\t-0.2"))
            assertThrows(IOException.class,()->predictions("0\tE1\t"+x+"\n0\tE2\t0\t1\n"));
    }
    private void models(String details,String features) throws Exception {
        Files.writeString(tmp.resolve("models.tsv"),"run\ttraining\ttrees\tmtry\tper_class\n"+details);
        Files.writeString(tmp.resolve("importance.tsv"),"run\tfeature\tvalue\n"+features);
        ForestResults.models(tmp,Files.createTempDirectory(tmp,"result"),request,data);
    }
    @Test void checksTrainingTotalsAndFeatureOrder() throws Exception {
        String ok="0\t4\t100\t1\t2\n",features="0\tX1\t5\n0\tX2\t3\n";
        models(ok,features);
        for (String s:List.of("0\t4\t100\t1\t3\n","0\t4\t101\t1\t2\n","0\t3\t100\t1\t2\n",
                "0\t4\t100\t2\t2\n",ok+ok))
            assertThrows(IOException.class,()->models(s,features));
        assertThrows(IOException.class,()->models(ok,"0\tX2\t3\n0\tX1\t5\n"));
    }
}
