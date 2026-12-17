/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class ForestModelCliTest {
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
        assertEquals(code,ForestModelCli.run(opts.toArray(String[]::new),stream,stream),log.toString());
        if (code!=0) {
            assertTrue(log.toString().contains(code==2?"FAIL2":"SKIP3"));
            try (var paths=Files.list(dir)) {
                assertEquals(Set.of("WARNINGS.md","manifest.yaml","analysis-status.json"),
                        new HashSet<>(paths.map(p->p.getFileName().toString()).toList()));
            }
        }
        return dir;
    }
    @Test void missingDataAndRuntime() throws Exception {
        run(3,"fit",null);
        run(3,"fit",DATA,"--task","classification","--validation","cv","--folds","2",
                "--rscript",tmp.resolve("nonexistent-rscript.exe").toString());
        run(3,"fit",DATA,"--task","classification","--predict",tmp.resolve("absent.tsv").toString());
    }
    @Test void validationOptions() throws Exception {
        run(2,"fit",DATA,"--task","classification");
        run(2,"fit",DATA,"--task","classification","--validation","cv","--folds","2","--threshold","0.5");
        run(2,"fit",DATA,"--task","classification","--validation","cv","--folds","2","--positive","no");
        run(2,"fit",DATA,"--task","classification","--validation","holdout","--folds","2");
        run(2,"fit",DATA,"--task","regression","--validation","cv","--folds","2");
    }
    @Test void rejectsWrongTuning() throws Exception {
        for (String arg:List.of("0","3","1,1","1,2","-1","1,"))
            run(2,"fit",DATA,"--task","classification","--validation","cv","--folds","2","--mtry",arg);
        run(2,"fit",DATA,"--task","classification","--validation","cv","--folds","2",
                "--engine","caret","--balanced","true");
        run(2,"fit",DATA,"--task","classification","--validation","cv","--folds","2",
                "--engine","caret","--inner-folds","2");
    }
    @Test void fitParameters() throws Exception {
        var d=new ForestTable.Data(List.of("a","b","c","d"),List.of("3","2","1","4"),
                List.of("e"),List.of("A","B"),List.of());
        var r=ForestModelCli.configure(d,Map.of("mtry","2,1","engine","caret"));
        assertEquals(List.of(1,2),r.mtry());
        assertEquals(3,r.inner());
        assertEquals(2,r.innerRepeats());
        assertEquals(500,r.trees());
        assertEquals(1,r.plan().size());
    }
    @Test void bundledWorkerPresent() throws Exception {
        try (var in=ForestModelCli.class.getResourceAsStream("/org/jlinalg/forest-model/fit.R")) {
            assertNotNull(in);
            String worker=new String(in.readAllBytes(),java.nio.charset.StandardCharsets.UTF_8);
            assertTrue(worker.contains("caret::train("));
            assertTrue(worker.contains("randomForest::randomForest"));
        }
    }
    @Test void nativeMatchSummary() throws Exception {
        String header="id\ttrials\tmatches\tprobability\n";
        var d=run(0,"matches",header+"m1\t10\t5\t0.2\n");
        assertTrue(Files.exists(d.resolve("matches.tsv")));
        run(2,"matches",header+"m2\t10\t11\t0.2\n");
    }
}
