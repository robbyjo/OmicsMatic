/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class BorutaCliTest {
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
        assertEquals(code,BorutaCli.run(opts.toArray(String[]::new),stream,stream),log.toString());
        if (code!=0) {
            assertTrue(log.toString().contains(code==2?"FAIL2":"SKIP3"));
            try (var paths=Files.list(dir)) {
                assertEquals(Set.of("WARNINGS.md","manifest.yaml","analysis-status.json"),
                        new HashSet<>(paths.map(p->p.getFileName().toString()).toList()));
            }
        }
        return dir;
    }
    @Test void missingInputOrRuntimeSkips() throws Exception {
        run(3,"python",null);
        run(3,"python",DATA,"--positive","Y","--cases","all","--python",tmp.resolve("absent").toString());
        run(3,"r",DATA,"--task","classification","--rscript",tmp.resolve("absent").toString());
    }
    @Test void invalidOptionOrTableFailsBeforeExecution() throws Exception {
        run(2,"r",DATA,"--task","regression");
        run(2,"r",DATA,"--task","classification","--rough","maybe");
        run(2,"python",DATA,"--positive","Z");
        run(2,"python",DATA,"--positive","Y");
        run(2,"python",DATA,"--positive","Y","--max-iter","1","--cases","all");
    }
    @Test void refusesConflictingMemberships() throws Exception {
        Path members=tmp.resolve("input");
        Files.writeString(members,"iteration\tid\n1\ts1\n1\ts2\n1\ts3\n1\ts4\n");
        for (var flags:List.of(List.of("--repeats","2"),List.of("--cases","all")))
            run(2,"python",DATA,"--positive","X","--memberships",members.toString(),flags.get(0),flags.get(1));
    }
    @Test void rejectsUnknownForcedPredictors() throws Exception {
        Path names=tmp.resolve("names");
        Files.writeString(names,"feature\nabsent\n");
        run(2,"python",DATA,"--positive","Y","--preserve",names.toString());
    }
    @Test void reproducibleNineRunPlan() throws Exception {
        Path table=tmp.resolve("data");
        Files.writeString(table,DATA+"s5\tY\t3\t4\ns6\tY\t3\t4\n");
        var data=ForestTable.prepare(table,null,tmp,true);
        var opts=Map.of("positive","Y");
        var warnings=new ArrayList<String>();
        var a=BorutaCli.plan(data,opts,null,42,warnings);
        var b=BorutaCli.plan(data,opts,null,42,new ArrayList<>());
        assertEquals(9,a.fits().size());
        assertEquals("C2",a.positive());
        assertEquals(100,a.maxIter());
        assertEquals(9,a.fits().stream().map(BorutaCli.Fit::selectorSeed).distinct().count());
        for (int i=0;i<9;i++) {
            assertEquals(a.fits().get(i).selectorSeed(),b.fits().get(i).selectorSeed());
            assertArrayEquals(a.fits().get(i).rows(),b.fits().get(i).rows());
        }
        assertTrue(warnings.get(0).contains("UNMATCHED"));
    }
    @Test void distinguishesChangesFromBrokenProvenance() throws Exception {
        var warnings=new ArrayList<String>();
        Path file=tmp.resolve("versions.txt");
        Files.writeString(file,"4.6.1\t10.0.0\t0.18.0\n");
        BorutaCli.versions(tmp,tmp,true,warnings);
        assertEquals(1,warnings.size());
        for (String s:List.of("","1\t2","4.6.1\t9.0.0\t0.18.0\nextra","a\tb\tc")) {
            Files.writeString(file,s);
            assertThrows(IOException.class,()->BorutaCli.versions(tmp,tmp,true,warnings));
        }
        Files.writeString(file,"3\t4\t5\t6\t7\tinvalid");
        assertThrows(IOException.class,()->BorutaCli.versions(tmp,tmp,false,warnings));
    }
    @Test void summaryWorksWithoutPackages() throws Exception {
        var result=run(0,"summarize","group\tfeature\tplatform\tmedian\tdecision\nA\tb\tc\t1\tConfirmed\n");
        assertTrue(Files.exists(result.resolve("summary.tsv")));
        assertTrue(Files.exists(result.resolve("WARNINGS.md")));
    }
}
