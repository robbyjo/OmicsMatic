/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.List;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class EpiXcanCliTest {
    @TempDir Path tmp;
    private static final String PRIOR = "variant\tposition\tref\teffect\tprior\n"
            + "b\t3000000\tT\tA\t2\na\t1000000\tG\tC\t.\nc\t3000001\tA\tT\t1\n";
    private Path run(int expected,String priors,int nfold) throws Exception {
        var s = new StringBuilder("sample_id\tfold\tresponse\ta\tb\tc\n");
        for (int i=0;i<32;i++)
            s.append("s"+i+"\t"+(i%nfold+1)+"\t"+(i%3-i%7*.1)+"\t"+(i%3)+"\t"+(i/3%3)+"\t1\n");
        Path out = tmp.resolve("out"), p = tmp.resolve("prior");
        if (priors!=null) Files.writeString(p,priors);
        var args = List.of("train","--samples",Files.writeString(tmp.resolve("input"),s).toString(),
                "--priors",p.toString(),"--max-weight","2","--start","2000000","--end","2000000",
                "--lambdas","1,.1,.02","--out",out.toString());
        var log = new ByteArrayOutputStream();
        int returned = EpiXcanCli.run(args.toArray(String[]::new),System.out,new PrintStream(log));
        assertEquals(expected,returned,log.toString());
        if (expected!=0) {
            assertTrue(log.toString().contains(expected==3?"SKIP3":"FAIL2"));
            assertFalse(Files.exists(out.resolve("weights.tsv")));
        }
        return out;
    }
    @Test void calibration() {
        assertEquals(1,EpiXcanCli.penalty(-1,5));
        assertEquals(.7,EpiXcanCli.penalty(5,5),1e-15);
        assertTrue(EpiXcanCli.penalty(3,5)<EpiXcanCli.penalty(1,5));
    }
    @Test void boundariesAndUnmatchedPrior() throws Exception {
        Path out = run(0,PRIOR,4);
        var rows = Files.readAllLines(out.resolve("weights.tsv"));
        assertEquals(3,rows.size());
        assertTrue(rows.get(1).startsWith("a\t1000000\tG\tC\t.\t1.0\t"));
        assertTrue(rows.get(2).startsWith("b\t3000000\tT\tA\t2.0\t0.7\t"));
        assertTrue(Double.parseDouble(rows.get(1).split("\t")[6])>.5);
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("unmatched"));
        assertEquals(33,Files.readAllLines(out.resolve("predictions.tsv")).size());
    }
    @Test void missing() throws Exception { run(3,null,4); }
    @Test void duplicatedPrior() throws Exception { run(2,PRIOR+"a\t10\tG\tC\t1\n",4); }
    @Test void wrongFolds() throws Exception { run(2,PRIOR,3); }
    @Test void noPrior() throws Exception { run(2,PRIOR.replace("A\t2","A\t."),4); }
}
