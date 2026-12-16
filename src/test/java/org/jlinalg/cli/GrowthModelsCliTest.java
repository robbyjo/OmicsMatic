/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;

import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class GrowthModelsCliTest {
    @TempDir Path tmp;
    private Path dest;
    private String message;
    private static final String DATA="id|v1|v2|v3;001|1|4|8;002|2|3|5;003|2|4|7;004|1|4|7;005|9|8|2;006|1|3|1";

    private int run(String op, String data, String... extra) throws IOException {
        Path path=tmp.resolve("data.tsv");
        dest=tmp.resolve(UUID.randomUUID().toString());
        if (data!=null) Files.writeString(path,data.replace('|','\t').replace(';','\n'));
        var args=new ArrayList<>(List.of(op,"--input",path.toString(),"--out",dest.toString(),
                "--rscript",tmp.resolve("no-Rscript").toString()));
        args.addAll(List.of(extra));
        var buf=new ByteArrayOutputStream();
        try (var ps=new PrintStream(buf)) {
            int result=GrowthModelsCli.run(args.toArray(String[]::new),ps,ps);
            message=buf.toString(java.nio.charset.StandardCharsets.UTF_8);
            return result;
        }
    }

    @Test void absentInputOrUnavailableRuntimeSkipsWithoutPublishing() throws Exception {
        assertEquals(3,run("growth",null,"--times","0,2,4"),message);
        assertEquals(3,run("growth",DATA.replace("1|4|8","1|NA|8"),"--times","0,2,4"),message);
        assertTrue(message.contains("lavaan 0.6-19"));
        assertTrue(Files.readString(dest.resolve("WARNINGS.md")).contains("SKIP3"));
        assertFalse(Files.exists(dest.resolve("results.tsv")));
        assertFalse(Files.exists(dest.resolve("work")));
        assertEquals(3,run("mixture",DATA,"--times","0,2,4","--lcmm","2.2.1"),message);
        assertTrue(message.contains("lcmm 2.2.1"));
    }

    @Test void rejectBadInputsBeforeTestingRuntime() throws Exception {
        for (String data:List.of(DATA.replace("002","001"),DATA.replace("1|4|8","NA|NA|NA"),
                DATA.replace("1|4|8","1|NaN|8"),DATA.replace("1|4|8","1|4"),DATA.replace("v1","v2"))) {
            assertEquals(2,run("mixture",data,"--times","0,1,2"),message);
            assertTrue(message.contains("FAIL2"));
            assertFalse(Files.exists(dest.resolve("posterior.tsv")));
        }
        for (String times:List.of("0,1","0,2,2","2,3,0","0,2,Infinity"))
            assertEquals(2,run("growth",DATA,"--times",times),message);
        assertEquals(2,run("growth",DATA,"--seed","3"),message);
        assertEquals(2,run("mixture",DATA,"--times","1,2,3","--max-classes","5"),message);
        assertEquals(2,run("mixture",DATA,"--times","1,2,3","--lcmm","2.2.2"),message);
    }

    @Test void mediationRequiresCompleteColumnsAndAdequateBootstrap() throws Exception {
        String data=DATA.replace("v1|v2|v3","outcome|exposure|mediator");
        assertEquals(3,run("mediation",data),message);
        assertEquals(2,run("mediation",DATA),message);
        assertEquals(2,run("mediation",data.replace("1|4|8","1|NA|8")),message);
        assertEquals(2,run("mediation",data,"--bootstrap","20"),message);
    }

    @Test void fivePercentIsInclusiveWithoutRounding() {
        assertTrue(GrowthModelsMixture.eligible(100,5));
        assertFalse(GrowthModelsMixture.eligible(101,5));
        assertFalse(GrowthModelsMixture.eligible(150,7));
        assertTrue(GrowthModelsMixture.eligible(150,8));
    }

    @Test void rejectsMissingAndInadmissibleEstimates() throws Exception {
        Path tab=tmp.resolve("results.tsv");
        String head="term\testimate\tse\tz\tp\tlower\tupper\tstandardized\n";
        String row="\t1\t1\t1\t0.3\t-1\t3\t0.7\n";
        Files.writeString(tab,head+"intercept"+row);
        assertThrows(IOException.class,() -> GrowthModelsCli.checkParameters(tmp,false));
        Files.writeString(tab,head+"intercept"+row+"slope"+row.replace("0.3","1.1"));
        assertThrows(IOException.class,() -> GrowthModelsCli.checkParameters(tmp,false));
        Files.writeString(tab,head+"intercept"+row+"slope"+row.replace("0.7","NaN"));
        assertThrows(IOException.class,() -> GrowthModelsCli.checkParameters(tmp,false));
    }

    private void fixture() throws Exception {
        Files.writeString(tmp.resolve("starts.tsv"),"groups\tstart\tconvergence\tloglik\n1\t1\t1\t-5\n2\t1\t1\t-2\n");
        StringBuilder c=new StringBuilder("groups\tparameters\tloglik\tbic\tsabic\tentropy\tsmallest\n");
        for (int k=1;k<=2;k++) {
            int d=k==1?10:4;
            c.append(k+"\t"+4*k+"\t"+(-d/2)+"\t"+(d+4*k*Math.log(2))+"\t"
                    +(d+4*k*Math.log(4./24))+"\t1\t"+(3-k)+"\n");
        }
        Files.writeString(tmp.resolve("criteria.tsv"),c);
        Files.writeString(tmp.resolve("curves.tsv"),"groups\tlabel\tintercept\tslope\n1\t1\t1\t2\n2\t1\t1\t1\n2\t2\t3\t2\n");
        Files.writeString(tmp.resolve("posterior.tsv"),"groups\trow\tassigned\tlabel\tprobability\n"
                +"1\t1\t1\t1\t1\n1\t2\t1\t1\t1\n2\t1\t1\t1\t1\n2\t1\t1\t2\t0\n2\t2\t2\t1\t0\n2\t2\t2\t2\t1\n");
    }

    private void verify() throws Exception {
        GrowthModelsMixture.validate(tmp,Files.createTempDirectory(tmp,"check"),List.of("001","02"),2,1,new ArrayList<>());
    }

    @Test void checksProbabilitiesAndCriterionArithmetic() throws Exception {
        fixture();
        Path p=tmp.resolve("posterior.tsv");
        Files.writeString(p,Files.readString(p).replace("2\t2\t2\t1\t0","2\t2\t2\t1\t0.1"));
        assertThrows(IOException.class,this::verify);
        fixture();
        p=tmp.resolve("criteria.tsv");
        Files.writeString(p,Files.readString(p).replace("\t-5\t","\t-7\t"));
        assertThrows(IOException.class,this::verify);
        fixture();
        verify();
    }
}
