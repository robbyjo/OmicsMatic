/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class P042SomaticQcCliTest {
    @TempDir Path tmp;
    private static final String CMD="p042-somatic-qc";
    private static final String HEADER="pair\tallele\tcaller\ttumor_alt\tnormal_alt\tmq\ttumor_vaf\tpanel_af\n";
    private static final String OUTPUT=HEADER.stripTrailing()+
            "\ttumor_alt_check\tnormal_alt_check\tmq_check\ttumor_vaf_check\tpanel_af_check\tdecision";
    private static final String GOOD="p1\tv1\tMutect2\t2\t1\t15\t0.05\t0.01";
    private static final String PASS="\tPASS\tPASS\tPASS\tPASS\tPASS\tPASS";
    private final ByteArrayOutputStream log=new ByteArrayOutputStream();
    private final PrintStream stream=new PrintStream(log);

    private Path run(String input,int code,String status) throws IOException {
        Path dir=Files.createTempDirectory(tmp,"test-");
        Path file=dir.resolve("paired metrics.tsv"), result=dir.resolve("result");
        if (input!=null) Files.writeString(file,input);
        log.reset();
        String[] args={CMD,"--input",file.toString(),"--out",result.toString(),"--no-log","--no-config"};
        assertEquals(code,JLinAlgCli.run(args,stream,stream),log::toString);
        assertFalse(Files.exists(dir.resolve("result.log")));
        String state=Files.readString(result.resolve("analysis-status.json")).replaceAll("\\s+","");
        assertTrue(state.contains("\"status\":\""+status+"\""));
        assertTrue(state.contains("\"exit_code\":"+code));
        String warnings=Files.readString(result.resolve("WARNINGS.md"));
        if (code!=0) {
            String marker=code==3?"SKIP3":"FAIL2";
            assertTrue(log.toString().contains(marker));
            assertTrue(warnings.contains(marker));
            assertFalse(Files.exists(result.resolve("decisions.tsv")));
            assertFalse(Files.exists(result.resolve("summary.tsv")));
        }
        return result;
    }

    @Test void inclusiveBoundsAndIndependentCalls() throws IOException {
        String second="p1\tv1\tStrelka2\t2\t2\t15\t0.05\t0.01";
        String third="p2\tv1\tMutect2\t9223372036854775807\t0\t255\t5e-2\t1.00E-2";
        String fourth="p1\tv2\tMutect2\t3\t0\t21\t0\t0";
        Path p=run(HEADER+String.join("\n",GOOD,second,third,fourth)+"\n",0,"completed");
        assertEquals(List.of(OUTPUT,GOOD+PASS,second+"\tPASS\tFAIL\tPASS\tPASS\tPASS\tFAIL",
                third+PASS,fourth+PASS),Files.readAllLines(p.resolve("decisions.tsv")));
        String warnings=Files.readString(p.resolve("WARNINGS.md"));
        assertTrue(warnings.contains("CancerVision"));
        assertTrue(warnings.contains("0.05"));
    }

    @Test void fractionsAndMappingQualityAreComparedBeforeRounding() throws IOException {
        String lowMq="p1\tv1\tMutect2\t2\t1\t14.99999999999999999\t0.05\t0.01";
        String highVaf="p1\tv2\tMutect2\t2\t1\t15\t0.0500000000000000001\t0.01";
        String highPanel="p1\tv3\tMutect2\t2\t1\t15\t0.05\t0.0100000000000000001";
        Path p=run(HEADER+String.join("\n",lowMq,highVaf,highPanel),0,"completed");
        assertEquals(List.of(OUTPUT,
                lowMq+"\tPASS\tPASS\tFAIL\tPASS\tPASS\tFAIL",
                highVaf+"\tPASS\tPASS\tPASS\tFAIL\tPASS\tFAIL",
                highPanel+"\tPASS\tPASS\tPASS\tPASS\tFAIL\tFAIL"),
                Files.readAllLines(p.resolve("decisions.tsv")));
    }

    @Test void missingMetricsRemainVisibleEvenWhenAnotherCheckFails() throws IOException {
        String none="p1\tv1\tStrelka2\t-\t-\t-\t-\t-";
        String partial="p1\tv2\tStrelka2\t2\t0\t-\t0.01\t0";
        String failed="p1\tv3\tStrelka2\t1\t-\t15\t-\t-";
        Path p=run(HEADER+String.join("\n",none,partial,failed)+"\n",0,"completed");
        assertEquals(List.of(OUTPUT,
                none+"\tUNASSESSABLE".repeat(6),
                partial+"\tPASS\tPASS\tUNASSESSABLE\tPASS\tPASS\tUNASSESSABLE",
                failed+"\tFAIL\tUNASSESSABLE\tPASS\tUNASSESSABLE\tUNASSESSABLE\tFAIL"),
                Files.readAllLines(p.resolve("decisions.tsv")));
    }

    @Test void duplicateCallerForSameAlleleRejectedEvenWhenMetricsDiffer() throws IOException {
        run(HEADER+GOOD+"\np1\tv1\tMutect2\t3\t1\t15\t0.05\t0.01\n",2,"failed");
    }

    @Test void badLateRowLeavesNoPartialResultsOrIdentifiersInDiagnostics() throws IOException {
        String bad="private_pair\tprivate_allele\tMutect2\t2\t1\t15\t0.05\tprivate_value";
        Path p=run(HEADER+GOOD+"\n"+bad+"\n",2,"failed");
        assertFalse(log.toString().contains("private_"));
        for (String f:List.of("analysis-status.json","WARNINGS.md"))
            assertFalse(Files.readString(p.resolve(f)).contains("private_"));
    }

    @Test void malformedKeysHeadersAndMetrics() throws IOException {
        run(HEADER.replace("normal_alt","tumor_alt")+GOOD+"\n",2,"failed");
        run(HEADER+GOOD+"\textra\n",2,"failed");
        for (String bad:List.of("-\tv1","p 1\tv1","p1\t","p1\t-","p1\tv 1"))
            run(HEADER+GOOD.replace("p1\tv1",bad)+"\n",2,"failed");
        run(HEADER+GOOD.replace("Mutect2","combined")+"\n",2,"failed");
        for (String metrics:List.of("-1\t0\t15\t0\t0","2\t1.0\t15\t0\t0",
                "9223372036854775808\t1\t15\t0\t0","2\t1\t255.000000000000001\t0\t0",
                "2\t1\tNaN\t0\t0","2\t1\t15\t5%\t0","2\t1\t15\t1.00000000000000001\t0",
                "2\t1\t15\t0\t-0.001","2\t1\t15\t0\t"))
            run(HEADER+"p1\tv1\tMutect2\t"+metrics+"\n",2,"failed");
    }

    @Test void noRows() throws IOException {
        Path p=run(HEADER,0,"no_result");
        assertEquals(List.of(OUTPUT),Files.readAllLines(p.resolve("decisions.tsv")));
        assertTrue(Files.readString(p.resolve("WARNINGS.md")).contains("NO_RESULT"));
    }

    @Test void missingInput() throws IOException { run(null,3,"skipped"); }

    @Test void loggingAndExistingResults() throws IOException {
        Path input=Files.writeString(tmp.resolve("input.tsv"),HEADER+GOOD+"\n");
        Path p=tmp.resolve("result"), journal=tmp.resolve("run.log");
        String[] args={CMD,"--input",input.toString(),"--out",p.toString(),"--log",journal.toString(),"--no-config"};
        assertEquals(0,JLinAlgCli.run(args,stream,stream),log::toString);
        String timing=Files.readString(journal);
        assertTrue(timing.contains(CMD));
        assertTrue(timing.contains("exit_code=0"));
        assertFalse(timing.contains(GOOD));
        Files.writeString(input,HEADER);
        assertEquals(2,P042SomaticQcCli.run(new String[]{"--input",input.toString(),"--out",p.toString()},stream,stream));
        assertEquals(List.of(OUTPUT,GOOD+PASS),Files.readAllLines(p.resolve("decisions.tsv")));
    }

    @Test void help() {
        assertEquals(0,JLinAlgCli.run(new String[]{CMD,"--help"},stream,stream));
        for (String term:List.of(CMD,"--input","--out","0.05","SKIP3","FAIL2"))
            assertTrue(log.toString().contains(term),term);
    }
}
