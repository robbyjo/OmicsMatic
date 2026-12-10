/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class ApexQtlOriginalTest {
    @TempDir Path root;
    final ByteArrayOutputStream output=new ByteArrayOutputStream();
    int run(String op,String... args) {
        try(var out=new PrintStream(output)) { return ApexQtlOriginal.run(op,args,out,out); }
    }
    @Test void identifiesOriginalInputsAndModes() {
        assertEquals(0,run("cohort-original","--help"));
        for(var s:List.of("--vcf","--expression","--cohorts","--backward","--weight","stepwise-original"))
            assertTrue(output.toString().contains(s));
    }
    @Test void absentBinaryCreatesUsableSkip() throws Exception {
        Path d=root.resolve("skipped");
        assertEquals(3,run("marginal-original","--apex",root.resolve("absent").toString(),"--out",d.toString()));
        assertTrue(Files.readString(d.resolve("WARNINGS.md")).contains("APEX_BIN"));
        assertFalse(Files.exists(d.resolve("meta.cis_meta.svar.tsv")));
    }
    @Test void refusesOptionsThatChangeAnotherMode() {
        assertEquals(2,run("marginal-original","--backward","--out",root.resolve("result").toString()));
        assertEquals(2,run("stepwise-original","--weight","ivw1","--out",root.resolve("invalid").toString()));
        assertEquals(2,run("other-original","--help"));
    }
    @Test void recordsInitialSignalsAboveTheRequestedThreshold() throws Exception {
        Path p=root.resolve("conditional.tsv");
        Files.writeString(p,"#gene\tsignal\tbeta\tse\tpval_joint\tpval_stepwise\n"
                +"g\t1:2\t1.0\t0.1\t1e-7\t1e-4\n"
                +"g\t2:2\t0.6\t0.1\t1e-6\t1e-6\n");
        var m=new LinkedHashMap<String,Object>();var w=new ArrayList<String>();
        ApexQtlOriginal.inspect(p,true,m,w,1e-5);
        assertEquals(1L,m.get("initial_signals_above_requested_entry_pvalue"));
        assertTrue(w.get(0).contains("pval_stepwise"));
    }
    @Test void preservesUnreportableRowsAndEmptyConditionalResults() throws Exception {
        Path p=root.resolve("marginal.tsv");
        String contents="#chr\tgene\tbeta\tse\tpval\n18\tgene1\t0.5\t0.1\t1e-4\n18\tgene2\tNA\tNA\tNA\n";
        Files.writeString(p,contents);
        var m=new LinkedHashMap<String,Object>();var w=new ArrayList<String>();
        ApexQtlOriginal.inspect(p,false,m,w);assertEquals(2L,m.get("original_result_rows"));
        assertEquals(1L,m.get("original_nonfinite_or_untestable_rows"));assertFalse(w.isEmpty());
        assertEquals(contents,Files.readString(p)); w.clear();
        Files.writeString(p,"#gene\tvariant\tbeta\tse\tpval_joint\n");
        ApexQtlOriginal.inspect(p,true,m,w);assertEquals(0L,m.get("original_result_rows"));
        assertTrue(w.get(0).contains("no signals"));
    }
}
