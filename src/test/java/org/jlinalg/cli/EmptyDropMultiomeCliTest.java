/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class EmptyDropMultiomeCliTest {
    @TempDir Path tmp;
    private static final String HEADER="barcode\tfeature\tcount\n";
    private static final String GOOD=HEADER+"C\tg1\t0\nC\tg2\t1\nB\tg1\t3\nA\tg2\t5\n";
    private static final String RETURNED="barcode\tTotal_RNA\tTotal_chromatin\tPValue_RNA\tPValue_chromatin"
            +"\tPValue_multi\tFDR\tFDR_multi\tabove_ambiguous\tLimited_RNA\tLimited_chromatin\n";
    private static final String ROW="A\t5\t7\t0.01\t0.03\t0.02\t0.05\t0.05\t0\t0\t0\n";

    private void check(String rna,String atac,int code,String message,String...options) throws Exception {
        Path out=tmp.resolve("out");
        var args=new ArrayList<>(List.of("call","--rna",Files.writeString(tmp.resolve("rna"),rna).toString(),
                "--atac",Files.writeString(tmp.resolve("atac"),atac).toString(),"--out",out.toString(),
                "--source-file",tmp.resolve("archive").toString(),"--rscript",tmp.resolve("Rscript").toString()));
        args.addAll(List.of(options));
        var err=new ByteArrayOutputStream();
        assertEquals(code,EmptyDropMultiomeCli.run(args.toArray(String[]::new),System.out,new PrintStream(err)),err.toString());
        assertTrue(err.toString().contains(message),err.toString());
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains(code==3 ? "SKIP3" : "FAIL2"));
        assertFalse(Files.exists(out.resolve("calls.tsv")));
        assertFalse(Files.exists(out.resolve("work")));
    }

    @Test void sparseFeatureAndBarcodeOrder() throws Exception {
        var totals=EmptyDropMultiomeCli.prepare(Files.writeString(tmp.resolve("counts"),GOOD),tmp,"rna");
        assertEquals(Map.of("C",1,"B",3,"A",5),totals);
        assertEquals(List.of("C","B","A"),Files.readAllLines(tmp.resolve("rna.ids")));
        assertEquals(List.of("1\t1\t0","2\t1\t1","1\t2\t3","2\t3\t5"),Files.readAllLines(tmp.resolve("rna.tsv")));
    }

    @Test void absentArchiveSkips() throws Exception { check(GOOD,GOOD,3,"archive"); }
    @Test void wrongSourceRejectedBeforeExecution() throws Exception {
        Files.writeString(tmp.resolve("archive"),"other");
        Files.writeString(tmp.resolve("Rscript"),"unused");
        check(GOOD,GOOD,2,"first_release");
    }
    @Test void duplicateFeature() throws Exception { check(GOOD+"A\tg2\t2\n",GOOD,2,"Duplicate"); }
    @Test void repeatedGroup() throws Exception { check(GOOD+"B\tg2\t2\n",GOOD,2,"Group all"); }
    @Test void missingDroplet() throws Exception { check(GOOD,GOOD.replace("A\t","D\t"),2,"matching"); }
    @Test void fractionalCount() throws Exception { check(GOOD.replace("\t5","\t5.5"),GOOD,2,"integer counts"); }
    @Test void negativeCount() throws Exception { check(GOOD,GOOD.replace("\t5","\t-1"),2,"Negative"); }
    @Test void integerOverflow() throws Exception { check(GOOD+"A\tg1\t2147483647\n",GOOD,2,"overflowing"); }
    @Test void invalidFdr() throws Exception { check(GOOD,GOOD,2,"--fdr","--fdr","0"); }

    @Test void strictThresholdAndUpstreamOverride() throws Exception {
        String extra="B\t3\t1\tNA\t0.2\tNA\t1\t1\t0\tNA\t0\n"
                +"C\t1\t6\t0.3\t0.1\t0.2\t0.2\t0\t1\t1\t0\n";
        Files.writeString(tmp.resolve("droplets.tsv"),RETURNED+ROW+extra);
        var w=new ArrayList<String>();
        int called=EmptyDropMultiomeCli.calls(tmp,Map.of("A",5,"B",3,"C",1),Map.of("A",7,"B",1,"C",6),0.05,w);
        assertEquals(1,called);
        assertTrue(w.get(0).contains("Monte Carlo"));
        assertEquals(List.of("barcode\tFDR_multi\tcalled","A\t0.05\tfalse","B\t1\tfalse","C\t0\ttrue"),
                Files.readAllLines(tmp.resolve("calls.tsv")));
    }

    @Test void rejectDamagedOutput() throws Exception {
        var rna=Map.of("A",5);
        var atac=Map.of("A",7);
        for (String s : List.of("",ROW+ROW,ROW.replace("0.02","0.03"),ROW.replace("A","X"),
                ROW.replace("\t5\t","\t3\t"),ROW.replace("0.05","NA"),ROW.replace("0.05","2"))) {
            Files.writeString(tmp.resolve("droplets.tsv"),RETURNED+s);
            assertThrows(IOException.class,() -> EmptyDropMultiomeCli.calls(tmp,rna,atac,0.05,new ArrayList<>()));
        }
    }
}
