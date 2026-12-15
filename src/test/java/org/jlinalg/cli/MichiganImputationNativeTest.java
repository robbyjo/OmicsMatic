/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class MichiganImputationNativeTest {
    @TempDir Path dir;
    private static final String OLD="SNP\tREF(0)\tALT(1)\tALT_Frq\tMAF\tAvgCall\tRsq\tGenotyped\tLooRsq\tEmpR\tEmpRsq\tDose0\tDose1\n";
    private static final String VCF="##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO";
    private static final String MISSING="variant\tref\talt\tmissing_calls\ttotal_calls\n";

    private String row(String id,String af,String maf,String rsq) {
        return String.join("\t",id,"T","C",af,maf,"0.99999",rsq,"Genotyped","1","1","1","1","0")+"\n";
    }
    private Path file(String name,String text) throws IOException {
        return Files.writeString(dir.resolve(name),text);
    }
    private int run(Path input,String cohort,String output,String... extra) {
        var args=new ArrayList<>(List.of("--input",input.toString(),"--out",dir.resolve(output).toString(),"--cohort",cohort));
        args.addAll(List.of(extra));
        return MichiganImputationNative.run(args.toArray(String[]::new),System.out,System.err);
    }
    private List<String> decisions(String output) throws IOException {
        return Files.readAllLines(dir.resolve(output+"/sites.tsv")).stream().skip(1)
                .map(s->s.substring(s.lastIndexOf('\t')+1)).toList();
    }
    @Test void strictPrintedAndExecutableSparkRulesUseTheCorrectFrequency() throws IOException {
        Path p=file("old.info",OLD+row("low",".001",".001",".99")+row("middle",".003",".003",".99")
                +row("high",".995",".005",".99")+row("pass",".99499999999999999",".005",".600000000000001")
                +row("equal",".10",".10",".600")+row("maf-only","-",".02",".9"));
        assertEquals(0,run(p,"spark","paper"));
        assertEquals(List.of("FAIL","PASS","PASS","PASS","FAIL","PASS"),decisions("paper"));
        assertEquals(0,run(p,"spark-script","script"));
        assertEquals(List.of("FAIL","FAIL","FAIL","PASS","FAIL","UNASSESSED"),decisions("script"));
        assertTrue(Files.readString(dir.resolve("script/retained.info.tsv")).contains("pass\tT\tC\t.99499999999999999"));
    }
    @Test void inclusiveRulesIgnoreUnrelatedLeaveOneOutAndAverageCallValues() throws IOException {
        Path p=file("old.info",OLD+row("a",".99","-",".3")+row("b",".01",".01","-")
                +row("c",".999",".001",".8")+row("d",".98",".02",".8"));
        assertEquals(0,run(p,"ibdverse","ibd"));
        assertEquals(List.of("PASS","UNASSESSED","PASS","PASS"),decisions("ibd"));
        assertEquals(0,run(p,"alspac","al"));
        assertEquals(List.of("PASS","PASS","FAIL","PASS"),decisions("al"));
        assertTrue(Files.readString(dir.resolve("al/sites.tsv")).contains("FROM_ALT_AF"));
        Path counts=file("missing.tsv",MISSING+"b\tT\tC\t3\t100\nd\tT\tC\t3\t100\n");
        assertEquals(0,run(p,"mcs","mcs","--missingness",counts.toString()));
        assertEquals(List.of("FAIL","UNASSESSED","FAIL","PASS"),decisions("mcs"));
    }
    @Test void vcfGtMissingnessIncludesPartialCallsAndRespectsExactThreePercent() throws IOException {
        StringBuilder header=new StringBuilder(VCF+"\tFORMAT");
        for (int i=0;i<100;i++) header.append("\ts").append(i);
        String prefix="\nX\t11\trs\tA\tG\t.\tPASS\tAF=.99;R2=.8;TYPED;IMPUTED\tGT:DS";
        String s=prefix+"\t0|.:.\t./.:.\t.:."+"\t1:1".repeat(97);
        String t=s.replace("X\t11\t","X\t12\t").replaceFirst("1:1","1/.:.");
        Path p=dir.resolve("dose.vcf.gz");
        try (var zip=new GZIPOutputStream(Files.newOutputStream(p))) {
            zip.write((header+s+t+"\n").getBytes(StandardCharsets.UTF_8));
        }
        assertEquals(0,run(p,"mcs","good"));
        assertEquals(List.of("PASS","FAIL"),decisions("good"));
        assertTrue(Files.readAllLines(dir.resolve("good/summary.tsv")).contains("TYPED\t2\t1\t1\t0\t0"));
        assertEquals(header+s+"\n",Files.readString(dir.resolve("good/retained.vcf")).replace("\r\n","\n"));
        Path counts=file("bad.tsv",MISSING+"X:11\tA\tG\t2\t100\n");
        assertEquals(2,run(p,"mcs","conflict","--missingness",counts.toString()));
        assertFalse(Files.exists(dir.resolve("conflict/retained.vcf")));
    }
    @Test void sitesOnlyAndDosageOnlyVcfCannotEstablishMissingHardCalls() throws IOException {
        String data="1\t54\t.\tG\tT\t.\tPASS\tR2=.8;MAF=.01;IMPUTED";
        Path p=file("sites.vcf",VCF+"\n"+data+"\n");
        assertEquals(0,run(p,"mcs","sites"));
        assertEquals(List.of("UNASSESSED"),decisions("sites"));
        Path counts=file("ok.tsv",MISSING+"1:54\tG\tT\t4\t100\n");
        assertEquals(0,run(p,"mcs","side","--missingness",counts.toString()));
        assertEquals(List.of("FAIL"),decisions("side"));
        Path ds=file("dose.vcf",VCF+"\tFORMAT\ts1\n"+data+"\tDS\t1.3\n");
        assertEquals(0,run(ds,"mcs","only-ds"));
        assertEquals(List.of("UNASSESSED"),decisions("only-ds"));
    }
    @Test void malformedAndMissingInputsReturnActionableStatuses() throws IOException {
        assertEquals(3,run(dir.resolve("absent.vcf"),"spark","absent"));
        Path bad=file("bad.info",OLD+row("bad",".25",".25","NaN"));
        assertEquals(2,run(bad,"alspac","bad"));
        assertFalse(Files.exists(dir.resolve("bad/sites.tsv")));
        Path p=file("test.info",OLD+row("good",".1",".1","1"));
        Path orphan=file("extra",MISSING+"other\tT\tC\t0\t2\n");
        assertEquals(2,run(p,"mcs","orphan","--missingness",orphan.toString()));
        assertEquals(2,run(p,"unrecognized","badcohort"));
    }
    @Test void multiallelicSitesRemainVisibleAndUnknownFlagsStayUnknown() throws IOException {
        Path p=file("s.vcf",VCF+"\n1\t9\t.\tT\tG,A\t.\t.\tAF=.1,.4;R2=.9,.9\n"
                +"1\t10\t.\tT\tC\t.\t.\tMAF=.2;ER2=1\n");
        assertEquals(0,run(p,"ibdverse","result"));
        assertEquals(List.of("UNSUPPORTED","UNASSESSED"),decisions("result"));
        assertTrue(Files.readAllLines(dir.resolve("result/summary.tsv")).contains("UNKNOWN\t2\t0\t0\t1\t1"));
    }
}
