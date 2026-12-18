/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class WheatVariantFilterTest {
    @TempDir Path dir;
    private static final String FIRST = "##fileformat=VCFv4.2\n";
    private static final String COLUMNS = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t";
    private static final String HEADER = FIRST+"##source=example\n"+COLUMNS+"s1\ts2\ts3\ts4\ts5\n";
    private static final String AUDIT = "chrom\tpos\tid\tref\talt\ttype\tmissing_calls\tsamples\tdecision\treasons";
    private static final String SNP = "QD=2;SOR=3;FS=60;MQ=40;MQRankSum=-12.5;ReadPosRankSum=-8";
    private static final String INDEL = "QD=2;SOR=10;FS=200;MQRankSum=-12.5;ReadPosRankSum=-8";
    private static final String CALLS = "GT\t0|0\t0/1\t1/1\t1|0\t0|1";

    private record Result(WheatVariantFilter.Summary summary, String vcf, List<String> audit) {}
    private static String row(String ref, String alt, String info) {
        return "1A\t123\trs1\t"+ref+"\t"+alt+"\t.\tPASS\t"+info+"\t"+CALLS+"\n";
    }
    private static String snp(String info) { return row("A","G",info); }
    private Result read(Path input, String missing, boolean author) throws IOException {
        Path out = Files.createTempDirectory(dir,"filtered-");
        var result = author ? WheatVariantFilter.apply(input,out,missing,true) : WheatVariantFilter.apply(input,out,missing);
        List<String> audit = Files.readAllLines(out.resolve("decisions.tsv"));
        assertEquals(AUDIT,audit.get(0));
        assertEquals(result.records()+1,audit.size());
        assertEquals(result.records(),result.retained()+result.rejected()+result.unresolved());
        return new Result(result,Files.readString(out.resolve("retained.vcf")),audit.subList(1,audit.size()));
    }
    private Result run(String rows, String missing) throws IOException {
        return read(Files.writeString(dir.resolve("in.vcf"),HEADER+rows),missing,false);
    }
    private Result author(String header, String rows) throws IOException {
        return read(Files.writeString(dir.resolve("a.vcf"),header+rows),"unresolved",true);
    }
    private void invalid(String input) throws IOException {
        Path file = Files.writeString(dir.resolve("original.vcf"),input);
        Path out = Files.createTempDirectory(dir,"bad-");
        assertThrows(IOException.class,()->WheatVariantFilter.apply(file,out,"ignore"),input);
        assertFalse(Files.exists(out.resolve("retained.vcf")));
        assertFalse(Files.exists(out.resolve("decisions.tsv")));
    }

    @Test void retainEqualityAndOriginalFields() throws Exception {
        String rows = snp(SNP+";Flag;AN=10;Other=a,b")
                +row("c","ca",INDEL+";MQ=1").replace("\tPASS\t","\t.\t")
                +row("GT","G",INDEL);
        var result = run(rows,"unresolved");
        assertEquals(new WheatVariantFilter.Summary(3,3,0,0,5),result.summary());
        assertEquals(HEADER+rows,result.vcf());
        assertEquals("1A\t123\trs1\tA\tG\tSNP\t0\t5\tKEEP\tPASS",result.audit().get(0));
        assertEquals("1A\t123\trs1\tc\tca\tINDEL\t0\t5\tKEEP\tPASS",result.audit().get(1));
    }

    @Test void exactDecimalSnpCutoffsAndAllReasons() throws Exception {
        String fail = "QD=1.9999999999999999999;SOR=3.0000000000000000001;FS=60.001;MQ=39.9999;"
                +"MQRankSum=-12.50001;ReadPosRankSum=-8.000001";
        String pass = snp("QD=2.00e+0;SOR=30e-1;FS=6E1;MQ=4.e1;MQRankSum=-125e-1;ReadPosRankSum=-80E-1");
        var result = run(snp(fail)+pass,"unresolved");
        assertEquals(HEADER+pass,result.vcf());
        assertTrue(result.audit().get(0).endsWith("\tREJECT\tQD_LT_2;SOR_GT_3;FS_GT_60;MQ_LT_40;"
                +"MQRankSum_LT_-12.5;ReadPosRankSum_LT_-8"));
    }

    @Test void indelSpecificRulesInBothDirections() throws Exception {
        String bad = "QD=1;SOR=10.01;FS=200.01;MQ=1;MQRankSum=-13;ReadPosRankSum=-9";
        String pass = row("C","CG","QD=2;SOR=4;FS=61;MQRankSum=-3;ReadPosRankSum=0");
        var result = run(row("T","TA",bad)+row("TA","T",bad)+pass,"unresolved");
        assertEquals(HEADER+pass,result.vcf());
        for (int i=0;i<2;i++)
            assertTrue(result.audit().get(i).endsWith("\tREJECT\tQD_LT_2;SOR_GT_10;FS_GT_200;"
                    +"MQRankSum_LT_-12.5;ReadPosRankSum_LT_-8"));
    }

    @Test void indelLengthUsesUnpaddedChange() throws Exception {
        String small = "C".repeat(49);
        String kept = row("AG","A"+small+"G",INDEL)+row(small+"T","T",INDEL);
        var result = run(kept+row("A","A"+small+"G",INDEL)+row("A"+small+"G","A",INDEL),"unresolved");
        assertEquals(HEADER+kept,result.vcf());
        for (int i=2;i<4;i++)
            assertTrue(result.audit().get(i).endsWith("\tINDEL\t0\t5\tREJECT\tINDEL_LENGTH_GE_50"));
    }

    @Test void countPartialMissingAllelesOncePerSample() throws Exception {
        String kept = snp(SNP).replace(CALLS,"GT:DP\t0/1|1/0:1\t1\t1|0|.:.\t1|1:5\t0:9");
        String rejected = snp(SNP).replace(CALLS,"GT\t.|.|.|.\t0/1\t1\t0/.\t1|0");
        var result = run(kept+rejected,"unresolved");
        assertEquals(HEADER+kept,result.vcf());
        assertTrue(result.audit().get(0).endsWith("\t1\t5\tKEEP\tPASS"));
        assertTrue(result.audit().get(1).endsWith("\t2\t5\tREJECT\tMISSING_CALLS_GT_20_PERCENT"));
    }

    @Test void classifyExceptionsWithoutCreatingAlternateRecords() throws Exception {
        String other = row("A","G,T",".").replace("1/1","2/2")+row("G","<DEL>",".")
                +row("T","*",".")+row("GA","TC",".")+row("AC","TGCA",".")
                +row("C","c",".")+row("N","T",".")+row("A",".",".").replace(CALLS,"GT\t0\t0\t0\t0\t0");
        var result = run(other,"ignore");
        assertEquals(HEADER,result.vcf());
        assertEquals(8,result.summary().rejected());
        var reasons = List.of("MULTIALLELIC","SYMBOLIC","SYMBOLIC","MNV_OR_COMPLEX","MNV_OR_COMPLEX",
                "NONVARIANT","AMBIGUOUS_ALLELE","NONVARIANT");
        for (int i=0;i<reasons.size();i++)
            assertTrue(result.audit().get(i).endsWith("\tOTHER\t0\t5\tREJECT\t"+reasons.get(i)));
    }

    @Test void absentMetricsVersusMeasuredFailure() throws Exception {
        String noValues = snp(".");
        String partial = row("G","GC","FS=.;SOR=6;QD=5;ReadPosRankSum=-7");
        String failed = snp("QD=1;SOR=.");
        String rows = noValues+partial+failed;
        var result = run(rows,"unresolved");
        assertEquals(new WheatVariantFilter.Summary(3,0,1,2,5),result.summary());
        assertEquals(HEADER,result.vcf());
        assertTrue(result.audit().get(0).endsWith("\tUNRESOLVED\tMISSING_QD;MISSING_SOR;MISSING_FS;"
                +"MISSING_MQ;MISSING_MQRankSum;MISSING_ReadPosRankSum"));
        assertTrue(result.audit().get(1).endsWith("\tUNRESOLVED\tMISSING_FS;MISSING_MQRankSum"));
        assertTrue(result.audit().get(2).contains("\tREJECT\tQD_LT_2;MISSING_SOR;"));
        var relaxed = run(rows,"ignore");
        assertEquals(new WheatVariantFilter.Summary(3,2,1,0,5),relaxed.summary());
        assertEquals(HEADER+noValues+partial,relaxed.vcf());
        assertTrue(relaxed.audit().get(1).endsWith("\tKEEP\tIGNORED_FS;IGNORED_MQRankSum"));
    }

    @Test void priorFilterIsNotCleared() throws Exception {
        var r = run(snp(".").replace("PASS","LowQual;PanelFail"),"ignore");
        assertEquals(1,r.summary().rejected());
        assertTrue(r.audit().get(0).contains("\tREJECT\tPRIOR_FILTER;IGNORED_QD"));
        invalid(HEADER+snp(SNP).replace("PASS","PASS;LowQual"));
        invalid(HEADER+snp(SNP).replace("PASS","LowQual;LowQual"));
    }

    @Test void authorCountsCalledChromosomesAndPartialMinorAllele() throws Exception {
        String partial = snp(SNP).replace(CALLS,"GT\t.|1\t0/.\t0/0\t0/0\t0/0");
        String fail = partial.replace("0/.","./.");
        var script = author(HEADER,partial+fail);
        assertEquals(HEADER+partial,script.vcf());
        assertTrue(script.audit().get(0).endsWith("\t2\t5\tKEEP\tPASS"));
        assertTrue(script.audit().get(1).endsWith("\t2\t5\tREJECT\tCALL_RATE_LT_0.8"));
        assertEquals(2,run(partial+fail,"unresolved").summary().rejected());
    }

    @Test void authorLoneDotPloidyAndNoObservedAlleles() throws Exception {
        String header = FIRST+COLUMNS+"s1\ts2\ts3\n";
        String kept = snp(SNP).replace(CALLS,"GT\t0/0\t1/1\t.");
        String failed = kept.replace("\t.\n","\t./.\n");
        String empty = snp(SNP).replace(CALLS,"GT\t.\t./.\t.|.");
        var r = author(header,kept+failed+empty);
        assertEquals(header+kept,r.vcf());
        assertEquals(2,r.summary().rejected());
        assertTrue(r.audit().get(2).endsWith("\tREJECT\tCALL_RATE_LT_0.8"));
        for (String bad : List.of("1","0/0/0","0|0|1|1")) {
            assertThrows(IOException.class,()->author(header,kept.replace("0/0",bad)));
        }
    }

    @Test void authorFoldedMafAtFivePercent() throws Exception {
        String ten = HEADER.replace("s5\n","s5\ts6\ts7\ts8\ts9\ts10\n");
        String exactAlt = snp(SNP).replace(CALLS,"GT\t0/1"+"\t0/0".repeat(9));
        String exactRef = exactAlt.replace("0/0","1|1");
        var r = author(ten,exactAlt+exactRef);
        assertEquals(ten+exactAlt+exactRef,r.vcf());
        String eleven = ten.replace("s10\n","s10\ts11\n");
        var low = author(eleven,exactAlt.stripTrailing()+"\t0/0\n"+exactRef.stripTrailing()+"\t1/1\n");
        assertEquals(2,low.summary().rejected());
        for (String line : low.audit()) assertTrue(line.endsWith("\tREJECT\tMAF_LT_0.05"));
        String fixed = snp(SNP).replace(CALLS,"GT"+"\t1/1".repeat(5));
        assertEquals(1,run(fixed,"unresolved").summary().retained());
        assertEquals(1,author(HEADER,fixed).summary().rejected());
    }

    @Test void malformedNumericsAndDuplicateInfoAreNeverIgnored() throws Exception {
        for (String info : List.of("QD","QD=","QD=NA","SOR=NaN","FS=Infinity","MQ=1e999",
                "MQRankSum=1,2","ReadPosRankSum=0x1.0p2","QD=1;QD=2","A;A","QD=2;")) {
            invalid(HEADER+snp(SNP)+snp(info));
        }
        invalid(HEADER+snp(SNP).replace("\t123\t","\t0\t"));
        invalid(HEADER+snp(SNP).replace("\t.\tPASS","\tNaN\tPASS"));
        invalid(HEADER+row("A","G,","QD=3"));
    }

    @Test void malformedGenotypesAndColumnCounts() throws Exception {
        for (String gt : List.of("1/2","1|","/0","0|.|-1","x","0.5","1//0","1\t1","0/0:8",""))
            invalid(HEADER+snp(SNP).replace("0|1\n",gt+"\n"));
        invalid(HEADER+snp(SNP).replace("GT\t","GT:GT\t"));
        invalid(HEADER+snp(SNP).replace("GT\t","DP\t"));
        invalid(HEADER+snp(SNP).replace("\t0|1\n","\n"));
        invalid(HEADER+snp(SNP).replace("GT\t0|0","GT:DP:GQ\t0|0::5"));
    }

    @Test void malformedHeadersOrMode() throws Exception {
        invalid(HEADER.replace("s5","s4"));
        invalid(HEADER.replace("FORMAT","INFO"));
        invalid(HEADER.replace("s5",""));
        invalid(HEADER.replace(FIRST,""));
        invalid(HEADER+HEADER);
        invalid(FIRST+"##INFO=<ID=QD,Number=1,Type=Float,Description=\"QD\">\n".repeat(2)+HEADER.substring(FIRST.length()));
        assertThrows(IOException.class,()->run(snp(SNP),"fill"));
        assertEquals(new WheatVariantFilter.Summary(0,0,0,0,5),run("","unresolved").summary());
    }

    @Test void concatenateGzipMembersAndKeepOriginalRows() throws Exception {
        Path path = dir.resolve("example.vcf.gz");
        for (String chunk : List.of(HEADER+snp(SNP),row("G","GA",INDEL))) {
            try (var gz = new GZIPOutputStream(Files.newOutputStream(path,StandardOpenOption.CREATE,StandardOpenOption.APPEND))) {
                gz.write(chunk.getBytes(StandardCharsets.UTF_8));
            }
        }
        var r = read(path,"unresolved",false);
        assertEquals(HEADER+snp(SNP)+row("G","GA",INDEL),r.vcf());
        assertEquals(2,r.summary().retained());
    }

    @Test void existingFilesPreserved() throws Exception {
        Path input = Files.writeString(dir.resolve("in.vcf"),HEADER+snp(SNP));
        for (String name : List.of("retained.vcf","decisions.tsv")) {
            Path out = Files.createTempDirectory(dir,"out-");
            Files.writeString(out.resolve(name),"previous result");
            assertThrows(IOException.class,()->WheatVariantFilter.apply(input,out,"unresolved"));
            assertEquals("previous result",Files.readString(out.resolve(name)));
            try (var files = Files.list(out)) { assertEquals(1,files.count()); }
        }
    }
}
