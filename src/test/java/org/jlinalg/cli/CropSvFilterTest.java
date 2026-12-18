/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;

import java.io.IOException;
import java.nio.file.*;
import org.junit.jupiter.api.BeforeEach;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;

class CropSvFilterTest {
    @TempDir Path dir;
    private Path raw, retained, decisions;

    private static final String AUDIT = "chrom\tpos\tid\tsvtype\tlength\tqual\tre\tdp\tdecision\treason\n";
    private static final String SOURCE = "##source=cuteSV-2.1.1\n";
    private static final String CONTIG = "##contig=<ID=chr1,length=60000>\n";
    private static final String HEADER = "##fileformat=VCFv4.2\n" + SOURCE + "##fileDate=2026-12-17 14:47\n"
            + CONTIG + "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tNULL\n";
    private static final String SVIM = HEADER.replace("cuteSV-2.1.1","SVIM-v2.0.0").replace("NULL","TEST");
    private static final String CUTE = "chr1\t11\tBND_in_id\tN\t<DEL>\t.\tPASS\tPRECISE;SVTYPE=DEL;SVLEN=-19999;"
            + "END=20010;RE=4;RNAMES=NULL\tGT:DR:DV:PL:GQ\t./.:.:4:.,.,.:.\n";
    private static final String INV = "chr1\t11\ti\tN\t<INV>\t10\tPASS\tSVTYPE=INV;END=20010;SUPPORT=1"
            + "\tGT:DP:AD\t0/1:4:3,1\n";
    private static final String TANDEM = "chr1\t100\td\tN\t<DUP:TANDEM>\t11.5\tPASS\t"
            + "SVTYPE=DUP:TANDEM;SVLEN=250;END=350\tGT:CN:DP:AD\t0/1:2:4:2,2\n";

    @BeforeEach void setup() {
        raw = dir.resolve("raw.vcf");
        retained = dir.resolve("filtered.vcf");
        decisions = dir.resolve("decisions.tsv");
    }

    private CropSvFilter.Summary apply(String input, boolean cute) throws IOException {
        Files.writeString(raw,input);
        var result = CropSvFilter.apply(raw,retained,decisions,cute ? "cutesv" : "svim",cute ? "NULL" : "TEST");
        assertEquals(input,Files.readString(raw));
        return result;
    }

    private void reject(String input, boolean cute) throws IOException {
        assertThrows(IOException.class,() -> apply(input,cute));
        assertEquals(input,Files.readString(raw));
        assertFalse(Files.exists(retained));
        assertFalse(Files.exists(decisions));
    }

    @Test void headerOnlyIsAValidEmptyResult() throws IOException {
        assertEquals(new CropSvFilter.Summary(0,0,0),apply(HEADER,true));
        assertEquals(HEADER,Files.readString(retained));
        assertEquals(AUDIT,Files.readString(decisions));
    }

    @Test void originalFieldsAndOrderArePreservedAndFilteringUsesExactKeys() throws IOException {
        String low = CUTE.replace("RE=4","RE=3;DP=40");
        String nonPass = CUTE.replace("\tPASS\t","\tq5\t").replace("RNAMES=NULL","RNAMES=PASS");
        String insertion = "chr1\t30\tj\tC\tCAAA\t.\tPASS\tSVTYPE=INS;SVLEN=3;RE=16\tGT\t./.\n";
        assertEquals(new CropSvFilter.Summary(4,2,0),apply(HEADER+low+CUTE+nonPass+insertion,true));
        assertEquals(HEADER+CUTE+insertion,Files.readString(retained));
        assertEquals(AUDIT
                + "chr1\t11\tBND_in_id\tDEL\t19999\t.\t3\t.\tEXCLUDE\tRE_LT_4\n"
                + "chr1\t11\tBND_in_id\tDEL\t19999\t.\t4\t.\tKEEP\tPASS\n"
                + "chr1\t11\tBND_in_id\tDEL\t19999\t.\t4\t.\tEXCLUDE\tNOT_PASS\n"
                + "chr1\t30\tj\tINS\t3\t.\t16\t.\tKEEP\tPASS\n",Files.readString(decisions));
    }

    @Test void missingAndZeroAreDistinctAndOnlyCountOneMissingRow() throws IOException {
        String truncated = CUTE.replace("RE=4","XRE=12").replace("SVLEN=-19999","SVLEN=.");
        String zero = CUTE.replace("SVLEN=-19999","SVLEN=0");
        assertEquals(new CropSvFilter.Summary(2,0,1),apply(HEADER+truncated+zero,true));
        assertEquals(HEADER,Files.readString(retained));
        String table = Files.readString(decisions);
        assertTrue(table.contains("MISSING_SVLEN,MISSING_RE"));
        assertTrue(table.contains("ZERO_LENGTH"));
    }

    @Test void excludeBreakendsWithoutDemandingLocalSpans() throws IOException {
        String bnd = "chr1\t12\tb\tN\tN]chr1:20]\t.\tPASS\tSVTYPE=BND;RE=20\tGT\t./.\n";
        assertEquals(new CropSvFilter.Summary(1,0,0),apply(HEADER+bnd,true));
        assertTrue(Files.readString(decisions).endsWith("\tEXCLUDE\tBND\n"));
    }

    @ParameterizedTest @ValueSource(strings={"20000","-20000","20001","-20001","0"})
    void strictSizeLimit(String length) throws IOException {
        assertEquals(new CropSvFilter.Summary(1,0,0),apply(HEADER+CUTE.replace("-19999",length),true));
    }

    @Test void useSpanOnlyForSvimInversions() throws IOException {
        String inv = INV.replace("SUPPORT=1","SUPPORT=1;SVLEN=50000");
        String equal = INV.replace("END=20010","END=20011;SVLEN=100");
        String missing = INV.replace("END=20010","SVLEN=5");
        assertEquals(new CropSvFilter.Summary(3,1,1),apply(SVIM+inv+equal+missing,false));
        assertEquals(SVIM+inv,Files.readString(retained));
        String table = Files.readString(decisions);
        assertTrue(table.contains("INV\t19999\t10\t.\t4\tKEEP\tPASS"));
        assertTrue(table.contains("INV\t20000\t10\t.\t4\tEXCLUDE\tLENGTH_GE_20000"));
        assertTrue(table.contains("MISSING_END"));
    }

    @Test void cuteInversionRequiresSvlen() throws IOException {
        String inv = INV.replace("SUPPORT=1","RE=10");
        assertEquals(new CropSvFilter.Summary(1,0,1),apply(HEADER+inv,true));
        assertTrue(Files.readString(decisions).contains("MISSING_SVLEN"));
    }

    @Test void tandemAndInterspersedDuplicationPreserveTheirTypeAndUseNamedDepth() throws IOException {
        String interspersed = TANDEM.replace("DUP:TANDEM","DUP:INT");
        String low = TANDEM.replace("0/1:2:4","0/1:12:3");
        String fail = TANDEM.replace("11.5","9.99");
        String large = TANDEM.replace("SVLEN=250","SVLEN=20000");
        assertEquals(new CropSvFilter.Summary(5,2,0),apply(SVIM+TANDEM+low+fail+large+interspersed,false));
        assertEquals(SVIM+TANDEM+interspersed,Files.readString(retained));
        String table = Files.readString(decisions);
        assertTrue(table.contains("DP_LT_4"));
        assertTrue(table.contains("QUAL_LT_10"));
        assertTrue(table.contains("LENGTH_GE_20000"));
    }

    @Test void absentSvimDepthIsNotReplacedWithSupportOrInfoDepth() throws IOException {
        String missing = INV.replace("SUPPORT=1","SUPPORT=42;DP=98").replace("0/1:4","0/1:.").replace("\t10\t","\t.\t");
        String absent = INV.replace("GT:DP:AD","GT:AD").replace("0/1:4:","0/1:");
        assertEquals(new CropSvFilter.Summary(2,0,2),apply(SVIM+missing+absent,false));
        assertEquals(SVIM,Files.readString(retained));
        assertTrue(Files.readString(decisions).contains("MISSING_QUAL,MISSING_DP"));
    }

    @ParameterizedTest @ValueSource(strings={"","chr1","chr2\t10\tid\tN\t<INV>\t10\tPASS\tSVTYPE=INV;END=20\tGT:DP\t./.:4",
            "chr1\t1\tid\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL\tGT\t./.\textra"})
    void malformedLateRecordsRemoveBothPartialOutputs(String bad) throws IOException {
        reject(SVIM+INV+bad+"\n",false);
    }

    @ParameterizedTest @ValueSource(strings={"SVTYPE=INV;END=120;END=121","SVTYPE=INV;END=-1",
            "SVTYPE=INV;END=xyz","SVTYPE=INV;END=60001","SVTYPE=INV;END=0","SVTYPE=INV;SVLEN=NaN",
            "SVTYPE=DEL;SVLEN=999999999999999999999","SVTYPE=DEL;SVLEN=--2","SVTYPE=INS;RE=4.1;SVLEN=5",
            "SVTYPE=INV;END=","SVTYPE=UNKNOWN;END=20","SVTYPE=DEL;SVTYPE=INV","SVLEN=-50"})
    void malformedInfo(String info) throws IOException {
        reject(SVIM+INV.replace("SVTYPE=INV;END=20010;SUPPORT=1",info),false);
    }

    @ParameterizedTest @ValueSource(strings={"NaN","Infinity","-1","1e900","0x10","7..2"})
    void malformedQuality(String qual) throws IOException {
        reject(SVIM+INV.replace("\t10\t","\t"+qual+"\t"),false);
    }

    @ParameterizedTest @ValueSource(strings={"GT:DP:DP\t0/1:30:40","GT:DP\t0/1:-4","GT:DP\t0/1:4x",
            "GT:DP\t0/1:","GT:DP:AD\t0/1:10","GT:DP\t2/2:10","DP\t4"})
    void malformedFormat(String format) throws IOException {
        reject(SVIM+INV.replace("GT:DP:AD\t0/1:4:3,1",format),false);
    }

    @Test void headerAndTerminationChecks() throws IOException {
        for (String bad : new String[]{"",HEADER.replace("VCFv4.2","VCFv4.3"),HEADER.replace(SOURCE,""),
                HEADER.replace(SOURCE,SOURCE+SOURCE),HEADER.replace("2.1.1","2.1.2"),HEADER.replace(CONTIG,""),
                HEADER.replace(CONTIG,CONTIG+CONTIG),HEADER.replace("60000","0"),HEADER.replace("NULL","S"),
                HEADER+CUTE.strip(),HEADER+CUTE.replace("\t11\t","\t0\t"),HEADER+CUTE.replace("\t11\t","\t60001\t")})
            reject(bad,true);
    }

    @Test void existingAuditIsNeverReplaced() throws IOException {
        Files.writeString(decisions,"existing");
        assertThrows(IOException.class,() -> apply(HEADER+CUTE,true));
        assertFalse(Files.exists(retained));
        assertEquals("existing",Files.readString(decisions));
    }

    @Test void existingVcfIsNeverReplaced() throws IOException {
        Files.writeString(retained,"existing");
        assertThrows(IOException.class,() -> apply(HEADER+CUTE,true));
        assertFalse(Files.exists(decisions));
        assertEquals("existing",Files.readString(retained));
    }
}
