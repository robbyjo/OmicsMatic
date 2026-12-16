/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class LdlinkCliTest {
    @TempDir Path tmp;
    private static final String HEADER="#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\tS3\n";

    private int command(String op,String records,String ids,Path out) throws Exception {
        Path vcf=tmp.resolve("panel.vcf"),roster=tmp.resolve("pop.tsv"),list=tmp.resolve("variants.txt");
        Files.writeString(vcf,HEADER+records);
        Files.writeString(roster,"sample\tpop\tsuper_pop\nS3\tCEU\tEUR\nS1\tCEU\tEUR\nS2\tCEU\tEUR\n");
        Files.writeString(list,ids);
        try(var log=new PrintStream(new ByteArrayOutputStream())) {
            return LdlinkCli.run(new String[]{op,"--vcf",vcf.toString(),"--panel",roster.toString(),"--variants",list.toString(),
                    "--pop","CEU","--genome-build","grch37","--out",out.toString()},log,log);
        }
    }
    private static String row(String chr,int pos,String id,String ref,String alt,String calls) {
        return chr+"\t"+pos+"\t"+id+"\t"+ref+"\t"+alt+"\t.\t.\t.\tGT\t"+calls+"\n";
    }
    @Test void pairKeepsStrandAndCountsHaploidChromosomes() throws Exception {
        Path o=tmp.resolve("pair");
        String v=row("X",10,"rs1","G","A","0|0\t1|0\t1")+row("X",19,"rs2","T","C","1|1\t0|1\t0");
        assertEquals(0,command("pair",v,"rs1\nchrX:19\n",o));
        var f=Files.readAllLines(o.resolve("pair.tsv")).get(1).split("\t");
        assertEquals(List.of("0","3","2","0","5","1.0","1.0","5.0","0.0253","G=C,A=T"),List.of(f).subList(8,18));
        assertEquals(5,Files.readAllLines(o.resolve("haplotypes.tsv")).size());
    }
    @Test void matrixUsesPositionOrderingAndMasksIncompleteDiploids() throws Exception {
        Path o=tmp.resolve("matrix");
        String v=row("X",10,"rs1","A","C","0|0\t1|0\t1")+row("X",19,"rs2","T","G","1|.\t0|1\t0");
        assertEquals(0,command("matrix",v,"rs2\nrs1\n",o));
        assertEquals("RS_number\trs1\trs2\nrs1\t1.0\t1.0\nrs2\t1.0\t1.0\n",Files.readString(o.resolve("r2.tsv")));
        assertTrue(Files.readString(o.resolve("WARNINGS.md")).contains("excluded both chromosome copies from 1"));
        assertEquals(2,command("pair",v,"rs1\nrs2\n",tmp.resolve("unsupported-pair")));
    }
    @Test void monomorphicIsUndefinedAndAbsentPairIsSkipped() throws Exception {
        String v=row("1",10,"rs1","A","C","0|0\t0|0\t0|0")+row("1",20,"rs2","A","G","0|1\t1|1\t0|1");
        Path o=tmp.resolve("mono");
        assertEquals(0,command("pair",v,"rs1\nrs2\n",o));
        assertTrue(Files.readAllLines(o.resolve("pair.tsv")).get(1).contains("\t6\tNA\tNA\tNA\tNA\t"));
        assertEquals(3,command("pair",v,"rs1\nrs9999\n",tmp.resolve("missing")));
        assertFalse(Files.exists(tmp.resolve("missing/pair.tsv")));
    }
    @Test void indirectQueriesCannotSilentlyCrossChromosomesOrPhaseSets() throws Exception {
        String v=row("1",10,"rs1","A","C","0|1\t1|0\t1|1")+row("2",20,"rs2","A","G","0|1\t1|1\t0|1");
        assertEquals(2,command("matrix",v,"rs1\nrs2\n",tmp.resolve("trans")));
        String ps="1\t10\trs1\tA\tC\t.\t.\t.\tGT:PS\t0|1:10\t1|0:10\t1|1:10\n"
                +"1\t20\trs2\tA\tG\t.\t.\t.\tGT:PS\t0|1:20\t1|1:10\t0|1:10\n";
        assertEquals(2,command("pair",ps,"rs1\nrs2\n",tmp.resolve("inconsistent")));
    }
    @Test void missingAllCallsIsSkippedAndInformativeSelfComparisonIsOne() throws Exception {
        String v=row("1",12,"rs1","A","G","./.\t.\t./.");
        assertEquals(3,command("matrix",v,"rs1\n",tmp.resolve("allmissing")));
        String het=row("1",12,"rs1","A","G","0|1\t1|0\t./.");
        Path self=tmp.resolve("self");
        assertEquals(0,command("pair",het,"rs1\nrs1\n",self));
        assertTrue(Files.readAllLines(self.resolve("pair.tsv")).get(1).contains("\t4\t1.0\t1.0\t"));
    }
    @Test void decimalOutputMatchesPythonTiesAndPreservesPrecisionOfEachModule() {
        assertEquals("0.062",LdlinkTables.display(.0625,3));
        assertEquals("0.0625",LdlinkTables.display(.0625,4));
        assertEquals("1.0",LdlinkTables.display(1,3));
        assertEquals("NA",LdlinkTables.display(Double.NaN,3));
    }
}
