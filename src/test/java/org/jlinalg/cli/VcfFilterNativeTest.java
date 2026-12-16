/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;
import static org.junit.jupiter.api.Assertions.*;

class VcfFilterNativeTest {
    @TempDir Path tmp;
    static final String HEADER = "##fileformat=VCFv4.2\n"
            +"##INFO=<ID=AC,Number=A,Type=Integer,Description=\"Allele copies, by ALT\">\n"
            +"##INFO=<ID=AN,Number=1,Type=Integer,Description=\"Total\">\n"
            +"##INFO=<ID=AO,Number=A,Type=Integer,Description=\"Reads\">\n"
            +"##INFO=<ID=RO,Number=1,Type=Integer,Description=\"Reads\">\n"
            +"##INFO=<ID=TYPE,Number=A,Type=String,Description=\"Class\">\n"
            +"##INFO=<ID=LETTER,Number=1,Type=Character,Description=\"Character\">\n"
            +"##INFO=<ID=F,Number=0,Type=Flag,Description=\"Flag\">\n"
            +"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tindividual\n";
    final PrintStream sink=new PrintStream(new ByteArrayOutputStream());
    Path input(String rows) throws Exception { return Files.writeString(tmp.resolve("in.vcf"),HEADER+rows); }
    String row(int pos,String alt,String q,String info) {
        return "1\t"+pos+"\t.\tA\t"+alt+"\t"+q+"\tPASS\t"+info+"\tGT:DP\t./.:11\n";
    }
    int one(String id,Path input,String expr,String... more) {
        var args=new java.util.ArrayList<>(List.of("filter","--input",input.toString(),"--expression",expr,"--out",tmp.resolve(id).toString()));
        args.addAll(List.of(more));
        return VcfFilterNative.run(args.toArray(String[]::new),sink,sink);
    }
    List<String> passed(String id) throws Exception {
        return Files.readAllLines(tmp.resolve(id+"/filtered.vcf")).stream().filter(l->!l.startsWith("#"))
                .map(l->l.split("\t")[1]).toList();
    }

    @Test void releasedRepeatedPredicatesCountCalledAllelesAndPreserveSampleText() throws Exception {
        String keep=row(2,"T","20.01","AN=4;AC=2;TYPE=snp;RO=0;AO=0");
        Path v=input(row(1,"T","20","AC=2;AN=4;TYPE=snp")+keep
                +row(3,"T","60","AC=2;AN=3;TYPE=snp")+row(4,"T","60","AC=1;AN=4;TYPE=snp")
                +row(5,"T","60","AC=2;AN=4;RO=8;AO=8")+row(6,"T,G","60","AC=2,2;AN=6;TYPE=snp,snp"));
        Path f=Files.writeString(tmp.resolve("exprs"),"QUAL > 20\nTYPE = snp\nAC > 1\nAN > AC + 1\n");
        assertEquals(0,VcfFilterNative.run(new String[]{"filter","--input",v.toString(),"--filters",f.toString(),
                "--prefilter","biallelic-snps","--out",tmp.resolve("r").toString()},sink,sink));
        assertEquals(HEADER+keep,Files.readString(tmp.resolve("r/filtered.vcf")));
        assertTrue(Files.readString(tmp.resolve("r/summary.tsv")).contains("6\t1\t4\t1"));
    }

    @Test void methodsReadFractionEndpointsAndZeroDenominator() throws Exception {
        Path v=input(row(1,"T","40","RO=9;AO=3")+row(2,"T","40","RO=3;AO=9")+row(3,"T","40","RO=4;AO=4")
                +row(4,"T","40","RO=2;AO=6")+row(5,"T",".","RO=0;AO=0"));
        String shared="QUAL > 20 & RO > 2 & AO > 2 & ";
        String freq="AO / ( RO + AO )";
        assertEquals(0,one("open",v,shared+freq+" > 0.25 & "+freq+" < 0.75"));
        assertEquals(List.of("3"),passed("open"));
        assertEquals(0,one("closed",v,shared+"! ( "+freq+" < 0.25 ) & ! ( "+freq+" > 0.75 )"));
        assertEquals(List.of("1","2","3"),passed("closed"));
    }

    @Test void siteModeRequiresEveryAltAndAlleleModeReportsPartialRewrite() throws Exception {
        Path v=input(row(1,"T,G","40","AC=2,5")+row(2,"T,G","40","AC=4,6")+row(3,"T,G","40","AC=0,1"));
        assertEquals(0,one("site",v,"AC > 2","--site","true"));
        assertEquals(List.of("2"),passed("site"));
        assertEquals(2,one("partial",v,"AC > 2"));
        assertFalse(Files.exists(tmp.resolve("partial/filtered.vcf")));
    }

    @Test void absentNumericZeroAbsentFlagFalseAndLiteralSnpPrefilter() throws Exception {
        Path v=input(row(1,"*",".","F")+row(2,".","0","AC=.")+row(3,"N","5","AC=2")+row(4,"TT","8","AC=0"));
        assertEquals(0,one("dot",v,"( AC = 0 | F ) & QUAL = 0","--prefilter","biallelic-snps"));
        assertEquals(List.of("1","2"),passed("dot"));
        assertEquals(0,one("flag",v,"! F & FILTER = PASS"));
        assertEquals(List.of("2","3","4"),passed("flag"));
    }

    @Test void diagnosticAndEvaluationOrdering() throws Exception {
        Path v=input(row(1,"T,G","10","AC=1;TYPE=snp,snp"));
        assertEquals(0,one("allfail",v,"QUAL > 20","--site","true"));
        assertTrue(passed("allfail").isEmpty());
        assertEquals(2,one("short",v,"AC > 0","--site","true"));
        assertEquals(2,one("no_spaces",v,"QUAL>20"));
        assertEquals(2,one("operator",v,"QUAL >= 20"));
        assertEquals(2,one("unknown",v,"UNKNOWN > 0"));
        assertEquals(2,one("character",v,"LETTER = Z"));
        assertEquals(3,one("missing",tmp.resolve("missing.vcf"),"QUAL > 0"));
    }
}
