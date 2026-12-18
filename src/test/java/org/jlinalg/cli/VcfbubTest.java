/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;
import static org.junit.jupiter.api.Assertions.*;

class VcfbubTest {
    @TempDir Path tmp;

    private static final String META = "##fileformat=VCFv4.2\n"
            +"##INFO=<ID=LV,Number=1,Type=Integer,Description=\"Level, zero at the root\">\n"
            +"##INFO=<Number=1,Type=String,ID=PS,Description=\"Parent snarl\">\n";
    private static final String COLUMNS = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO";
    private static final String HEADER = META+COLUMNS+"\n";

    private static String site(String id, String ref, String alt, String info) {
        return "chr1\t7\t"+id+"\t"+ref+"\t"+alt+"\t.\tPASS\t"+info+"\n";
    }

    private String run(String stage, String body, long expected) throws IOException {
        Path in = Files.writeString(tmp.resolve("in.vcf"),HEADER+body);
        Path out = tmp.resolve(stage+".vcf");
        assertEquals(expected,Vcfbub.filter(in,out,stage,4,3));
        assertEquals(HEADER+body,Files.readString(in));
        return Files.readString(out);
    }

    @Test void referenceBoundaryAndOrderIndependentRescue() throws IOException {
        String at = site("a","AAAA","T,CCCCCC","LV=0");
        String child = site("b","A","C","LV=1;PS=r");
        String root = site("r","AAAAA","A","LV=0");
        String grandchild = site("c","G","C","LV=2;PS=b");
        String other = site("d","T","A","LV=1;PS=a");
        String nested = site("x","AAAAA","G","LV=1;PS=r");
        String rescued = site("y","TT","C","LV=2;PS=x");
        String body = at+child+grandchild+other+rescued+root+nested;
        assertEquals(HEADER+at+child+rescued,run("reference",body,3));
    }

    @Test void longestIncludesRefAndEveryAlt() throws IOException {
        String ref = site("r","ACGT","A","LV=0");
        String alt = site("a","A","A,T,ACGT","LV=0");
        String symbolic = site("s","A","<DEL>","LV=0");
        String shortSite = site("b","TAC","G,CCC","LV=0;SVLEN=999999");
        String child = site("c","A","T","LV=1;PS=a");
        assertEquals(HEADER+shortSite+child,run("alleles",ref+alt+symbolic+shortSite+child,2));
    }

    @Test void bothMeansTwoIndependentRunsWithoutReleveling() throws IOException {
        String r = site("r","AAAAA","A","LV=0");
        String c = site("child","G","T","LV=1;PS=r");
        String a = site("a","C","AAAA","LV=0");
        String d = site("d","G","C","LV=1;PS=a");
        String k = site("k","AA","T","LV=0");
        String body = c+d+a+r+k;
        assertEquals(HEADER+c+a+k,run("reference",body,3));
        assertEquals(HEADER+c+d+k,run("alleles",body,3));
        assertEquals(HEADER+k,run("both",body,1));
        Path seq = tmp.resolve("sequential.vcf");
        assertEquals(1,Vcfbub.filter(tmp.resolve("reference.vcf"),seq,"alleles",4,3));
        assertEquals(-1L,Files.mismatch(seq,tmp.resolve("both.vcf")));
    }

    @Test void secondStageOnlyPopsFirstStageSurvivors() throws IOException {
        String x = site("x","A","C","LV=2;PS=y");
        String y = site("y","A","TTTT","LV=2;PS=z");
        String z = site("z","GGGGG","A","LV=0");
        String alsoY = site("y","AAAAA","T","LV=1;PS=z");
        String alsoZ = site("y","T","A","LV=0");
        // Same ID can occur at different positions. It still keys the global popped set.
        assertEquals(HEADER+alsoZ,run("both",x+y+z+alsoY+alsoZ,1));
    }

    @Test void reuseIdAcrossChromosomesAndUseFirstCommaValues() throws IOException {
        String first = site("root,extra","AAAAA","T","LV=0");
        String second = site("x","A","G","PS=root,unused;LV=1,0").replace("chr1","chr2");
        String unselected = site("y","A","G","LV=1;PS=extra");
        String unsplit = site("root;other","G","A","LV=1;PS=root");
        String samePopped = site("root","G","A","LV=1;PS=root");
        assertEquals(HEADER+second+unsplit,run("reference",second+unselected+unsplit+first+samePopped,2));
    }

    @Test void gzippedInputHeaderAndGenotypes() throws IOException {
        String header = META+COLUMNS+"\tFORMAT\tone\ttwo\n";
        String row = "chr1\t0007\t>a>b\tA\tC,G\t40\tPASS\tLV=0;FLAG\tGT:DP\t1|0:3\t./.:.\n";
        Path in = tmp.resolve("sites.vcf.gz"), out = tmp.resolve("out.vcf");
        try (var gzip = new GZIPOutputStream(Files.newOutputStream(in))) {
            gzip.write((header+row).getBytes(StandardCharsets.UTF_8));
        }
        assertEquals(1,Vcfbub.filter(in,out,"both"));
        assertEquals(header+row.replace("0007","7").replace("\t40\t","\t40.0\t"),Files.readString(out));
    }

    @Test void productionAlleleBoundary() throws IOException {
        String at = site("a","C","A".repeat(100_000),"LV=0");
        String above = site("b","G","T".repeat(100_001),"LV=0");
        Path in = Files.writeString(tmp.resolve("in.vcf"),HEADER+at+above);
        Path out = tmp.resolve("out.vcf");
        assertEquals(1,Vcfbub.filter(in,out,"both"));
        assertEquals(HEADER+at,Files.readString(out));
    }

    @Test void populationUsesTheExactReferenceBoundary() throws IOException {
        String at = site("a","A".repeat(100_000),"C","LV=0");
        String above = site("b","G".repeat(100_001),"T","LV=0");
        Path in = Files.writeString(tmp.resolve("in.vcf"),HEADER+at+above);
        Path out = tmp.resolve("population.vcf");
        assertEquals(1,Vcfbub.filter(in,out,"population"));
        assertEquals(HEADER+at,Files.readString(out));
        assertEquals(2,Vcfbub.filter(in,tmp.resolve("benchmark.vcf"),"reference"));
    }

    @Test void populationRescuesChildrenOnlyForOversizedParents() throws IOException {
        String hidden = site("h","C","G","LV=1;PS=a");
        String rescued = site("r","T","G","LV=1;PS=b");
        String at = site("a","A".repeat(100_000),"C","LV=0");
        String above = site("b","G".repeat(100_001),"T","LV=0");
        Path in = Files.writeString(tmp.resolve("in.vcf"),HEADER+hidden+rescued+at+above);
        Path out = tmp.resolve("population.vcf");
        assertEquals(2,Vcfbub.filter(in,out,"population"));
        assertEquals(HEADER+rescued+at,Files.readString(out));
    }

    @Test void populationIgnoresLongAlternateAlleles() throws IOException {
        String parent = site("p","C","T,"+"A".repeat(100_001),"LV=0");
        String child = site("c","A","G","LV=1;PS=p");
        Path in = Files.writeString(tmp.resolve("in.vcf"),HEADER+parent+child);
        Path pop = tmp.resolve("population.vcf"), alleles = tmp.resolve("alleles.vcf");
        assertEquals(1,Vcfbub.filter(in,pop,"population"));
        assertEquals(HEADER+parent,Files.readString(pop));
        assertEquals(1,Vcfbub.filter(in,alleles,"alleles"));
        assertEquals(HEADER+child,Files.readString(alleles));
    }

    @Test void emptyAndAllDroppedStillHaveHeaders() throws IOException {
        assertEquals(HEADER,run("reference","",0));
        assertEquals(HEADER,run("both",site("s","T","G","LV=3"),0));
    }

    @Test void missingOrMisleadingHeader() throws IOException {
        String fake = META.replace("ID=LV","ID=ZZ").replace("Level, zero","Level,ID=LV, zero");
        for (String meta : new String[]{fake,META.replace("ID=PS","ID=XX"),META+META}) {
            Path in = Files.writeString(tmp.resolve("in.vcf"),meta+COLUMNS+"\n");
            Path out = tmp.resolve("out.vcf");
            assertThrows(IOException.class,()->Vcfbub.filter(in,out,"reference"));
            assertFalse(Files.exists(out));
        }
    }

    @ParameterizedTest @ValueSource(strings={"PS=p","LV=.","LV","LV=-","LV=2147483648",
            "LV=1;LV=0","LV=1;PS","LV=1;PS=","LV=0;PS=a;PS=b"})
    void malformedNestingNeverPublishes(String info) throws IOException {
        Path in = Files.writeString(tmp.resolve("bad.vcf"),HEADER+site("good","A","T","LV=0")+site("bad","C","G",info));
        Path out = tmp.resolve("out.vcf");
        assertThrows(IOException.class,()->Vcfbub.filter(in,out,"both"));
        assertFalse(Files.exists(out));
    }

    @Test void badSiteAndCollisions() throws IOException {
        String body = site("r","A","G","LV=0");
        Path out = tmp.resolve("out.vcf");
        for (String bad : new String[]{body.replace("\tr\t","\t.\t"),body.replace("\t7\t","\tx\t"),
                body.replace("\t.\t","\tNaN\t"),body.replace("PASS\t",""),body.replace("\tG\t","\tG,\t")}) {
            Path in = Files.writeString(tmp.resolve("in.vcf"),HEADER+bad);
            assertThrows(IOException.class,()->Vcfbub.filter(in,out,"both"));
            assertFalse(Files.exists(out));
        }
        Path in = Files.writeString(tmp.resolve("in.vcf"),HEADER+body);
        assertThrows(IOException.class,()->Vcfbub.filter(in,out,"other"));
        Files.writeString(out,"keep");
        assertThrows(IOException.class,()->Vcfbub.filter(in,out,"reference"));
        assertThrows(IOException.class,()->Vcfbub.filter(in,in,"reference"));
        assertEquals("keep",Files.readString(out));
        assertEquals(HEADER+body,Files.readString(in));
    }
}
