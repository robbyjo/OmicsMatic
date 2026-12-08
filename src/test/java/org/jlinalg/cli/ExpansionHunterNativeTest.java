/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class ExpansionHunterNativeTest {
    @TempDir Path dir;
    private int run(String... args) {
        return ExpansionHunterCli.run(args,System.out,System.err);
    }
    private static final String JSON="""
            {"LocusResults":{"loc":{"LocusId":"loc","AlleleCount":2,"Coverage":33,"ReadLength":150,
              "Variants":{"var":{"VariantId":"var","VariantType":"Repeat","RepeatUnit":"AC","ReferenceRegion":"X:2-8",
              "Genotype":"2/3","GenotypeConfidenceInterval":"1-2/3-3","CountsOfSpanningReads":"(2, 4)",
              "CountsOfFlankingReads":"(0, 2), (3, 5)","CountsOfInrepeatReads":"(1, 2)"}}}},
              "SampleParameters":{"SampleId":"test"}}
            """;
    @Test void jsonUsesReferenceFirstAndExactSupportTypeWithCumulativeReadCounts() throws Exception {
        Path p=dir.resolve("x.json");Path o=dir.resolve("out");Files.writeString(p,JSON);
        assertEquals(0,run("review-genotypes","--json",p.toString(),"--out",o.toString()));
        assertEquals("test\tloc\tvar\tX\t2\t8\tAC\t3\t2\t0/1\t3/2\t3-3/1-2\tFLANKING/SPANNING\t0/4\t7/2\t2/2\t33\t.\tCALLED",
                     Files.readAllLines(o.resolve("repeats.tsv")).get(1));
        assertEquals(5,Files.readAllLines(o.resolve("histograms.tsv")).size());
    }
    @Test void noCallUsesReleaseMissingAlleleEncodingAndRetainsObservedEvidence() throws Exception {
        Path p=dir.resolve("x.json");Path o=dir.resolve("out");
        Files.writeString(p,JSON.replace("\"Genotype\":\"2/3\",\"GenotypeConfidenceInterval\":\"1-2/3-3\",",""));
        assertEquals(0,run("review-genotypes","--json",p.toString(),"--out",o.toString()));
        assertTrue(Files.readString(o.resolve("repeats.tsv")).contains("./.\t./.\t./.\t./.\t./.\t./.\t.\t33\t.\tNO_CALL"));
        assertTrue(Files.exists(o.resolve("WARNINGS.md")));
    }
    @Test void vcfReadsFormatByNameAndPreservesPartialAllelesAndFilter() throws Exception {
        Path p=dir.resolve("x.vcf");Path o=dir.resolve("out");
        Files.writeString(p,"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n"+
            "X\t2\t.\tT\t<STR2>\t.\tLowDepth\tVARID=R;END=8;REF=3;RU=AC\tGT:ADIR:REPCI:REPCN:SO:ADSP:ADFL:LC\t0/.:1/.:3-3/.:3/.:FLANKING/.:0/.:6/.:7.9\n"+
            "X\t18\t.\tA\tG\t.\tPASS\tVARID=V\tAD:LC:GT\t3,20:33:1/1\n");
        assertEquals(0,run("review-genotypes","--vcf",p.toString(),"--out",o.toString()));
        assertTrue(Files.readString(o.resolve("repeats.tsv")).contains("7.9\tLowDepth\tPARTIAL"));
        assertTrue(Files.readString(o.resolve("small-variants.tsv")).contains("CALLED\t18\tA\tG"));
    }
    @Test void duplicateShardAndMalformedHistogramPublishOnlyFailure() throws Exception {
        Path p=dir.resolve("x.json");Files.writeString(p,JSON);
        Path list=dir.resolve("list");Files.writeString(list,"x.json\nx.json\n");
        Path o=dir.resolve("out");
        assertEquals(2,run("review-genotypes","--json-list",list.toString(),"--out",o.toString()));
        assertFalse(Files.exists(o.resolve("repeats.tsv")));
        Files.writeString(p,JSON.replace("(2, 4)","(2, 4),"));
        assertEquals(2,run("review-genotypes","--json",p.toString(),"--out",dir.resolve("bad").toString()));
    }
    @Test void smallCallsRespectCoverageBreakpointFilterAndPublishedExample() {
        var x=ExpansionHunterSmall.call(2,99.6486486486486,150,47,39,.02,10000,10,5,4,20,false);
        assertEquals("0/1",x.gt());assertEquals("LowDepth",x.filter());assertEquals("Present",x.altStatus());
        assertEquals(54.2604,x.refLlr(),.00005);assertEquals(40.2624,x.altLlr(),.00005);
        var empty=ExpansionHunterSmall.call(1,4,150,1,0,.02,10000,10,5,null,null,false);
        assertEquals(".",empty.gt());assertEquals("Uncertain",empty.refStatus());
        var smn=ExpansionHunterSmall.call(1,25,150,0,22,.02,10000,10,5,null,null,true);
        assertEquals("1",smn.gt());assertEquals("PASS",smn.filter());
    }
    @Test void presenceThresholdUsesStrictComparisonsAndRequiresPositiveHaplotypeDepth() {
        var result=ExpansionHunterSmall.call(2,20,150,0,0,.02,0,10,5,5,5,false);
        assertEquals("Absent",result.refStatus());
        assertThrows(IllegalArgumentException.class,() ->
            ExpansionHunterSmall.call(2,0,150,0,0,.02,10000,0,5,5,5,false));
    }
    @Test void classSpectrumWeightsCopiesAndCarriersSeparately() throws Exception {
        Path p=dir.resolve("a.tsv");Path o=dir.resolve("out");
        Files.writeString(p,"variation\tcount\treported_percent\tlength\tggt\tgac\tagt\tcgc\nA\t2\t66.67\t21\t2\t0\t1\t0\nB\t1\t33.33\t20\t0\t0\t1\t0\n");
        assertEquals(0,run("repeat-spectrum","--input",p.toString(),"--out",o.toString()));
        assertTrue(Files.readString(o.resolve("motifs.tsv")).toLowerCase().contains("ggt\t2\t4\t66.66"));
        assertTrue(Files.readString(o.resolve("summary.tsv")).contains("2\t3\t20\t21"));
        Files.writeString(p,Files.readString(p).replace("66.67","NaN"));
        assertEquals(2,run("repeat-spectrum","--input",p.toString(),"--out",dir.resolve("nan").toString()));
    }
}
