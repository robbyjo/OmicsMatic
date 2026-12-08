/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import static org.junit.jupiter.api.Assertions.*;

class ExpansionHunterOriginalTest {
    @TempDir Path tmp;

    @Test void catalogAcceptsCompoundVariantsAndPreservesCoordinates() throws Exception {
        Path p=tmp.resolve("catalog.json");
        String locus="{\"LocusId\":\"HTT\",\"LocusStructure\":\"(CAG)*CAACAG(CCG)*\",\"ReferenceRegion\":[\"4:12-18\",\"4:24-30\"],\"VariantType\":[\"Repeat\",\"Repeat\"]}";
        Files.writeString(p,"["+locus+"]");
        assertEquals(Set.of("HTT"),ExpansionHunterOriginal.catalog(p));
        Files.writeString(p,"["+locus+","+locus+"]");
        assertThrows(IOException.class,()->ExpansionHunterOriginal.catalog(p));
    }
    @Test void summaryRetainsSourceGenotypesIncompleteEvidenceAndMixedVariants() throws Exception {
        Path dir=Files.createDirectory(tmp.resolve("original"));
        var json="""
            {"SampleParameters":{"SampleId":"one"},"LocusResults":{"A":{"LocusId":"A","AlleleCount":2,"Coverage":7.2,
              "Variants":{"R":{"VariantId":"R","VariantType":"Repeat","ReferenceRegion":"1:12-18","Genotype":"4|7","GenotypeConfidenceInterval":"4-4|7-7"},
              "S":{"VariantId":"S","VariantType":"SmallVariant","ReferenceRegion":"1:19-20"}}}}}
            """;
        Files.writeString(dir.resolve("genotypes.json"),json);
        Files.writeString(dir.resolve("genotypes.vcf"),"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tone\n"+
                "1\t12\t.\tA\t<STR4>,<STR7>\t.\tPASS\tVARID=R\tGT:REPCN\t1|2:4|7\n"+
                "1\t20\t.\tG\tA\t.\tLowDepth\tVARID=S\tGT\t.\n");
        var warnings=new ArrayList<String>();ExpansionHunterOriginal.summarize(dir,tmp,Set.of("A"),warnings);
        assertTrue(Files.readString(tmp.resolve("summary.tsv")).contains("4|7\t4-4|7-7\tPASS"));
        assertTrue(warnings.get(0).contains("1 uncalled genotypes, 1 filtered VCF records"));
        Files.writeString(dir.resolve("genotypes.json"),json.replace("\"S\":","\"wrong\":"));
        assertThrows(IOException.class,()->ExpansionHunterOriginal.summarize(dir,tmp,Set.of("A"),new ArrayList<>()));
    }
    @Test void v5SeekingRequiresAppendedIndexSuffix() throws Exception {
        Path bam=tmp.resolve("sample.bam");
        Files.createFile(tmp.resolve("sample.bai"));
        var ex=assertThrows(VariantScoreAnalysis.Unavailable.class,()->ExpansionHunterOriginal.requireSeekingIndex(bam));
        assertTrue(ex.getMessage().contains("sample.bam.bai"));
        Files.createFile(tmp.resolve("sample.bam.bai"));
        ExpansionHunterOriginal.requireSeekingIndex(bam);
    }
    @Test void missingCallerProducesActionableSkip() throws Exception {
        Path out=tmp.resolve("skip");var err=new ByteArrayOutputStream();
        int code=ExpansionHunterOriginal.run("original-genotype",new String[]{"--executable",tmp.resolve("absent").toString(),"--out",out.toString()},System.out,new PrintStream(err));
        assertEquals(3,code);assertTrue(err.toString().contains("--executable"));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("SKIP3."));
        assertFalse(Files.exists(out.resolve("original")));
    }
    @Test void historicalLoggerReportsReadLossWithoutPrintingReadNamesInSummary() throws Exception {
        Path log=tmp.resolve("caller.log");
        Files.writeString(log,"TIME,[Could not recover the mate of unique_read_name]\nTIME,[Skipping unrelated because it is unpaired]\n"+
                "TIME,[Cannot summarize alignment clipped from left for STR on node 1]\n[W::hts] HTS warning\nTIME,[Analyzing a locus]\n");
        var warnings=new ArrayList<String>();ExpansionHunterOriginal.callerWarnings(log,warnings);
        assertEquals(1,warnings.size());assertTrue(warnings.get(0).contains("1 missing-mate, 1 unpaired-read, 1 unsummarized STR alignment and 1 HTSlib"));
        assertFalse(warnings.get(0).contains("unique_read_name"));
    }
}
