/* Copyright (C) 2026 JLinAlg contributors
 * SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class VepMasksTest {
    @TempDir Path temp;

    private static Map<String,String> row(String csq, String lof, String revel, String cadd, String ds) {
        return new HashMap<>(Map.of("Consequence",csq,"LoF",lof,"REVEL",revel,"CADD_PHRED",cadd,
                "DS_AG","0","DS_AL","0","DS_DG","0","DS_DL",ds));
    }

    @Test void sixTermsDoNotNeedPluginFields() throws Exception {
        for (String term : List.of("frameshift_variant","stop_gained","stop_lost","start_lost",
                "splice_acceptor_variant","splice_donor_variant"))
            assertEquals("PLOF",VepMasks.classify("six-term",Map.of("Consequence","splice_region_variant&"+term)).category());
        for (String term : List.of("missense_variant","splice_region_variant","transcript_ablation"))
            assertEquals("OUTSIDE",VepMasks.classify("six-term",Map.of("Consequence",term)).category());
        assertThrows(IllegalArgumentException.class, () -> VepMasks.classify("six-term",Map.of("Consequence","stop_gained&bad")));
    }

    @Test void spliceThresholdsAndHierarchyAreStudySpecific() throws Exception {
        for (String delta : List.of("DS_AG","DS_AL","DS_DG","DS_DL")) {
            var f = row("synonymous_variant","","","10","0");
            f.put(delta,"0.1999999999999999999");
            assertEquals("SYNONYMOUS",VepMasks.classify("p194",f).category());
            assertEquals("SYNONYMOUS",VepMasks.classify("p210",f).category());
            f.put(delta,"0.2");
            assertEquals("DAMAGING",VepMasks.classify("p194",f).category());
            assertEquals("OUTSIDE",VepMasks.classify("p210",f).category());
            f.put(delta,"0.5");
            assertEquals("DAMAGING",VepMasks.classify("p210",f).category());
        }
        var f = row("stop_gained","HC","1","50","1");
        assertEquals("PLOF",VepMasks.classify("p210",f).category());
        f.put("LoF","LC");
        assertEquals("LOFTEE_LC",VepMasks.classify("p210",f).evidence());
        f.put("LoF","");
        assertEquals("UNRESOLVED",VepMasks.classify("p210",f).category());
    }

    @Test void missenseCutoffsAndMissingScores() throws Exception {
        for (String term : List.of("missense_variant&splice_region_variant","start_lost","stop_lost",
                "inframe_insertion","inframe_deletion")) {
            var f = row(term,"","0.772999999999999999","28.09999999999999999","0.1");
            assertEquals("OTHER_MISSENSE",VepMasks.classify("p210",f).category());
            f.put("REVEL","0.773");
            assertEquals("REVEL",VepMasks.classify("p210",f).evidence());
            f.put("REVEL",".");
            assertEquals(term.startsWith("missense_variant")?"UNRESOLVED":"OTHER_MISSENSE",
                    VepMasks.classify("p210",f).category());
            f.put("CADD_PHRED","28.1");
            assertEquals("CADD_PHRED",VepMasks.classify("p194",f).evidence());
        }
        var f = row("synonymous_variant","","","","0.1");
        f.put("DS_AG","NA");
        assertEquals("UNRESOLVED",VepMasks.classify("p210",f).category());
        f.put("DS_AL","0.9");
        assertEquals("DAMAGING",VepMasks.classify("p210",f).category());
        for (String bad : List.of("1.1","-0.01","NaN","Infinity","0.1&0.2","1e")) {
            f.put("DS_AG",bad);
            assertThrows(IOException.class, () -> VepMasks.classify("p210",f));
        }
    }

    @Test void geneMapAndScoresStayOnTheSameTranscriptAndAllele() throws Exception {
        var vcf = temp.resolve("a.vcf");
        var map = temp.resolve("targets.tsv");
        Files.writeString(map,"gene\ttranscript\tpriority\nG\tA\tGENCODE_CANONICAL\nG\tB\tMANE_SELECT\n");
        String header = "##fileformat=VCFv4.2\n##INFO=<ID=CSQ,Number=.,Type=String,Description=\"Format: Allele|Consequence|Gene|Feature_type|Feature|BIOTYPE|ALLELE_NUM|LoF|REVEL|CADD_PHRED|DS_AG|DS_AL|DS_DG|DS_DL\">\n"
                + "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n";
        String line = "1\t10\t.\tA\tT,G\t.\tPASS\tCSQ=T|stop_gained|G|Transcript|A|protein_coding|1|HC|||0|0|0|0,"
                + "T|missense_variant|G|Transcript|B|protein_coding|1||0.2|13|0|0.2|0|0,"
                + "G|synonymous_variant|G|Transcript|B|protein_coding|2|||10|0|0|0|0\n";
        Files.writeString(vcf,header+line);
        for (String profile : List.of("p194","p210","bad-score")) {
            Path out = temp.resolve(profile);
            boolean fail = profile.equals("bad-score");
            if (fail) Files.writeString(vcf,header+line+line.replace("0.2|13","0.2|NaN"));
            int exit = VepToolsCli.run(new String[]{"--select","mane-canonical","--input",vcf.toString(),
                    "--transcripts",map.toString(),"--mask",fail?"p210":profile,"--out",out.toString()},System.out,System.err);
            assertEquals(fail?2:0,exit);
            if (fail) {
                assertFalse(Files.exists(out.resolve("selected.tsv")));
                assertFalse(Files.exists(out.resolve("audit.tsv")));
                assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("CADD_PHRED"));
            } else {
                List<String> lines = Files.readAllLines(out.resolve("selected.tsv"));
                assertEquals(3,lines.size());
                assertTrue(lines.get(1).contains(profile.equals("p194")?"\tDAMAGING\t":"\tOTHER_MISSENSE\t"));
                assertTrue(lines.get(2).contains("\tSYNONYMOUS\t"));
            }
        }
    }

    @Test void scoreScopeDependsOnTheStudy() throws Exception {
        var f = row("protein_altering_variant","","","30","0.0");
        assertEquals("DAMAGING",VepMasks.classify("p210",f).category());
        assertEquals("OUTSIDE",VepMasks.classify("p194",f).category());
        f.put("CADD_PHRED","");
        assertEquals("UNRESOLVED",VepMasks.classify("p210",f).category());
        f.put("REVEL","0.773");
        assertEquals("DAMAGING",VepMasks.classify("p210",f).category());
        assertEquals("OUTSIDE",VepMasks.classify("p194",f).category());
        f = row("inframe_deletion","","","10","0.1");
        assertEquals("OTHER_MISSENSE",VepMasks.classify("p194",f).category());
    }
}
