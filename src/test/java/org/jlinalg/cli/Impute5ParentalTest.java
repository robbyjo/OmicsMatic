/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class Impute5ParentalTest {
    @TempDir Path temp;
    private static final String HEADER = """
            ##fileformat=VCFv4.2
            ##contig=<ID=20,length=1000000>
            ##FORMAT=<ID=GT,Number=1,Type=String,Description="Phased calls">
            ##FORMAT=<ID=AP,Number=2,Type=Float,Description="Ordered probabilities">
            #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB
            """;
    private static String row(int pos, String info, String a, String b) {
        return "20\t"+pos+"\tv"+pos+"\tA\tC\t.\tPASS\t"+info+"\tGT:AP\t"+a+"\t"+b+"\n";
    }

    private int encode(String sites, String assignments, String filter) throws Exception {
        Path vcf = temp.resolve("in.vcf"), prob = temp.resolve("probs.tsv");
        Files.writeString(vcf, HEADER + sites);
        Files.writeString(prob, assignments);
        var log = new PrintStream(new ByteArrayOutputStream());
        return Impute5Parental.run(new String[]{"--vcf",vcf.toString(),"--assignments",prob.toString(),
                "--filter",filter,"--out",temp.resolve(filter).toString()},log,log);
    }

    private List<String> variants(String dir, String name) throws Exception {
        try (var reader = FollowupSupport.textReader(temp.resolve(dir).resolve(name+".vcf.gz"))) {
            return reader.lines().filter(s -> !s.startsWith("#")).toList();
        }
    }

    @Test void weightedDosageDifferentialOrientationAndMissingAssignment() throws Exception {
        String sites = row(1,"INFO=0.9;MAF=0.2","1|0:0.75,0.25","1|1:0.25,0.75")
                + row(2,"INFO=0.99;MAF=0.1","0|1:0.25,0.75","0|1:0.75,0.25");
        assertEquals(0,encode(sites,"sample\tassignment_probability\nA\t1\n","paper"));
        assertTrue(variants("paper","maternal").get(0).endsWith("\t1|0:0.75:0.25,0.75,0\t0|0:0.5:0.5,0.5,0"));
        assertTrue(variants("paper","paternal").get(0).contains("\t0|0:0.25:0.75,0.25,0"));
        var differential = variants("paper","differential");
        assertTrue(differential.get(0).endsWith("\t0|0:0.25:0.75,0.25,0\t./.:.:0,0,0"));
        assertTrue(differential.get(differential.size() - 1).endsWith("\t1|1:0.75:0.25,0.75,0\t1|1:0.5:0.5,0.5,0"));
        assertTrue(Files.readString(temp.resolve("paper/WARNINGS.md")).contains("0.5"));
    }

    @Test void paperAndTutorialThresholdsAndFrequencySources() throws Exception {
        String sites = row(1,"INFO=0.8;AF=0.25;AC=1;AN=100","1|0:1,0","0|0:0,0")
                + row(2,"INFO=0.9;AF=0.99;AC=20;AN=100","1|0:1,0","0|0:0,0")
                + row(3,"INFO=0.9;AC=0;AN=100","1|0:1,0","0|0:0,0")
                + row(4,"INFO=0.99","1|0:1,0","0|0:0,0");
        String a="target x y z p\nB 0 0 0 1\nA 0 0 0 1\n";
        assertEquals(0,encode(sites,a,"paper"));
        assertEquals(1,variants("paper","maternal").size());
        assertTrue(variants("paper","maternal").get(0).startsWith("20\t4\t"));
        assertEquals(0,encode(sites,a,"tutorial"));
        assertEquals(3,variants("tutorial","maternal").size());
    }

    @Test void tutorialUsesVcfFloatPrecisionAndKeepsMissingInfoWithAWarn() throws Exception {
        String sites = row(1,"INFO=0.79999999;AC=2;AN=100","1|0:1,0","0|0:0,0")
                + row(2,"AC=2;AN=100","1|0:1,0","0|0:0,0")
                + row(3,"INFO=0.79999995;AC=2;AN=100","1|0:1,0","0|0:0,0");
        assertEquals(0,encode(sites,"sample assignment_probability\nA 1\nB 1\n","tutorial"));
        var kept = variants("tutorial","maternal");
        assertEquals(2,kept.size());
        assertTrue(kept.get(0).startsWith("20\t1\t"));
        assertTrue(kept.get(kept.size() - 1).startsWith("20\t2\t"));
        assertTrue(Files.readString(temp.resolve("tutorial/WARNINGS.md")).contains("missing INFO"));
    }

    @Test void zeroSumHeterozygoteDiscardsEarlierRows() throws Exception {
        String sites=row(1,".","0|1:0,1","0|0:1,0") + row(2,".","1|0:0,0","1|1:1,1");
        assertEquals(2,encode(sites,"sample assignment_probability\nA 1\nB 0\n","prefiltered"));
        assertFalse(Files.exists(temp.resolve("prefiltered/differential.vcf.gz")));
        assertTrue(Files.readString(temp.resolve("prefiltered/WARNINGS.md")).contains("zero total AP"));
    }

    @Test void duplicateAssignmentFails() throws Exception {
        assertEquals(2,encode(row(1,".","1|0:1,0","0|1:0,1"),"sample assignment_probability\nA 1\nA 0\n","prefiltered"));
        assertFalse(Files.exists(temp.resolve("prefiltered/maternal.vcf.gz")));
    }

    @Test void rejectUnphasedOrMissingApRatherThanImplyingDifferentialEffect() throws Exception {
        assertEquals(2,encode(row(1,".","1/0:1,0","0|1:0,1"),"sample assignment_probability\n","prefiltered"));
        assertTrue(Files.readString(temp.resolve("prefiltered/WARNINGS.md")).contains("phased"));
        assertEquals(2,encode(row(1,"INFO=0.9;MAF=0.2","1|0:.","0|1:0,1"),"sample assignment_probability\n","paper"));
        assertFalse(Files.exists(temp.resolve("paper/maternal.vcf.gz")));
    }
}
