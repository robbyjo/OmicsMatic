/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

final class SpeaqeasyCliTest {
    @TempDir Path dir;
    private static final String HEADER="##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t";
    private static final String MAP="assay\tsample\tdonor\nDNA\td\tfirst\nRNA\tr\tsecond\n";

    private String panel(boolean dna, String alleles) {
        var builder=new StringBuilder(HEADER).append(dna?"d\n":"r\n");
        for (int i=0;i<alleles.length();i++) {
            String gt=switch(alleles.charAt(i)) {
                case '0' -> dna?"0|0":"0/0";
                case '1' -> dna?"1|0":"0/1";
                case '2' -> dna?"1|1":"1/1";
                case '.' -> dna?".|.":"./.";
                case 'x' -> dna?"0|2":"0/2";
                case 'z' -> "1/0";
                default -> "invalid";
            };
            builder.append("1\t").append(i+1).append("\tm").append(i+1).append("\tA\t")
                .append(alleles.charAt(i)=='x'?"G,C":"G").append("\t.\t.\t.\tGT:DP\t").append(gt).append(":20\n");
        }
        return builder.toString();
    }

    private Path run(int expected, String dna, String rna, String mapping, String... extra) throws Exception {
        Path dest=dir.resolve("out");
        Path dp=dir.resolve("dna.vcf"), rp=dir.resolve("rna.vcf.gz"), mp=dir.resolve("samples.tsv");
        if (dna!=null) Files.writeString(dp,dna);
        try (var zip=new GZIPOutputStream(Files.newOutputStream(rp))) {
            zip.write(rna.getBytes(java.nio.charset.StandardCharsets.UTF_8));
        }
        Files.writeString(mp,mapping);
        var argv=new ArrayList<>(List.of("concordance","--dna",dp.toString(),"--rna",rp.toString(),
                "--samples",mp.toString(),"--out",dest.toString()));
        argv.addAll(List.of(extra));
        try (var p=new PrintStream(new ByteArrayOutputStream())) {
            assertEquals(expected,SpeaqeasyCli.run(argv.toArray(String[]::new),p,p));
        }
        if (expected!=0) {
            assertTrue(Files.readString(dest.resolve("WARNINGS.md")).contains(expected==3?"SKIP3":"FAIL2"));
            assertFalse(Files.exists(dest.resolve("flags.tsv")));
            assertFalse(Files.exists(dest.resolve("correlations.tsv")));
        }
        return dest;
    }

    @Test void pairwise() throws Exception {
        var dest=run(0,panel(true,"01.2x2"),panel(false,"0122xz"),MAP);
        try (var records=AnalysisFileSupport.open(dest.resolve("flags.tsv"),"decision")) {
            var r=records.getRecords();
            assertEquals(1,r.size());
            assertEquals("DNA_RNA",r.get(0).get("matrix"));
            assertEquals("unexpected_match",r.get(0).get("decision"));
            assertEquals("3",r.get(0).get("paired"));
            assertEquals("1.0",r.get(0).get("signif3"));
        }
        assertTrue(Files.readString(dest.resolve("WARNINGS.md")).contains("2 unsupported"));
    }

    @Test void lowWithinDonor() throws Exception {
        var dest=run(0,panel(true,"012"),panel(false,"210"),MAP.replace("second","first"));
        assertTrue(Files.readString(dest.resolve("flags.tsv")).contains("failed_match"));
    }

    @Test void roundedBoundary() throws Exception {
        String x="0".repeat(1002)+"1".repeat(1002);
        String y="0".repeat(902)+"1".repeat(1002)+"0".repeat(100);
        Path dest=run(0,panel(true,x),panel(false,y),MAP);
        try (var records=AnalysisFileSupport.open(dest.resolve("correlations.tsv"),"pearson")) {
            var r=records.getRecords().get(2);
            assertTrue(Double.parseDouble(r.get("pearson"))>.8);
            assertEquals("0.8",r.get("signif3"));
            assertEquals("boundary",r.get("decision"));
        }
        assertEquals(1,Files.readAllLines(dest.resolve("flags.tsv")).size());
    }

    @Test void constantAndMasked() throws Exception {
        var dest=run(0,panel(true,"000"),panel(false,"01."),MAP);
        try (var records=AnalysisFileSupport.open(dest.resolve("correlations.tsv"),"decision")) {
            var r=records.getRecords().get(2);
            assertEquals("NA",r.get("pearson"));
            assertEquals("undefined",r.get("decision"));
        }
    }

    @Test void rectangular() throws Exception {
        String dna=panel(true,"012").replace("\td\n","\td\td2\n").replace(":20\n",":20\t0|0\n");
        var dest=run(0,dna,panel(false,"012"),MAP+"DNA\td2\tthird\n");
        assertEquals(8,Files.readAllLines(dest.resolve("correlations.tsv")).size());
        assertTrue(Files.readString(dest.resolve("WARNINGS.md")).contains("Rectangular"));
    }

    @Test void duplicateMarker() throws Exception {
        run(2,panel(true,"012").replace("m2","m1"),panel(false,"012"),MAP);
    }
    @Test void unexpectedAllele() throws Exception {
        run(2,panel(true,"012"),panel(false,"012").replace("\tA\tG","\tG\tA"),MAP);
    }
    @Test void malformedGT() throws Exception {
        run(2,panel(true,"01!"),panel(false,"012"),MAP);
    }
    @Test void noOverlap() throws Exception {
        run(2,panel(true,"012"),panel(false,"012").replace("\tm","\tr"),MAP);
    }
    @Test void ambiguousMapping() throws Exception {
        run(2,panel(true,"012"),panel(false,"012"),MAP+"DNA\td\tother\n");
    }
    @Test void missingMapping() throws Exception {
        run(2,panel(true,"012"),panel(false,"012"),MAP.replace("RNA\tr","RNA\tr2"));
    }
    @Test void missingAssay() throws Exception {
        run(3,null,panel(false,"012"),MAP);
    }
}
