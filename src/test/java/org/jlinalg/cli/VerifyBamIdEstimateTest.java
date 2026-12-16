/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.samtools.*;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class VerifyBamIdEstimateTest {
    @TempDir Path dir;
    private static final String HEADER = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO";
    private void bam(String chromosome, int depth) {
        var h = new SAMFileHeader();
        h.setSortOrder(SAMFileHeader.SortOrder.coordinate);
        h.addSequence(new SAMSequenceRecord(chromosome,10000));
        var group = new SAMReadGroupRecord("g");
        group.setSample("HG"); h.addReadGroup(group);
        try (var w = new SAMFileWriterFactory().setCreateIndex(true).makeBAMWriter(h,true,dir.resolve("x.bam"))) {
            for (int i=1; i<=12; i++) for (int j=0; j<depth; j++) {
                var r = new SAMRecord(h);
                r.setReadName("r"+i+"-"+j);
                r.setReferenceName(chromosome); r.setAlignmentStart(i*100);
                r.setCigarString("1M"); r.setMappingQuality(60);
                char b = i%3 == 0 ? 'A' : i%3 == 1 ? 'C' : (j%2 == 0 ? 'A' : 'C');
                r.setReadString(Character.toString(b)); r.setBaseQualityString("I"); r.setAttribute("RG","g");
                w.addAlignment(r);
            }
        }
    }

    private void panel(String chrom, boolean chip, int first, int n) throws IOException {
        StringBuilder b = new StringBuilder("##fileformat=VCFv4.2\n").append(HEADER);
        if (chip) b.append("\tFORMAT\tHG\tOTHER");
        b.append('\n');
        for (int i=first; i<first+n; i++) {
            b.append(chrom).append('\t').append(i*100).append("\t.\tA\tC\t.\tPASS\tAF=0.4");
            if (chip) b.append("\tGT\t").append(i%3==0?"0/0\t1/1":i%3==1?"1/1\t0/0":"0/1\t0/0");
            b.append('\n');
        }
        Files.writeString(dir.resolve("x.vcf"),b);
    }

    private int run(String dest, String... opts) {
        var args = new ArrayList<>(List.of("estimate","--bam",dir.resolve("x.bam").toString(),"--vcf",dir.resolve("x.vcf").toString(),"--out",dir.resolve(dest).toString()));
        args.addAll(List.of(opts));
        return VerifyBamIdEstimate.run(args.toArray(String[]::new),System.out,System.err);
    }

    private String[] row(String out, String name) throws IOException {
        return Files.readAllLines(dir.resolve(out).resolve(name+".tsv")).get(1).split("\t");
    }

    @Test void exactDonorMatchesSelfAndBestAndDepthCountsDescending() throws Exception {
        bam("chr1",12); panel("chr1",true,1,12);
        assertEquals(0,run("best","--mode","best","--precise","true"));
        var best=row("best","bestSM"); var self=row("best","selfSM");
        assertArrayEquals(best,self);
        assertEquals("HG",best[2]); assertEquals("12",best[3]); assertEquals("144",best[4]);
        assertTrue(Double.parseDouble(best[11])<0.001);
        assertEquals("ALL\t20\t0\t0.00000\t0.00000",Files.readAllLines(dir.resolve("best/depthSM.tsv")).get(1));
    }

    @Test void prefixedBamMatchesUnprefixedVcfOnlyInNewerEdition() throws Exception {
        bam("chr1",4); panel("1",false,1,12);
        assertEquals(0,run("new","--runtime-version","1.1.3"));
        assertEquals("48",row("new","selfSM")[4]);
        assertEquals(2,run("old","--runtime-version","1.1.1"));
        assertFalse(Files.exists(dir.resolve("old/selfSM.tsv")));
        assertTrue(Files.readString(dir.resolve("old/WARNINGS.md")).contains("No usable read"));
    }

    @Test void inputCountsAndGenotypesControlFrequencyAdmission() throws Exception {
        var warnings = new ArrayList<String>();
        Path file=dir.resolve("x.vcf");
        Files.writeString(file,HEADER+"\tFORMAT\tHG\tOTHER\n1\t100\t.\tA\tC\t.\tPASS\tAF=0.8;AC=1;AN=100\tGT\t1/1\t1/1\n"
                +"1\t101\t.\tA\tC\t.\tPASS\tAF=0.8\tGT\t0/0\t0/0\n");
        for (String mode:List.of("site","self","best")) {
            var options=new VerifyBamIdSites.Options(false,mode,10,13,40,20,.1,.5,false);
            var parsed=VerifyBamIdSites.read(file,"HG",options,warnings);
            assertEquals(1,parsed.sites().size());
            assertEquals(mode.equals("best")?100:101,parsed.sites().get(0).position);
        }
    }

    @Test void flatSequenceOnlyLikelihoodAndMissingSelfAreExplicit() throws Exception {
        bam("1",1); panel("1",true,1,12);
        assertEquals(0,run("flat","--mode","self","--sample-id","UNMATCHED"));
        String[] fields=row("flat","selfSM");
        assertEquals("NA",fields[2]); assertEquals("NA",fields[6]); assertEquals("NA",fields[11]);
        assertTrue(Files.readString(dir.resolve("flat/WARNINGS.md")).contains("flat"));
    }

    @Test void mateNameReservedBeforeQualityCheckAndDuplicateFilteredBeforeReservation() throws Exception {
        var header = new SAMFileHeader();
        header.setSortOrder(SAMFileHeader.SortOrder.coordinate);
        header.addSequence(new SAMSequenceRecord("1",10000));
        Path bam = dir.resolve("x.bam");
        try (var writer = new SAMFileWriterFactory().setCreateIndex(true).makeBAMWriter(header,true,bam)) {
            String[] names = {"mates","mates","flagged","flagged","other"};
            for (int i=0;i<names.length;i++) {
                var read = new SAMRecord(header);
                read.setReadName(names[i]); read.setReferenceName("1"); read.setAlignmentStart(100);
                read.setCigarString("1M"); read.setMappingQuality(60); read.setReadString("A");
                read.setBaseQualityString(i==0?"!":"I"); read.setDuplicateReadFlag(i==2);
                writer.addAlignment(read);
            }
        }
        panel("1",false,1,1);
        assertEquals(0,run("once","--min-baseq","30","--max-baseq","20"));
        assertEquals("2",row("once","selfSM")[4]);
        assertEquals(0,run("twice","--count-overlaps","true"));
        assertEquals("3",row("twice","selfSM")[4]);
    }

    @Test void unavailableAndMalformedInputHaveNoPartialProducts() throws Exception {
        bam("1",4);
        assertEquals(3,run("missing"));
        panel("1",true,1,12);
        Path v=dir.resolve("x.vcf");
        Files.writeString(v,Files.readString(v).replace("0/0","0/."));
        assertEquals(2,run("bad","--mode","self"));
        assertFalse(Files.exists(dir.resolve("bad/selfSM.tsv")));
    }
}
