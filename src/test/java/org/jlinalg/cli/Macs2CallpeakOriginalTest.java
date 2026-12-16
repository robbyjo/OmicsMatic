/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class Macs2CallpeakOriginalTest {
    @TempDir Path dir;

    private int run(String name,String... options) throws IOException {
        Path bed=dir.resolve("tags.bed");
        if (!Files.exists(bed)) Files.writeString(bed,"chr1\t10\t50\ttag\t1\t+\n");
        var args=new ArrayList<>(List.of("--out",dir.resolve(name).toString(),"--expected-version","2.2.9.1",
                "--genome-size","hs","--executable",dir.resolve("missing-macs2").toString()));
        args.addAll(List.of(options));
        try (var quiet=new PrintStream(new ByteArrayOutputStream())) {
            return Macs2CallpeakOriginal.run(args.toArray(String[]::new),quiet,quiet);
        }
    }

    @Test void defaultPairedAndExplicitSingleEnd() throws IOException {
        assertEquals(List.of("-g","hs","-f","BAMPE"), Macs2CallpeakOriginal.settings(
                Map.of("format","BAMPE","genome-size","hs"),new ArrayList<>()));
        var single=Macs2CallpeakOriginal.settings(Map.of("format","BED","genome-size","2.7e9",
                "nomodel","true","extsize","100","shift","-50","keep-dup","all","qvalue","0.001",
                "fe-cutoff","5"),new ArrayList<>());
        assertEquals(List.of("-g","2.7e9","-f","BED","--qvalue","0.001","--fe-cutoff","5",
                "--nomodel","--shift","-50","--extsize","100","--keep-dup","all"),single);
    }

    @Test void broadAndSignalFlagsUseStockSpelling() throws IOException {
        var warnings=new ArrayList<String>();
        var settings=Macs2CallpeakOriginal.settings(Map.of("format","BEDPE","genome-size","hs","broad","true",
                "pvalue",".001","broad-cutoff",".1","bedgraph","true","spmr","true",
                "nolambda","true","shift","-100"),warnings);
        assertEquals(List.of("-g","hs","-f","BEDPE","--pvalue",".001","--broad-cutoff",".1","--broad",
                "--nolambda","--bdg","--SPMR","--shift","-100"),settings);
        assertTrue(warnings.stream().anyMatch(s -> s.contains("resets --shift to zero")));
    }

    @Test void ambiguousAndNonfiniteOptions() {
        for (var options : List.of(Map.of("pvalue","0.1","qvalue","0.1"),Map.of("broad","true","call-summits","true"),
                Map.of("broad-cutoff",".05"),Map.of("spmr","true"),Map.of("qvalue","NaN"),
                Map.of("qvalue","0"),Map.of("qvalue","1.1"),Map.of("fe-cutoff","Infinity"))) {
            var o=new HashMap<>(options); o.put("format","BAM"); o.put("genome-size","hs");
            assertThrows(IOException.class,() -> Macs2CallpeakOriginal.settings(o,new ArrayList<>()));
        }
    }

    @Test void missingRuntimeAndBadPairedGeometry() throws IOException {
        Path bed=dir.resolve("tags.bed");
        assertEquals(3,run("skip","--treatment",bed.toString(),"--format","BED"));
        assertTrue(Files.readString(dir.resolve("skip/WARNINGS.md")).contains("2.2.9.1"));
        assertFalse(Files.exists(dir.resolve("skip/summary.tsv")));
        Path ten=Files.writeString(dir.resolve("ten.bedpe"),"chr1\t10\t20\tchr1\t30\t40\tp\t10\t+\t-\n");
        assertEquals(2,run("wrong","--treatment",ten.toString(),"--format","BEDPE"));
        assertTrue(Files.readString(dir.resolve("wrong/WARNINGS.md")).contains("chromosome/start/end"));
        assertFalse(Files.exists(dir.resolve("wrong/peaks_peaks.xls")));
    }

    @Test void relativeTreatmentAndControlLists() throws IOException {
        Path sub=Files.createDirectory(dir.resolve("inputs"));
        Files.writeString(sub.resolve("first sample.bedpe"),"chr1\t2\t14\n");
        Files.writeString(sub.resolve("second.bedpe"),"chr1\t20\t32\n");
        Path list=Files.writeString(sub.resolve("tags.list"),"first sample.bedpe\nsecond.bedpe\n");
        Path ctrl=Files.writeString(sub.resolve("control.list"),"second.bedpe\n");
        assertEquals(3,run("lists","--treatment-list",list.toString(),"--control-list",ctrl.toString(),"--format","BEDPE"));
        assertTrue(Files.readString(dir.resolve("lists/WARNINGS.md")).contains("Cannot run MACS2"));
        Files.writeString(list,"second.bedpe\nsecond.bedpe\n");
        assertEquals(2,run("duplicates","--treatment-list",list.toString(),"--format","BEDPE"));
        assertTrue(Files.readString(dir.resolve("duplicates/WARNINGS.md")).contains("Repeated input"));
        assertEquals(2,run("ambiguous","--treatment-list",list.toString(),"--treatment",
                sub.resolve("first sample.bedpe").toString(),"--format","BEDPE"));
    }
}
