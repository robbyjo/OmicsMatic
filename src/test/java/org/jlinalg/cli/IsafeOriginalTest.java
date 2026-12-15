/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class IsafeOriginalTest {
    @TempDir Path dir;

    @Test void selectsPolymorphicHaplotypesAndHonorsFrequencyBoundary() throws Exception {
        String hap="#pos\tA\tB\tC\tD\n10\t0\t0\t0\t0\n20\t0\t1\t0\t1\n30\t0\t1\t1\t1\n40\t1\t1\t1\t1\n";
        Path f=dir.resolve("data.hap.gz");
        try (var out=new GZIPOutputStream(Files.newOutputStream(f))) {out.write(hap.getBytes(java.nio.charset.StandardCharsets.UTF_8));}
        assertEquals(Map.of(20L,0.5),IsafeOriginal.hapFrequencies(f,1,40,false,0.75));
        assertEquals(Map.of(30L,0.75),IsafeOriginal.hapFrequencies(f,25,35,true,0.75));
    }

    @Test void rejectsAmbiguousAllelesAndInconsistentHapRows() throws Exception {
        for (String content : List.of("10\t0\t2\n","10\t0\t1\n10\t1\t0\n","10\t0\t1\n20\t0\n","10\t0\t\n")) {
            Path f=dir.resolve("input.hap");Files.writeString(f,content);
            assertThrows(IOException.class,()->IsafeOriginal.hapFrequencies(f,1,30,false,1));
        }
    }

    @Test void validatesAllScoreRowsAndFrequencyAgainstHapInput() throws Exception {
        Path f=dir.resolve("scores.iSAFE.out");
        Files.writeString(f,"POS\tiSAFE\tDAF\n20\t0.7\t0.5\n40\t\t0.75\n");
        var manifest=new LinkedHashMap<String,Object>();var warnings=new ArrayList<String>();
        IsafeOriginal.verifyOutput(f,false,10,50,Map.of(20L,.5,40L,.75),manifest,warnings);
        assertEquals(2L,manifest.get("reported_variants"));assertEquals(1L,manifest.get("original_nonfinite_fields"));
        assertEquals(1,warnings.size());
        assertThrows(IOException.class,()->IsafeOriginal.verifyOutput(f,false,10,50,Map.of(20L,.5),manifest,warnings));
        assertThrows(IOException.class,()->IsafeOriginal.verifyOutput(f,false,10,50,Map.of(20L,.5,40L,.25),manifest,warnings));
    }

    @Test void slidingWindowOutputMayBeSparseButWholeRegionSafeMustBeComplete() throws Exception {
        Path f=dir.resolve("sparse.out");var manifest=new LinkedHashMap<String,Object>();var warnings=new ArrayList<String>();
        var input=Map.of(10L,.25,20L,.5);
        Files.writeString(f,"POS\tiSAFE\tDAF\n20\t0.8\t0.5\n");
        IsafeOriginal.verifyOutput(f,false,1,100,input,manifest,warnings);
        assertEquals(1L,manifest.get("reported_variants"));
        assertEquals(2,manifest.get("input_sites_passing_frequency_filter"));
        Files.writeString(f,"POS\tSAFE\tDAF\tphi\tkappa\n20\t0.8\t0.5\t0.4\t0.5\n");
        assertThrows(IOException.class,()->IsafeOriginal.verifyOutput(f,true,1,100,input,manifest,warnings));
    }

    @Test void distinguishesWholeRegionSafeAndEmptyFilteredOutputs() throws Exception {
        Path f=dir.resolve("scores"); var manifest=new LinkedHashMap<String,Object>();var warnings=new ArrayList<String>();
        Files.writeString(f,"POS\tSAFE\tDAF\tphi\tkappa\n20\t-0.6\t0.5\t0.3\t0.8\n");
        IsafeOriginal.verifyOutput(f,true,1,100,Map.of(20L,.5),manifest,warnings);
        assertThrows(IOException.class,()->IsafeOriginal.verifyOutput(f,false,1,100,null,manifest,warnings));
        Files.writeString(f,"POS\tiSAFE\tDAF\n");
        IsafeOriginal.verifyOutput(f,false,1,100,Map.of(),manifest,warnings);assertEquals(1,warnings.size());
    }

    @Test void permitsSingleContigAndRejectsConcatenatedAncestralRecords() throws Exception {
        Path f=dir.resolve("anc.fa");Files.writeString(f,">single\nAcgRnN\n");
        IsafeOriginal.validateAncestral(f);
        Files.writeString(f,">chr1\nACGT\n>chr2\nACGT\n");
        assertThrows(IOException.class,()->IsafeOriginal.validateAncestral(f));
    }

    @Test void missingRuntimeSkipsAndInvalidModeFailsWithoutPartialScores() throws Exception {
        Path f=dir.resolve("data.hap");Files.writeString(f,"10\t0\t1\n");
        var stream=new PrintStream(OutputStream.nullOutputStream());
        Path missing=dir.resolve("missing"),invalid=dir.resolve("invalid");
        assertEquals(3,IsafeOriginal.run(new String[]{"--hap",f.toString(),"--out",missing.toString()},stream,stream));
        assertTrue(Files.readString(missing.resolve("WARNINGS.md")).contains("SKIP3"));
        assertFalse(Files.exists(missing.resolve("scores.iSAFE.out")));
        assertEquals(2,IsafeOriginal.run(new String[]{"--hap",f.toString(),"--mode","unknown","--out",invalid.toString()},stream,stream));
        assertTrue(Files.readString(invalid.resolve("WARNINGS.md")).contains("FAIL2"));
    }
}
