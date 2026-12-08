/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class ReViewerOriginalTest {
    @TempDir Path d;
    @Test void selectsRepeatOnlyLociWithFaithfulDefaultCompoundIds() throws Exception {
        Path catalog=d.resolve("catalog.json");Files.writeString(catalog,"""
          [{"LocusId":"Y","ReferenceRegion":["chr1:1-7","chr1:8-14"],"VariantType":["Repeat","RareRepeat"]},
           {"LocusId":"A","ReferenceRegion":"chr1:5-6","VariantType":"SmallVariant"}]
          """);
        assertEquals(Map.of("Y_chr1:1-7","Y","Y_chr1:8-14","Y"),ReViewerOriginal.variants(catalog,List.of("Y")));
        assertThrows(IOException.class,()->ReViewerOriginal.variants(catalog,List.of("A")));
        assertThrows(IOException.class,()->ReViewerOriginal.requested("Y,../A"));
        assertThrows(IOException.class,()->ReViewerOriginal.requested("Y,Y"));
    }
    @Test void stagesTrueCopyNumbersFromTheNamedFormatAndAddsOriginalDelimiter() throws Exception {
        Path a=d.resolve("sample.vcf"),staged=d.resolve("staged.vcf");
        String head="#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n";
        Files.writeString(a,head+"1\t123\t.\tA\t<STR10>\t.\tPASS\tRU=CAG;VARID=ABC\tGT:REPCN:SO\t1/1:10/24:SPANNING/FLANKING\n");
        var result=ReViewerOriginal.stageVcf(a,staged,Set.of("ABC"));
        assertArrayEquals(new int[]{10,24},result.copies().get("ABC"));assertEquals(1,result.adapted());
        assertTrue(Files.readString(staged).contains("VARID=ABC;\tGT:SO:REPCN\t1/1:SPANNING/FLANKING:10/24"));
        Files.writeString(a,Files.readString(a).replace("10/24:","./.:"));
        assertThrows(IOException.class,()->ReViewerOriginal.stageVcf(a,staged,Set.of("ABC")));
    }
    @Test void originalWarningsSummarizeCountsWithoutReadSequences() throws Exception {
        Path log=Files.writeString(d.resolve("caller.log"),"[info] Loading specification of locus ABC\n[info] Fragment length is estimated to be 299\n[warning] Found 12 unpaired reads\n[warning] Encountered inconsistent alignment\nraw sequence\n[error] Path was not compatible with graph alignment\n");
        var m=ReViewerOriginal.messages(log);assertEquals(299,m.fragments().get("ABC"));assertEquals(12,m.unpaired());assertEquals(1,m.inconsistent());assertEquals(2,m.warnings());assertTrue(m.error().contains("--region-extension-length"));
    }
    @Test void rejectsEmptyFiguresAndShowsMissingRuntimeRecovery() throws Exception {
        Path p=Files.writeString(d.resolve("empty.svg"),"<svg/>");assertThrows(IOException.class,()->ReViewerOriginal.shapes(p));
        Files.writeString(p,"<svg><rect width='3' height='4'/></svg>");assertEquals(1,ReViewerOriginal.shapes(p));
        Path dest=d.resolve("out");var err=new ByteArrayOutputStream();
        int rc=ReViewerOriginal.run("original",new String[]{"--executable",d.resolve("absent").toString(),"--out",dest.toString()},System.out,new PrintStream(err));
        assertEquals(3,rc);assertTrue(err.toString().contains("SKIP3."));assertTrue(Files.readString(dest.resolve("WARNINGS.md")).contains("v0.2.7"));assertFalse(Files.exists(dest.resolve("figures.tsv")));
    }
}
