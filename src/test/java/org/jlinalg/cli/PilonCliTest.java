/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.samtools.*;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class PilonCliTest {
    @TempDir Path dir;
    private Path draft() throws IOException {
        Path p=dir.resolve("draft.fasta");
        Files.writeString(p,">c first scaffold\nAACCGGTTAACCGGTT\n");
        return p;
    }
    private Path bam(String name, String md5, boolean coordinate, boolean index, boolean withRead) {
        SAMFileHeader hdr=new SAMFileHeader();
        hdr.setSortOrder(coordinate ? SAMFileHeader.SortOrder.coordinate : SAMFileHeader.SortOrder.unsorted);
        SAMSequenceRecord ref=new SAMSequenceRecord("c",16);
        if (md5!=null) ref.setMd5(md5);
        hdr.addSequence(ref);
        Path path=dir.resolve(name+".bam");
        try (var w=new SAMFileWriterFactory().setCreateIndex(index).makeBAMWriter(hdr,true,path.toFile())) {
            if (withRead) {
                var r=new SAMRecord(hdr); r.setReadName("read1"); r.setReadString("AACC");
                r.setBaseQualityString("IIII"); r.setReferenceName("c"); r.setAlignmentStart(1);
                r.setCigarString("4M"); r.setMappingQuality(60); w.addAlignment(r);
            }
        }
        return path;
    }
    @Test void helpAndInvalidOperationUseNormalDispatcher() {
        var log=new ByteArrayOutputStream(); var io=new PrintStream(log);
        assertEquals(0,PilonCli.run(new String[]{"--help"},io,io));
        assertTrue(log.toString().contains("--aligned-assembly-sha256"));
        assertTrue(log.toString().contains("pilon changes"));
        assertEquals(2,PilonCli.run(new String[]{"unknown"},io,io));
    }
    @Test void acceptsSourceFixClassesAndRejectsNonpolishingOrDuplicateOptions() throws Exception {
        for (String f:List.of("all","bases","snps,indels","gaps,local")) PilonCli.checkFix(f);
        for (String f:List.of("none","mix","snps,snps","gaps,")) assertThrows(IOException.class,()->PilonCli.checkFix(f));
    }
    @Test void actualIndexIsQueryableAndAvailableM5Validated() throws Exception {
        var seq=PilonInputs.fasta(draft()); var lib=new PilonInputs.Library("frags",bam("mapped",seq.get("c").md5(),true,true,true));
        var a=PilonInputs.audit(lib,seq,new ArrayList<>());
        assertEquals(1,a.get("matched_M5"));assertEquals(1,a.get("reference_sequences"));
        assertThrows(IOException.class,()->PilonInputs.audit(new PilonInputs.Library("bam",bam("wrong","00000000000000000000000000000000",true,true,true)),seq,new ArrayList<>()));
    }
    @Test void nameLengthOnlyCheckWarnsAndMismatchedReferenceFails() throws Exception {
        var lib=new PilonInputs.Library("bam",bam("partial",null,true,true,true));var warnings=new ArrayList<String>();
        var s=PilonInputs.fasta(draft());PilonInputs.audit(lib,s,warnings);
        assertTrue(warnings.stream().anyMatch(x->x.contains("0/1")));
        assertThrows(IOException.class,()->PilonInputs.audit(lib,Map.of("renamed",s.get("c")),new ArrayList<>()));
    }
    @Test void missingIndexAndUnmappedInputHaveActionableSkips() throws Exception {
        var seq=PilonInputs.fasta(draft());
        var missing=new PilonInputs.Library("frags",bam("noindex",null,true,false,true));
        assertThrows(VariantScoreAnalysis.Unavailable.class,()->PilonInputs.audit(missing,seq,new ArrayList<>()));
        var empty=new PilonInputs.Library("bam",bam("empty",null,true,true,false));
        assertThrows(VariantScoreAnalysis.Unavailable.class,()->PilonInputs.audit(empty,seq,new ArrayList<>()));
    }
    @Test void manifestSupportsMultipleLibrariesAndRejectsDuplicateSource() throws Exception {
        var one=bam("one",null,true,true,true);var two=bam("two",null,true,true,true);
        var f=dir.resolve("libraries.tsv");Files.writeString(f,"type\tbam\nfrags\t"+one.getFileName()+"\nunpaired\t"+two.getFileName()+"\n");
        assertEquals(2,PilonInputs.libraries(Map.of("libraries",f.toString())).size());
        assertThrows(IOException.class,()->PilonInputs.libraries(Map.of("bam",one.toString(),"libraries",f.toString())));
    }
    @Test void missingOriginalRuntimeLeavesDiagnosticAndNoScientificProduct() throws Exception {
        var input=bam("normal",null,true,true,true);var out=dir.resolve("new");var io=new PrintStream(new ByteArrayOutputStream());
        int code=PilonCli.run(new String[]{"polish-original","--assembly",draft().toString(),"--bam",input.toString(),"--jar",dir.resolve("absent.jar").toString(),"--out",out.toString()},io,io);
        assertEquals(3,code);assertFalse(Files.exists(out.resolve("pilon.fasta")));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("Pilon 1.22"));
    }
    @Test void genuineLedgerOmissionIsSeparateAndWrongReportedAlleleStillFails() throws Exception {
        Path source=draft(), ledger=dir.resolve("pilon.changes"), polished=dir.resolve("pilon.fasta");
        Files.writeString(ledger,"c:3 c_pilon:3 C T\n");
        Files.writeString(polished,">c_pilon\nAATCGGTAAACCGGTT\n");
        var manifest=new LinkedHashMap<String,Object>(); var warnings=new ArrayList<String>();
        PilonCli.checkLedger(ledger,source,polished,dir,manifest,warnings);
        assertEquals(1,manifest.get("changes_verified"));
        assertEquals(1L,manifest.get("unreported_base_differences"));
        assertTrue(warnings.stream().anyMatch(x->x.contains("unreported-differences.tsv")));
        assertEquals(2,Files.readAllLines(dir.resolve("unreported-differences.tsv")).size());
        Files.writeString(ledger,"c:3 c_pilon:3 G T\n");
        assertThrows(IOException.class,()->PilonCli.checkLedger(ledger,source,polished,dir,manifest,warnings));
    }
}
