/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.api.io.CleanupMode;
import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPOutputStream;
import static org.junit.jupiter.api.Assertions.*;

class StarSoloInputAuditTest {
    @TempDir(cleanup=CleanupMode.NEVER) Path temp;
    private Path root(String name)throws IOException{return Files.createDirectory(temp.resolve(name)).toRealPath();}
    private static StarSoloRequest.Capacity limits(){return new StarSoloRequest.Capacity(1000000,2000000,1000,10000,10000,10000,100,20,2,1000000,100,10000000);}
    private static StarSoloRequest.Geometry geometry(int mate){return new StarSoloRequest.Geometry(1,4,5,4,mate,8,mate==0?List.of(0):List.of(0,0),mate==0?List.of(0):List.of(0,0));}
    private static String fq(String name,String sequence){return "@"+name+" original annotation\r\n"+sequence+"\r\n+literal plus annotation\r\n"+"I".repeat(sequence.length())+"\r\n";}
    private static Path write(Path root,String name,String text)throws IOException {return Files.writeString(root.resolve(name),text,StandardCharsets.UTF_8);}
    private static byte[] gz(byte[] plain)throws IOException{var out=new ByteArrayOutputStream();try(var gzip=new GZIPOutputStream(out)){gzip.write(plain);}return out.toByteArray();}
    @Test void entireLiteralReadsKeepCaseHeadersDuplicateIdsAndShortBarcodes()throws Exception {
        Path root=root("reads");var budget=new StarSoloIo.Budget(root,10000000);
        Path one=write(root,"one.fastq",fq("same/2","aCGTN")+fq("same/2","ACGT"));
        Path bc=write(root,"bc.fastq",fq("same/1","acacACGT")+fq("same/1","NN"));
        var summary=new LinkedHashMap<String,Object>();Path ledger=root.resolve("ledger.jsonl");
        assertEquals(2,StarSoloInputAudit.reads(List.of(new StarSoloInputAudit.StagedLane(one,null,bc)),geometry(0),"slash-mate",ledger,limits(),budget,()->{},summary));
        assertEquals(1L,summary.get("insufficient_barcode_geometry_fragments"));
        var rows=Files.readAllLines(ledger);assertEquals(2,rows.size());assertTrue(rows.get(0).contains("61636163"));assertTrue(rows.get(0).contains("2b6c69746572616c"));
        assertTrue(rows.get(1).contains("unassessable-short-original-read"));assertTrue(Files.readString(one).contains("aCGTN"));
    }
    @Test void unequalMateCountsAndMismatchedLiteralIdsRefuseWholeInput()throws Exception {
        Path root=root("pairing");Path one=write(root,"one",fq("one","ACGT")+fq("two","ACGT")),bc=write(root,"bc",fq("one","ACACACGT"));
        assertThrows(IOException.class,()->StarSoloInputAudit.reads(List.of(new StarSoloInputAudit.StagedLane(one,null,bc)),geometry(0),"exact-token",root.resolve("short-ledger"),limits(),new StarSoloIo.Budget(root,10000000),()->{},new LinkedHashMap<>()));
        Path other=write(root,"other",fq("different","ACACACGT"));
        assertThrows(IOException.class,()->StarSoloInputAudit.reads(List.of(new StarSoloInputAudit.StagedLane(bc,null,other)),geometry(0),"exact-token",root.resolve("id-ledger"),limits(),new StarSoloIo.Budget(root,10000000),()->{},new LinkedHashMap<>()));
    }
    @Test void malformedFourLineAndQualityInputsNeverGetFilledOrFiltered()throws Exception {
        Path root=root("invalid");int i=0;for(String content:List.of("@x\nACGT\n+\n","@x\nACGT\n+\nIII\n","@x\nACGT\n+\nIII \n","@x\nACXT\n+\nIIII\n","@ x\nA\n+\nI\n")){
            Path input=write(root,"input-"+(++i),content);try(var lines=new StarSoloIo.Lines(input,1000,10000,()->{})){assertThrows(IOException.class,()->StarSoloInputAudit.read(lines));}
        }
    }
    @Test void embeddedBarcodeUsesExplicitOriginalMateWithoutClippingOrRewriting()throws Exception {
        Path root=root("embedded");Path one=write(root,"one",fq("x/1","acacACGTGG")),two=write(root,"two",fq("x/2","TTGCAA"));
        Path ledger=root.resolve("ledger");var summary=new LinkedHashMap<String,Object>();
        assertEquals(1,StarSoloInputAudit.reads(List.of(new StarSoloInputAudit.StagedLane(one,two,null)),geometry(1),"slash-mate",ledger,limits(),new StarSoloIo.Budget(root,10000000),()->{},summary));
        assertTrue(Files.readString(ledger).contains("\"cb_hex\":\"61636163\""));assertTrue(Files.readString(one).contains("acacACGTGG"));
    }
    @Test void sourceWhitelistProjectionKeepsInvalidStatusAndPartialCodeQuirks()throws Exception {
        var valid=StarSoloInputAudit.project("acac".getBytes(StandardCharsets.US_ASCII),4);assertEquals("ACAC",valid.barcode());assertEquals(-1,valid.sourceStatus());assertTrue(valid.admitted());assertTrue(valid.canonical());
        var ignored=StarSoloInputAudit.project("NCCC".getBytes(StandardCharsets.US_ASCII),4);assertEquals(0,ignored.sourceStatus());assertFalse(ignored.admitted());
        var converted=StarSoloInputAudit.project("CNCG".getBytes(StandardCharsets.US_ASCII),4);assertEquals("CACG",converted.barcode());assertEquals(1,converted.sourceStatus());assertTrue(converted.admitted());
        var partial=StarSoloInputAudit.project("CNNG".getBytes(StandardCharsets.US_ASCII),4);assertEquals("AACA",partial.barcode());assertEquals(-2,partial.sourceStatus());
        assertEquals("AAAA",StarSoloInputAudit.project("NNNN".getBytes(StandardCharsets.US_ASCII),4).barcode());
        assertThrows(IOException.class,()->StarSoloInputAudit.project("ACAC-1".getBytes(StandardCharsets.US_ASCII),4));
    }
    @Test void wholeWhitelistLedgerMatchesActualSourceColumnOracleWithoutEditingInput()throws Exception {
        Path root=root("whitelist");String content="GCGC\nacac\nACAC\nNNNN\nCACA\nACAC\n";Path input=write(root,"original",content);
        var result=StarSoloInputAudit.whitelist(input,4,"upstream-literal",root.resolve("ledger"),limits(),new StarSoloIo.Budget(root,10000000),()->{});
        assertEquals(List.of("AAAA","ACAC","CACA","GCGC"),result.projected());assertEquals(6,result.tokens());assertEquals(1,result.noncanonical());assertEquals(2,result.duplicates());assertEquals(content,Files.readString(input));
        assertEquals(6,Files.readAllLines(root.resolve("ledger")).size());
        assertThrows(IOException.class,()->StarSoloInputAudit.whitelist(input,4,"canonical-ACGT-required",root.resolve("refused-ledger"),limits(),new StarSoloIo.Budget(root,10000000),()->{}));
        assertEquals(content,Files.readString(input));
    }
    @Test void gzipAllMembersAreDecodedExactlyAndBadCrcTrailingJunkTruncationRefused()throws Exception {
        Path root=root("gzip");byte[] first=gz("@x\r\nACGT\r\n".getBytes(StandardCharsets.US_ASCII)),last=gz("+\r\nIIII\r\n".getBytes(StandardCharsets.US_ASCII));
        var joined=new ByteArrayOutputStream();joined.write(first);joined.write(last);Path input=Files.write(root.resolve("all.gz"),joined.toByteArray());Path decoded=root.resolve("decoded");
        var pin=StarSoloIo.stage(input,decoded,limits(),new StarSoloIo.Budget(root,10000000),()->{});assertEquals("@x\r\nACGT\r\n+\r\nIIII\r\n",Files.readString(decoded));assertEquals(Files.size(decoded),pin.bytes());
        byte[] crc=first.clone();crc[crc.length-8]^=1;Path bad=Files.write(root.resolve("bad-crc.gz"),crc);
        assertThrows(IOException.class,()->StarSoloIo.stage(bad,root.resolve("bad-out"),limits(),new StarSoloIo.Budget(root,10000000),()->{}));
        var trailing=new ByteArrayOutputStream();trailing.write(first);trailing.write("junk".getBytes(StandardCharsets.US_ASCII));Path junk=Files.write(root.resolve("junk.gz"),trailing.toByteArray());
        assertThrows(IOException.class,()->StarSoloIo.stage(junk,root.resolve("junk-out"),limits(),new StarSoloIo.Budget(root,10000000),()->{}));
        Path truncated=Files.write(root.resolve("truncated.gz"),Arrays.copyOf(first,first.length-2));assertThrows(IOException.class,()->StarSoloIo.stage(truncated,root.resolve("truncated-out"),limits(),new StarSoloIo.Budget(root,10000000),()->{}));
    }
    @Test void trustedCaptureAndWholeDecodedCapacitiesDoNotAdmitPrefixes()throws Exception {
        Path root=root("capacity"),original=root("original");Path input=write(original,"reads","ACGTACGT");Path destination=root.resolve("capture");var budget=new StarSoloIo.Budget(root,10000000);
        var pin=NextflowFiles.pin(input,10000,()->{});assertEquals(pin,StarSoloIo.capture(new StarSoloRequest.Artifact(input.toString(),pin),destination,limits(),budget,()->{}));assertArrayEquals(Files.readAllBytes(input),Files.readAllBytes(destination));
        assertThrows(IOException.class,()->StarSoloIo.capture(new StarSoloRequest.Artifact(input.toString(),new NextflowFiles.Pin(pin.bytes(),"0".repeat(64))),root.resolve("wrong"),limits(),budget,()->{}));
        var c=limits();var small=new StarSoloRequest.Capacity(c.fileBytes(),4,c.fragments(),c.lineBytes(),c.axisEntries(),c.matrixEntries(),c.numericCharacters(),c.numericScale(),c.sortRecords(),c.sortBytes(),c.sortFiles(),c.workspaceBytes());
        assertThrows(IOException.class,()->StarSoloIo.stage(destination,root.resolve("too-large"),small,budget,()->{}));assertEquals(8,Files.size(input));
    }
    @Test void wholeWaspVcfKeepsAllAllelesGenotypesSamplesAndLiteralMissingValues()throws Exception {
        Path root=root("vcf");String original="##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t--literal\tsample2\nchr1\t10\trs1\tA\tC,G\t.\tPASS\t.\tGT:DP\t0/1:20\t./.:.\nchr1\t11\t.\tAC\tA\t.\t.\t.\tGT\t./.\t0/0\n";
        Path input=write(root,"original.vcf",original);var result=StarSoloAuxInputs.vcf(input,"--literal",root.resolve("ledger"),limits(),new StarSoloIo.Budget(root,10000000),()->{});
        assertEquals(2L,result.get("original_variant_rows"));assertEquals(List.of("--literal","sample2"),result.get("original_sample_headers"));assertEquals(4,Files.readAllLines(root.resolve("ledger")).size());assertEquals(original,Files.readString(input));
        assertTrue(Files.readString(root.resolve("ledger")).contains("./.:."));
        assertThrows(IOException.class,()->StarSoloAuxInputs.vcf(input,"sample2",root.resolve("wrong-sample"),limits(),new StarSoloIo.Budget(root,10000000),()->{}));assertEquals(original,Files.readString(input));
    }
    @Test void sourceGenotypeFirstAssumptionNeverCausesSilentFormatReordering()throws Exception {
        Path root=root("vcf-format");String original="##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tsample\nchr1\t10\t.\tA\tC\t.\t.\t.\tDP:GT\t20:0/1\n";Path input=write(root,"original.vcf",original);
        assertThrows(IOException.class,()->StarSoloAuxInputs.vcf(input,"sample",root.resolve("ledger"),limits(),new StarSoloIo.Budget(root,10000000),()->{}));assertEquals(original,Files.readString(input));
    }
}
