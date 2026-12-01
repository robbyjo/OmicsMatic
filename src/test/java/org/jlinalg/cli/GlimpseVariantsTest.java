/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.samtools.util.BlockCompressedOutputStream;
import java.io.*;
import java.nio.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.concurrent.CancellationException;
import java.util.concurrent.atomic.AtomicInteger;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

final class GlimpseVariantsTest {
    @TempDir Path temporary;
    private static final GlimpseRequest.Limits LIMITS=new GlimpseRequest.Limits(120000,10,100000000,100000000,100000000,
            1000,10000,10,10000,200000,1000000,64000000,1000,10000,NextflowProcess.Limits.health());
    private record Fixture(GlimpseRequest.Variants source,byte[] index,int countOffset) { }
    private static void i32(OutputStream out,int n)throws IOException { out.write(ByteBuffer.allocate(4).order(ByteOrder.LITTLE_ENDIAN).putInt(n).array()); }
    private static void i64(OutputStream out,long n)throws IOException { out.write(ByteBuffer.allocate(8).order(ByteOrder.LITTLE_ENDIAN).putLong(n).array()); }
    private Fixture fixture(String format,List<String> body,boolean crlf)throws Exception {
        Path vcf=temporary.resolve(UUID.randomUUID()+".vcf.gz"),index=Path.of(vcf+"."+format.toLowerCase(Locale.ROOT));String newline=crlf?"\r\n":"\n";
        String text="##fileformat=VCFv4.2\n##contig=<ID=chr22,length=1000000>\n##INFO=<ID=END,Number=1,Type=Integer,Description=\"End\">\n##INFO=<ID=X,Number=1,Type=String,Description=\"Unchanged\">\n##INFO=<ID=AC,Number=A,Type=Integer,Description=\"AC\">\n##INFO=<ID=AN,Number=1,Type=Integer,Description=\"AN\">\n##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">\n##FORMAT=<ID=PL,Number=G,Type=Integer,Description=\"PL\">\n##FORMAT=<ID=GL,Number=G,Type=Float,Description=\"GL\">\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSämple\n";
        long first;
        try(var out=new BlockCompressedOutputStream(vcf.toFile())) {
            out.write(text.replace("\n",newline).getBytes(StandardCharsets.UTF_8));out.flush();first=out.getFilePointer();
            for(String row:body)out.write((row+newline).getBytes(StandardCharsets.UTF_8));
        }
        long last=(Files.size(vcf)-28)<<16;byte[] names="chr22\0".getBytes(StandardCharsets.UTF_8);var raw=new ByteArrayOutputStream();
        raw.write((format+"\1").getBytes(StandardCharsets.US_ASCII));
        if(format.equals("CSI")) { i32(raw,14);i32(raw,6);i32(raw,28+names.length); }else i32(raw,1);
        for(int n:new int[]{2,1,2,0,35,0,names.length})i32(raw,n);raw.write(names);if(format.equals("CSI"))i32(raw,1);
        int countOffset=-1;
        if(body.isEmpty())i32(raw,0);else {
            i32(raw,2);i32(raw,0);if(format.equals("CSI"))i64(raw,first);i32(raw,1);i64(raw,first);i64(raw,last);
            i32(raw,format.equals("CSI")?299594:37450);if(format.equals("CSI"))i64(raw,0);i32(raw,2);i64(raw,first);i64(raw,last);
            countOffset=raw.size();i64(raw,body.size());i64(raw,0);
        }
        if(format.equals("TBI")) { i32(raw,64);for(int i=0;i<64;i++)i64(raw,first); }i64(raw,0);
        byte[] bytes=raw.toByteArray();try(var out=new BlockCompressedOutputStream(index.toFile())) { out.write(bytes); }
        return new Fixture(new GlimpseRequest.Variants(vcf,index,"VCF_BGZF",format),bytes,countOffset);
    }
    private static String row(int position,String format,String value) { return "chr22\t"+position+"\tv"+position+"\tA\tC\t.\tPASS\tAC=1;AN=2\t"+format+"\t"+value; }
    private static List<GlimpseVariants.Row> read(Fixture fixture)throws Exception {
        var rows=new ArrayList<GlimpseVariants.Row>();var result=GlimpseVariants.read(fixture.source,LIMITS,new GlimpseVariants.Visitor() {
            @Override public void header(GlimpseVariants.Header header) { assertEquals(List.of("Sämple"),header.samples()); }
            @Override public void row(GlimpseVariants.Row row) { rows.add(row); }
        },()->{});
        assertTrue(result.complete());assertEquals(rows.size(),result.records());return rows;
    }
    private static GlimpseRequest.Task task(Fixture fixture,boolean one,String field,boolean keepMono) {
        var settings=new GlimpseRequest.Settings(15052011,1,one?"RECURSIVE":"SEQUENTIAL",Map.of(),Map.of(),field,false,false,keepMono,false,null,one?null:"0.001",Map.of());
        var target=new GlimpseRequest.Target(GlimpseRequest.TargetKind.LIKELIHOODS,fixture.source,List.of(new GlimpseRequest.Sample("Sämple",2)),List.of());
        return new GlimpseRequest.Task("whole cohort","chr22","GRCh38",fixture.source,null,GlimpseRequest.MapPolicy.SOURCE_CONSTANT_RATE,null,GlimpseRequest.AllelePolicy.UNASSESSED,target,settings);
    }
    @Test void preflightUsesOriginalAcAnToReconcileKeptAndSkippedMarkers()throws Exception {
        var f=fixture("CSI",List.of(row(10,"GT","0|1"),row(20,"GT","0|0").replace("AC=1;AN=2","AC=0;AN=2"),row(30,"GT","1|1").replace("AC=1;AN=2","AC=2;AN=2")),false);
        var value=GlimpseVariantPreflight.inspect(task(f,false,"PL",false),"2.0.1",f.source,GlimpseVariantPreflight.Role.REFERENCE,temporary.resolve("reference-markers"),LIMITS,()->{});
        assertEquals(3,value.biallelicRows());assertEquals(1,value.sourceEligibleRows());assertEquals(2,value.skippedMonomorphic());assertEquals(1000000L,value.header().contigLengths().get("chr22"));
        try(var reader=value.markers().open(()->{})) {
            assertTrue(reader.next().sourceEligible());assertFalse(reader.next().sourceEligible());assertFalse(reader.next().sourceEligible());
            assertThrows(IOException.class,reader::finish);assertNull(reader.next());reader.finish();
        }
    }
    @Test void originalKeepMonomorphicChoiceRetainsAllMarkers()throws Exception {
        var f=fixture("TBI",List.of(row(10,"GT","0|0").replace("AC=1;AN=2","AC=0;AN=2")),false);
        var v=GlimpseVariantPreflight.inspect(task(f,false,"PL",true),"2.0.1",f.source,GlimpseVariantPreflight.Role.REFERENCE,temporary.resolve("keep-markers"),LIMITS,()->{});
        assertEquals(1,v.sourceEligibleRows());assertEquals(0,v.skippedMonomorphic());
    }
    @Test void refCountsAreNeverRewrittenToHideOriginalAcAnDisagreement()throws Exception {
        var f=fixture("CSI",List.of(row(10,"GT","0|1").replace("AN=2","AN=4")),false);byte[] input=Files.readAllBytes(f.source.file());
        IOException failure=assertThrows(IOException.class,()->GlimpseVariantPreflight.inspect(task(f,false,"PL",false),"2.0.1",f.source,GlimpseVariantPreflight.Role.REFERENCE,temporary.resolve("bad-counts"),LIMITS,()->{}));
        assertTrue(failure.getMessage().contains("inconsistent with GT"));assertArrayEquals(input,Files.readAllBytes(f.source.file()));
    }
    @Test void originalMissingReferenceInterpretationAndUnphasedCellsRemainVisible()throws Exception {
        var f=fixture("CSI",List.of(row(10,"GT",".|1"),row(20,"GT","0/1")),false);
        var v=GlimpseVariantPreflight.inspect(task(f,false,"PL",false),"2.0.1",f.source,GlimpseVariantPreflight.Role.REFERENCE,temporary.resolve("questionable-reference"),LIMITS,()->{});
        assertEquals(1,v.missingReferenceAlleles());assertEquals(1,v.unphasedReferenceCells());assertEquals(2,v.sourceEligibleRows());
    }
    @Test void likelihoodOnlyInputsDoNotInventGtAndExposeNonfiniteValues()throws Exception {
        var f=fixture("TBI",List.of(row(10,"GL",".,-Inf,NaN")),false);
        var v=GlimpseVariantPreflight.inspect(task(f,true,"GL",false),"1.1.1",f.source,GlimpseVariantPreflight.Role.LIKELIHOODS,temporary.resolve("likelihood-markers"),LIMITS,()->{});
        assertEquals(1,v.missingLikelihoodCells());assertEquals(2,v.nonfiniteLikelihoodValues());assertFalse(read(f).get(0).hasFormat("GT"));
    }
    @Test void negativePlAndWrongPloidyRefuseWholeLikelihoodCohort()throws Exception {
        var negative=fixture("CSI",List.of(row(10,"PL","0,-1,20")),false);
        assertThrows(IOException.class,()->GlimpseVariantPreflight.inspect(task(negative,true,"PL",false),"1.1.1",negative.source,GlimpseVariantPreflight.Role.LIKELIHOODS,temporary.resolve("negative-pl"),LIMITS,()->{}));
        var width=fixture("CSI",List.of(row(10,"PL","0,20")),false);
        assertThrows(IOException.class,()->GlimpseVariantPreflight.inspect(task(width,true,"PL",false),"1.1.1",width.source,GlimpseVariantPreflight.Role.LIKELIHOODS,temporary.resolve("wrong-ploidy"),LIMITS,()->{}));
    }
    @Test void absentOriginalPlFieldRemainsAbsentForBothOriginalReaders()throws Exception {
        for(String edition:List.of("1.1.1","2.0.1")) {
            var f=fixture("CSI",List.of(row(10,"GT:PL","0/1:30,0,40"),row(20000,"GT","0/0")),false);
            byte[] original=Files.readAllBytes(f.source.file()),index=Files.readAllBytes(f.source.index());
            var report=GlimpseVariantPreflight.inspect(task(f,true,"PL",false),edition,f.source,GlimpseVariantPreflight.Role.LIKELIHOODS,temporary.resolve("absent-pl-"+edition),LIMITS,()->{});
            assertEquals(2,report.sourceEligibleRows());assertEquals(1,report.missingLikelihoodCells());assertEquals(2,report.markers().records());
            assertFalse(read(f).get(1).hasFormat("PL"));assertNull(read(f).get(1).likelihood("PL",0));
            assertArrayEquals(original,Files.readAllBytes(f.source.file()));assertArrayEquals(index,Files.readAllBytes(f.source.index()));
        }
    }
    @Test void absentOriginalGlFieldRemainsAbsentWithoutAnInventedLikelihoodVector()throws Exception {
        for(String edition:List.of("1.1.1","2.0.1")) {
            var f=fixture("TBI",List.of(row(10,"GT","0|1")),false);byte[] original=Files.readAllBytes(f.source.file());
            var report=GlimpseVariantPreflight.inspect(task(f,true,"GL",false),edition,f.source,GlimpseVariantPreflight.Role.LIKELIHOODS,temporary.resolve("absent-gl-"+edition),LIMITS,()->{});
            assertEquals(1,report.missingLikelihoodCells());assertEquals(1,report.markers().records());assertNull(read(f).get(0).likelihood("GL",0));assertArrayEquals(original,Files.readAllBytes(f.source.file()));
        }
    }
    @Test void changedMarkerLedgerIsNeverAdmittedAsAnOriginalPopulation()throws Exception {
        var f=fixture("CSI",List.of(row(10,"GT","0|1")),false);
        var v=GlimpseVariantPreflight.inspect(task(f,true,"PL",false),"1.1.1",f.source,GlimpseVariantPreflight.Role.REFERENCE,temporary.resolve("changed-markers"),LIMITS,()->{});
        Files.write(v.markers().path(),new byte[]{1,2,3});assertThrows(IOException.class,()->v.markers().open(()->{}));
    }
    @Test void readsAllTbiRowsAndRequiredLikelihoodsWithoutEditingOriginalBytes()throws Exception {
        var f=fixture("TBI",List.of(row(10,"GT:PL","0|1:30,0,40"),row(20000,"GT:PL","0/0:0,50,100")),false);
        byte[] original=Files.readAllBytes(f.source.file()),index=Files.readAllBytes(f.source.index());var rows=read(f);
        assertEquals(2,rows.size());assertArrayEquals(new int[]{2,5},rows.get(0).genotypes().codes());assertArrayEquals(new int[]{30,0,40},rows.get(0).likelihood("PL",0));
        assertArrayEquals(new int[]{1},rows.get(0).integerInfo("AC"));assertArrayEquals(original,Files.readAllBytes(f.source.file()));assertArrayEquals(index,Files.readAllBytes(f.source.index()));
    }
    @Test void readsCsiMixedMissingAndFloatLikelihoodTokensAsDiagnosticsOnly()throws Exception {
        var f=fixture("CSI",List.of(row(10,"GT:GL",".:.,-Inf,NaN"),row(100000,"GT:GL","1:0.0,-1.25")),true);var rows=read(f);
        assertArrayEquals(new int[]{0},rows.get(0).genotypes().codes());int[] values=rows.get(0).likelihood("GL",0);
        assertEquals(0x7f800001,values[0]);assertEquals(Float.NEGATIVE_INFINITY,Float.intBitsToFloat(values[1]));assertTrue(Float.isNaN(Float.intBitsToFloat(values[2])));
        assertEquals(1,rows.get(1).genotypes().width());
    }
    @Test void handlesUtf8AndLongRecordsAcrossFinalizedBgzfBlocks()throws Exception {
        String line=row(10,"GT:PL","0|1:0,1,2").replace("AC=1;AN=2","AC=1;AN=2;X=µ"+"A".repeat(140000));
        assertEquals(1,read(fixture("CSI",List.of(line),true)).size());
    }
    @Test void validatesLongSpanInteriorAndKeepsLiteralCoordinates()throws Exception {
        var f=fixture("TBI",List.of(row(10,"GT:PL","0|1:0,1,2").replace("AC=1;AN=2","END=50000;AC=1;AN=2"),row(60000,"GT:PL","0|0:0,1,2")),false);
        assertEquals(49991,read(f).get(0).referenceLength);
    }
    @Test void permitsEmptyIndexedContigAsTransportWithoutClaimingAnImputationResult()throws Exception { assertTrue(read(fixture("CSI",List.of(),false)).isEmpty()); }
    @Test void refusesLateBadBodyWithoutReturningACompletedPrefix()throws Exception {
        var f=fixture("CSI",List.of(row(10,"GT:PL","0|1:0,1,2"),row(20,"GT:PL","0|1:0,1,2").replace("chr22\t20","chr22\tbroken")),false);
        assertThrows(IOException.class,()->read(f));
    }
    @Test void refusesIndexRecordCountMismatch()throws Exception {
        var f=fixture("CSI",List.of(row(10,"GT:PL","0|1:0,1,2")),false);byte[] raw=f.index.clone();ByteBuffer.wrap(raw).order(ByteOrder.LITTLE_ENDIAN).putLong(f.countOffset,2);
        try(var out=new BlockCompressedOutputStream(f.source.index().toFile())) { out.write(raw); }
        assertThrows(IOException.class,()->read(f));
    }
    @Test void refusesIndexEditionSubstitutionAndMalformedIndexTails()throws Exception {
        var f=fixture("TBI",List.of(row(10,"GT:PL","0|1:0,1,2")),false);
        assertThrows(IOException.class,()->new GlimpseVcfIndex.Audit(f.source.file(),f.source.index(),"CSI",GlimpseVariants.indexLimits(LIMITS),()->{}));
        try(var out=new BlockCompressedOutputStream(f.source.index().toFile())) { out.write(f.index);out.write(1); }
        assertThrows(IOException.class,()->read(f));
    }
    @Test void eofIsRequiredAndCancellationClosesTheOriginalStream()throws Exception {
        var f=fixture("CSI",List.of(row(10,"GT:PL","0|1:0,1,2")),false);var audit=new GlimpseVcfIndex.Audit(f.source.file(),f.source.index(),"CSI",GlimpseVariants.indexLimits(LIMITS),()->{});
        try(var lines=new GlimpseBgzfLines(f.source.file(),10000000,200000,64000000,()->{})) { assertNotNull(lines.next());assertThrows(IOException.class,()->audit.finish(lines)); }
        var calls=new AtomicInteger();assertThrows(CancellationException.class,()-> {
            try(var lines=new GlimpseBgzfLines(f.source.file(),10000000,200000,64000000,()-> { if(calls.incrementAndGet()>2)throw new CancellationException(); })) { while(lines.next()!=null) { /* no prefix */ } }
        });
    }
}
