/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.samtools.util.BlockCompressedOutputStream;
import java.io.*;
import java.nio.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.concurrent.CancellationException;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

/** Independent physical BCF fixtures exercise scientific whole-output admission. */
final class GlimpseOutputTest {
    @TempDir Path temporary;
    private static final GlimpseRequest.Limits LIMITS=new GlimpseRequest.Limits(120000,10,100000000,100000000,100000000,1000,10000,10,10000,200000,1000000,64000000,1000,10000,NextflowProcess.Limits.health());
    private static void i32(OutputStream out,int n)throws IOException { out.write(ByteBuffer.allocate(4).order(ByteOrder.LITTLE_ENDIAN).putInt(n).array()); }
    private static void text(OutputStream out,String value)throws IOException { byte[] bytes=value.getBytes(StandardCharsets.US_ASCII);out.write(bytes.length<<4|7);out.write(bytes); }
    private static int bits(float value) { return Float.floatToRawIntBits(value); }
    private static int[] probabilities() { return new int[]{bits(.333f),bits(.333f),bits(.333f),bits(.25f),bits(.75f),0x7f800002}; }
    private Path bcf(int[] positions,List<String> samples,boolean phased,boolean gp,int[] probabilities,int infoBits)throws Exception {
        return bcf(positions,samples,phased,gp,probabilities,infoBits,Collections.nCopies(positions.length,"C"));
    }
    private Path bcf(int[] positions,List<String> samples,boolean phased,boolean gp,int[] probabilities,int infoBits,List<String> alternates)throws Exception {
        Path bcf=temporary.resolve(UUID.randomUUID()+".bcf");
        String header="##fileformat=VCFv4.2\n##contig=<ID=chr22,length=100000,IDX=0>\n##FILTER=<ID=PASS,Description=\"Passed\",IDX=0>\n"
                +"##INFO=<ID=X,Number=1,Type=Float,Description=\"Original score\",IDX=1>\n"
                +"##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\",IDX=2>\n"
                +"##FORMAT=<ID=GP,Number=3,Type=Float,Description=\"Legacy GP\",IDX=3>\n"
                +"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t"+String.join("\t",samples)+"\n";
        try(var out=new BlockCompressedOutputStream(bcf.toFile())) {
            out.write(new byte[]{'B','C','F',2,2});byte[] bytes=(header+'\0').getBytes(StandardCharsets.UTF_8);i32(out,bytes.length);out.write(bytes);
            for(int i=0;i<positions.length;i++) {
                int position=positions[i];
                var shared=new ByteArrayOutputStream();i32(shared,0);i32(shared,position-1);i32(shared,1);i32(shared,0x7f800001);
                i32(shared,1|(2<<16));i32(shared,2|((gp?2:1)<<24));text(shared,"v"+position);text(shared,"A");text(shared,alternates.get(i));
                shared.write(new byte[]{0x11,0,0x11,1,0x15});i32(shared,infoBits);
                var individual=new ByteArrayOutputStream();individual.write(new byte[]{0x11,2,0x21,2,(byte)(phased?5:4),4,(byte)0x81});
                if(gp) { individual.write(new byte[]{0x11,3,0x35});for(int value:probabilities)i32(individual,value); }
                i32(out,shared.size());i32(out,individual.size());shared.writeTo(out);individual.writeTo(out);
            }
        }
        return bcf;
    }
    private Path bcf(int... positions)throws Exception { return bcf(positions,List.of("diploid","haploid"),true,true,probabilities(),bits(1)); }
    private GlimpseMarkers.Store expected(int... positions)throws Exception {
        return expected(positions,Collections.nCopies(positions.length,"C"));
    }
    private GlimpseMarkers.Store expected(int[] positions,List<String> alternates)throws Exception {
        try(var writer=new GlimpseMarkers.Writer(temporary.resolve(UUID.randomUUID()+".markers"),LIMITS,()->{})) {
            for(int i=0;i<positions.length;i++)writer.row(new GlimpseMarkers.Marker(positions[i],"A",alternates.get(i),true));return writer.finish();
        }
    }
    private GlimpseRequest.Task task() {
        var source=new GlimpseRequest.Variants(temporary.resolve("reference.bcf"),temporary.resolve("reference.bcf.csi"),"BCF2_2","CSI");
        var target=new GlimpseRequest.Target(GlimpseRequest.TargetKind.LIKELIHOODS,source,List.of(new GlimpseRequest.Sample("diploid",2),new GlimpseRequest.Sample("haploid",1)),List.of());
        var settings=new GlimpseRequest.Settings(15052011,1,"RECURSIVE",Map.of(),Map.of(),"PL",false,false,false,false,null,null,Map.of());
        return new GlimpseRequest.Task("cohort","chr22","GRCh38",source,null,GlimpseRequest.MapPolicy.SOURCE_CONSTANT_RATE,null,GlimpseRequest.AllelePolicy.UNASSESSED,target,settings);
    }
    private GlimpseOutput.Report inspect(Path bcf,GlimpseMarkers.Store expected)throws Exception { return GlimpseOutput.inspect(bcf,task(),expected,null,true,true,LIMITS,()->{}); }
    @Test void completeMixedPloidyAndQuantizedGpAreAdmittedWithoutNormalization()throws Exception {
        Path bcf=bcf(10,20000,60000);byte[] original=Files.readAllBytes(bcf);var result=inspect(bcf,expected(10,20000,60000));
        assertTrue(result.complete());assertEquals(3,result.records());assertEquals(6,result.genotypeCells());assertEquals(3,result.phasedDiploidCells());assertFalse(result.originalIndex());assertArrayEquals(original,Files.readAllBytes(bcf));
        assertTrue(inspect(bcf,expected(10,20000,60000)).originalIndex());
    }
    @Test void aMissingLateRecordCannotBecomeACompletedPrefix()throws Exception { assertThrows(IOException.class,()->inspect(bcf(10,20000),expected(10,20000,60000))); }
    @Test void anExtraOrReorderedRecordCannotBeAdmitted()throws Exception {
        assertThrows(IOException.class,()->inspect(bcf(10,20000,60000),expected(10,20000)));
        assertThrows(IOException.class,()->inspect(bcf(20000,10),expected(10,20000)));
    }
    @Test void originalSameCoordinateAlleleOrderIsPreservedWhileEveryOccurrenceIsChecked()throws Exception {
        int[] positions={10,10,10,20000};
        Path bcf=bcf(positions,List.of("diploid","haploid"),true,true,probabilities(),bits(1),List.of("G","C","C","T"));
        byte[] original=Files.readAllBytes(bcf);
        assertEquals(4,inspect(bcf,expected(positions,List.of("C","G","C","T"))).records());
        assertArrayEquals(original,Files.readAllBytes(bcf));
    }
    @Test void duplicateAlleleMultiplicityCannotBeReplacedByAnotherAlleleAtTheSamePosition()throws Exception {
        Path bcf=bcf(new int[]{10,10},List.of("diploid","haploid"),true,true,probabilities(),bits(1),List.of("G","G"));
        assertThrows(IOException.class,()->inspect(bcf,expected(new int[]{10,10},List.of("C","G"))));
        assertThrows(IOException.class,()->inspect(bcf(10,10,10),expected(10,10)));
        assertThrows(IOException.class,()->inspect(bcf(10,10),expected(10,10,10)));
    }
    @Test void advancingToAnotherCoordinateCannotHideAnUnconsumedAlleleOccurrence()throws Exception {
        Path bcf=bcf(new int[]{10,20000},List.of("diploid","haploid"),true,true,probabilities(),bits(1),List.of("G","T"));
        IOException failure=assertThrows(IOException.class,()->inspect(bcf,expected(new int[]{10,10,20000},List.of("C","G","T"))));
        assertTrue(failure.getMessage().contains("omits declared allele occurrences at position 10"));
    }
    @Test void completeSampleOrderMustMatchTheExplicitCohort()throws Exception {
        Path bcf=bcf(new int[]{10},List.of("haploid","diploid"),true,true,probabilities(),bits(1));assertThrows(IOException.class,()->inspect(bcf,expected(10)));
    }
    @Test void unphasedStageAndGtOnlySolveHaveDifferentAdmissionRequirements()throws Exception {
        Path unphased=bcf(new int[]{10},List.of("diploid","haploid"),false,true,probabilities(),bits(1));
        assertThrows(IOException.class,()->inspect(unphased,expected(10)));
        assertEquals(1,GlimpseOutput.inspect(unphased,task(),expected(10),null,false,true,LIMITS,()->{}).records());
        Path solved=bcf(new int[]{10},List.of("diploid","haploid"),true,false,probabilities(),bits(1));
        assertThrows(IOException.class,()->inspect(solved,expected(10)));
        assertEquals(1,GlimpseOutput.inspect(solved,task(),expected(10),null,true,false,LIMITS,()->{}).records());
    }
    @Test void missingNonfiniteOrOutsideUnitProbabilitiesRefuseTheWholeOutput()throws Exception {
        for(int invalid:new int[]{0x7f800001,bits(Float.NaN),bits(Float.POSITIVE_INFINITY),bits(-.01f),bits(1.01f)}) {
            int[] probabilities=probabilities();probabilities[0]=invalid;
            Path bcf=bcf(new int[]{10,20000},List.of("diploid","haploid"),true,true,probabilities,bits(1));byte[] original=Files.readAllBytes(bcf);
            assertThrows(IOException.class,()->inspect(bcf,expected(10,20000)));assertArrayEquals(original,Files.readAllBytes(bcf));
        }
    }
    @Test void nonfiniteInfoIsNotHiddenByValidGtAndGp()throws Exception {
        Path bcf=bcf(new int[]{10},List.of("diploid","haploid"),true,true,probabilities(),bits(Float.NaN));assertThrows(IOException.class,()->inspect(bcf,expected(10)));
    }
    @Test void aChunkIncludesItsInputBufferButConsumesTheWholeExpectedLedger()throws Exception {
        var ledger=expected(10,20000,60000);Path bcf=bcf(20000);
        assertEquals(1,GlimpseOutput.inspect(bcf,task(),ledger,new GlimpseChunks.Region("chr22",10000,30000),true,true,LIMITS,()->{}).records());
        try(var out=Files.newOutputStream(ledger.path(),StandardOpenOption.APPEND)) { out.write(1); }
        assertThrows(IOException.class,()->GlimpseOutput.inspect(bcf,task(),ledger,new GlimpseChunks.Region("chr22",10000,30000),true,true,LIMITS,()->{}));
    }
    @Test void emptyOrCancelledOutputsNeverComplete()throws Exception {
        assertThrows(IOException.class,()->inspect(bcf(),expected()));
        Path bcf=bcf(10);var markers=expected(10);
        assertThrows(CancellationException.class,()->GlimpseOutput.inspect(bcf,task(),markers,null,true,true,LIMITS,()->{throw new CancellationException();}));
    }
}
