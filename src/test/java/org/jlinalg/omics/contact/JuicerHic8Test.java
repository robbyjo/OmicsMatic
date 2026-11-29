/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.omics.contact;
import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.zip.DeflaterOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class JuicerHic8Test {
    @TempDir Path temporary;
    private static final JuicerHic8.Limits LIMITS = new JuicerHic8.Limits(1000000,10000,10000,10000,10000,10000,10000);
    private static final long NAN = 0x7ff8000000000042L;
    private static final class LE {
        final ByteArrayOutputStream bytes = new ByteArrayOutputStream(); final DataOutputStream out = new DataOutputStream(bytes);
        LE integer(int value) throws IOException { out.writeInt(Integer.reverseBytes(value)); return this; }
        LE longValue(long value) throws IOException { out.writeLong(Long.reverseBytes(value)); return this; }
        LE shortValue(int value) throws IOException { out.writeShort(Short.reverseBytes((short)value)); return this; }
        LE octet(int value) throws IOException { out.writeByte(value); return this; }
        LE string(String value) throws IOException { out.write(value.getBytes(StandardCharsets.UTF_8)); out.writeByte(0); return this; }
        LE floating(float value) throws IOException { return integer(Float.floatToRawIntBits(value)); }
        LE real(double value) throws IOException { return longValue(Double.doubleToRawLongBits(value)); }
        LE raw(byte[] value) throws IOException { out.write(value); return this; }
        byte[] data() { return bytes.toByteArray(); }
    }
    private static byte[] compressed(int representation, boolean floating) throws IOException {
        LE block = new LE(); block.integer(representation==1?3:2).integer(0).integer(0).octet(floating?1:0).octet(representation);
        if (representation==1) {
            block.shortValue(2).shortValue(0).shortValue(2).shortValue(0);
            if(floating)block.floating(1.25f);else block.shortValue(10);
            block.shortValue(1);if(floating)block.floating(40000.5f);else block.shortValue(20);
            block.shortValue(1).shortValue(1).shortValue(0);if(floating)block.floating(2.5f);else block.shortValue(30);
        } else {
            block.integer(4).shortValue(2);
            if(floating)block.floating(1.5f).floating(Float.NaN).floating(Float.NaN).floating(40000.25f);
            else block.shortValue(2).shortValue(Short.MIN_VALUE).shortValue(Short.MIN_VALUE).shortValue(3);
        }
        ByteArrayOutputStream zipped = new ByteArrayOutputStream();
        try(DeflaterOutputStream out = new DeflaterOutputStream(zipped)){out.write(block.data());}return zipped.toByteArray();
    }
    private static byte[] header(long footer) throws IOException {
        return new LE().string("HIC").integer(8).longValue(footer).string("generated-v8").integer(1).string("statistics").string("α\nsecond line")
            .integer(3).string("All").integer(1).string("chrA").integer(200).string("chrB").integer(200).integer(1).integer(50).integer(0).data();
    }
    private static byte[] matrix(long block, int length) throws IOException {
        return new LE().integer(1).integer(2).integer(1).string("BP").integer(0).floating(60).integer(0).floating(0).floating(0)
            .integer(50).integer(4).integer(2).integer(1).integer(0).longValue(block).integer(length).data();
    }
    private static byte[] rawExpected() throws IOException {
        return new LE().integer(1).string("BP").integer(50).integer(2).real(1.0).longValue(NAN).integer(2).integer(1).real(1.25).integer(2).longValue(NAN).data();
    }
    private static byte[] normalizedExpected() throws IOException {
        return new LE().integer(1).string("SCALE").string("BP").integer(50).integer(2).real(2.0).longValue(NAN).integer(1).integer(1).real(0.75).data();
    }
    private static byte[] normalizationIndex(long data) throws IOException {
        return new LE().integer(1).string("SCALE").integer(1).string("BP").integer(50).longValue(data).integer(28).data();
    }
    private Path fixture(int representation, boolean floating) throws IOException {
        byte[] block=compressed(representation,floating);int headerSize=header(0).length,matrixSize=matrix(0,block.length).length;long footer=headerSize+matrixSize+(long)block.length;
        byte[] legacy=new LE().integer(1).string("1_2").longValue(headerSize).integer(matrixSize).raw(rawExpected()).data();
        byte[] normalized=normalizedExpected();long vectorPosition=footer+4+legacy.length+normalized.length+normalizationIndex(0).length;
        byte[] data=new LE().raw(header(footer)).raw(matrix(headerSize+matrixSize,block.length)).raw(block).integer(legacy.length).raw(legacy).raw(normalized).raw(normalizationIndex(vectorPosition)).integer(3).real(1).longValue(NAN).real(2).data();
        return Files.write(temporary.resolve("fixture-"+representation+"-"+floating+".hic"),data);
    }
    private static List<String> records(JuicerHic8 file, JuicerHic8.Zoom zoom) throws IOException {
        List<String> data=new ArrayList<>();file.visitRecords(zoom,(x,y,bits)->data.add(x+","+y+","+Float.intBitsToFloat(bits)));return data;
    }
    @Test void completeHeaderMatrixAndLiteralUtf8MetadataAreRetained() throws Exception {
        try(var file=new JuicerHic8(fixture(1,false),LIMITS)){
            assertEquals("generated-v8",file.header().genomeId());assertEquals("α\nsecond line",file.header().attributes().get("statistics"));assertEquals("chrA",file.header().chromosomes().get(1).name());assertEquals(List.of(50),file.header().basePairResolutions());assertTrue(file.header().fragmentResolutions().isEmpty());
            assertEquals(1,file.matrices().size());assertEquals("1_2",file.matrices().get(0).key());assertEquals(Float.floatToRawIntBits(60),file.matrices().get(0).zooms().get(0).sumCountsBits());
        }
    }
    @Test void sparseShortRecordsKeepEveryCountAndCoordinate() throws Exception {
        try(var file=new JuicerHic8(fixture(1,false),LIMITS)){
            var zoom=file.matrices().get(0).zooms().get(0);assertEquals(List.of("0,0,10.0","1,0,20.0","0,1,30.0"),records(file,zoom));
            var count=file.visitRecords(zoom,(x,y,bits)->{});assertEquals(3,count.records());assertEquals(1,count.sparseShortBlocks());
        }
    }
    @Test void sparseFloatingCountsAreNotRoundedToIntegers() throws Exception {
        try(var file=new JuicerHic8(fixture(1,true),LIMITS)){
            var zoom=file.matrices().get(0).zooms().get(0);assertEquals(List.of("0,0,1.25","1,0,40000.5","0,1,2.5"),records(file,zoom));assertEquals(1,file.visitRecords(zoom,(x,y,bits)->{}).sparseFloatBlocks());
        }
    }
    @Test void denseShortSentinelsAreMissingCells() throws Exception {
        try(var file=new JuicerHic8(fixture(2,false),LIMITS)){
            var zoom=file.matrices().get(0).zooms().get(0);assertEquals(List.of("0,0,2.0","1,1,3.0"),records(file,zoom));var census=file.visitRecords(zoom,(x,y,bits)->{});assertEquals(2,census.denseMissingCells());assertEquals(1,census.denseShortBlocks());
        }
    }
    @Test void denseFloatNanSentinelsAreMissingCells() throws Exception {
        try(var file=new JuicerHic8(fixture(2,true),LIMITS)){
            var zoom=file.matrices().get(0).zooms().get(0);assertEquals(List.of("0,0,1.5","1,1,40000.25"),records(file,zoom));var census=file.visitRecords(zoom,(x,y,bits)->{});assertEquals(2,census.denseMissingCells());assertEquals(1,census.denseFloatBlocks());
        }
    }
    @Test void everyExpectedVectorAndChromosomeFactorKeepsRawIeeeBits() throws Exception {
        try(var file=new JuicerHic8(fixture(1,false),LIMITS)){
            assertEquals(2,file.expectedValues().size());var raw=file.expectedValues().get(0);assertEquals("NONE_BP_50",raw.key());assertArrayEquals(new long[]{Double.doubleToRawLongBits(1),NAN},file.readExpectedBits(raw));assertEquals(NAN,raw.chromosomeFactorBits().get(2));
            var normalized=file.expectedValues().get(1);assertEquals("SCALE_BP_50",normalized.key());assertArrayEquals(new long[]{Double.doubleToRawLongBits(2),NAN},file.readExpectedBits(normalized));
        }
    }
    @Test void normalizationVectorsKeepLengthAndNanPayloadWithoutZeroFilling() throws Exception {
        try(var file=new JuicerHic8(fixture(1,false),LIMITS)){
            assertEquals(1,file.normalizations().size());var vector=file.normalizations().get(0);assertEquals("SCALE_1_BP_50",vector.key());assertArrayEquals(new long[]{Double.doubleToRawLongBits(1),NAN,Double.doubleToRawLongBits(2)},file.readNormalizationBits(vector));
        }
    }
    @Test void intentionallyAbsentNormalizationKeepsEveryRawRecordAndExpectedValue() throws Exception {
        Path path=fixture(1,true);byte[] data=Files.readAllBytes(path);long end;
        try(var file=new JuicerHic8(path,LIMITS)){long footer=file.header().footerPosition();int n=java.nio.ByteBuffer.wrap(data,(int)footer,4).order(java.nio.ByteOrder.LITTLE_ENDIAN).getInt();end=footer+4+n;}
        Files.write(path,Arrays.copyOf(data,(int)end));
        try(var file=new JuicerHic8(path,LIMITS)){
            assertEquals(List.of("0,0,1.25","1,0,40000.5","0,1,2.5"),records(file,file.matrices().get(0).zooms().get(0)));
            assertEquals(1,file.expectedValues().size());assertEquals("NONE_BP_50",file.expectedValues().get(0).key());assertTrue(file.normalizations().isEmpty());
        }
        Files.write(path,Arrays.copyOf(data,(int)end+4));assertThrows(IOException.class,()->new JuicerHic8(path,LIMITS));
    }
    @Test void wrongVersionAndTruncatedFilesAreRefused() throws Exception {
        Path path=fixture(1,false);byte[] original=Files.readAllBytes(path);byte[] changed=original.clone();changed[4]=9;Files.write(path,changed);assertThrows(IOException.class,()->new JuicerHic8(path,LIMITS));Files.write(path,Arrays.copyOf(original,16));assertThrows(IOException.class,()->new JuicerHic8(path,LIMITS));
    }
    @Test void oversizedWholeFilesAndMetadataCannotAdmitAPrefix() throws Exception {
        Path path=fixture(1,false);assertThrows(IOException.class,()->new JuicerHic8(path,new JuicerHic8.Limits(10,10000,10000,10000,10000,10000,10000)));assertThrows(IOException.class,()->new JuicerHic8(path,new JuicerHic8.Limits(1000000,1,10000,10000,10000,10000,10000)));
    }
    @Test void wholeBlockAndVectorCapacitiesAreExplicit() throws Exception {
        Path path=fixture(1,false);assertThrows(IOException.class,()->new JuicerHic8(path,new JuicerHic8.Limits(1000000,10000,10000,1,10000,10000,10000)));
        try(var file=new JuicerHic8(path,new JuicerHic8.Limits(1000000,10000,2,10000,10000,10000,10000))){assertThrows(IOException.class,()->file.visitRecords(file.matrices().get(0).zooms().get(0),(x,y,bits)->{}));}
        try(var file=new JuicerHic8(path,new JuicerHic8.Limits(1000000,10000,10000,10000,10000,10,10000))){assertThrows(IOException.class,()->file.visitRecords(file.matrices().get(0).zooms().get(0),(x,y,bits)->{}));}
    }
    @Test void zlibCorruptionIsRefused() throws Exception {
        Path path=fixture(1,false);long position;try(var file=new JuicerHic8(path,LIMITS)){position=file.matrices().get(0).zooms().get(0).blocks().get(0).position();}
        byte[] raw=Files.readAllBytes(path);raw[(int)position]^=127;Files.write(path,raw);try(var file=new JuicerHic8(path,LIMITS)){assertThrows(IOException.class,()->records(file,file.matrices().get(0).zooms().get(0)));}
    }
    @Test void invalidCapacitiesAreRejected() {assertThrows(IllegalArgumentException.class,()->new JuicerHic8.Limits(0,1,1,1,1,1,1));}
}
