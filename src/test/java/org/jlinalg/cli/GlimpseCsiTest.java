/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.samtools.util.BlockCompressedOutputStream;
import java.io.*;
import java.nio.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

final class GlimpseCsiTest {
    @TempDir Path temporary;
    private record Pair(Path bcf,Path csi,byte[] index,int secondBinOffset,int firstLinearOffset,int metadataCountOffset) { }
    private static final GlimpseCsi.Limits LIMITS=new GlimpseCsi.Limits(10000000,10000000,10000000,10,100,100,100,100000,100000);
    private static void i32(OutputStream out,long value)throws IOException { out.write(ByteBuffer.allocate(4).order(ByteOrder.LITTLE_ENDIAN).putInt((int)value).array()); }
    private static void i64(OutputStream out,long value)throws IOException { out.write(ByteBuffer.allocate(8).order(ByteOrder.LITTLE_ENDIAN).putLong(value).array()); }
    private static byte[] record(int position)throws IOException { return record(position,1); }
    private static byte[] record(int position,int referenceLength) throws IOException {
        var shared=new ByteArrayOutputStream();i32(shared,0);i32(shared,position-1);i32(shared,referenceLength);i32(shared,0x7f800001);i32(shared,2L<<16);i32(shared,0x01000001);
        shared.write(new byte[]{0x17,'.'});
        if(referenceLength<15)shared.write((referenceLength<<4)|7);
        else { shared.write(0xf7);shared.write(0x13);i32(shared,referenceLength); }
        shared.write("A".repeat(referenceLength).getBytes(StandardCharsets.US_ASCII));shared.write(new byte[]{0x17,'C',0x11,0});
        byte[] individual={0x11,1,0x21,2,5};var out=new ByteArrayOutputStream();i32(out,shared.size());i32(out,individual.length);shared.writeTo(out);out.write(individual);return out.toByteArray();
    }
    private Pair pair(boolean gzipIndex)throws Exception {
        Path bcf=temporary.resolve(UUID.randomUUID()+".bcf"),csi=Path.of(bcf+".csi");
        String header="##fileformat=VCFv4.2\n##contig=<ID=chr22,length=1000000,IDX=0>\n##FILTER=<ID=PASS,Description=\"All filters passed\",IDX=0>\n##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\",IDX=1>\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tsample\n";
        long first,second,endFirst;
        try(var out=new BlockCompressedOutputStream(bcf.toFile())) {
            out.write(new byte[]{'B','C','F',2,2});byte[] h=(header+'\0').getBytes(StandardCharsets.UTF_8);i32(out,h.length);out.write(h);
            first=out.getFilePointer();out.write(record(20));endFirst=out.getFilePointer();second=out.getFilePointer();out.write(record(20000));
        }
        long end=(Files.size(bcf)-28)<<16;var bytes=new ByteArrayOutputStream();bytes.write(new byte[]{'C','S','I',1});
        i32(bytes,14);i32(bytes,6);i32(bytes,0);i32(bytes,1);i32(bytes,3);
        i32(bytes,37449);int linear=bytes.size();i64(bytes,first);i32(bytes,1);i64(bytes,first);i64(bytes,endFirst);
        int secondBin=bytes.size();i32(bytes,37450);i64(bytes,second);i32(bytes,1);i64(bytes,second);i64(bytes,end);
        i32(bytes,299594);i64(bytes,0);i32(bytes,2);i64(bytes,first);i64(bytes,end);int count=bytes.size();i64(bytes,2);i64(bytes,0);i64(bytes,0);
        byte[] index=bytes.toByteArray();write(csi,index,gzipIndex);return new Pair(bcf,csi,index,secondBin,linear,count);
    }
    private static void write(Path path,byte[] bytes,boolean gzip)throws IOException {
        if(gzip)try(var out=new GZIPOutputStream(Files.newOutputStream(path))){out.write(bytes);}
        else Files.write(path,bytes);
    }
    private Pair longPair(boolean endpointsOnly,boolean wrongInteriorLinear)throws Exception {
        Path bcf=temporary.resolve(UUID.randomUUID()+".bcf"),csi=Path.of(bcf+".csi");
        var source=pair(false);byte[] header;
        try(var in=new htsjdk.samtools.util.BlockCompressedInputStream(source.bcf.toFile())) {
            byte[] first=in.readNBytes(9);int length=ByteBuffer.wrap(first,5,4).order(ByteOrder.LITTLE_ENDIAN).getInt();
            var out=new ByteArrayOutputStream();out.write(first);out.write(in.readNBytes(length));header=out.toByteArray();
        }
        long begin,endFirst,second;
        try(var out=new BlockCompressedOutputStream(bcf.toFile())) {
            out.write(header);begin=out.getFilePointer();out.write(record(20,40001));endFirst=out.getFilePointer();second=endFirst;out.write(record(100000));
        }
        long end=(Files.size(bcf)-28)<<16;var bytes=new ByteArrayOutputStream();bytes.write(new byte[]{'C','S','I',1});
        i32(bytes,14);i32(bytes,6);i32(bytes,0);i32(bytes,1);i32(bytes,3+(endpointsOnly||wrongInteriorLinear?1:0));
        for(int bin:endpointsOnly?new int[]{37449,37451}:new int[]{4681}) {
            i32(bytes,bin);i64(bytes,begin);i32(bytes,1);i64(bytes,begin);i64(bytes,endFirst);
        }
        if(wrongInteriorLinear) { i32(bytes,37450);i64(bytes,second);i32(bytes,1);i64(bytes,second);i64(bytes,end); }
        i32(bytes,37455);i64(bytes,second);i32(bytes,1);i64(bytes,second);i64(bytes,end);
        i32(bytes,299594);i64(bytes,0);i32(bytes,2);i64(bytes,begin);i64(bytes,end);int count=bytes.size();i64(bytes,2);i64(bytes,0);i64(bytes,0);
        byte[] raw=bytes.toByteArray();write(csi,raw,false);return new Pair(bcf,csi,raw,0,0,count);
    }
    private static GlimpseCsi.Report audit(Pair pair,GlimpseCsi.Limits limits)throws IOException {
        try(var index=GlimpseCsi.open(pair.bcf,pair.csi,limits,()->{})) {
            var report=ShapeitBcf.read(pair.bcf,ShapeitBcf.Limits.defaults(),new ShapeitBcf.Visitor() {
                @Override public void header(ShapeitBcf.HeaderView h)throws IOException { index.header(h); }
                @Override public void row(ShapeitBcf.Row row)throws IOException { index.row(row); }
            },()->{});
            assertTrue(report.complete());return index.finish();
        }
    }
    @Test void auditsEveryOriginalRecordAgainstUncompressedAndGzippedCsi()throws Exception {
        for(boolean gzip:new boolean[]{false,true}) { var result=audit(pair(gzip),LIMITS);assertTrue(result.complete());assertEquals(2,result.records());assertEquals(3,result.bins()); }
    }
    @Test void laterWrongQueryBinCannotAdmitEarlierRecordPrefix()throws Exception {
        var p=pair(false);byte[] bad=p.index.clone();ByteBuffer.wrap(bad).order(ByteOrder.LITTLE_ENDIAN).putInt(p.secondBinOffset,37451);write(p.csi,bad,false);
        assertThrows(IOException.class,()->audit(p,LIMITS));
    }
    @Test void staleLinearOffsetIsRefusedEvenWhenChunkSpanCoversData()throws Exception {
        var p=pair(false);byte[] bad=p.index.clone();var b=ByteBuffer.wrap(bad).order(ByteOrder.LITTLE_ENDIAN);b.putLong(p.firstLinearOffset,b.getLong(p.firstLinearOffset)+1);write(p.csi,bad,false);
        assertThrows(IOException.class,()->audit(p,LIMITS));
    }
    @Test void completeMetadataCountMustMatchAllDecodedRecords()throws Exception {
        var p=pair(false);byte[] bad=p.index.clone();ByteBuffer.wrap(bad).order(ByteOrder.LITTLE_ENDIAN).putLong(p.metadataCountOffset,1);write(p.csi,bad,false);
        assertThrows(IOException.class,()->audit(p,LIMITS));
    }
    @Test void truncatedForeignAndTrailingIndexDataAreRefused()throws Exception {
        for(int kind=0;kind<3;kind++) {
            var p=pair(false);byte[] bad=kind==0?Arrays.copyOf(p.index,p.index.length-1):kind==1?p.index.clone():Arrays.copyOf(p.index,p.index.length+1);
            if(kind==1)bad[0]='T';write(p.csi,bad,false);assertThrows(IOException.class,()->audit(p,LIMITS));
        }
    }
    @Test void completeRecordAndInventoryCapacityAreEnforced()throws Exception {
        var p=pair(false);
        assertThrows(IOException.class,()->audit(p,new GlimpseCsi.Limits(10000000,10000000,10000000,10,100,100,1,100000,100000)));
        assertThrows(IOException.class,()->audit(p,new GlimpseCsi.Limits(10000000,10000000,10000000,10,2,100,100,100000,100000)));
        assertThrows(IOException.class,()->audit(p,new GlimpseCsi.Limits(10000000,10000000,100,10,100,100,100,100000,100000)));
    }
    @Test void corruptGzipCrcAndOutsideFileOffsetsAreRefused()throws Exception {
        var p=pair(true);byte[] bad=Files.readAllBytes(p.csi);bad[bad.length-8]^=1;Files.write(p.csi,bad);assertThrows(IOException.class,()->audit(p,LIMITS));
        var q=pair(false);bad=q.index.clone();ByteBuffer.wrap(bad).order(ByteOrder.LITTLE_ENDIAN).putLong(q.firstLinearOffset,Long.MAX_VALUE);write(q.csi,bad,false);
        assertThrows(IOException.class,()->audit(q,LIMITS));
    }
    @Test void fullLongAlleleSpanRequiresOneContainingQueryBin()throws Exception {
        assertTrue(audit(longPair(false,false),LIMITS).complete());
        assertThrows(IOException.class,()->audit(longPair(true,false),LIMITS));
    }
    @Test void interiorLinearOffsetCannotHideAnOverlappingLongRecord()throws Exception {
        assertThrows(IOException.class,()->audit(longPair(false,true),LIMITS));
    }
}
