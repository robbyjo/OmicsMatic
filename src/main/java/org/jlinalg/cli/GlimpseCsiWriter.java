/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.samtools.util.BlockCompressedOutputStream;
import java.io.*;
import java.nio.file.*;
import java.util.*;

/** Complete BCF CSI writer: coordinate-sorted records, real BGZF virtual offsets. */
final class GlimpseCsiWriter implements AutoCloseable {
    private static final int SHIFT=14,DEPTH=6,LEAVES=1<<(DEPTH*3);
    private static final long METADATA=(((1L<<(3*(DEPTH+1)))-1)/7)+1;
    private static final class Bin {
        final long genomicStart;
        final ArrayList<long[]> chunks=new ArrayList<>();
        Bin(long genomicStart) { this.genomicStart=genomicStart; }
    }
    private final BlockCompressedOutputStream out;
    private final GlimpseCsi.Limits limits;
    private final Runnable check;
    private final int references;
    private final TreeMap<Long,Bin> bins=new TreeMap<>();
    private final long[] linear=new long[LEAVES];
    private final int[] next=new int[LEAVES+1];
    private int current=-1,position=-1;
    private long firstOffset,lastOffset,records,allRecords,binsTotal,chunksTotal;
    private boolean finished;
    GlimpseCsiWriter(Path destination,int references,GlimpseCsi.Limits limits,Runnable check)throws IOException {
        this.references=references;this.limits=limits;this.check=check;
        if(references<1||references>limits.references()||3L*LEAVES*4>limits.retainedBytes()/2)
            throw new IOException("Complete CSI reference/linear-offset memory exceeds declared capacity");
        out=new BlockCompressedOutputStream(Files.newOutputStream(destination,StandardOpenOption.CREATE_NEW),destination.toFile());
        out.write(new byte[]{'C','S','I',1});i32(SHIFT);i32(DEPTH);i32(0);i32(references);reset();
    }
    private void reset() { bins.clear();Arrays.fill(linear,0);for(int i=0;i<next.length;i++)next[i]=i;position=-1;records=0;firstOffset=lastOffset=0; }
    private int unset(int n) { int root=n;while(next[root]!=root)root=next[root];while(next[n]!=n) { int value=next[n];next[n]=root;n=value; }return root; }
    private void i32(long n)throws IOException { for(int i=0;i<4;i++)out.write((int)(n>>>(8*i))&255); }
    private void i64(long n)throws IOException { for(int i=0;i<8;i++)out.write((int)(n>>>(8*i))&255); }
    private void flushReference()throws IOException {
        if(current<0)return;check.run();
        if(bins.isEmpty()) { i32(0);return; }
        i32(bins.size()+1);
        for(var entry:bins.entrySet()) {
            check.run();Bin bin=entry.getValue();i32(entry.getKey());i64(linear[(int)(bin.genomicStart>>>SHIFT)]);i32(bin.chunks.size());
            for(long[] chunk:bin.chunks) { i64(chunk[0]);i64(chunk[1]); }
        }
        i32(METADATA);i64(0);i32(2);i64(firstOffset);i64(lastOffset);i64(records);i64(0);
    }
    void record(int rid,int zeroPosition,int referenceLength,long start,long end)throws IOException {
        check.run();long last=(long)zeroPosition+referenceLength-1;
        if(finished||rid<0||rid>=references||rid<current||zeroPosition<0||referenceLength<1||last>=(1L<<(SHIFT+DEPTH*3))||start<0||end<start)
            throw new IOException("Invalid or unsorted complete BCF CSI record");
        while(current<rid) { flushReference();current++;reset(); }
        if(zeroPosition<position||records>0&&start<lastOffset)throw new IOException("BCF CSI genomic/physical order differs");
        position=zeroPosition;if(records++==0)firstOffset=start;lastOffset=end;
        if(++allRecords>limits.records())throw new IOException("Whole CSI record capacity exceeded");
        for(int leaf=unset(zeroPosition>>>SHIFT);leaf<=(last>>>SHIFT);leaf=unset(leaf)) {
            check.run();linear[leaf]=start;next[leaf]=unset(leaf+1);
        }
        long bin=0,genomicStart=0;
        for(int level=DEPTH;level>=0;level--) {
            int shift=SHIFT+3*(DEPTH-level);
            if(((long)zeroPosition>>>shift)==(last>>>shift)) {
                bin=(((1L<<(3*level))-1)/7)+((long)zeroPosition>>>shift);
                genomicStart=((long)zeroPosition>>>shift)<<shift;break;
            }
        }
        Bin value=bins.get(bin);
        if(value==null) {
            if(++binsTotal+references>limits.bins())throw new IOException("Whole CSI bin capacity exceeded");
            value=new Bin(genomicStart);bins.put(bin,value);
        }
        long[] previous=value.chunks.isEmpty()?null:value.chunks.get(value.chunks.size()-1);
        if(previous!=null&&(start<=previous[1]||(start>>>16)==(previous[1]>>>16)))previous[1]=end;
        else {
            if(++chunksTotal+2L*references>limits.chunks()||binsTotal*256+chunksTotal*48+3L*LEAVES*4>limits.retainedBytes()/2)
                throw new IOException("Whole CSI chunk/retained capacity exceeded");
            value.chunks.add(new long[]{start,end});
        }
        if(out.getFilePointer()>>>16>limits.fileBytes())throw new IOException("Whole CSI compressed byte capacity exceeded");
    }
    void finish()throws IOException {
        if(finished)throw new IOException("CSI already finished");
        while(current<references) { flushReference();current++;reset(); }
        i64(0);finished=true;
    }
    static void build(Path bcf,Path csi,ShapeitBcf.Limits raw,GlimpseCsi.Limits limits,Runnable check)throws IOException {
        // Writer-buffer virtual offsets are not final block addresses. Build only
        // from a closed BCF, independently matching all physical record bytes.
        GlimpseBcfWire[] physical={null};GlimpseCsiWriter[] writer={null};
        try {
            var report=ShapeitBcf.read(bcf,raw,new ShapeitBcf.Visitor() {
                @Override public void header(ShapeitBcf.HeaderView header)throws IOException {
                    int count=Math.addExact(Collections.max(header.contigs().keySet()),1);
                    physical[0]=new GlimpseBcfWire(bcf,header,limits,check);writer[0]=new GlimpseCsiWriter(csi,count,limits,check);
                }
                @Override public void row(ShapeitBcf.Row row)throws IOException {
                    var frame=physical[0].frame(row,limits.recordBytes());
                    int rid=java.nio.ByteBuffer.wrap(frame.shared()).order(java.nio.ByteOrder.LITTLE_ENDIAN).getInt();
                    writer[0].record(rid,row.position()-1,row.referenceLength(),frame.start(),frame.end());
                }
            },check);
            if(!report.complete()||writer[0]==null)throw new IOException("Cannot index an incomplete BCF");physical[0].finish();writer[0].finish();
        } finally {
            try { if(physical[0]!=null)physical[0].close(); }
            finally { if(writer[0]!=null)writer[0].close(); }
        }
    }
    @Override public void close()throws IOException { out.close(); }
}
