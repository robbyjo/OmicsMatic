/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.samtools.util.BlockCompressedInputStream;
import java.io.*;
import java.nio.*;
import java.nio.file.*;
import java.security.MessageDigest;
import java.security.NoSuchAlgorithmException;
import java.util.*;
import static org.jlinalg.cli.NextflowFiles.*;

/** Complete BCF2.2/CSI association checks, including every record's virtual span. */
final class GlimpseCsi {
    private GlimpseCsi() { }
    record Limits(long fileBytes,long decodedBytes,long retainedBytes,int references,int bins,int chunks,long records,int headerBytes,long recordBytes) {
        Limits { if(fileBytes<1||fileBytes>1000000000000L||decodedBytes<1||retainedBytes<1||references<1||bins<1||chunks<1||records<0||headerBytes<1||recordBytes<24)throw new IllegalArgumentException("Invalid complete BCF/CSI capacities"); }
    }
    private record Bin(long genomicStart,long linearOffset,long[] starts,long[] maximumEnds) {
        boolean covers(long start,long end) {
            int low=0,high=starts.length;
            while(low<high) { int middle=(low+high)>>>1;if(starts[middle]<=start)low=middle+1;else high=middle; }
            return low>0&&maximumEnds[low-1]>=end;
        }
    }
    private record Reference(Map<Integer,Bin> bins,Long mapped,Long unmapped,boolean nonemptyChunks) { }
    private record Index(int shift,int depth,List<Reference> references,int bins,int chunks) { }
    record Report(long records,int references,int bins,int chunks,String bcfSha256,String csiSha256,boolean complete) { }
    private static final class Little implements Closeable {
        final InputStream input;final long maximum;final Runnable cancel;long count;
        Little(InputStream input,long maximum,Runnable cancel) { this.input=input;this.maximum=maximum;this.cancel=cancel; }
        byte[] exact(int n)throws IOException {
            cancel.run();if(n<0||count>maximum-n)throw new IOException("Complete BCF/CSI decoded byte capacity exceeded");
            byte[] raw=input.readNBytes(n);if(raw.length!=n)throw new EOFException("Truncated complete BCF/CSI structure");count+=n;return raw;
        }
        long u32()throws IOException { return Integer.toUnsignedLong(ByteBuffer.wrap(exact(4)).order(ByteOrder.LITTLE_ENDIAN).getInt()); }
        long u64()throws IOException { long v=ByteBuffer.wrap(exact(8)).order(ByteOrder.LITTLE_ENDIAN).getLong();if(v<0)throw new IOException("CSI unsigned offset/count exceeds complete supported capacity");return v; }
        int next()throws IOException { cancel.run();int b=input.read();if(b>=0&&++count>maximum)throw new IOException("Complete CSI byte capacity exceeded");return b; }
        @Override public void close()throws IOException { input.close(); }
    }
    private static void memory(long references,long bins,long chunks,Limits limits)throws IOException {
        try {
            long bytes=Math.addExact(Math.multiplyExact(references,160),Math.addExact(Math.multiplyExact(bins,160),Math.multiplyExact(chunks,32)));
            if(bytes>limits.retainedBytes)throw new IOException("Complete CSI inventory exceeds retained capacity; no bin/chunk prefix admitted");
        } catch(ArithmeticException overflow) { throw new IOException("Complete CSI inventory capacity overflow",overflow); }
    }
    private static int bounded(long value,int maximum,String name)throws IOException {
        if(value>maximum)throw new IOException("Complete CSI "+name+" capacity exceeded");return (int)value;
    }
    private static void virtual(long value,long fileBytes)throws IOException {
        if((value>>>16)>fileBytes)throw new IOException("CSI virtual offset points outside the complete BCF");
    }
    private static Index index(Path path,long bcfBytes,Limits limits,Runnable cancel)throws IOException {
        try(var physical=new BufferedInputStream(Files.newInputStream(path))) {
            physical.mark(2);int a=physical.read(),b=physical.read();physical.reset();
            InputStream decoded=a==31&&b==139?new RepeatGzip(physical,cancel):physical;
            try(var input=new Little(decoded,limits.decodedBytes,cancel)) {
                if(!Arrays.equals(input.exact(4),new byte[]{'C','S','I',1}))throw new IOException("Require complete CSI1 index");
                int shift=bounded(input.u32(),31,"minimum shift"),depth=bounded(input.u32(),10,"depth");
                if(shift+3*depth>62||input.u32()!=0)throw new IOException("Require BCF CSI with supported coordinate range and no foreign auxiliary format");
                int n=bounded(input.u32(),limits.references,"reference");memory(n,0,0,limits);
                var refs=new ArrayList<Reference>(n);long totalBins=0,totalChunks=0;
                long ordinaryBins=((1L<<(3*(depth+1)))-1)/7,metadataBin=ordinaryBins+1;
                for(int rid=0;rid<n;rid++) {
                    int count=bounded(input.u32(),limits.bins,"bin");totalBins=Math.addExact(totalBins,count);
                    if(totalBins>limits.bins)throw new IOException("Whole CSI bin capacity exceeded");memory(n,totalBins,totalChunks,limits);
                    var bins=new HashMap<Integer,Bin>();var used=new HashSet<Long>();Long mapped=null,unmapped=null;boolean populated=false;
                    for(int i=0;i<count;i++) {
                        long id=input.u32(),offset=input.u64();int chunks=bounded(input.u32(),limits.chunks,"chunk");
                        totalChunks=Math.addExact(totalChunks,chunks);if(totalChunks>limits.chunks)throw new IOException("Whole CSI chunk capacity exceeded");memory(n,totalBins,totalChunks,limits);
                        if(!used.add(id)||id>=ordinaryBins&&id!=metadataBin)throw new IOException("Duplicate or invalid CSI bin");
                        if(id==metadataBin) {
                            if(chunks!=2)throw new IOException("CSI metadata bin must contain its two defined pairs");
                            long first=input.u64(),last=input.u64();virtual(first,bcfBytes);virtual(last,bcfBytes);
                            if(last<first)throw new IOException("Reversed CSI metadata span");
                            mapped=input.u64();unmapped=input.u64();continue;
                        }
                        virtual(offset,bcfBytes);long[] starts=new long[chunks],maximumEnds=new long[chunks];long previous=-1,maximumEnd=0;
                        for(int j=0;j<chunks;j++) {
                            long start=input.u64(),end=input.u64();virtual(start,bcfBytes);virtual(end,bcfBytes);
                            if(start<previous||end<start)throw new IOException("Unsorted/reversed original CSI chunks");
                            starts[j]=start;maximumEnd=Math.max(maximumEnd,end);maximumEnds[j]=maximumEnd;previous=start;
                            if(start<end)populated=true;
                        }
                        long genomicStart=-1,base=0;
                        for(int level=0;level<=depth;level++) {
                            long width=1L<<(3*level);
                            if(id>=base&&id<base+width) { genomicStart=(id-base)<<(shift+3*(depth-level));break; }
                            base=base*8+1;
                        }
                        if(genomicStart<0)throw new IOException("Unresolved original CSI bin coordinate");
                        bins.put((int)id,new Bin(genomicStart,offset,starts,maximumEnds));
                    }
                    refs.add(new Reference(Map.copyOf(bins),mapped,unmapped,populated));
                }
                int first=input.next();
                if(first>=0) {
                    byte[] tail=input.exact(7);boolean zero=first==0;for(byte value:tail)zero&=value==0;
                    if(!zero||input.next()!=-1)throw new IOException("Unexpected CSI unplaced records or trailing bytes");
                }
                return new Index(shift,depth,List.copyOf(refs),(int)totalBins,(int)totalChunks);
            }
        } catch(ArithmeticException overflow) { throw new IOException("Complete CSI arithmetic overflow",overflow); }
    }
    static final class Auditor implements AutoCloseable {
        final Path bcf,csi;final Limits limits;final Runnable cancel;final Identity bcfIdentity,csiIdentity;
        final Index index;final BlockCompressedInputStream raw;final Little input;final long[] records;
        final byte[] scratch=new byte[65536];final MessageDigest wire;
        Map<Integer,String> contigs;long rows;boolean finished;
        private Auditor(Path bcf,Path csi,Limits limits,Runnable cancel)throws IOException {
            this.bcf=bcf;this.csi=csi;this.limits=limits;this.cancel=cancel;
            bcfIdentity=identity(bcf,limits.fileBytes,cancel);csiIdentity=identity(csi,limits.fileBytes,cancel);
            index=index(csi,bcfIdentity.pin().bytes(),limits,cancel);records=new long[index.references.size()];
            try { wire=MessageDigest.getInstance("SHA-256"); }
            catch(NoSuchAlgorithmException impossible) { throw new AssertionError(impossible); }
            raw=new BlockCompressedInputStream(bcf.toFile());raw.setCheckCrcs(true);input=new Little(raw,limits.decodedBytes,cancel);
        }
        void header(ShapeitBcf.HeaderView header)throws IOException {
            if(contigs!=null||!Arrays.equals(input.exact(5),new byte[]{'B','C','F',2,2}))throw new IOException("Require one original BGZF BCF2.2 header");
            int length=bounded(input.u32(),limits.headerBytes,"BCF header");if(length<1)throw new IOException("Empty BCF header");
            byte[] bytes=input.exact(length);
            if(bytes[length-1]!=0||!utf8(Arrays.copyOf(bytes,length-1)).equals(header.rawText()))throw new IOException("Independent complete BCF headers differ");
            contigs=header.contigs();
        }
        private void covers(int rid,long first,long last,long start,long end)throws IOException {
            long maximum=1L<<(index.shift+3*index.depth);
            if(first<0||last<first||last>=maximum||rid<0||rid>=index.references.size())throw new IOException("CSI omits a populated BCF coordinate/reference");
            boolean covered=false;long base=0;Reference reference=index.references.get(rid);
            for(int level=0;level<=index.depth;level++) {
                int shift=index.shift+3*(index.depth-level);long bin=base+(first>>>shift);base=base*8+1;
                Bin value=reference.bins.get((int)bin);
                if(value!=null) {
                    if(value.linearOffset>start)throw new IOException("CSI linear offset skips an original BCF record");
                    // One containing bin must cover the whole genomic span;
                    // two isolated endpoint bins cannot hide an internal gap.
                    if((first>>>shift)==(last>>>shift))covered|=value.covers(start,end);
                }
            }
            if((first>>>index.shift)!=(last>>>index.shift))
                for(Bin value:reference.bins.values())
                    if(value.genomicStart>first&&value.genomicStart<=last&&value.linearOffset>start)
                        throw new IOException("CSI linear offset skips an overlapping original BCF record");
            if(!covered)throw new IOException("CSI query bins do not cover the complete original BCF record span");
        }
        void row(ShapeitBcf.Row row)throws IOException {
            if(contigs==null||finished||++rows>limits.records||row.ordinal()!=rows)throw new IOException("Complete BCF/CSI row population/capacity differs");
            long start=raw.getFilePointer();byte[] sizes=input.exact(8);var lengths=ByteBuffer.wrap(sizes).order(ByteOrder.LITTLE_ENDIAN);
            long shared=Integer.toUnsignedLong(lengths.getInt()),individual=Integer.toUnsignedLong(lengths.getInt());
            if(shared<24||shared+individual>limits.recordBytes)throw new IOException("Complete BCF record framing exceeds capacity");
            byte[] fixed=input.exact(24);var fields=ByteBuffer.wrap(fixed).order(ByteOrder.LITTLE_ENDIAN);
            int rid=fields.getInt(),position=fields.getInt(),length=fields.getInt();
            if(!row.contig().equals(contigs.get(rid))||row.position()-1!=position||row.referenceLength()!=length||position<0||length<1)
                throw new IOException("Independent original BCF coordinate framing differs");
            wire.reset();wire.update(sizes);wire.update(fixed);long remaining=shared-24+individual;
            while(remaining>0) {
                cancel.run();int wanted=(int)Math.min(remaining,scratch.length),count=raw.read(scratch,0,wanted);
                if(count<1)throw new EOFException("Truncated complete BCF record");
                if(input.count>limits.decodedBytes-count)throw new IOException("Complete BCF decoded capacity exceeded");
                input.count+=count;wire.update(scratch,0,count);remaining-=count;
            }
            if(!HexFormat.of().formatHex(wire.digest()).equals(row.rawWireSha256()))throw new IOException("Independent complete BCF record bytes differ");
            long end=raw.getFilePointer();covers(rid,position,(long)position+length-1,start,end);records[rid]++;
        }
        Report finish()throws IOException {
            if(contigs==null||finished||input.next()!=-1)throw new IOException("Complete BCF EOF not reached; no record prefix admitted");
            for(int i=0;i<records.length;i++) {
                var reference=index.references.get(i);
                if(reference.mapped!=null&&(reference.mapped!=records[i]||reference.unmapped!=0)
                        ||records[i]==0&&reference.nonemptyChunks)
                    throw new IOException("CSI complete reference metadata/population differs from all original BCF records");
            }
            if(!identity(bcf,limits.fileBytes,cancel).equals(bcfIdentity)||!identity(csi,limits.fileBytes,cancel).equals(csiIdentity))
                throw new IOException("Original complete BCF/CSI changed during independent audit");
            finished=true;return new Report(rows,records.length,index.bins,index.chunks,bcfIdentity.pin().sha256(),csiIdentity.pin().sha256(),true);
        }
        @Override public void close()throws IOException { input.close(); }
    }
    static Auditor open(Path bcf,Path csi,Limits limits,Runnable cancel)throws IOException {
        return new Auditor(bcf,csi,limits,cancel);
    }
}
