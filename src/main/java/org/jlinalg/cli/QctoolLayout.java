/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.*;
import java.nio.charset.StandardCharsets;
import java.util.*;
import java.util.zip.*;
import com.github.luben.zstd.Zstd;

/** Layout 2 sample selection. Copy probability integers, avoiding a dosage-to-genotype conversion. */
final class QctoolLayout {
    private QctoolLayout() {}
    private static final int MAX_BYTES = 256 << 20;
    record Header(int variants, List<String> ids, int compression) {}

    private static int intLE(DataInputStream in) throws IOException {
        return Integer.reverseBytes(in.readInt());
    }

    private static int shortLE(DataInputStream in) throws IOException {
        return Short.toUnsignedInt(Short.reverseBytes(in.readShort()));
    }

    private static void put(DataOutputStream out, int n) throws IOException {
        out.writeInt(Integer.reverseBytes(n));
    }

    private static byte[] bytes(DataInputStream in, int length) throws IOException {
        if (length<0 || length>MAX_BYTES) throw new IOException("BGEN block length outside supported range");
        byte[] b = new byte[length];
        in.readFully(b);
        return b;
    }

    static Header read(DataInputStream in, List<String> supplied) throws IOException {
        int offset=intLE(in), header=intLE(in), m=intLE(in), n=intLE(in), magic=in.readInt();
        if (offset<header || header<20 || m<1 || n<1 || magic!=0 && magic!=0x6267656e)
            throw new IOException("Check BGEN header, magic and counts");
        in.skipNBytes(header-20);
        int flags=intLE(in);
        if ((flags & 0x7ffffffc)!=8 || (flags & 3)==3)
            throw new IOException("Expected BGEN Layout 2 with none, zlib or zstd compression");
        long gap = offset-header;
        List<String> ids = supplied;
        if (flags<0) {
            int size=intLE(in);
            if (size<8 || size>gap || intLE(in)!=n)
                throw new IOException("Inconsistent BGEN sample block");
            gap-=size;
            long remaining=size-8L;
            ids = new ArrayList<>();
            for (int i=0; i<n; i++) {
                int length=shortLE(in);
                remaining-=2L+length;
                if (remaining<0) throw new IOException("Truncated sample block");
                ids.add(StandardCharsets.UTF_8.newDecoder().decode(ByteBuffer.wrap(bytes(in,length))).toString());
            }
            if (remaining!=0) throw new IOException("Unexpected sample block length");
        }
        if (ids==null || ids.size()!=n)
            throw new IOException("Supply --sample with exactly "+n+" Oxford rows for BGEN without IDs");
        in.skipNBytes(gap);
        return new Header(m,ids,flags & 3);
    }

    static void writeHeader(Header h, int[] selected, int compression, DataOutputStream out) throws IOException {
        int size=8;
        for (int i : selected) {
            int len=h.ids.get(i).getBytes(StandardCharsets.UTF_8).length;
            if (len>65535) throw new IOException("Sample ID exceeds BGEN limit");
            size=Math.addExact(size,2+len);
        }
        put(out,Math.addExact(20,size));
        put(out,20);
        put(out,h.variants);
        put(out,selected.length);
        out.writeBytes("bgen");
        put(out,0x80000008 | compression);
        put(out,size);
        put(out,selected.length);
        for (int i : selected) {
            byte[] b=h.ids.get(i).getBytes(StandardCharsets.UTF_8);
            out.writeShort(Short.reverseBytes((short)b.length));
            out.write(b);
        }
    }

    private static byte[] inflate(DataInputStream in, int codec) throws IOException {
        int c=intLE(in);
        if (codec==0) return bytes(in,c);
        if (c<=4) throw new IOException("Short compressed block");
        int length=intLE(in);
        if (length<10 || length>MAX_BYTES) throw new IOException("Check BGEN decompressed size");
        byte[] src=bytes(in,c-4), dest=new byte[length];
        if (codec==2) {
            if (Zstd.decompress(dest,src)!=length) throw new IOException("Invalid zstd length");
        } else {
            Inflater inflater=new Inflater();
            try {
                inflater.setInput(src);
                int n=inflater.inflate(dest);
                if (n!=length || !inflater.finished() || inflater.getRemaining()!=0)
                    throw new IOException("Inconsistent zlib block");
            } catch (DataFormatException e) {
                throw new IOException("Corrupt zlib data",e);
            } finally {
                inflater.end();
            }
        }
        return dest;
    }

    static void subset(DataInputStream in, DataOutputStream out, Header h, int[] selected, int codec)
            throws IOException {
        for (int i=0; i<3; i++) {
            int length=shortLE(in);
            out.writeShort(Short.reverseBytes((short)length));
            out.write(bytes(in,length));
        }
        out.writeInt(in.readInt());
        int k=shortLE(in);
        if (k<2) throw new IOException("Expected at least two alleles");
        out.writeShort(Short.reverseBytes((short)k));
        for (int i=0; i<k; i++) {
            int length=intLE(in);
            put(out,length);
            out.write(bytes(in,length));
        }
        byte[] raw=filter(inflate(in,h.compression),h.ids.size(),k,selected);
        if (codec==0) {
            put(out,raw.length);
            out.write(raw);
            return;
        }
        byte[] block;
        if (codec==1) {
            var buffer=new ByteArrayOutputStream();
            try (var z=new DeflaterOutputStream(buffer)) { z.write(raw); }
            block=buffer.toByteArray();
        } else block=Zstd.compress(raw);
        put(out,block.length+4);
        put(out,raw.length);
        out.write(block);
    }

    // The last probability in each simplex is implicit (per haplotype when phased).
    private static int width(int ploidy, int k, boolean phased) throws IOException {
        if (phased) return ploidy*(k-1);
        if (k==2) return ploidy;
        long n=1;
        for (int j=1; j<=ploidy; j++) {
            n=n*(k-1+j)/j;
            if (n>Integer.MAX_VALUE) throw new IOException("Genotype count exceeds block limit");
        }
        return (int)n-1;
    }

    static byte[] filter(byte[] data, int n, int k, int[] selected) throws IOException {
        if (data.length<10L+n) throw new IOException("Short probability block");
        var b=ByteBuffer.wrap(data).order(ByteOrder.LITTLE_ENDIAN);
        if (b.getInt()!=n || Short.toUnsignedInt(b.getShort())!=k)
            throw new IOException("Sample or allele counts disagree");
        int low=data[6]&255, high=data[7]&255, phase=data[8+n]&255, bits=data[9+n]&255;
        if (low>high || high>63 || phase>1 || bits<1 || bits>32)
            throw new IOException("Invalid ploidy, phase or precision");
        int m=selected.length, min=64, max=0;
        long cells=0;
        for (int index : selected) {
            int ploidy=data[8+index]&63;
            min=Math.min(min,ploidy);
            max=Math.max(max,ploidy);
            cells+=width(ploidy,k,phase==1);
            if (cells*bits>8L*data.length) throw new IOException("Invalid probability count");
        }
        byte[] result=new byte[10+m+(int)((cells*bits+7)/8)];
        ByteBuffer.wrap(result).order(ByteOrder.LITTLE_ENDIAN).putInt(m).putShort((short)k)
                .put((byte)min).put((byte)max);
        result[8+m]=(byte)phase;
        result[9+m]=(byte)bits;
        long scale=(1L<<bits)-1;
        long source=0, dest=0;
        int available=0, pending=0, read=10+n, write=10+m, next=0;
        for (int i=0; i<n; i++) {
            int flag=data[8+i]&255, ploidy=flag&63;
            if ((flag&64)!=0 || ploidy<low || ploidy>high)
                throw new IOException("Ploidy outside declared range");
            boolean keep=next<m && selected[next]==i;
            if (keep) result[8+next++]=(byte)flag;
            int size=width(ploidy,k,phase==1);
            long total=0;
            for (int j=0; j<size; j++) {
                while (available<bits) {
                    if (read>=data.length) throw new IOException("Truncated packed probabilities");
                    source|=(data[read++]&255L)<<available;
                    available+=8;
                }
                long value=source&scale;
                source>>>=bits;
                available-=bits;
                if (phase==1 && j%(k-1)==0) total=0;
                total+=value;
                if (total>scale || (flag&128)!=0 && value!=0)
                    throw new IOException("Invalid probability sum or missing genotype encoding");
                if (keep) {
                    dest|=value<<pending;
                    pending+=bits;
                    while (pending>=8) {
                        result[write++]=(byte)dest;
                        dest>>>=8;
                        pending-=8;
                    }
                }
            }
        }
        if (pending>0) result[write++]=(byte)dest;
        if (read!=data.length || next!=m || write!=result.length)
            throw new IOException("Inconsistent probability block size or sample order");
        return result;
    }
}
