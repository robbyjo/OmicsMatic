/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.samtools.BAMFileWriter;
import htsjdk.samtools.BAMRecord;
import htsjdk.samtools.BAMRecordCodec;
import htsjdk.samtools.SAMFileHeader;
import htsjdk.samtools.SAMRecord;
import htsjdk.samtools.util.BlockCompressedOutputStream;
import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.nio.ByteBuffer;
import java.nio.ByteOrder;
import java.nio.file.Files;
import java.nio.file.Path;

/** Preserve the wire type of FF. The historical BamTools integer conversion depends on signedness. */
final class LeehomBamWriter implements AutoCloseable {
    private static final String ORIGINAL_TYPE="org.jlinalg.leehom.FF_BAM_type";
    private final BlockCompressedOutputStream out;
    private final BAMRecordCodec codec;
    private final ByteArrayOutputStream encoded=new ByteArrayOutputStream();

    LeehomBamWriter(SAMFileHeader header,Path path) throws IOException {
        var file=Files.newOutputStream(path);
        try {
            BAMFileWriter.writeHeader(file,header);
            out=new BlockCompressedOutputStream(file,path);
        } catch (RuntimeException ex) {
            file.close();
            throw ex;
        }
        codec=new BAMRecordCodec(header);
    }

    static char capture(SAMRecord row) {
        if (!row.hasAttribute("FF")) return 0;
        if (!(row instanceof BAMRecord bam)) throw new IllegalArgumentException("Existing FF requires its binary BAM encoding");
        byte[] binary=bam.getVariableBinaryRepresentation();
        int size=bam.getAttributesBinarySize();
        if (binary==null || size<0) throw new IllegalArgumentException("Existing FF requires its original BAM bytes");
        var data=wrap(binary);
        int field=find(data,binary.length-size);
        if (field<0) throw new IllegalArgumentException("Missing binary FF payload");
        char type=(char)data.get(field);
        remember(row,type);
        return type;
    }

    static void remember(SAMRecord row,char type) {row.setTransientAttribute(ORIGINAL_TYPE,type);}

    static void updateFlag(SAMRecord output,SAMRecord template,int bit) {
        Object old=template.getAttribute("FF");
        int prior=0;
        if (old!=null) {
            if (!(old instanceof Number number)) throw new IllegalArgumentException("FF BAM tag must be an integer");
            char type=(char)template.getTransientAttribute(ORIGINAL_TYPE);
            // BamTools copies signed bytes into a zero-initialized int and refuses unsigned-to-signed conversion.
            prior=switch(type) {
                case 'c' -> number.intValue()&0xff;
                case 's' -> number.intValue()&0xffff;
                case 'i' -> number.intValue();
                case 'C','S','I' -> 0;
                default -> throw new IllegalArgumentException("FF BAM tag must be an integer");
            };
        }
        output.setAttribute("FF",prior|bit);
        remember(output,'i');
    }

    void addAlignment(SAMRecord row) throws IOException {
        Character type=(Character)row.getTransientAttribute(ORIGINAL_TYPE);
        if (type==null || !row.hasAttribute("FF")) {
            codec.setOutputStream(out);
            codec.encode(row);
            return;
        }
        // HTSJDK selects the smallest integer representation for edited records.
        // Restore the input type for untouched FF or signed int32 for a changed FF.
        encoded.reset();codec.setOutputStream(encoded);codec.encode(row);
        byte[] raw=encoded.toByteArray();
        ByteBuffer b=wrap(raw);
        int nameLength=Byte.toUnsignedInt(b.get(12)), cigarOps=Short.toUnsignedInt(b.getShort(16)), length=b.getInt(20);
        int field=find(b,36+nameLength+4*cigarOps+(length+1)/2+length);
        if (field<0) throw new IOException("Encoded BAM lost its FF tag");
        char encodedType=(char)b.get(field);
        if (encodedType==type) {
            out.write(raw);
            return;
        }
        int oldWidth=width(encodedType),newWidth=width(type);
        if (oldWidth==0 || newWidth==0) throw new IOException("Cannot restore a noninteger FF encoding");
        b.putInt(0,b.getInt(0)+newWidth-oldWidth);
        out.write(raw,0,field);out.write(type);
        long value=((Number)row.getAttribute("FF")).longValue();
        for (int i=0;i<newWidth;i++) out.write((int)(value>>>(8*i))&0xff);
        int rest=field+1+oldWidth;
        out.write(raw,rest,raw.length-rest);
    }

    private static ByteBuffer wrap(byte[] bytes) {return ByteBuffer.wrap(bytes).order(ByteOrder.LITTLE_ENDIAN);}

    private static int width(char type) {
        return switch(type) {
            case 'A','c','C' -> 1;
            case 's','S' -> 2;
            case 'i','I','f' -> 4;
            case 'd' -> 8;
            default -> 0;
        };
    }

    private static int find(ByteBuffer data,int offset) {
        while (offset<data.limit()) {
            if (data.get(offset)=='F' && data.get(offset+1)=='F') return offset+2;
            char type=(char)data.get(offset+2);
            offset+=3;
            if (type=='Z' || type=='H') {
                while(data.get(offset++)!=0) { /* NUL-terminated string */ }
            } else if (type=='B') {
                int elementWidth=width((char)data.get(offset));
                int elements=data.getInt(offset+1);
                if (elementWidth==0 || elements<0) throw new IllegalArgumentException("Invalid BAM auxiliary array");
                offset=Math.addExact(offset+5,Math.multiplyExact(elements,elementWidth));
            } else {
                int size=width(type);
                if(size==0) throw new IllegalArgumentException("Invalid BAM auxiliary field type");
                offset+=size;
            }
        }
        return -1;
    }

    @Override public void close() throws IOException {out.close();}
}
