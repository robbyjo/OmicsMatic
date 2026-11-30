/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.samtools.util.BlockCompressedInputStream;
import java.io.*;
import java.nio.*;
import java.nio.file.Path;
import java.util.*;
import static org.jlinalg.cli.NextflowFiles.*;

/** Independent original BCF blocks and canonical virtual offsets from completed BGZF bytes. */
final class GlimpseBcfWire implements AutoCloseable {
    record Frame(byte[] shared,long start,long end) { }
    private final BlockCompressedInputStream input;
    private final long maximum;
    private final Runnable check;
    private long bytes;
    GlimpseBcfWire(Path source,ShapeitBcf.HeaderView header,GlimpseCsi.Limits limits,Runnable check)throws IOException {
        maximum=limits.decodedBytes();this.check=check;input=new BlockCompressedInputStream(source.toFile());input.setCheckCrcs(true);
        try {
            if(!Arrays.equals(exact(5),new byte[]{'B','C','F',2,2}))throw new IOException("Require complete BGZF BCF2.2");
            int n=ByteBuffer.wrap(exact(4)).order(ByteOrder.LITTLE_ENDIAN).getInt();if(n<1||n>limits.headerBytes())throw new IOException("Whole BCF header exceeds capacity");
            byte[] text=exact(n);
            if(text[n-1]!=0||!utf8(Arrays.copyOf(text,n-1)).equals(header.rawText()))throw new IOException("Independent BCF header bytes differ");
        } catch(IOException|RuntimeException invalid) { input.close();throw invalid; }
    }
    private byte[] exact(int count)throws IOException {
        check.run();if(count<0||bytes>maximum-count)throw new IOException("Whole BCF decoded byte capacity exceeded");
        byte[] data=input.readNBytes(count);if(data.length!=count)throw new EOFException("Truncated complete original BCF");bytes+=count;return data;
    }
    Frame frame(ShapeitBcf.Row row,long maximumRecord)throws IOException {
        long start=input.getFilePointer();byte[] sizes=exact(8);var framing=ByteBuffer.wrap(sizes).order(ByteOrder.LITTLE_ENDIAN);
        int shared=framing.getInt(),individual=framing.getInt();
        if(shared<24||individual<0||(long)shared+individual>maximumRecord)throw new IOException("Whole BCF physical record exceeds capacity");
        byte[] block=exact(shared),genotypes=exact(individual);
        try {
            var hash=java.security.MessageDigest.getInstance("SHA-256");hash.update(sizes);hash.update(block);hash.update(genotypes);
            if(!HexFormat.of().formatHex(hash.digest()).equals(row.rawWireSha256()))throw new IOException("Independent original BCF record bytes differ");
        } catch(java.security.NoSuchAlgorithmException impossible) { throw new AssertionError(impossible); }
        return new Frame(block,start,input.getFilePointer());
    }
    void finish()throws IOException { check.run();if(input.read()!=-1)throw new IOException("Original BCF has an unconsumed record suffix"); }
    @Override public void close()throws IOException { input.close(); }
}
