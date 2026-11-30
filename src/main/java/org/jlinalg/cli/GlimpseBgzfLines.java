/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.samtools.util.BlockCompressedInputStream;
import java.io.*;
import java.nio.file.Path;
import java.util.Arrays;
import static org.jlinalg.cli.NextflowFiles.*;

/** Bounded strict UTF-8 lines with canonical virtual positions, without prefetch-offset confusion. */
final class GlimpseBgzfLines implements AutoCloseable {
    record Line(String text,long start,long end) { }
    final Path source;private final BlockCompressedInputStream in;private final Runnable check;
    private final long maximumDecoded,maximumLineBytes;private final int maximumCharacters;
    private final byte[] block=new byte[65536];private int at,length;private long blockStart,blockEnd,decoded;private boolean eof;
    GlimpseBgzfLines(Path source,long maximumDecoded,int maximumCharacters,long retained,Runnable check)throws IOException {
        this.source=source;this.maximumDecoded=maximumDecoded;this.maximumCharacters=maximumCharacters;this.check=check;
        maximumLineBytes=Math.min(Math.multiplyExact(4L,maximumCharacters)+2,Math.min(retained/8,Runtime.getRuntime().maxMemory()/16));
        if(maximumLineBytes<maximumCharacters)throw new IOException("Complete BGZF line needs more declared retained capacity/heap");
        if(BlockCompressedInputStream.checkTermination(source)!=BlockCompressedInputStream.FileTermination.HAS_TERMINATOR_BLOCK)
            throw new IOException("Original BGZF VCF requires a complete terminator block");
        in=new BlockCompressedInputStream(source.toFile());in.setCheckCrcs(true);
    }
    private boolean available()throws IOException {
        if(at<length)return true;check.run();int n=in.available();
        if(n==0) { eof=true;return false; }
        blockStart=in.getFilePointer();length=in.read(block,0,Math.min(n,block.length));at=0;
        if(length<1||decoded>maximumDecoded-length)throw new IOException("Whole BGZF decoded capacity exceeded");decoded+=length;blockEnd=in.getFilePointer();return true;
    }
    private long pointer() { return at<length?blockStart+at:blockEnd; }
    Line next()throws IOException {
        if(!available())return null;long start=pointer();var text=new ByteArrayOutputStream();boolean newline=false;
        while(available()) {
            check.run();int end=at;while(end<length&&block[end]!='\n')end++;
            if((long)text.size()+end-at>maximumLineBytes)throw new IOException("Complete original VCF line exceeds retained/line capacity");
            text.write(block,at,end-at);at=end;
            if(at<length) { at++;newline=true;break; }
        }
        byte[] bytes=text.toByteArray();int size=bytes.length;if(size>0&&bytes[size-1]=='\r')size--;
        String value=utf8(size==bytes.length?bytes:Arrays.copyOf(bytes,size));
        if(value.length()>maximumCharacters||value.indexOf('\0')>=0)throw new IOException("Invalid or excessive complete UTF-8 VCF line");
        if(!newline&&!eof)throw new IOException("Original VCF line termination not reached");return new Line(value,start,pointer());
    }
    boolean complete() { return eof; }
    @Override public void close()throws IOException { in.close(); }
}
