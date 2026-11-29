/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.nio.file.attribute.BasicFileAttributes;
import java.util.*;
import org.apache.commons.compress.compressors.gzip.GzipCompressorInputStream;

/** Bounded literal original streams; gzip members/CRC are consumed, no prefix or repaired input admitted. */
final class BwaMem2Io {
    private BwaMem2Io() { }
    record State(Path path,BasicFileAttributes original,int mode) {
        void verify()throws IOException {var after=Files.readAttributes(path,BasicFileAttributes.class,LinkOption.NOFOLLOW_LINKS);if(!after.isRegularFile()||!path.toRealPath().equals(path)||after.size()!=original.size()||!Objects.equals(after.fileKey(),original.fileKey())||!after.lastModifiedTime().equals(original.lastModifiedTime())||NextflowFiles.mode(path)!=mode)throw new IOException("Original BWA-MEM2 file changed during complete native inspection: "+path);}
    }
    static State state(Path path,long maximum)throws IOException {
        if(maximum<0||!path.isAbsolute()||!path.normalize().equals(path)||!path.toRealPath().equals(path))throw new IOException("Require a canonical complete original file and byte capacity");
        var attributes=Files.readAttributes(path,BasicFileAttributes.class,LinkOption.NOFOLLOW_LINKS);if(!attributes.isRegularFile()||attributes.size()>maximum)throw new IOException("Nonregular or oversized complete original BWA-MEM2 file");return new State(path,attributes,NextflowFiles.mode(path));
    }
    static final class Lines implements AutoCloseable {
        final State original;final InputStream input;final int maximumLine;final long maximumDecoded;final Runnable cancellation;long decoded,number;
        Lines(Path path,long maximumFile,long maximumDecoded,int maximumLine,boolean gzip,Runnable cancellation)throws IOException {
            if(maximumDecoded<1||maximumLine<1)throw new IOException("Positive whole-stream capacities required");this.original=state(path,maximumFile);this.maximumLine=maximumLine;this.maximumDecoded=maximumDecoded;this.cancellation=cancellation;
            var raw=new BufferedInputStream(Files.newInputStream(path,LinkOption.NOFOLLOW_LINKS),65536);
            try{raw.mark(2);int a=raw.read(),b=raw.read();raw.reset();input=gzip&&a==31&&b==139?GzipCompressorInputStream.builder().setInputStream(raw).setDecompressConcatenated(true).get():raw;}catch(IOException|RuntimeException failure){raw.close();throw failure;}
        }
        byte[] next()throws IOException {
            cancellation.run();var result=new ByteArrayOutputStream();int b;
            for(;;){b=input.read();if(b<0)break;if(decoded>=maximumDecoded)throw new IOException("Entire decoded original input exceeds capacity; no truncated input admitted");decoded++;if(b==10)break;if(result.size()>=maximumLine)throw new IOException("Original complete line exceeds declared capacity");result.write(b);if((result.size()&65535)==0)cancellation.run();}
            // Original ks_getuntil also strips terminal CR at EOF, when length >1.
            if(b<0&&result.size()==0)return null;byte[] value=result.toByteArray();if(value.length>1&&value[value.length-1]==13)value=Arrays.copyOf(value,value.length-1);number++;return value;
        }
        @Override public void close()throws IOException{try{input.close();}finally{original.verify();}}
    }
    static final class Exact implements AutoCloseable {
        final State original;final InputStream input;long compared;
        Exact(Path file,long maximum)throws IOException{original=state(file,maximum);input=new BufferedInputStream(Files.newInputStream(file,LinkOption.NOFOLLOW_LINKS),65536);}
        void value(int expected)throws IOException{int actual=input.read();if(actual!=expected)throw new IOException("Complete original index byte differs at offset "+compared+": "+original.path());compared++;}
        void line(String expected)throws IOException{for(byte b:(expected+'\n').getBytes(StandardCharsets.UTF_8))value(b&255);}
        @Override public void close()throws IOException {try{if(input.read()!=-1)throw new IOException("Extra original index bytes beyond entire expected population: "+original.path());}finally{try{input.close();}finally{original.verify();}}}
    }
}
