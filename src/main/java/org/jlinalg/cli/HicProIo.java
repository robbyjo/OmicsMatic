/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;
import java.io.*;
import java.nio.file.*;
import java.nio.file.attribute.BasicFileAttributes;
import java.util.*;
import org.apache.commons.compress.compressors.gzip.GzipCompressorInputStream;
import static org.jlinalg.cli.NextflowFiles.*;

/** Complete bounded streams/copies. Never truncates or repairs original HiC-Pro identifiers/data. */
final class HicProIo {
    private HicProIo(){ }
    record State(Path path,BasicFileAttributes original,int mode){
        void verify()throws IOException{var now=Files.readAttributes(path,BasicFileAttributes.class,LinkOption.NOFOLLOW_LINKS);if(!now.isRegularFile()||!path.toRealPath().equals(path)||now.size()!=original.size()||!Objects.equals(now.fileKey(),original.fileKey())||!now.lastModifiedTime().equals(original.lastModifiedTime())||NextflowFiles.mode(path)!=mode)throw new IOException("Complete original HiC-Pro artifact changed during inspection: "+path);}
    }
    static State state(Path path,long maximum)throws IOException{
        if(!path.isAbsolute()||!path.normalize().equals(path)||!path.toRealPath().equals(path))throw new IOException("Canonical physical original HiC-Pro file required: "+path);var a=Files.readAttributes(path,BasicFileAttributes.class,LinkOption.NOFOLLOW_LINKS);if(!a.isRegularFile()||a.size()>maximum)throw new IOException("Complete original HiC-Pro file exceeds capacity or has unsupported type: "+path);return new State(path,a,mode(path));
    }
    static void disjoint(Path first,Path second)throws IOException{if(first.startsWith(second)||second.startsWith(first))throw new IOException("Owned HiC-Pro output must be disjoint from original data/runtime: "+second);}
    /** Sampled whole-owned-directory bounds also apply during native computation/copying. */
    static Runnable bounded(Path owned,HicProRequest.Capacity capacity,Runnable cancellation){
        long[] last={0};return()->{cancellation.run();long now=System.nanoTime();if(last[0]!=0&&now-last[0]<1000000000L)return;
            try{directory(owned);int members=0;long bytes=0;try(var walk=Files.walk(owned)){var iterator=walk.iterator();while(iterator.hasNext()){
                cancellation.run();Path p=iterator.next();if(p.equals(owned))continue;if(++members>capacity.bundleMembers())throw new IOException("Complete owned HiC-Pro evidence/native scratch member capacity exceeded");
                if(Files.isSymbolicLink(p)){if(!p.toRealPath().startsWith(owned))throw new IOException("Original HiC-Pro working link escapes its owned input/output graph");continue;}
                if(Files.isDirectory(p,LinkOption.NOFOLLOW_LINKS))continue;var attrs=Files.readAttributes(p,BasicFileAttributes.class,LinkOption.NOFOLLOW_LINKS);if(!attrs.isRegularFile()||attrs.size()>capacity.fileBytes())throw new IOException("Complete owned HiC-Pro file type/byte capacity exceeded");bytes=Math.addExact(bytes,attrs.size());if(bytes>capacity.bundleBytes())throw new IOException("Complete owned HiC-Pro inputs/outputs/native scratch byte capacity exceeded");
            }}last[0]=System.nanoTime();}catch(IOException failure){throw new UncheckedIOException(failure);}
        };
    }
    static Pin copy(Path original,Path target,Path owned,HicProRequest.Capacity capacity,Runnable cancellation)throws IOException{
        disjoint(owned,original);if(!target.startsWith(owned)||!target.getParent().toRealPath().equals(target.getParent()))throw new IOException("HiC-Pro capture target is outside the owned canonical namespace");var state=state(original,capacity.fileBytes());Pin before=pin(original,capacity.fileBytes(),cancellation);long copied=0;
        try(var input=new BufferedInputStream(Files.newInputStream(original,LinkOption.NOFOLLOW_LINKS));var output=Files.newOutputStream(target,StandardOpenOption.CREATE_NEW)){byte[] buffer=new byte[65536];int n;while((n=input.read(buffer))!=-1){cancellation.run();copied=Math.addExact(copied,n);if(copied>capacity.fileBytes()||copied>capacity.bundleBytes())throw new IOException("Complete HiC-Pro capture capacity exceeded; no prefix admitted");output.write(buffer,0,n);}}
        state.verify();if(!pin(original,capacity.fileBytes(),cancellation).equals(before)||!pin(target,capacity.fileBytes(),cancellation).equals(before))throw new IOException("Entire original HiC-Pro capture identity differs");return before;
    }
    static final class Lines implements AutoCloseable {
        final State source;final InputStream input;final long maximumDecoded;final int maximumLine;final Runnable cancellation;long decoded;
        Lines(Path path,HicProRequest.Capacity capacity,boolean gzip,Runnable cancellation)throws IOException{
            source=state(path,capacity.fileBytes());this.maximumDecoded=capacity.decodedBytes();this.maximumLine=capacity.lineBytes();this.cancellation=cancellation;var raw=new BufferedInputStream(Files.newInputStream(path,LinkOption.NOFOLLOW_LINKS),65536);
            try{raw.mark(2);int a=raw.read(),b=raw.read();raw.reset();input=new BufferedInputStream(gzip&&a==31&&b==139?GzipCompressorInputStream.builder().setInputStream(raw).setDecompressConcatenated(true).get():raw,65536);}catch(IOException|RuntimeException error){raw.close();throw error;}
        }
        String next()throws IOException{
            cancellation.run();var line=new ByteArrayOutputStream();int ch;
            while((ch=input.read())!=-1){if(++decoded>maximumDecoded)throw new IOException("Complete HiC-Pro decoded stream capacity exceeded");if(ch==10)break;if(line.size()>=maximumLine)throw new IOException("Complete HiC-Pro line capacity exceeded");line.write(ch);if((line.size()&65535)==0)cancellation.run();}
            if(ch<0&&line.size()==0)return null;byte[] bytes=line.toByteArray();if(bytes.length>0&&bytes[bytes.length-1]==13)bytes=Arrays.copyOf(bytes,bytes.length-1);return utf8(bytes);
        }
        @Override public void close()throws IOException{try{input.close();}finally{source.verify();}}
    }
}
