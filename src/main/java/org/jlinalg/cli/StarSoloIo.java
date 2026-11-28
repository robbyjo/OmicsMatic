/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.ByteBuffer;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.nio.file.attribute.BasicFileAttributes;
import java.security.*;
import java.util.*;
import org.apache.commons.compress.compressors.gzip.GzipCompressorInputStream;
import static org.jlinalg.cli.NextflowFiles.*;

/** Complete literal captures and bounded lossless decompression; no installation or source input repairs. */
final class StarSoloIo {
    private StarSoloIo() { }
    record State(long bytes,Object key,java.nio.file.attribute.FileTime modified,int mode) {
        void verify(Path path)throws IOException {
            var after=Files.readAttributes(path,BasicFileAttributes.class,LinkOption.NOFOLLOW_LINKS);
            if(!after.isRegularFile()||!path.toRealPath().equals(path)||bytes!=after.size()||!Objects.equals(key,after.fileKey())||!modified.equals(after.lastModifiedTime())||mode!=NextflowFiles.mode(path))throw new IOException("Original STARsolo artifact changed during complete capture: "+path);
        }
    }
    static final class Budget {
        final Path root;final long maximum;long reserved,decoded;
        Budget(Path root,long maximum)throws IOException {this.root=directory(root);this.maximum=maximum;reserved=size(root,maximum,Integer.MAX_VALUE);}
        void add(long n)throws IOException {reserved=Math.addExact(reserved,n);if(reserved>maximum)throw new IOException("Complete captured/native STARsolo workspace exceeds declared byte capacity; no prefix admitted");}
        OutputStream output(Path file)throws IOException {
            if(!file.toAbsolutePath().normalize().startsWith(root))throw new IOException("Owned capture writer escapes the new analysis root");
            OutputStream original=Files.newOutputStream(file,StandardOpenOption.CREATE_NEW);
            return new BufferedOutputStream(new OutputStream(){
                @Override public void write(int value)throws IOException {add(1);original.write(value);}
                @Override public void write(byte[] data,int start,int length)throws IOException {add(length);original.write(data,start,length);}
                @Override public void flush()throws IOException {original.flush();}
                @Override public void close()throws IOException {original.close();}
            },65536);
        }
    }
    static void require(Path path,String what)throws IOException {
        if(!Files.exists(path,LinkOption.NOFOLLOW_LINKS)||!Files.isReadable(path))throw new NextflowProcess.Unavailable("Missing/forbidden "+what+": "+path+". Supply the exact permitted prerequisite separately, or skip dependent STARsolo analysis; no substitute or installation is attempted.");
    }
    static State state(Path path,long maximum)throws IOException {
        if(!path.isAbsolute()||!path.normalize().equals(path)||!path.toRealPath().equals(path))throw new IOException("Require a canonical unlinked original STARsolo artifact");
        var a=Files.readAttributes(path,BasicFileAttributes.class,LinkOption.NOFOLLOW_LINKS);
        if(!a.isRegularFile()||a.size()>maximum)throw new IOException("Nonregular or oversized complete STARsolo artifact");
        return new State(a.size(),a.fileKey(),a.lastModifiedTime(),mode(path));
    }
    static Pin capture(StarSoloRequest.Artifact artifact,Path destination,StarSoloRequest.Capacity limits,Budget budget,Runnable cancellation)throws IOException {
        Path source=Path.of(artifact.file());require(source,"complete explicitly declared STARsolo input/runtime/index artifact");State before=state(source,limits.fileBytes());
        if(source.equals(destination)||source.startsWith(budget.root))throw new IOException("Original input and NEW owned analysis output must be disjoint");
        MessageDigest digest=sha();long bytes=0;
        try(var input=new BufferedInputStream(Files.newInputStream(source,LinkOption.NOFOLLOW_LINKS));var output=budget.output(destination)){
            byte[] buffer=new byte[65536];int n;while((n=input.read(buffer))!=-1){
                cancellation.run();bytes=Math.addExact(bytes,n);if(bytes>limits.fileBytes()||bytes>artifact.pin().bytes())throw new IOException("Original complete artifact grew or exceeded its explicitly trusted byte identity");
                digest.update(buffer,0,n);output.write(buffer,0,n);
            }
        }
        before.verify(source);Pin actual=new Pin(bytes,HexFormat.of().formatHex(digest.digest()));
        if(!actual.equals(artifact.pin()))throw new IOException("Complete original STARsolo artifact differs from its explicitly trusted bytes/SHA256: "+source);
        return actual;
    }
    static Pin stage(Path original,Path destination,StarSoloRequest.Capacity limits,Budget budget,Runnable cancellation)throws IOException {
        State before=state(original,limits.fileBytes());long decoded=0;MessageDigest digest=sha();
        try(var probe=new BufferedInputStream(Files.newInputStream(original));var output=budget.output(destination)){
            probe.mark(2);int a=probe.read(),b=probe.read();probe.reset();
            try(InputStream input=a==31&&b==139?GzipCompressorInputStream.builder().setInputStream(probe).setDecompressConcatenated(true).get():probe){
                byte[] buffer=new byte[65536];int n;while((n=input.read(buffer))!=-1){
                    cancellation.run();decoded=Math.addExact(decoded,n);budget.decoded=Math.addExact(budget.decoded,n);
                    if(decoded>limits.decodedBytes()||budget.decoded>limits.decodedBytes())throw new IOException("Entire decompressed input exceeds declared capacity; no truncated source stream admitted");
                    output.write(buffer,0,n);digest.update(buffer,0,n);
                }
            }
        }
        before.verify(original);return new Pin(decoded,HexFormat.of().formatHex(digest.digest()));
    }
    static Pin copyOwned(Path original,Path destination,StarSoloRequest.Capacity limits,Budget budget,Runnable cancellation)throws IOException {
        if(!destination.startsWith(budget.root)||original.equals(destination))throw new IOException("Literal source audit views require a separate NEW owned destination");
        State before=state(original,limits.fileBytes());MessageDigest digest=sha();long bytes=0;
        try(var input=new BufferedInputStream(Files.newInputStream(original,LinkOption.NOFOLLOW_LINKS));var output=budget.output(destination)){
            byte[] buffer=new byte[65536];int n;while((n=input.read(buffer))!=-1){cancellation.run();bytes=Math.addExact(bytes,n);if(bytes>limits.fileBytes())throw new IOException("Complete literal source audit view exceeds declared capacity");output.write(buffer,0,n);digest.update(buffer,0,n);}
        }
        before.verify(original);return new Pin(bytes,HexFormat.of().formatHex(digest.digest()));
    }
    static void json(Path file,Object data,Budget budget)throws IOException {try(var output=budget.output(file)){output.write((NextflowJson.json(data)+'\n').getBytes(StandardCharsets.UTF_8));}}
    static void jsonLine(OutputStream stream,Object data)throws IOException {stream.write((NextflowJson.json(data)+'\n').getBytes(StandardCharsets.UTF_8));}
    static Map<String,Object> pinMap(Pin value){return Map.of("bytes",value.bytes(),"sha256",value.sha256());}
    static Map<String,Object> pinMap(org.jlinalg.sequence.StarSoloCounts.Pin value){return Map.of("bytes",value.bytes(),"sha256",value.sha256());}
    static Map<String,Object> artifactMap(StarSoloRequest.Artifact value){return Map.of("file",value.file(),"bytes",value.pin().bytes(),"sha256",value.pin().sha256());}
    static long size(Path root,long maximum,int files)throws IOException {
        long[] total={0};int[] count={0};Files.walkFileTree(root,new SimpleFileVisitor<>(){
            @Override public FileVisitResult preVisitDirectory(Path path,BasicFileAttributes a)throws IOException {
                if(!path.toRealPath().equals(path)||++count[0]>files)throw new IOException("Complete owned STARsolo directory/member capacity or namespace differs");return FileVisitResult.CONTINUE;
            }
            @Override public FileVisitResult visitFile(Path path,BasicFileAttributes a)throws IOException {
                if(a.isSymbolicLink()){
                    Path target=path.toRealPath();if(!path.getFileName().toString().equals("features.tsv")||!target.startsWith(root)||!Files.isRegularFile(target,LinkOption.NOFOLLOW_LINKS)||++count[0]>files)throw new IOException("Unadmitted original source link/member capacity in owned STARsolo output");
                    total[0]=Math.addExact(total[0],a.size());if(total[0]>maximum)throw new IOException("Complete STARsolo workspace capacity exceeded");return FileVisitResult.CONTINUE;
                }
                if(!a.isRegularFile()||!path.toRealPath().equals(path)||++count[0]>files)throw new IOException("Linked/nonregular/excessive owned STARsolo member");
                total[0]=Math.addExact(total[0],a.size());if(total[0]>maximum)throw new IOException("Complete STARsolo workspace byte capacity exceeded");return FileVisitResult.CONTINUE;
            }
        });return total[0];
    }
    static MessageDigest sha(){try{return MessageDigest.getInstance("SHA-256");}catch(NoSuchAlgorithmException impossible){throw new AssertionError(impossible);}}
    static String hex(byte[] bytes){return HexFormat.of().formatHex(bytes);}
    static String utf8Strict(byte[] bytes)throws IOException {return NextflowFiles.utf8(bytes);}
    static final class Lines implements AutoCloseable {
        final Path file;final int maximum;final Runnable cancellation;final State original;final InputStream stream;long number;
        Lines(Path file,int maximum,long fileMaximum,Runnable cancellation)throws IOException {
            this.file=file;this.maximum=maximum;this.cancellation=cancellation;original=state(file,fileMaximum);stream=new BufferedInputStream(Files.newInputStream(file,LinkOption.NOFOLLOW_LINKS),65536);
        }
        byte[] next()throws IOException {
            cancellation.run();var out=new ByteArrayOutputStream();boolean lf=false;int b;
            for(;;){b=stream.read();if(b<0)break;if(b==10){lf=true;break;}if(out.size()>=maximum)throw new IOException("Original input line exceeds declared complete line capacity");out.write(b);}
            if(b<0&&out.size()==0)return null;byte[] value=out.toByteArray();if(lf&&value.length>0&&value[value.length-1]==13)value=Arrays.copyOf(value,value.length-1);number++;return value;
        }
        @Override public void close()throws IOException {try{stream.close();}finally{original.verify(file);}}
    }
}
