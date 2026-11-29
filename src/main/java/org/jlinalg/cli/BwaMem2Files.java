/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;
import java.io.*;
import java.nio.file.*;
import java.nio.file.attribute.BasicFileAttributes;
import java.security.*;
import java.util.*;
import static org.jlinalg.cli.NextflowFiles.*;

/** Whole captures and closed private evidence inventories; never deletes original inputs or failed attempts. */
final class BwaMem2Files {
    private BwaMem2Files() { }
    static final List<String> COMPONENTS=List.of("reference.ann","reference.amb","reference.pac","reference.0123","reference.bwt.2bit.64");
    static void disjoint(Path root,Path external)throws IOException {if(root.startsWith(external)||external.startsWith(root))throw new IOException("NEW BWA-MEM2 output must be disjoint from original inputs, runtimes and complete index: "+external);}
    static void copy(Path source,Path target,Pin expected,BwaMem2Request.Capacity capacity,Path root,Runnable cancellation)throws IOException {
        disjoint(root,source);copyBytes(source,target,expected,capacity,root,cancellation);
    }
    static void copyBytes(Path source,Path target,Pin expected,BwaMem2Request.Capacity capacity,Path root,Runnable cancellation)throws IOException {
        var before=BwaMem2Io.state(source,capacity.fileBytes());if(before.original().size()!=expected.bytes()||!target.startsWith(root))throw new IOException("Complete original artifact length/output namespace differs");
        long used=size(root,capacity.bundleBytes(),capacity.bundleMembers()),count=0;MessageDigest digest;
        try{digest=MessageDigest.getInstance("SHA-256");}catch(NoSuchAlgorithmException impossible){throw new AssertionError(impossible);}
        try(var input=new BufferedInputStream(Files.newInputStream(source,LinkOption.NOFOLLOW_LINKS));var output=Files.newOutputStream(target,StandardOpenOption.CREATE_NEW)){
            byte[] buffer=new byte[65536];int n;while((n=input.read(buffer))!=-1){cancellation.run();if(n>expected.bytes()-count||n>capacity.bundleBytes()-used-count)throw new IOException("Entire original artifact exceeds captured/workspace capacity; no prefix admitted");output.write(buffer,0,n);digest.update(buffer,0,n);count+=n;}
        }
        before.verify();if(!new Pin(count,HexFormat.of().formatHex(digest.digest())).equals(expected))throw new IOException("Whole original artifact SHA256 differs from its explicitly trusted identity");
    }
    static long size(Path root,long maximum,int maximumMembers)throws IOException {long[] bytes={0};int[] members={0};Files.walkFileTree(root,new SimpleFileVisitor<>(){
        @Override public FileVisitResult preVisitDirectory(Path p,BasicFileAttributes a)throws IOException{if(!p.toRealPath().equals(p)||++members[0]>maximumMembers)throw new IOException("Closed evidence directory/member capacity differs");return FileVisitResult.CONTINUE;}
        @Override public FileVisitResult visitFile(Path p,BasicFileAttributes a)throws IOException{if(!a.isRegularFile()||!p.toRealPath().equals(p)||++members[0]>maximumMembers||a.size()>maximum-bytes[0])throw new IOException("Complete evidence byte/member capacity or file kind differs");bytes[0]+=a.size();return FileVisitResult.CONTINUE;}
    });return bytes[0];}
    static Map<String,Object> inventory(Path root,BwaMem2Request.Capacity capacity,Set<String> excluded,Runnable cancellation)throws IOException {
        directory(root);size(root,capacity.bundleBytes(),capacity.bundleMembers());var rows=new TreeMap<String,Object>();
        Files.walkFileTree(root,new SimpleFileVisitor<>(){
            private String name(Path p)throws IOException{return member(root.relativize(p).toString().replace('\\','/'));}
            @Override public FileVisitResult preVisitDirectory(Path p,BasicFileAttributes a)throws IOException{cancellation.run();if(!p.equals(root))rows.put(name(p),Map.of("kind","directory"));return FileVisitResult.CONTINUE;}
            @Override public FileVisitResult visitFile(Path p,BasicFileAttributes a)throws IOException{cancellation.run();String name=name(p);if(!excluded.contains(name)){var identity=pin(p,capacity.fileBytes(),cancellation);rows.put(name,Map.of("kind","file","bytes",identity.bytes(),"sha256",identity.sha256()));}return FileVisitResult.CONTINUE;}
        });return rows;
    }
    static void equalJson(Path file,Object expected,long maximum)throws IOException {byte[] wanted=(NextflowJson.json(expected)+'\n').getBytes(java.nio.charset.StandardCharsets.UTF_8);if(wanted.length>maximum||!Arrays.equals(bytes(file,(int)Math.min(maximum,Integer.MAX_VALUE-8)),wanted))throw new IOException("Complete saved native BWA-MEM2 report differs; preserve the original without changing expected values");}
    static Map<String,Object> artifact(String relative,Pin pin){return Map.of("file",relative,"bytes",pin.bytes(),"sha256",pin.sha256());}
    static Path owned(Path root,Object value)throws IOException {String relative=member(text(value));Path path=root.resolve(relative).normalize();if(!path.startsWith(root)||!path.toRealPath().equals(path))throw new IOException("Captured BWA-MEM2 evidence member escapes its immutable bundle");return path;}
}
