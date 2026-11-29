/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.NextflowFiles.*;

/** Complete physical source outputs and exact original logical links, portable without Linux symlinks. */
final class HicProOriginalFiles {
    final Path root;final String sourceRoot;final Map<String,Pin> files;final Map<String,String> links;
    HicProOriginalFiles(Path root,String sourceRoot,Map<String,Pin> files,Map<String,String> links)throws IOException{
        this.root=directory(root);this.sourceRoot=sourceRoot;this.files=Collections.unmodifiableMap(new TreeMap<>(files));this.links=Collections.unmodifiableMap(new TreeMap<>(links));
        if(!sourceRoot.startsWith("/")||sourceRoot.endsWith("/")||sourceRoot.indexOf('\\')>=0)throw new IOException("Original source root must retain its canonical Linux namespace");
        for(String name:this.files.keySet())member(name);for(String name:this.links.keySet())if(this.files.containsKey(member(name)))throw new IOException("Source file/link declarations overlap");
    }
    Path file(String relative)throws IOException {
        String name=member(relative);var seen=new HashSet<String>();
        for(int count=0;count<64;count++){
            if(!seen.add(name))throw new IOException("Original HiC-Pro logical link cycle");
            if(files.containsKey(name)){Path p=root.resolve(name);if(!p.toRealPath().equals(p)||!Files.isRegularFile(p,LinkOption.NOFOLLOW_LINKS))throw new IOException("Captured original HiC-Pro file is missing/aliased: "+name);return p;}
            String target=links.get(name);if(target==null)throw new IOException("Required complete original HiC-Pro output is absent: "+name);
            if(target.startsWith("/")){if(!target.startsWith(sourceRoot+"/"))throw new IOException("Original source link needs its declared input binding, not an external filesystem read: "+name);name=member(target.substring(sourceRoot.length()+1));}
            else{int slash=name.lastIndexOf('/');name=normalize((slash<0?"":name.substring(0,slash+1))+target);}
        }
        throw new IOException("Original HiC-Pro link depth exceeds explicit capacity");
    }
    private static String normalize(String value)throws IOException{
        if(value.indexOf('\\')>=0||value.startsWith("/"))throw new IOException("Unsafe captured source relative link");var parts=new ArrayDeque<String>();for(String part:value.split("/",-1)){if(part.isEmpty()||part.equals("."))continue;if(part.equals("..")){if(parts.isEmpty())throw new IOException("Source link escapes its captured namespace");parts.removeLast();}else parts.addLast(part);}return member(String.join("/",parts));
    }
    void verify(HicProRequest.Capacity capacity,Runnable cancellation)throws IOException {
        var found=new HashSet<String>();try(var walk=Files.walk(root)){var iterator=walk.iterator();int count=0;long bytes=0;while(iterator.hasNext()){cancellation.run();Path p=iterator.next();if(++count>capacity.bundleMembers())throw new IOException("Complete captured original HiC-Pro file family exceeds capacity");if(p.equals(root))continue;if(Files.isSymbolicLink(p)||!p.toRealPath().equals(p))throw new IOException("Captured physical original namespace contains a filesystem alias");if(Files.isDirectory(p,LinkOption.NOFOLLOW_LINKS))continue;String name=member(root.relativize(p).toString().replace('\\','/'));Pin expected=files.get(name);if(expected==null||!pin(p,capacity.fileBytes(),cancellation).equals(expected))throw new IOException("Captured complete original HiC-Pro output changed: "+name);bytes=Math.addExact(bytes,expected.bytes());if(bytes>capacity.bundleBytes())throw new IOException("Entire captured source-output bytes exceed capacity");found.add(name);}}
        if(!found.equals(files.keySet()))throw new IOException("Captured original HiC-Pro source outputs are incomplete");
    }
    Map<String,Object> declaration(){var rows=new TreeMap<String,Object>();files.forEach(rows::put);return Map.of("schema_version",1,"original_source_root",sourceRoot,"physical_files",rows,"original_links",links);}
    static HicProOriginalFiles read(Path physicalRoot,Path declaration)throws IOException{
        var data=object(json(declaration,67108864));keys(data,"schema_version","original_source_root","physical_files","original_links");integer(data.get("schema_version"),1,1);var files=new TreeMap<String,Pin>();for(var e:object(data.get("physical_files")).entrySet())files.put(member(text(e.getKey())),fingerprint(e.getValue(),1000000000000L));var links=new TreeMap<String,String>();for(var e:object(data.get("original_links")).entrySet())links.put(member(text(e.getKey())),text(e.getValue()));return new HicProOriginalFiles(physicalRoot,text(data.get("original_source_root")),files,links);
    }
    static HicProOriginalFiles capture(Path source,Path target,Path declaration,HicProRequest.Capacity capacity,Runnable cancellation)throws IOException{
        directory(source);directory(target.getParent());directory(declaration.getParent());HicProIo.disjoint(source,target);HicProIo.disjoint(target,declaration);if(Files.exists(target,LinkOption.NOFOLLOW_LINKS)||Files.exists(declaration,LinkOption.NOFOLLOW_LINKS))throw new IOException("New original capture and external declaration paths required");
        Map<String,Object> sourceBefore=sourceSnapshot(source,capacity,cancellation);Files.createDirectory(target);var files=new TreeMap<String,Pin>();var links=new TreeMap<String,String>();int count=0;long total=0;
        try(var walk=Files.walk(source)){var iterator=walk.iterator();while(iterator.hasNext()){
            cancellation.run();Path p=iterator.next();if(p.equals(source))continue;if(++count>capacity.bundleMembers())throw new IOException("Complete original HiC-Pro source output population exceeds capacity");String name=member(source.relativize(p).toString().replace('\\','/'));Path destination=target.resolve(name);
            if(Files.isSymbolicLink(p)){links.put(name,Files.readSymbolicLink(p).toString());continue;}
            if(Files.isDirectory(p,LinkOption.NOFOLLOW_LINKS)){Files.createDirectories(destination);continue;}
            Pin before=pin(p,capacity.fileBytes(),cancellation);total=Math.addExact(total,before.bytes());if(total>capacity.bundleBytes())throw new IOException("Entire original source-output capture exceeds capacity");Files.createDirectories(destination.getParent());Files.copy(p,destination);if(!pin(p,capacity.fileBytes(),cancellation).equals(before)||!pin(destination,capacity.fileBytes(),cancellation).equals(before))throw new IOException("Original HiC-Pro output changed during full capture: "+name);files.put(name,before);
        }}
        if(!sourceBefore.equals(sourceSnapshot(source,capacity,cancellation)))throw new IOException("Entire original output/link/directory family changed during capture");var captured=new HicProOriginalFiles(target,source.toString(),files,links);captured.verify(capacity,cancellation);writeJson(declaration,captured.declaration());return captured;
    }
    private static Map<String,Object> sourceSnapshot(Path root,HicProRequest.Capacity capacity,Runnable cancellation)throws IOException{
        var found=new TreeMap<String,Object>();long bytes=0;try(var walk=Files.walk(root)){var iterator=walk.iterator();while(iterator.hasNext()){
            cancellation.run();Path p=iterator.next();if(p.equals(root))continue;if(found.size()>=capacity.bundleMembers())throw new IOException("Complete original source family exceeds capture capacity");String name=member(root.relativize(p).toString().replace('\\','/'));
            if(Files.isSymbolicLink(p))found.put(name,Map.of("link",Files.readSymbolicLink(p).toString(),"mode",mode(p)));
            else if(Files.isDirectory(p,LinkOption.NOFOLLOW_LINKS))found.put(name,Map.of("directory",true,"mode",mode(p)));
            else{Pin pin=pin(p,capacity.fileBytes(),cancellation);bytes=Math.addExact(bytes,pin.bytes());if(bytes>capacity.bundleBytes())throw new IOException("Entire source capture bytes exceed capacity");found.put(name,Map.of("identity",pin,"mode",mode(p)));}
        }}return found;
    }
}
