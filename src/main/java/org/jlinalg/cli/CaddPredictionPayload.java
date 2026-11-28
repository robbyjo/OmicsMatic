/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.*;
import java.nio.file.attribute.BasicFileAttributes;
import java.util.*;
import static org.jlinalg.cli.NextflowFiles.*;

/** Whole installed runtime payload integrity. A setup manifest is an integrity binding, not upstream authentication. */
final class CaddPredictionPayload {
    private CaddPredictionPayload() { }
    record Limits(long fileBytes,long totalBytes,int entries) {
        Limits { if(fileBytes<1||totalBytes<1||entries<1)throw new IllegalArgumentException("Positive complete runtime payload capacities required"); }
    }
    static Map<String,Object> capture(Map<String,Path> supplied,Limits limits,Runnable cancellation)throws IOException {
        if(!supplied.keySet().equals(Set.of("science","engine","manager")))throw new IOException("Bind all three exact CADD runtime roles");
        var roots=new TreeMap<String,Path>();
        for(var entry:supplied.entrySet()){
            Path root=directory(entry.getValue());
            for(Path prior:roots.values())if(root.startsWith(prior)||prior.startsWith(root))throw new IOException("Complete CADD runtime roots must be disjoint");
            roots.put(entry.getKey(),root);
        }
        var result=new TreeMap<String,Object>();long[] total={0},count={0};
        for(var runtime:roots.entrySet()){
            Path root=runtime.getValue();var rows=new TreeMap<String,Object>();var directoryStates=new HashMap<Path,BasicFileAttributes>();
            Files.walkFileTree(root,new SimpleFileVisitor<>(){
                private void capacity()throws IOException {cancellation.run();if(++count[0]>limits.entries())throw new IOException("Complete CADD runtime entry capacity exceeded; no omitted entries");}
                @Override public FileVisitResult preVisitDirectory(Path path,BasicFileAttributes attributes)throws IOException {
                    cancellation.run();directoryStates.put(path,attributes);
                    if(!path.equals(root)){capacity();rows.put(member(root.relativize(path).toString().replace('\\','/')),Map.of("kind","directory","mode",permissions(path)));}
                    return FileVisitResult.CONTINUE;
                }
                @Override public FileVisitResult visitFile(Path path,BasicFileAttributes attributes)throws IOException {
                    capacity();String relative=member(root.relativize(path).toString().replace('\\','/'));var row=new LinkedHashMap<String,Object>();row.put("path",relative);row.put("mode",permissions(path));
                    if(attributes.isSymbolicLink()){
                        String literal=Files.readSymbolicLink(path).toString();Path target;
                        boolean exists=Files.exists(path);
                        if(exists)target=path.toRealPath();
                        else {
                            Path lexical=path.getParent().resolve(Files.readSymbolicLink(path)).normalize();
                            if(!runtime.getKey().equals("science")||!relative.equals("lib/libstdc++.so.6.0.21")||!literal.equals("libstdc++.so.6.0.24")
                                    ||!lexical.equals(root.resolve("lib/libstdc++.so.6.0.24"))||Files.exists(lexical,LinkOption.NOFOLLOW_LINKS)
                                    ||!lexical.getParent().toRealPath().equals(lexical.getParent()))
                                throw new IOException("Unresolved original CADD runtime link requires exact separate setup; no link repaired or omitted: "+path);
                            target=lexical;
                        }
                        Path resolved=target;if(roots.values().stream().noneMatch(resolved::startsWith))throw new IOException("CADD runtime link escapes the complete declared closure: "+path);
                        row.put("kind","link");row.put("link",literal);row.put("resolved",target.toString());row.put("resolved_exists",exists);
                        if(!Files.isSymbolicLink(path)||!Files.readSymbolicLink(path).toString().equals(literal))throw new IOException("CADD runtime link changed while binding: "+path);
                    }else if(attributes.isRegularFile()){
                        Pin value=pin(path,limits.fileBytes(),cancellation);total[0]=Math.addExact(total[0],value.bytes());
                        if(total[0]>limits.totalBytes())throw new IOException("Complete CADD runtime byte capacity exceeded; no payload subset");
                        row.put("kind","file");row.put("bytes",value.bytes());row.put("sha256",value.sha256());
                    }else throw new IOException("Nonregular CADD runtime member: "+path);
                    if(permissions(path)!=(int)row.get("mode"))throw new IOException("CADD runtime permissions changed during binding: "+path);
                    rows.put(relative,row);return FileVisitResult.CONTINUE;
                }
                @Override public FileVisitResult postVisitDirectory(Path path,IOException failure)throws IOException {
                    if(failure!=null)throw failure;var before=directoryStates.remove(path);var after=Files.readAttributes(path,BasicFileAttributes.class,LinkOption.NOFOLLOW_LINKS);
                    if(!after.isDirectory()||!Objects.equals(before.fileKey(),after.fileKey())||!before.lastModifiedTime().equals(after.lastModifiedTime())||!path.toRealPath().equals(path)
                            ||(!path.equals(root)&&permissions(path)!=integer(object(rows.get(root.relativize(path).toString().replace('\\','/'))).get("mode"),-1,07777)))throw new IOException("CADD runtime directory changed during whole-payload capture: "+path);
                    return FileVisitResult.CONTINUE;
                }
            });
            // Same explicit row schema as the independent source-bound setup inventory, including empty directories.
            var entries=new ArrayList<Map<String,Object>>();
            for(var item:rows.entrySet()){
                var row=new LinkedHashMap<String,Object>();row.put("path",item.getKey());for(var e:object(item.getValue()).entrySet())row.put(text(e.getKey()),e.getValue());entries.add(row);
            }
            result.put(runtime.getKey(),Map.of("root",root.toString(),"entries",entries));
        }
        return result;
    }
    static void verify(Map<String,Path> roots,Object expected,Limits limits,Runnable cancellation)throws IOException {
        var actual=capture(roots,limits,cancellation);
        if(!NextflowJson.json(actual).equals(NextflowJson.json(expected)))throw new IOException("Complete CADD runtime payload, path, permission or literal link differs from the separately bound setup; no result admitted");
    }
    private static int permissions(Path path)throws IOException {
        return path.getFileSystem().supportedFileAttributeViews().contains("unix")?((Number)Files.getAttribute(path,"unix:mode",LinkOption.NOFOLLOW_LINKS)).intValue()&07777:-1;
    }
}
