/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.*;
import java.nio.file.attribute.BasicFileAttributes;
import java.util.*;
import static org.jlinalg.cli.NextflowFiles.*;

/** Closed original source namespace; scientific runtime payloads are verified separately, never skipped as source files. */
final class CaddPredictionSource {
    private CaddPredictionSource() { }
    static Set<String> setupMembers(String environment)throws IOException {
        if(!environment.matches("[a-f0-9]{32}_"))throw new IOException("Require the genuine explicit-pin Snakemake environment name; no alternate source environment substituted");
        return Set.of("envs/environment_minimal.linux-64.pin.txt","envs/conda/"+environment+".pin.txt","envs/conda/"+environment+".env_setup_done");
    }
    static Map<String,Pin> verify(Path source,Path science,Map<String,Pin> setup,Runnable cancellation)throws IOException {
        directory(source);directory(science);
        if(!science.getParent().equals(source.resolve("envs/conda")))throw new IOException("Original source must resolve its exact scientific environment within its declared Conda prefix");
        String environment=science.getFileName().toString();if(!setup.keySet().equals(setupMembers(environment)))throw new IOException("Bind every genuine source-supported explicit-pin/setup record separately");
        var expected=new TreeMap<>(CaddPredictionProfiles.sourceFiles());expected.putAll(setup);
        var allowedDirectories=new HashSet<String>();allowedDirectories.add("");
        for(String member:expected.keySet())for(Path parent=Path.of(member).getParent();parent!=null;parent=parent.getParent())allowedDirectories.add(parent.toString().replace('\\','/'));
        String environmentRelative=source.relativize(science).toString().replace('\\','/');allowedDirectories.add(environmentRelative);
        Set<String> emptyMountpoints=Set.of("data/annotations/GRCh37_v1.6","data/annotations/GRCh38_v1.6");allowedDirectories.addAll(emptyMountpoints);
        var seen=new HashSet<String>();
        Files.walkFileTree(source,new SimpleFileVisitor<>(){
            @Override public FileVisitResult preVisitDirectory(Path path,BasicFileAttributes attributes)throws IOException {
                cancellation.run();String relative=source.relativize(path).toString().replace('\\','/');
                if(!path.toRealPath().equals(path)||!allowedDirectories.contains(relative))throw new IOException("Unexpected/linked original CADD source directory: "+path);
                if(path.equals(science))return FileVisitResult.SKIP_SUBTREE;
                if(emptyMountpoints.contains(relative)){try(var entries=Files.list(path)){if(entries.findAny().isPresent())throw new IOException("Original CADD reference bind mountpoint must be empty on the host: "+path);}return FileVisitResult.SKIP_SUBTREE;}
                return FileVisitResult.CONTINUE;
            }
            @Override public FileVisitResult visitFile(Path path,BasicFileAttributes attributes)throws IOException {
                cancellation.run();String relative=source.relativize(path).toString().replace('\\','/');
                if(!attributes.isRegularFile()||!expected.containsKey(relative)||!path.toRealPath().equals(path))throw new IOException("Unadmitted/shadowing original CADD source member: "+path);
                if(!pin(path,1000000000L,cancellation).equals(expected.get(relative)))throw new IOException("Original CADD source or genuine supported setup bytes differ: "+relative);
                seen.add(relative);return FileVisitResult.CONTINUE;
            }
        });
        if(!seen.equals(expected.keySet())){var missing=new TreeSet<>(expected.keySet());missing.removeAll(seen);throw new NextflowProcess.Unavailable("Incomplete exact CADD source/setup: "+missing+". Complete the original permitted source and genuine explicit environment setup separately; dependent analysis skipped.");}
        if(Files.exists(source.resolve("data/omicsmatic_predict_all_absent"),LinkOption.NOFOLLOW_LINKS))throw new IOException("Declared PREDICT_ALL absent-cache path exists; preserve it and use a separately valid exact setup");
        return Collections.unmodifiableMap(expected);
    }
}
