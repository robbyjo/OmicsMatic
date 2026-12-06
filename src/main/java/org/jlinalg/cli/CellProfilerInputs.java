/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import io.jhdf.HdfFile;
import io.jhdf.api.Group;
import java.io.IOException;
import java.lang.reflect.Array;
import java.net.URI;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;

/** Prepare private image copies and the active text pipeline; embedded project file lists may be machine-specific. */
final class CellProfilerInputs {
    private CellProfilerInputs() { }
    record Staged(Path directory, Path list, Path pipeline, Map<String,String> originals, List<Map<String,String>> redirects) { }

    static Path file(String value) throws IOException {
        Path p=Path.of(value).toRealPath();
        if (!Files.isRegularFile(p) || !Files.isReadable(p)) throw new IOException("Expected readable file: "+p);
        return p;
    }

    static Staged stage(Path work,Path project,Path source,boolean directory,Path destination) throws IOException {
        Path images=Files.createDirectory(work.resolve("images"));
        Path pipeline=work.resolve("experiment.cppipe");
        if (project.getFileName().toString().toLowerCase(Locale.ROOT).endsWith(".cpproj")) {
            Files.writeString(pipeline,activePipeline(project));
        } else {
            if (!project.getFileName().toString().toLowerCase(Locale.ROOT).endsWith(".cppipe"))
                throw new IOException("Supply a .cppipe pipeline or .cpproj project.");
            Files.copy(project,pipeline);
        }
        try (var reader=Files.newBufferedReader(pipeline)) {
            String header=reader.readLine();
            if (header==null || !header.startsWith("CellProfiler Pipeline:"))
                throw new IOException("Missing CellProfiler text pipeline header.");
            for (String line; (line=reader.readLine())!=null;) {
                if ((line.startsWith("EditObjectsManually:[") || line.startsWith("IdentifyObjectsManually:["))
                        && !line.contains("|enabled:False|") && !line.contains("|enabled:False]"))
                    throw new IOException("Interactive CellProfiler module "+line.substring(0,line.indexOf(':'))+
                            " requires GUI curation. Complete the ROI review in the original GUI, export label images, then run cellprofiler measure.");
            }
        }
        var redirects=CellProfilerOutputPaths.prepare(pipeline,work.resolve("exports"));
        List<Path> files=new ArrayList<>();
        Path root=source;
        if (directory) {
            if (!Files.isDirectory(source)) throw new IOException("Expected an image directory: "+source);
            if (destination.toFile().getCanonicalFile().toPath().startsWith(source) || work.startsWith(source))
                throw new IOException("Choose --out outside the source image directory.");
            try (var stream=Files.walk(source)) {
                for (Path p:(Iterable<Path>)stream::iterator) {
                    if (Files.isSymbolicLink(p)) throw new IOException("Supply regular input files in place of symbolic links: "+p);
                    if (Files.isRegularFile(p)) files.add(p);
                }
            }
            files.sort(Comparator.naturalOrder());
        } else {
            try (var reader=Files.newBufferedReader(source)) {
                String line;
                while ((line=reader.readLine())!=null) {
                    String entry=line.strip();
                    if (entry.isEmpty()) continue;
                    Path p=entry.startsWith("file:") ? Path.of(URI.create(entry)) : source.getParent().resolve(entry);
                    files.add(file(p.toString()));
                }
            }
            if (!files.isEmpty()) {
                root=files.get(0).getParent();
                for (Path p:files) while (root!=null && !p.startsWith(root)) root=root.getParent();
                if (root==null) throw new IOException("The supplied image files require a common filesystem root.");
            }
        }
        if (files.isEmpty()) throw new IOException("The input contains no image files.");
        var originals=new TreeMap<String,String>();
        Path list=work.resolve("file-list.txt");
        try (var writer=Files.newBufferedWriter(list)) {
            for (Path p:files) {
                Path rel=root.relativize(p),copy=images.resolve(rel);
                if (rel.toString().isBlank() || p.toString().contains("\n") || p.toString().contains("\r"))
                    throw new IOException("Image path cannot be represented in the upstream file list: "+p);
                if (originals.containsKey(rel.toString())) throw new IOException("Duplicate input file: "+p);
                Files.createDirectories(copy.getParent());
                Files.copy(p,copy);
                String digest=FollowupSupport.hash(copy);
                if (!digest.equals(FollowupSupport.hash(p))) throw new IOException("Image changed during staging: "+p);
                originals.put(rel.toString(),digest);
                writer.write(copy.toString()); writer.newLine();
            }
        }
        return new Staged(images,list,pipeline,originals,redirects);
    }

    static String activePipeline(Path project) throws IOException {
        try (var hdf=new HdfFile(project.toFile())) {
            var meas=hdf.getByPath("/Measurements");
            if (!(meas instanceof Group measurements)) throw new IOException("Missing project Measurements group.");
            String found=null;
            for (var run:measurements.getChildren().values()) {
                if (!(run instanceof Group group)) continue;
                var exp=group.getChildren().get("Experiment");
                if (!(exp instanceof Group experiment)) continue;
                var marker=experiment.getChildren().get("Pipeline_Pipeline");
                if (!(marker instanceof Group pipe)) continue;
                Object values=pipe.getDatasetByPath("data").getDataFlat();
                Object indices=pipe.getDatasetByPath("index").getDataFlat();
                if (Array.getLength(indices)%3!=0) throw new IOException("Malformed experiment pipeline index.");
                String active=null;
                for (int i=0;i<Array.getLength(indices);i+=3) {
                    if (((Number)Array.get(indices,i)).longValue()!=0) continue;
                    int lo=Math.toIntExact(((Number)Array.get(indices,i+1)).longValue());
                    int hi=Math.toIntExact(((Number)Array.get(indices,i+2)).longValue());
                    if (lo<0 || hi!=lo+1 || hi>Array.getLength(values) || active!=null)
                        throw new IOException("Ambiguous active pipeline in the experiment index.");
                    Object text=Array.get(values,lo);
                    if (text instanceof String s) active=s;
                    else if (text instanceof byte[] bytes) active=new String(bytes,StandardCharsets.UTF_8);
                    else throw new IOException("Unsupported project pipeline encoding.");
                }
                if (active!=null) {
                    if (found!=null && !found.equals(active))
                        throw new IOException("Project contains multiple distinct active pipelines; export the desired one as .cppipe.");
                    found=active;
                }
            }
            if (found==null) throw new IOException("Project has no indexed experiment pipeline; export a .cppipe from CellProfiler.");
            return found;
        }
    }

    /** Preserve outputs written using 'same folder as image' and reject overwrites or links. */
    static void collectSiblingOutputs(Staged input,Path exports) throws IOException {
        for (var item:input.originals.entrySet()) {
            Path copy=input.directory.resolve(item.getKey());
            if (Files.isSymbolicLink(copy) || !Files.isRegularFile(copy) || !FollowupSupport.hash(copy).equals(item.getValue()))
                throw new IOException("Pipeline replaced a staged source image: "+item.getKey()+". Change its output settings.");
        }
        try (var tree=Files.walk(input.directory)) {
            for (Path p:(Iterable<Path>)tree::iterator) {
                if (Files.isSymbolicLink(p)) throw new IOException("Pipeline produced a symbolic link: "+p);
                Path rel=input.directory.relativize(p);
                if (Files.isRegularFile(p) && !input.originals.containsKey(rel.toString())) {
                    Path target=exports.resolve("beside-input").resolve(rel);
                    Files.createDirectories(target.getParent()); Files.move(p,target);
                }
            }
        }
    }
}
