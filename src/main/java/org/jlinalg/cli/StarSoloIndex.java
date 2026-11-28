/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.NextflowFiles.*;
import static org.jlinalg.cli.StarSoloIo.*;

/** Exact annotated STAR index inventory, kept external and read in its entirety. */
final class StarSoloIndex {
    private StarSoloIndex() { }
    private static final Set<String> REQUIRED=Set.of("Genome","SA","SAindex","genomeParameters.txt","chrName.txt","chrLength.txt","chrStart.txt","chrNameLength.txt",
        "geneInfo.tab","transcriptInfo.tab","exonInfo.tab","exonGeTrInfo.tab","sjdbInfo.txt","sjdbList.out.tab","sjdbList.fromGTF.out.tab");
    record Index(Path setup,Map<String,Object> manifest,Map<String,Pin> components,Pin geneIds,Map<String,Long> dictionary) {
        Index {manifest=Collections.unmodifiableMap(new LinkedHashMap<>(manifest));components=Collections.unmodifiableMap(new TreeMap<>(components));dictionary=Collections.unmodifiableMap(new LinkedHashMap<>(dictionary));}
        Path directory(){return setup.resolve("index");}
    }
    static Index capture(StarSoloRequest.Request request,Path root,Budget budget,Runnable cancellation)throws IOException {
        var artifact=request.index();Path original=Path.of(artifact.file());require(original,"annotated STAR index manifest");
        Path setup=directory(original.getParent());if(setup.startsWith(root)||root.startsWith(setup))throw new IOException("Original index setup and NEW analysis must be disjoint");
        Path captured=Files.createDirectory(root.resolve("index-metadata"));StarSoloIo.capture(artifact,captured.resolve("star-index.json"),request.capacity(),budget,cancellation);
        var source=object(NextflowParameters.parse(utf8(bytes(captured.resolve("star-index.json"),67108864)),67108864,1000000));
        keys(source,"schema_version","engine","version","reference_sha256","reference_sequences","gtf_sha256","gene_ids_sha256","sjdb_overhang","sa_index_bases","chr_bin_bits","index_sha256");
        integer(source.get("schema_version"),1,1);if(!"STAR".equals(source.get("engine"))||!StarSoloRequest.VERSION.equals(source.get("version")))throw new IOException("Exact STAR2.7.11b annotated index required; no historic index is silently reused");
        for(String key:List.of("reference_sha256","gtf_sha256","gene_ids_sha256"))if(!text(source.get(key)).matches("[0-9a-f]{64}"))throw new IOException("Index requires complete original reference, GTF and gene identifier identities");
        integer(source.get("sjdb_overhang"),1,1000000);integer(source.get("sa_index_bases"),1,14);integer(source.get("chr_bin_bits"),1,18);
        var dict=new LinkedHashMap<String,Long>();for(Object raw:list(source.get("reference_sequences"))){var row=object(raw);keys(row,"name","length");String name=text(row.get("name"));
            if(name.isEmpty()||name.chars().anyMatch(c->Character.isWhitespace(c)||Character.isISOControl(c))||dict.put(name,integer(row.get("length"),1,Integer.MAX_VALUE))!=null)throw new IOException("Invalid literal index contig dictionary; aliases are never inferred");
            if(dict.size()>request.capacity().axisEntries())throw new IOException("Complete contig dictionary exceeds declared capacity");
        }
        if(dict.isEmpty())throw new IOException("Empty original index dictionary");var hashes=object(source.get("index_sha256"));
        if(!hashes.keySet().containsAll(REQUIRED)||hashes.size()>request.process().fileCount())throw new IOException("Complete annotated index component population missing/excessive");
        Path index=directory(setup.resolve("index"));var components=new TreeMap<String,Pin>();var names=new HashSet<String>();
        try(var files=Files.list(index)){for(Path file:files.toList()){
            cancellation.run();String name=file.getFileName().toString();if(!name.matches("[A-Za-z0-9_.-]+")||name.equals(".")||name.equals("..")||!hashes.containsKey(name)||!Files.isRegularFile(file,LinkOption.NOFOLLOW_LINKS))throw new IOException("Unlisted/nonregular original index component; complete index population required");
            String expected=text(hashes.get(name));if(!expected.matches("[0-9a-f]{64}"))throw new IOException("Invalid complete index component SHA256");
            Pin actual=pin(file,request.capacity().fileBytes(),cancellation);if(!expected.equals(actual.sha256()))throw new IOException("Original full index component differs: "+name);components.put(name,actual);names.add(name);
        }}
        if(!names.equals(hashes.keySet()))throw new IOException("Missing complete original index component");
        Path ids=setup.resolve("gene-ids.txt");require(ids,"complete annotated index gene identifiers");Pin geneIds=pin(ids,request.capacity().fileBytes(),cancellation);
        if(!geneIds.sha256().equals(source.get("gene_ids_sha256")))throw new IOException("Original index gene identifiers differ");
        for(String name:List.of("geneInfo.tab","chrNameLength.txt","genomeParameters.txt"))StarSoloIo.capture(new StarSoloRequest.Artifact(index.resolve(name).toString(),components.get(name)),captured.resolve(name),request.capacity(),budget,cancellation);
        StarSoloIo.capture(new StarSoloRequest.Artifact(ids.toString(),geneIds),captured.resolve("gene-ids.txt"),request.capacity(),budget,cancellation);
        dictionary(captured.resolve("chrNameLength.txt"),dict,request.capacity(),cancellation);
        var manifest=new LinkedHashMap<String,Object>();for(var row:source.entrySet())manifest.put(text(row.getKey()),row.getValue());Index result=new Index(setup,manifest,components,geneIds,dict);
        verify(result,request,cancellation);json(captured.resolve("COMPLETE-INDEX-BEFORE.json"),record(result),budget);return result;
    }
    static void verify(Index index,StarSoloRequest.Request request,Runnable cancellation)throws IOException {
        if(!pin(Path.of(request.index().file()),request.capacity().fileBytes(),cancellation).equals(request.index().pin()))throw new IOException("Original trusted index manifest changed");
        directory(index.setup);directory(index.directory());var names=new HashSet<String>();try(var paths=Files.list(index.directory())){
            for(Path file:paths.toList()){
                String name=file.getFileName().toString();if(!index.components.containsKey(name)||!pin(file,request.capacity().fileBytes(),cancellation).equals(index.components.get(name)))throw new IOException("Complete original index changed: "+name);names.add(name);
            }
        }
        if(!names.equals(index.components.keySet())||!pin(index.setup.resolve("gene-ids.txt"),request.capacity().fileBytes(),cancellation).equals(index.geneIds))throw new IOException("Original index population/gene identifiers changed");
    }
    static Map<String,Object> record(Index index){var parts=new TreeMap<String,Object>();index.components.forEach((k,v)->parts.put(k,pinMap(v)));return Map.of("complete_components",parts,"gene_ids",pinMap(index.geneIds),"dictionary",index.dictionary,"original_index_reduced",false);}
    static void dictionary(Path file,Map<String,Long> expected,StarSoloRequest.Capacity limits,Runnable cancellation)throws IOException {
        var actual=new LinkedHashMap<String,Long>();try(var lines=new Lines(file,limits.lineBytes(),limits.fileBytes(),cancellation)){
            for(byte[] raw=lines.next();raw!=null;raw=lines.next()){
                String[] fields=utf8Strict(raw).split("\\t",-1);if(fields.length!=2||!fields[1].matches("[1-9][0-9]*"))throw new IOException("Original index contig dictionary structure differs");
                long length;try{length=Long.parseLong(fields[1]);}catch(NumberFormatException invalid){throw new IOException("Original contig length overflows",invalid);}
                if(actual.put(fields[0],length)!=null||actual.size()>limits.axisEntries())throw new IOException("Duplicate/excessive original contig dictionary");
            }
        }
        if(!new ArrayList<>(actual.entrySet()).equals(new ArrayList<>(expected.entrySet())))throw new IOException("Complete literal source contig names/lengths/order differ from trusted index manifest");
    }
}
