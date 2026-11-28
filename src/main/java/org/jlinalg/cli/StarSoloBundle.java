/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.nio.file.attribute.BasicFileAttributes;
import java.util.*;
import static org.jlinalg.cli.NextflowFiles.*;
import static org.jlinalg.cli.StarSoloIo.*;

/** Private, complete original-source evidence, immutable native verification and explicit fresh replay. */
final class StarSoloBundle {
    private StarSoloBundle() { }
    static final String COMPLETE="COMPLETE_SCOPED_ORIGINAL_STARsolo_WITH_FULL_INPUT_AND_NATIVE_MATRIX_AUDIT";
    static void finish(Path root,StarSoloWorkflow.Result result,Runnable cancellation)throws IOException {
        writeJson(root.resolve("producer.json"),producer());
        writeJson(root.resolve("analysis-status.json"),Map.of("status",COMPLETE,"results_admitted",true,"original_full_input_and_index_executed",true,"whole_paper_reproduced",false,"whole_goal_complete",false));
        Files.writeString(root.resolve("WARNINGS.md"),warnings(result.warnings()),StandardCharsets.UTF_8,StandardOpenOption.CREATE_NEW);
        writeJson(root.resolve("capture-files.json"),Map.of("schema_version",1,"authentication",false,"files",inventory(root,result.request(),cancellation)));
        StarSoloIo.size(root,result.request().capacity().workspaceBytes(),result.request().process().fileCount());
    }
    static Map<String,Object> verify(Path supplied,Path newScratch,Runnable cancellation)throws IOException {
        Path root=directory(supplied.toAbsolutePath().normalize()),scratch=newScratch.toAbsolutePath().normalize();directory(scratch.getParent());
        if(root.startsWith(scratch)||scratch.startsWith(root))throw new IOException("Portable verification requires NEW scratch disjoint from the immutable saved STARsolo bundle");Files.createDirectory(scratch);
        var r=StarSoloRequest.read(root.resolve("request.json"));checkSeal(root,r,cancellation);
        if(!same(producer(),json(root.resolve("producer.json"),67108864)))throw new IOException("Use the retained exact complete producing JAR for native STARsolo verification; never refresh the saved producer identity to obtain a pass");
        var status=object(json(root.resolve("analysis-status.json"),1048576));if(!COMPLETE.equals(status.get("status"))||!Boolean.TRUE.equals(status.get("results_admitted"))||!Boolean.FALSE.equals(status.get("whole_paper_reproduced"))||!Boolean.FALSE.equals(status.get("whole_goal_complete")))throw new IOException("Incomplete, failed or skipped source execution admits no complete saved bundle");
        process(root.resolve("version-process/process.json"));process(root.resolve("source-process/process.json"));
        var budget=new Budget(scratch,r.capacity().workspaceBytes());var input=StarSoloInputAudit.recompute(r,scratch,budget,cancellation,root);
        for(String name:List.of("SUMMARY.json","ARTIFACTS.json","fragments.jsonl"))equal(root.resolve("input-audit").resolve(name),scratch.resolve("input-audit").resolve(name));
        if(r.whitelist()!=null)equal(root.resolve("input-audit/whitelist.jsonl"),scratch.resolve("input-audit/whitelist.jsonl"));
        if(input.vcf()!=null)equal(root.resolve("input-audit/variants.jsonl"),scratch.resolve("input-audit/variants.jsonl"));
        if(input.junctions()!=null)equal(root.resolve("input-audit/junctions.jsonl"),scratch.resolve("input-audit/junctions.jsonl"));
        for(var row:input.artifacts())equal(root.resolve(text(row.get("staged_member"))),scratch.resolve(text(row.get("staged_member"))));
        var manifest=object(NextflowParameters.parse(utf8(bytes(root.resolve("index-metadata/star-index.json"),67108864)),67108864,1000000));
        if(!pin(root.resolve("index-metadata/star-index.json"),r.capacity().fileBytes(),cancellation).equals(r.index().pin()))throw new IOException("Saved index manifest differs from separately trusted request identity");
        var dict=new LinkedHashMap<String,Long>();for(Object item:list(manifest.get("reference_sequences"))){var row=object(item);if(dict.put(text(row.get("name")),integer(row.get("length"),1,Integer.MAX_VALUE))!=null)throw new IOException("Duplicate saved source dictionary");}
        StarSoloIndex.dictionary(root.resolve("index-metadata/chrNameLength.txt"),dict,r.capacity(),cancellation);
        var hashes=object(manifest.get("index_sha256"));for(String name:List.of("geneInfo.tab","chrNameLength.txt","genomeParameters.txt"))if(!pin(root.resolve("index-metadata").resolve(name),r.capacity().fileBytes(),cancellation).sha256().equals(text(hashes.get(name))))throw new IOException("Saved complete native index metadata identity differs");
        equal(root.resolve("index-metadata/COMPLETE-INDEX-BEFORE.json"),root.resolve("index-metadata/COMPLETE-INDEX-AFTER.json"));
        var audit=StarSoloOutputAudit.run(r,root,scratch.resolve("native-audit"),scratch,input.fragments(),dict,cancellation);
        if(!same(audit,json(root.resolve("native-audit/COMPLETED.json"),67108864)))throw new IOException("Whole original native matrix/filtered/input/index/SAM audit differs; no changed saved result admitted");
        checkSeal(root,r,cancellation);var result=Map.<String,Object>of("status","PASS_IMMUTABLE_PORTABLE_NATIVE_STARsolo_FULL_INPUT_AND_MATRIX_VERIFICATION","original_source_reexecuted",false,"original_complete_index_rehashed",false,"full_saved_bundle_unchanged",true,"whole_goal_complete",false);writeJson(scratch.resolve("COMPLETED.json"),result);return result;
    }
    static void admitReplay(Path root,Path newRequest,Runnable cancellation)throws IOException {
        var old=StarSoloRequest.read(root.resolve("request.json"));var next=StarSoloRequest.read(newRequest);
        // Scientific settings, original input byte identities and declared capacities remain exact.
        if(!same(withoutPaths(old.raw()),withoutPaths(next.raw())))throw new IOException("Fresh replay requires unchanged complete captured inputs, scientific settings and capacities; only explicit relocation to exactly identical artifacts is permitted");
        var originals=StarSoloWorkflow.artifacts(next);for(var item:originals){Path file=Path.of(item.file());require(file,"whole original fresh-replay input");if(!pin(file,next.capacity().fileBytes(),cancellation).equals(item.pin()))throw new IOException("Fresh replay original bytes differ from the complete captured input");}
    }
    private static Object withoutPaths(Object value)throws IOException {
        if(value instanceof Map<?,?> map){var result=new TreeMap<String,Object>();for(var row:map.entrySet())if(!text(row.getKey()).equals("file"))result.put(text(row.getKey()),withoutPaths(row.getValue()));return result;}
        if(value instanceof List<?> values){var result=new ArrayList<Object>();for(Object item:values)result.add(withoutPaths(item));return result;}return value;
    }
    static void checkSeal(Path root,StarSoloRequest.Request request,Runnable cancellation)throws IOException {
        var saved=object(json(root.resolve("capture-files.json"),67108864));keys(saved,"schema_version","authentication","files");integer(saved.get("schema_version"),1,1);
        if(!Boolean.FALSE.equals(saved.get("authentication"))||!same(saved.get("files"),inventory(root,request,cancellation)))throw new IOException("Complete original STARsolo evidence population/bytes/link targets changed; saved hashes do not authenticate a producer");
    }
    private static Map<String,Object> inventory(Path root,StarSoloRequest.Request request,Runnable cancellation)throws IOException {
        var files=new TreeMap<String,Object>();long[] total={0};int[] count={0};Files.walkFileTree(root,new SimpleFileVisitor<>(){
            private String name(Path path){return root.relativize(path).toString().replace('\\','/');}
            private void count()throws IOException {if(++count[0]>request.process().fileCount())throw new IOException("Complete saved STARsolo file/directory population exceeds declared capacity");}
            @Override public FileVisitResult preVisitDirectory(Path path,BasicFileAttributes a)throws IOException {cancellation.run();count();if(!path.toRealPath().equals(path))throw new IOException("Linked original bundle directory");if(!path.equals(root))files.put(name(path),Map.of("kind","directory"));return FileVisitResult.CONTINUE;}
            @Override public FileVisitResult visitFile(Path path,BasicFileAttributes a)throws IOException {
                cancellation.run();if(path.equals(root.resolve("capture-files.json")))return FileVisitResult.CONTINUE;count();String name=name(path);
                if(a.isSymbolicLink()){
                    if(!Set.of("source/Solo.out/SJ/raw/features.tsv","source/Solo.out/SJ/filtered/features.tsv").contains(name))throw new IOException("Unadmitted original source link in saved bundle");
                    files.put(name,Map.of("kind","symlink","literal_target",Files.readSymbolicLink(path).toString()));total[0]=Math.addExact(total[0],a.size());
                }else {
                    if(!a.isRegularFile()||!path.toRealPath().equals(path))throw new IOException("Nonregular or linked saved STARsolo member");Pin pin=pin(path,Math.max(67108864,request.capacity().fileBytes()),cancellation);total[0]=Math.addExact(total[0],pin.bytes());files.put(name,Map.of("kind","file","pin",pinMap(pin)));
                }
                if(total[0]>request.capacity().workspaceBytes())throw new IOException("Complete retained STARsolo evidence exceeds byte capacity");return FileVisitResult.CONTINUE;
            }
        });return files;
    }
    static Map<String,Object> producer()throws IOException {
        var containers=new TreeMap<String,Object>();var paths=new HashSet<Path>();var types=List.of(StarSoloBundle.class,StarSoloToolsCli.class,StarSoloRequest.class,StarSoloIo.class,StarSoloInputAudit.class,StarSoloAuxInputs.class,StarSoloOutputAudit.class,StarSoloIndex.class,StarSoloWorkflow.class,org.jlinalg.sequence.StarSoloCounts.class,NextflowFiles.class,NextflowJson.class,NextflowParameters.class,NfcoreProcess.class,NextflowProcess.class,org.jlinalg.workflow.LinuxProcessSnapshot.class,htsjdk.samtools.SamReaderFactory.class,org.apache.commons.compress.compressors.gzip.GzipCompressorInputStream.class);
        for(Class<?> type:types){try{
            Path source=Path.of(type.getProtectionDomain().getCodeSource().getLocation().toURI()).toAbsolutePath().normalize();if(!Files.isRegularFile(source,LinkOption.NOFOLLOW_LINKS))throw new IOException("Complete saved STARsolo evidence requires packaged producing JARs");paths.add(source);
        }catch(java.net.URISyntaxException invalid){throw new IOException("Invalid exact producing JAR location",invalid);}}
        for(Path source:paths){Pin identity=pin(source,1000000000L,()->{});containers.put(identity.sha256(),pinMap(identity));}return Map.of("schema_version",1,"authentication",false,"complete_jar_containers",containers);
    }
    private static void process(Path file)throws IOException {var row=object(json(file,67108864));if(!"completed-process-only".equals(row.get("status"))||integer(row.get("exit_code"),0,0)!=0||!list(row.get("owned_live_after_cleanup")).isEmpty())throw new IOException("Original complete owned source process/cleanup did not succeed");}
    private static void equal(Path first,Path second)throws IOException {if(Files.mismatch(first,second)!=-1)throw new IOException("Whole literal original/native ledger or staged bytes differ: "+first.getFileName());}
    private static boolean same(Object a,Object b)throws IOException{return NextflowJson.json(a).equals(NextflowJson.json(b));}
    static String warnings(List<String> warnings){return "# WARNINGS AND REQUIRED ACTIONS\n\n"+String.join("\n\n",warnings)+"\n\n"+StarSoloToolsCli.ACTION+"\n\nThis is an explicitly scoped current STARsolo workflow. Whole-paper reproduction and completion of the 250-paper goal are false. Keep original private data, runtimes, failed checks and scientific evidence. Hashes establish integrity, not authentication.\n";}
}
