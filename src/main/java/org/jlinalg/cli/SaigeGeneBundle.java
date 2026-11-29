/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.jlinalg.cli.NextflowFiles.*;
import java.io.IOException;
import java.nio.file.*;
import java.nio.file.attribute.BasicFileAttributes;
import java.util.*;

/** Closed private original-input evidence, portable native checks and strict replay. */
final class SaigeGeneBundle {
    private SaigeGeneBundle() { }
    private static final Set<String> EXCLUDED=Set.of("manifest.yaml","capture-files.json");
    private static final List<String> AUDIT_INPUTS=List.of("original-gene-results.tsv","original-gene-results.tsv.markerList.txt","gene.stdout","gene.stderr");
    private static final List<String> NATIVE_OUTPUTS=List.of("original-group-format.json","genotype-sample-ledger.tsv","gene-variant-ledger.tsv",
            "gene-member-ledger.tsv","gene-mask-ledger.tsv","gene-associations.tsv","gene-result-audit.tsv");

    static Pin producer() throws IOException {
        try {
            Path jar=Path.of(SaigeGeneToolsCli.class.getProtectionDomain().getCodeSource().getLocation().toURI()).toRealPath();
            if(!Files.isRegularFile(jar,LinkOption.NOFOLLOW_LINKS))throw new IOException("Use and retain the exact packaged producing JAR for private SAIGE gene evidence");
            return pin(jar,1000000000,()->{});
        }catch(java.net.URISyntaxException failure){throw new IOException("Original packaged gene producer unavailable",failure);}
    }
    static void start(Path root) throws IOException {
        writeJson(root.resolve("producer.json"),producer());
        writeJson(root.resolve("execution-root.json"),Map.of("root",root.toString().replace('\\','/')));
    }
    static void finish(Path root,SaigeGeneInputs.Spec spec) throws IOException {
        var original=fingerprint(json(root.resolve("producer.json"),100000),1000000000);
        if(!producer().equals(original))throw new IOException("Original gene producing JAR changed during analysis");
        var files=inventory(root,spec);writeJson(root.resolve("capture-files.json"),Map.of("schema_version",1,
                "kind","PRIVATE_WHOLE_ORIGINAL_SAIGE_GENE_EVIDENCE","producer",original,"files",files,
                "authentication",false,"independent_estimator_refit",false,"whole_goal_complete",false));
    }
    static void verify(Path saved,Path scratch) throws Exception {
        saved=saved.toAbsolutePath().normalize();scratch=scratch.toAbsolutePath().normalize();directory(saved);directory(scratch.getParent());
        if(saved.startsWith(scratch)||scratch.startsWith(saved))throw new IOException("Native scratch must be NEW and disjoint from the whole original gene bundle");
        Files.createDirectory(scratch);
        try {
            var spec=SaigeGeneInputs.read(saved.resolve("supplied-recipe.json"));
            var seal=object(json(saved.resolve("capture-files.json"),64*1048576));
            keys(seal,"schema_version","kind","producer","files","authentication","independent_estimator_refit","whole_goal_complete");
            integer(seal.get("schema_version"),1,1);
            if(!"PRIVATE_WHOLE_ORIGINAL_SAIGE_GENE_EVIDENCE".equals(seal.get("kind"))||!Boolean.FALSE.equals(seal.get("authentication"))
                    ||!Boolean.FALSE.equals(seal.get("independent_estimator_refit"))||!Boolean.FALSE.equals(seal.get("whole_goal_complete"))
                    ||!producer().equals(fingerprint(seal.get("producer"),1000000000))
                    ||!producer().equals(fingerprint(json(saved.resolve("producer.json"),100000),1000000000)))
                throw new IOException("Saved gene producer/seal differs; retain and use the exact original producing JAR; never refresh saved identities");
            Pin sealPin=pin(saved.resolve("capture-files.json"),64*1048576,()->{});
            var before=inventory(saved,spec);equalValue(before,seal.get("files"),"Complete original gene bytes/member population differs");
            var loader=new org.yaml.snakeyaml.LoaderOptions();loader.setMaxAliasesForCollections(0);loader.setNestingDepthLimit(64);loader.setCodePointLimit(16*1048576);
            var manifest=object(new org.yaml.snakeyaml.Yaml(new org.yaml.snakeyaml.constructor.SafeConstructor(loader)).load(utf8(bytes(saved.resolve("manifest.yaml"),16*1048576))));
            if(!"original-saige-gene-typed-audited-operation".equals(manifest.get("operation"))||!"completed-with-review-warnings".equals(manifest.get("analysis_status")))
                throw new IOException("Saved gene analysis lacks completed typed source provenance");
            var manifestPins=new TreeMap<String,Object>();object(manifest.get("output_sha256")).forEach((k,v)->manifestPins.put(String.valueOf(k).replace('\\','/'),v));
            var expectedPins=new TreeMap<String,Object>();before.forEach((name,value)->{var row=(Map<?,?>)value;if("file".equals(row.get("kind")))expectedPins.put(name,row.get("sha256"));});
            expectedPins.put("capture-files.json",sealPin.sha256());equalValue(manifestPins,expectedPins,"Whole gene wrapper manifest output pins differ");
            for(String file:List.of("analysis-status.json","results.json","session.json")) {
                var row=object(json(saved.resolve(file),file.equals("session.json")?32*1048576:1048576));
                if(!"completed-with-review-warnings".equals(row.get("status")))throw new IOException("Saved gene analysis was not completed");
            }
            var session=object(json(saved.resolve("session.json"),32*1048576));runtimeFamily(session);
            var rootResults=object(json(saved.resolve("results.json"),1048576));
            if(!"gene".equals(rootResults.get("operation"))||!pin(saved.resolve("native-audit.json"),8*1048576,()->{}).sha256().equals(rootResults.get("native_audit_sha256")))
                throw new IOException("Saved gene result/native audit identity differs");
            Path work=scratch.resolve("native");Files.createDirectory(work);
            for(String file:AUDIT_INPUTS)Files.copy(saved.resolve(file),work.resolve(file));
            var inputs=SaigeGeneRecorded.prepare(saved,spec,work);validateProcesses(saved,inputs,session);
            var report=SaigeGeneAudit.audit(inputs,work);writeJson(work.resolve("native-audit.json"),report);
            equalValue(json(saved.resolve("native-audit.json"),8*1048576),report,"Saved original gene native report differs");
            for(String file:NATIVE_OUTPUTS)if(!pin(saved.resolve(file),fileLimit(spec),()->{}).equals(pin(work.resolve(file),fileLimit(spec),()->{})))
                throw new IOException("Complete original gene native artifact differs: "+file);
            equalValue(before,inventory(saved,spec),"Saved gene bundle changed during native verification");
            if(!sealPin.equals(pin(saved.resolve("capture-files.json"),64*1048576,()->{})))throw new IOException("Saved original gene seal changed during verification");
            writeJson(scratch.resolve("COMPLETED.json"),Map.of("status","PASS_COMPLETE_IMMUTABLE_ORIGINAL_GENE_NATIVE_VERIFICATION",
                    "source_reexecuted",false,"original_bundle_unchanged",true,"whole_goal_complete",false));
        }catch(Exception failure) {
            writeJson(scratch.resolve("FAILURE.json"),Map.of("status","FAIL2_NO_NATIVE_GENE_EVIDENCE_ADMISSION","cause",failure.toString(),
                    "required_action","Retain the original complete bundle and exact producing JAR. Diagnose the named identity/source/native mismatch; do not replace original inputs, change expected source values or refresh saved identities."));
            throw failure;
        }
    }
    static void runtimeFamily(Map<?,?> session) throws IOException {
        byte[] raw;
        try(var stream=SaigeGeneBundle.class.getResourceAsStream("/org/jlinalg/omics/saige-runtime-lock.json")) {
            if(stream==null)throw new IOException("Packaged original SAIGE lock missing");raw=stream.readNBytes(16*1048576+1);
        }
        if(raw.length>16*1048576)throw new IOException("Oversized packaged SAIGE lock");var lock=object(SimpleJson.parse(utf8(raw)));
        if(!sha(raw).equals(session.get("runtime_lock_sha256"))||!Objects.equals(lock.get("source_commit"),session.get("source_commit"))
                ||!Objects.equals(lock.get("version"),session.get("upstream_version")))throw new IOException("Captured original SAIGE source/runtime family differs");
    }
    private static void validateProcesses(Path saved,SaigeGeneInputs.Prepared inputs,Map<?,?> session) throws Exception {
        String root=text(object(json(saved.resolve("execution-root.json"),100000)).get("root")),home=text(session.get("runtime_home"));
        var probe=object(session.get("actual_runtime_probe"));
        try(var stream=SaigeGeneBundle.class.getResourceAsStream("/org/jlinalg/omics/saige-runtime-lock.json")) {
            var lock=object(SimpleJson.parse(utf8(stream.readAllBytes())));
            if(!Objects.equals(lock.get("R"),probe.get("R"))||!Objects.equals(lock.get("R_packages"),probe.get("packages"))
                    ||!(home+"/source/.pixi/envs/default/lib/R/library").equals(probe.get("library_paths")))
                throw new IOException("Captured original R/package probe differs");
        }
        var calls=list(session.get("processes"));if(calls.size()!=2)throw new IOException("Original gene evidence requires exactly the runtime probe and typed source process");
        var expected=new ArrayList<String>(List.of(home+"/source/.pixi/envs/default/bin/Rscript","--vanilla",home+"/source/extdata/step2_SPAtests.R"));
        String current=saved.toString().replace('\\','/');
        for(String arg:SaigeGeneInputs.command(inputs,saved))expected.add(arg.replace('\\','/').replace(current+"/",root+"/"));
        var probeCommand=List.of(home+"/source/.pixi/envs/default/bin/Rscript","--vanilla",home+"/adapter/saige_probe.R",home+"/source/.pixi/envs/default");
        for(int i=0;i<2;i++) {
            var call=object(calls.get(i));equalValue(call.get("command"),i==0?probeCommand:expected,"Captured original gene argv differs from every typed scientific setting");
            if(integer(call.get("exit_code"),0,0)!=0||!Boolean.FALSE.equals(call.get("alive_after_cleanup"))||Boolean.TRUE.equals(call.get("timed_out")))
                throw new IOException("Original gene source process did not complete cleanly");
        }
    }
    static void admitReplay(Path saved,Path recipe) throws Exception {
        var old=SaigeGeneInputs.read(saved.resolve("supplied-recipe.json"));var next=SaigeGeneInputs.read(recipe);
        var a=scientific(old.structural().source());var b=scientific(next.structural().source());
        equalValue(a,b,"Replay requires every unchanged original scientific and capacity setting");
        for(String suffix:List.of(".bed",".bim",".fam"))same(saved.resolve("inputs/genotypes"+suffix),Path.of(next.structural().prefix()+suffix),fileLimit(old));
        same(saved.resolve("inputs/original.groups"),next.groupFile(),fileLimit(old));
        for(String name:SaigeGeneRecorded.MODEL)same(saved.resolve("model/"+name),next.structural().modelBundle().resolve(name),fileLimit(old));
        if(Files.exists(saved.resolve("model/grm.mtx")))for(String name:List.of("grm.mtx","sample-ids.txt"))same(saved.resolve("model/"+name),next.structural().modelBundle().resolve("inputs/"+name),fileLimit(old));
    }
    private static Map<Object,Object> scientific(Map<?,?> value) throws IOException {
        var copy=new LinkedHashMap<Object,Object>(value);copy.remove("model_bundle");copy.remove("genotypes");
        var groups=new LinkedHashMap<Object,Object>(object(copy.get("groups")));groups.remove("file");copy.put("groups",groups);return copy;
    }
    static void compareReplay(Path original,Path replay,SaigeGeneInputs.Spec spec) throws IOException {
        for(String name:List.of("original-gene-results.tsv","original-gene-results.tsv.markerList.txt","original-gene-results.tsv.singleAssoc.txt","original-gene-results.tsv.index"))
            same(original.resolve(name),replay.resolve(name),fileLimit(spec));
        writeJson(replay.resolve("replay-comparison.json"),Map.of("status","PASS_FRESH_WHOLE_ORIGINAL_GENE_SOURCE_REPLAY",
                "every_original_group_marker_single_diagnostic_and_index_byte_equal",true,"whole_goal_complete",false));
    }
    private static void same(Path one,Path two,long limit) throws IOException {
        if(!pin(one,limit,()->{}).equals(pin(two,limit,()->{})))throw new IOException("Whole original gene replay input/output bytes differ: "+one.getFileName()+"; retain both attempts without changing expected data");
    }
    private static long fileLimit(SaigeGeneInputs.Spec spec){return Math.max(Math.max(spec.structural().maxBytes(),spec.structural().maxResultBytes()),512L*1048576);}
    private static Map<String,Object> inventory(Path root,SaigeGeneInputs.Spec spec) throws IOException {
        directory(root);var entries=new TreeMap<String,Object>();long[] size={0};int[] count={0};
        long limit=Math.addExact(Math.multiplyExact(4,spec.structural().maxBytes()),Math.addExact(Math.multiplyExact(8,spec.structural().maxResultBytes()),2L*1073741824));
        Files.walkFileTree(root,new SimpleFileVisitor<>() {
            @Override public FileVisitResult preVisitDirectory(Path path,BasicFileAttributes attrs) throws IOException {
                if(++count[0]>4096||!path.toRealPath().equals(path))throw new IOException("Closed original gene directory population exceeds4096members or contains aliases");
                if(!path.equals(root))entries.put(member(root.relativize(path).toString().replace('\\','/')),Map.of("kind","directory"));return FileVisitResult.CONTINUE;
            }
            @Override public FileVisitResult visitFile(Path path,BasicFileAttributes attrs) throws IOException {
                if(++count[0]>4096||!attrs.isRegularFile())throw new IOException("Closed original gene capture has nonregular or excessive members");
                String name=member(root.relativize(path).toString().replace('\\','/'));var identity=pin(path,fileLimit(spec),()->{});
                size[0]=Math.addExact(size[0],identity.bytes());if(size[0]>limit)throw new IOException("Whole original gene capture exceeds complete evidence byte capacity");
                if(!EXCLUDED.contains(name))entries.put(name,Map.of("kind","file","bytes",identity.bytes(),"sha256",identity.sha256()));return FileVisitResult.CONTINUE;
            }
        });return entries;
    }
    private static void equalValue(Object one,Object two,String message) throws IOException {
        if(!NextflowJson.json(one).equals(NextflowJson.json(two)))throw new IOException(message);
    }
}
