/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.nio.file.attribute.BasicFileAttributes;
import java.security.*;
import java.util.*;
import java.util.concurrent.TimeUnit;
import java.util.zip.GZIPInputStream;
import static org.jlinalg.cli.NextflowFiles.*;

/** Full original reference identities, whole-byte preparation and closed namespace integrity. Never selects tracks. */
final class CaddPredictionReference {
    private CaddPredictionReference() { }
    static final String KIND="CADD16_COMPLETE_REFERENCE_SETUP";
    static final Pin GRCH38=new Pin(630761,"3f4423a36f226fe95041565a49f70a4a44cbb619b1a81a07665b1db1bab5d3aa");
    static final Pin GRCH37=new Pin(560005,"d8770084e3783cb44e945876ecf5ea6d7e7e91a338971c3c310432c780e36e11");
    record Member(String kind,Pin pin) { }
    record Catalog(String assembly,Pin identity,Map<String,Member> members,long bytes) { }
    record State(String kind,long bytes,String key,long modified) { }
    record Limits(long fileBytes,long totalBytes,int members) {
        Limits {if(fileBytes<1||totalBytes<1||members<1)throw new IllegalArgumentException("Positive complete original-reference capacities required");}
    }
    record Snapshot(Path root,Catalog catalog,Map<String,State> states,boolean fullRead) { }
    record Binding(Path manifest,Pin manifestPin,Path snapshotFile,Pin snapshotPin,Snapshot snapshot,Limits limits) {
        void verifyMetadata()throws IOException {integrity();walk(snapshot.root(),snapshot.catalog(),limits,snapshot,false,()->{},(name,bytes,files,total)->{});}
        void verifyFull()throws IOException {integrity();walk(snapshot.root(),snapshot.catalog(),limits,snapshot,true,()->{},(name,bytes,files,total)->{});}
        private void integrity()throws IOException {if(!pin(manifest,67108864,()->{}).equals(manifestPin)||!pin(snapshotFile,67108864,()->{}).equals(snapshotPin))throw new IOException("Changed trusted CADD reference manifest/snapshot");}
    }
    @FunctionalInterface interface Progress {void update(String member,long fileBytes,int files,long totalBytes)throws IOException;}

    static Catalog catalog(String assembly)throws IOException {
        var spec=CaddPredictionProfiles.assembly(assembly);
        Pin identity=switch(assembly){case "GRCh37"->GRCH37;case "GRCh38"->GRCH38;default->throw new NextflowProcess.Unavailable("The complete original CADD1.6 reference profile is unavailable; supply the exact supported assembly or skip dependent prediction, without assembly substitution.");};
        byte[] encoded=CaddPredictionProfiles.resource("REFERENCE_"+assembly+".json.gz",identity),raw;
        try(var input=new GZIPInputStream(new ByteArrayInputStream(encoded))){raw=input.readNBytes(8388609);if(raw.length>8388608||input.read()!=-1)throw new IOException("Complete packaged original-reference identities exceed capacity");}
        var p=object(NextflowParameters.parse(utf8(raw),8388608,400000));keys(p,"schema_version","assembly","version","archive","archive_root","original_members","entries","scope");integer(p.get("schema_version"),1,1);
        if(!assembly.equals(p.get("assembly"))||!"1.6".equals(p.get("version"))||!(assembly+"_v1.6").equals(p.get("archive_root"))||!NextflowJson.json(p.get("archive")).equals(NextflowJson.json(spec.get("reference_archive"))))throw new IOException("Original reference assembly/archive identity differs");
        var members=new TreeMap<String,Member>();long bytes=0;int files=0;
        for(var entry:object(p.get("entries")).entrySet()){
            String name=member(text(entry.getKey()));var row=object(entry.getValue());String kind=text(row.get("kind"));
            if(kind.equals("directory")){keys(row,"kind");members.put(name,new Member(kind,null));}
            else if(kind.equals("file")){keys(row,"kind","bytes","sha256");Pin value=fingerprint(row,1000000000000L);bytes=Math.addExact(bytes,value.bytes());files++;members.put(name,new Member(kind,value));}
            else throw new IOException("Unknown original reference member kind; no member omitted");
        }
        int expectedMembers=assembly.equals("GRCh37")?12656:14940,expectedFiles=assembly.equals("GRCh37")?11914:13610;
        long expectedBytes=assembly.equals("GRCh37")?154439658036L:231206587361L;
        if(members.size()+1!=integer(p.get("original_members"),1,1000000)||members.size()!=expectedMembers||files!=expectedFiles||bytes!=expectedBytes)throw new IOException("Complete original reference population/byte total differs for "+assembly);
        for(String name:members.keySet())for(Path parent=Path.of(name).getParent();parent!=null;parent=parent.getParent()){var expected=members.get(parent.toString().replace('\\','/'));if(expected==null||!expected.kind().equals("directory"))throw new IOException("Original reference member has an undeclared parent");}
        return new Catalog(assembly,identity,Collections.unmodifiableMap(members),bytes);
    }
    static Path prepare(Path definition,Path supplied,Runnable cancellation)throws IOException {
        CaddPredictionRuntime.linux();Path out=supplied.toAbsolutePath().normalize();directory(out.getParent());Files.createDirectory(out);
        try {
            Pin before=pin(definition,1048576,cancellation);Files.copy(definition,out.resolve("definition.json"));if(!before.equals(pin(definition,1048576,cancellation))||!before.equals(pin(out.resolve("definition.json"),1048576,cancellation)))throw new IOException("Reference definition changed while capturing it");
            var p=object(json(out.resolve("definition.json"),1048576));keys(p,"schema_version","assembly","root","maximum_reference_file_bytes","maximum_reference_bytes","maximum_members");integer(p.get("schema_version"),1,1);var catalog=catalog(text(p.get("assembly")));Path root=Path.of(CaddPredictionRequest.path(p.get("root")));CaddPredictionRuntime.require(root,"entire original CADD1.6 reference directory");directory(root);
            if(root.startsWith(out)||out.startsWith(root))throw new IOException("Reference setup evidence and entire original data directory must be disjoint");
            var limits=limits(p);Path progress=out.resolve("progress.json");long[] last={0};
            Progress report=(name,bytes,files,total)->{long now=System.nanoTime();if(now-last[0]>1000000000L){last[0]=now;writeProgress(progress,Map.of("status","HASHING_EVERY_ORIGINAL_REFERENCE_FILE","member",name,"current_file_bytes",bytes,"verified_files",files,"verified_bytes",total));}};
            var snapshot=walk(root,catalog,limits,null,true,cancellation,report);writeJson(out.resolve("snapshot.json"),snapshotJson(snapshot));
            var manifest=new LinkedHashMap<String,Object>();manifest.put("schema_version",1);manifest.put("kind",KIND);manifest.put("assembly",catalog.assembly());manifest.put("root",root.toString());manifest.put("reference_identity",catalog.identity());manifest.put("snapshot",pin(out.resolve("snapshot.json"),67108864,cancellation));manifest.put("maximum_reference_file_bytes",limits.fileBytes());manifest.put("maximum_reference_bytes",limits.totalBytes());manifest.put("maximum_members",limits.members());manifest.put("full_sha256_verified",true);manifest.put("authentication",false);writeJson(out.resolve("manifest.json"),manifest);return out.resolve("manifest.json");
        }catch(IOException|RuntimeException failure){try{writeJson(out.resolve("FAILURE.json"),Map.of("status",failure instanceof NextflowProcess.Unavailable?"SKIP3_DEPENDENT_PREDICTION_SKIPPED":"FAIL2_NO_COMPLETE_REFERENCE_SETUP","error",failure.toString(),"required_action",action()));}catch(IOException diagnostic){failure.addSuppressed(diagnostic);}throw failure;}
    }
    static Binding load(CaddPredictionRequest.Artifact artifact)throws IOException {
        CaddPredictionRuntime.linux();Path file=Path.of(artifact.file());CaddPredictionRuntime.require(file,"separately prepared complete original-reference manifest");if(!pin(file,67108864,()->{}).equals(artifact.pin()))throw new IOException("Explicitly trusted original reference manifest SHA256 differs");
        var p=object(json(file,67108864));keys(p,"schema_version","kind","assembly","root","reference_identity","snapshot","maximum_reference_file_bytes","maximum_reference_bytes","maximum_members","full_sha256_verified","authentication");integer(p.get("schema_version"),1,1);
        var catalog=catalog(text(p.get("assembly")));if(!KIND.equals(p.get("kind"))||!fingerprint(p.get("reference_identity"),1048576).equals(catalog.identity())||!Boolean.TRUE.equals(p.get("full_sha256_verified"))||!Boolean.FALSE.equals(p.get("authentication")))throw new IOException("Incomplete/unbound original-reference setup scope");
        Path snapshot=file.getParent().resolve("snapshot.json");Pin snapshotPin=fingerprint(p.get("snapshot"),67108864);if(!pin(snapshot,67108864,()->{}).equals(snapshotPin))throw new IOException("Complete original-reference snapshot differs");
        var parsed=parseSnapshot(object(json(snapshot,67108864)),catalog);if(!parsed.root().toString().equals(text(p.get("root"))))throw new IOException("Reference setup and snapshot roots differ");
        var binding=new Binding(file,artifact.pin(),snapshot,snapshotPin,parsed,limits(p));binding.verifyMetadata();return binding;
    }
    private static Limits limits(Map<?,?> p)throws IOException {try{return new Limits(integer(p.get("maximum_reference_file_bytes"),1,1000000000000L),integer(p.get("maximum_reference_bytes"),1,2000000000000L),(int)integer(p.get("maximum_members"),1,1000000));}catch(IllegalArgumentException invalid){throw new IOException("Invalid whole-reference capacities",invalid);}}
    static Snapshot walk(Path root,Catalog catalog,Limits limits,Snapshot previous,boolean full,Runnable cancellation,Progress progress)throws IOException {
        directory(root);if(!full&&(previous==null||!previous.fullRead()))throw new IOException("Fast reference phase guards require an independently full-SHA-verified snapshot");
        if(catalog.members().size()+1>limits.members()||catalog.bytes()>limits.totalBytes())throw new IOException("Complete original reference population exceeds capacity; no track subset");
        if(previous!=null&&(!root.equals(previous.root())||!catalog.identity().equals(previous.catalog().identity())))throw new IOException("Reference snapshot root/profile binding differs");
        var states=new TreeMap<String,State>();var directories=new HashMap<Path,BasicFileAttributes>();byte[] buffer=full?new byte[8388608]:null;long[] total={0};int[] files={0};
        Files.walkFileTree(root,new SimpleFileVisitor<>(){
            private String name(Path path){return root.relativize(path).toString().replace('\\','/');}
            private State state(String kind,BasicFileAttributes a)throws IOException {if(a.fileKey()==null)throw new NextflowProcess.Unavailable("Reference filesystem provides no stable file identity; prepare/use the complete reference on a supported Linux filesystem. Dependent prediction skipped.");return new State(kind,kind.equals("file")?a.size():0,a.fileKey().toString(),a.lastModifiedTime().to(TimeUnit.NANOSECONDS));}
            private void observe(Path path,State state)throws IOException {String name=name(path);if(previous!=null&&!state.equals(previous.states().get(name)))throw new IOException("Original reference identity/size/mtime changed: "+path);states.put(name,state);}
            @Override public FileVisitResult preVisitDirectory(Path path,BasicFileAttributes a)throws IOException {
                cancellation.run();if(!path.equals(root)){Member member=catalog.members().get(name(path));if(member==null||!member.kind().equals("directory"))throw new IOException("Unexpected original-reference directory: "+path);}directories.put(path,a);observe(path,state("directory",a));return FileVisitResult.CONTINUE;
            }
            @Override public FileVisitResult visitFile(Path path,BasicFileAttributes a)throws IOException {
                cancellation.run();String name=name(path);Member member=catalog.members().get(name);
                if(member==null||!member.kind().equals("file")||!a.isRegularFile()||a.size()!=member.pin().bytes())throw new IOException("Missing/extra/linked/changed original reference file: "+path);
                if(a.size()>limits.fileBytes()||a.size()>limits.totalBytes()-total[0])throw new IOException("Complete original reference byte capacity exceeded; no omitted file");State before=state("file",a);observe(path,before);
                if(full){MessageDigest digest;try{digest=MessageDigest.getInstance("SHA-256");}catch(NoSuchAlgorithmException impossible){throw new AssertionError(impossible);}long read=0;
                    try(var input=Files.newInputStream(path,LinkOption.NOFOLLOW_LINKS)){for(int n;(n=input.read(buffer))!=-1;){cancellation.run();if(n>member.pin().bytes()-read)throw new IOException("Original reference grew during complete SHA256 read: "+path);digest.update(buffer,0,n);read+=n;progress.update(name,read,files[0],total[0]);}}
                    if(!new Pin(read,HexFormat.of().formatHex(digest.digest())).equals(member.pin()))throw new IOException("Original whole reference SHA256 differs: "+path);
                }
                var after=Files.readAttributes(path,BasicFileAttributes.class,LinkOption.NOFOLLOW_LINKS);if(!after.isRegularFile()||!before.equals(state("file",after)))throw new IOException("Original reference changed while reading: "+path);total[0]+=a.size();files[0]++;return FileVisitResult.CONTINUE;
            }
            @Override public FileVisitResult postVisitDirectory(Path path,IOException error)throws IOException {
                if(error!=null)throw error;var before=directories.remove(path);var after=Files.readAttributes(path,BasicFileAttributes.class,LinkOption.NOFOLLOW_LINKS);if(!after.isDirectory()||!state("directory",before).equals(state("directory",after)))throw new IOException("Original reference directory changed during census: "+path);return FileVisitResult.CONTINUE;
            }
        });
        var expected=new HashSet<>(catalog.members().keySet());expected.add("");if(!states.keySet().equals(expected)||total[0]!=catalog.bytes())throw new IOException("Incomplete original reference member/byte population; no result admitted");directory(root);
        progress.update("",0,files[0],total[0]);return new Snapshot(root,catalog,Collections.unmodifiableMap(states),full);
    }
    static Object snapshotJson(Snapshot snapshot){
        var states=new TreeMap<String,Object>();snapshot.states().forEach((name,s)->states.put(name,Map.of("kind",s.kind(),"bytes",s.bytes(),"file_key",s.key(),"mtime_ns",s.modified())));
        return Map.of("schema_version",1,"assembly",snapshot.catalog().assembly(),"root",snapshot.root().toString(),"reference_identity",snapshot.catalog().identity(),"full_sha256_verified",snapshot.fullRead(),"states",states);
    }
    static Snapshot parseSnapshot(Map<?,?> p,Catalog catalog)throws IOException {
        keys(p,"schema_version","assembly","root","reference_identity","full_sha256_verified","states");integer(p.get("schema_version"),1,1);if(!catalog.assembly().equals(p.get("assembly"))||!fingerprint(p.get("reference_identity"),1048576).equals(catalog.identity())||!Boolean.TRUE.equals(p.get("full_sha256_verified")))throw new IOException("Unbound/incomplete original reference snapshot");
        var states=new TreeMap<String,State>();for(var entry:object(p.get("states")).entrySet()){
            String name=text(entry.getKey());if(!name.isEmpty())member(name);var row=object(entry.getValue());keys(row,"kind","bytes","file_key","mtime_ns");String kind=text(row.get("kind"));Member expected=catalog.members().get(name);
            if(name.isEmpty()?!kind.equals("directory"):expected==null||!kind.equals(expected.kind()))throw new IOException("Original reference snapshot member kind differs");long bytes=integer(row.get("bytes"),0,1000000000000L);if(kind.equals("directory")?bytes!=0:bytes!=expected.pin().bytes())throw new IOException("Original reference snapshot byte shape differs");String key=text(row.get("file_key"));if(key.isEmpty()||key.equals("null"))throw new IOException("Missing stable original reference file identity");states.put(name,new State(kind,bytes,key,integer(row.get("mtime_ns"),0,Long.MAX_VALUE)));
        }
        var expected=new HashSet<>(catalog.members().keySet());expected.add("");if(!states.keySet().equals(expected))throw new IOException("Incomplete original-reference snapshot population");return new Snapshot(Path.of(CaddPredictionRequest.path(p.get("root"))),catalog,Collections.unmodifiableMap(states),true);
    }
    private static void writeProgress(Path target,Object data)throws IOException {Path stage=target.resolveSibling("progress-next.json");Files.writeString(stage,NextflowJson.json(data)+'\n',StandardOpenOption.CREATE_NEW);Files.move(stage,target,StandardCopyOption.REPLACE_EXISTING);}
    static String action(){return "Keep every original archive/reference member and failed attempt. Download/extract the complete exact original reference separately only where permitted, verify all original file identities and prepare a NEW reference setup. If installation is forbidden or an exact prerequisite is missing, skip dependent prediction. Never subset tracks, repair IDs, replace an assembly or relax checks.";}
}
