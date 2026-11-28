/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.NextflowFiles.*;

/** Separate exact existing-runtime preparation; analysis never installs or substitutes software. */
final class CaddPredictionRuntime {
    private CaddPredictionRuntime() { }
    static final String KIND="CADD16_COMPLETE_EXISTING_RUNTIME_SETUP";
    private static final String IMAGE_URI="https://depot.galaxyproject.org/singularity/samtools:1.15.1--h1170115_0";
    record Binding(Path source,Path science,Path engine,Path manager,Path containers,Path image,
                   Map<String,Pin> setupRecords,Map<String,Path> roots,Object payloads,Path setupFile,Pin setupPin,Path payloadFile,Pin payloadPin) {
        void verify()throws IOException {
            if(!pin(setupFile,67108864,()->{}).equals(setupPin)||!pin(payloadFile,67108864,()->{}).equals(payloadPin))throw new IOException("Changed trusted CADD runtime setup/payload manifest during analysis");
            if(!pin(image,5000000000L,()->{}).equals(imagePin()))throw new IOException("Exact original CADD OS-only carrier image bytes differ");
            CaddPredictionSource.verify(source,science,setupRecords,()->{});packages(roots);
            CaddPredictionPayload.verify(roots,payloads,new CaddPredictionPayload.Limits(2000000000L,10000000000L,100000),()->{});
        }
    }
    static Path prepare(Path definition,Path supplied)throws IOException {
        linux();Path out=supplied.toAbsolutePath().normalize();directory(out.getParent());Files.createDirectory(out);
        try {
            Pin original=pin(definition,1048576,()->{});Files.copy(definition,out.resolve("definition.json"));
            if(!original.equals(pin(definition,1048576,()->{}))||!original.equals(pin(out.resolve("definition.json"),1048576,()->{})))throw new IOException("Runtime definition changed while capturing it");
            var p=object(json(out.resolve("definition.json"),1048576));keys(p,"schema_version","source_root","science_prefix","engine_prefix","manager_prefix","container_home","image");integer(p.get("schema_version"),1,1);
            Path source=existingDirectory(p.get("source_root")),science=existingDirectory(p.get("science_prefix")),engine=existingDirectory(p.get("engine_prefix")),manager=existingDirectory(p.get("manager_prefix")),containers=existingDirectory(p.get("container_home")),image=existingFile(p.get("image"));
            for(Path external:List.of(source,science,engine,manager,containers,image))if(out.startsWith(external)||external.startsWith(out))throw new IOException("Runtime setup records must be disjoint from every source/runtime/image prefix");
            for(Path prefix:List.of(source,science,engine,manager))originalShellPrefix(prefix);
            Map<String,Path> roots=Map.of("science",science,"engine",engine,"manager",manager);var records=new TreeMap<String,Pin>();
            for(String name:CaddPredictionSource.setupMembers(science.getFileName().toString())){Path file=source.resolve(name);require(file,"genuine original explicit-pin/setup record");records.put(name,pin(file,1000000000L,()->{}));}
            CaddPredictionSource.verify(source,science,records,()->{});var packageCounts=packages(roots);
            var payloads=CaddPredictionPayload.capture(roots,new CaddPredictionPayload.Limits(2000000000L,10000000000L,100000),()->{});writeJson(out.resolve("payloads.json"),payloads);
            writeJson(out.resolve("images.json"),Map.of("schema_version",1,"images",Map.of(IMAGE_URI,image.toString())));
            var limits=new NextflowProcess.Limits(120000,4294967296L,120,67108864,1024,268435456,10000,64,1024,2147483648L,100);
            var backend=new NfcoreContainerSet(containers,out.resolve("images.json"),Files.createDirectory(out.resolve("health")),limits,CaddPredictionProfiles.RESOURCE+"IMAGES.json",CaddPredictionProfiles.IMAGES);backend.health();
            CaddPredictionSource.verify(source,science,records,()->{});CaddPredictionPayload.verify(roots,payloads,new CaddPredictionPayload.Limits(2000000000L,10000000000L,100000),()->{});
            var manifest=new LinkedHashMap<String,Object>();manifest.put("schema_version",1);manifest.put("kind",KIND);manifest.put("profile",CaddPredictionProfiles.PROFILE);manifest.put("source_root",source.toString());manifest.put("science_prefix",science.toString());manifest.put("engine_prefix",engine.toString());manifest.put("manager_prefix",manager.toString());manifest.put("container_home",containers.toString());manifest.put("image",image.toString());manifest.put("setup_records",records);manifest.put("package_counts",packageCounts);manifest.put("payloads",pin(out.resolve("payloads.json"),67108864,()->{}));manifest.put("analysis_installs_allowed",false);manifest.put("authentication",false);manifest.put("full_workflow_health_and_reference_admission_separate",true);
            writeJson(out.resolve("manifest.json"),manifest);return out.resolve("manifest.json");
        }catch(IOException|RuntimeException failure){
            try{writeJson(out.resolve("FAILURE.json"),Map.of("status",failure instanceof NextflowProcess.Unavailable?"SKIP3_DEPENDENT_ANALYSIS_SKIPPED":"FAIL2_NO_RUNTIME_SETUP_ADMITTED","error",failure.toString(),"required_action",action()));}catch(IOException diagnostic){failure.addSuppressed(diagnostic);}throw failure;
        }
    }
    static Binding load(CaddPredictionRequest.Artifact supplied)throws IOException {
        linux();Path file=Path.of(supplied.file());require(file,"separately prepared complete runtime manifest");
        if(!pin(file,67108864,()->{}).equals(supplied.pin()))throw new IOException("CADD runtime setup manifest differs from its explicitly trusted complete SHA256 identity");
        var p=object(json(file,67108864));keys(p,"schema_version","kind","profile","source_root","science_prefix","engine_prefix","manager_prefix","container_home","image","setup_records","package_counts","payloads","analysis_installs_allowed","authentication","full_workflow_health_and_reference_admission_separate");integer(p.get("schema_version"),1,1);
        if(!KIND.equals(p.get("kind"))||!fingerprint(p.get("profile"),1048576).equals(CaddPredictionProfiles.PROFILE)||!Boolean.FALSE.equals(p.get("analysis_installs_allowed"))||!Boolean.FALSE.equals(p.get("authentication"))||!Boolean.TRUE.equals(p.get("full_workflow_health_and_reference_admission_separate")))throw new IOException("Incomplete, unbound or changed CADD runtime profile/setup scope");
        Path payloadFile=file.getParent().resolve("payloads.json");if(!pin(payloadFile,67108864,()->{}).equals(fingerprint(p.get("payloads"),67108864)))throw new IOException("Changed complete CADD runtime payload inventory");
        Path source=existingDirectory(p.get("source_root")),science=existingDirectory(p.get("science_prefix")),engine=existingDirectory(p.get("engine_prefix")),manager=existingDirectory(p.get("manager_prefix")),containers=existingDirectory(p.get("container_home")),image=existingFile(p.get("image"));
        for(Path prefix:List.of(source,science,engine,manager))originalShellPrefix(prefix);
        var records=new TreeMap<String,Pin>();for(var entry:object(p.get("setup_records")).entrySet())records.put(member(text(entry.getKey())),fingerprint(entry.getValue(),1000000000L));
        Map<String,Path> roots=Map.of("science",science,"engine",engine,"manager",manager);if(!NextflowJson.json(packages(roots)).equals(NextflowJson.json(p.get("package_counts"))))throw new IOException("Complete installed CADD package population differs");
        var binding=new Binding(source,science,engine,manager,containers,image,Collections.unmodifiableMap(records),roots,json(payloadFile,67108864),file,supplied.pin(),payloadFile,fingerprint(p.get("payloads"),67108864));binding.verify();return binding;
    }
    static Map<String,Integer> packages(Map<String,Path> roots)throws IOException {
        if(!roots.keySet().equals(Set.of("science","engine","manager")))throw new IOException("Bind every exact CADD package/runtime role");var counts=new TreeMap<String,Integer>();
        for(String role:List.of("science","engine","manager")){
            Path folder=directory(roots.get(role).resolve("conda-meta"));var actual=new HashSet<String>();
            try(var files=Files.list(folder)){for(var iterator=files.iterator();iterator.hasNext();){Path path=iterator.next();if(path.getFileName().toString().endsWith(".json"))actual.add(path.getFileName().toString());}}
            var expectedNames=new HashSet<String>();for(var item:CaddPredictionProfiles.packages(role)){
                var expected=object(item);String name=text(expected.get("name"))+"-"+text(expected.get("version"))+"-"+text(expected.get("build"))+".json";member(name);expectedNames.add(name);Path file=folder.resolve(name);require(file,"exact original "+role+" package record "+name);var record=object(json(file,16777216));
                for(String field:List.of("name","version","build","subdir","md5"))if(!Objects.equals(expected.get(field),record.get(field)))throw new IOException("Original CADD "+role+" package identity differs: "+name+"/"+field);
                String expectedSha=expected.get("sha256")==null?fingerprint(expected.get("archive_pin"),2000000000L).sha256():text(expected.get("sha256"));
                if(!expectedSha.equals(record.get("sha256")))throw new IOException("Original CADD package archive SHA256 identity differs: "+name);
            }
            if(!actual.equals(expectedNames))throw new IOException("Complete original CADD "+role+" package record population differs; no extra or missing packages admitted");counts.put(role,actual.size());
        }
        return counts;
    }
    static void linux()throws IOException {if(!"Linux".equals(System.getProperty("os.name"))||!Set.of("amd64","x86_64").contains(System.getProperty("os.arch")))throw new NextflowProcess.Unavailable("Exact original CADD prediction requires x86_64 Linux Java and permitted unprivileged containers, including WSL. Use that allowed environment; dependent analysis skipped. Native portable evidence verification is separate.");}
    static void require(Path path,String what)throws IOException {if(!Files.exists(path,LinkOption.NOFOLLOW_LINKS)||!Files.isReadable(path))throw new NextflowProcess.Unavailable("Missing/forbidden "+what+": "+path+". "+action());}
    private static Path existingDirectory(Object value)throws IOException {Path path=Path.of(CaddPredictionRequest.path(value));require(path,"exact CADD source/runtime directory");return directory(path);}
    private static Path existingFile(Object value)throws IOException {Path path=Path.of(CaddPredictionRequest.path(value));require(path,"exact original OS-only carrier image");pin(path,5000000000L,()->{});return path;}
    private static Pin imagePin()throws IOException {var profile=object(NextflowParameters.parse(utf8(CaddPredictionProfiles.resource("IMAGES.json",CaddPredictionProfiles.IMAGES)),1048576,10000));return fingerprint(object(object(profile.get("images")).get(IMAGE_URI)).get("pin"),5000000000L);}
    static void originalShellPrefix(Path path)throws IOException {if(!path.toString().matches("[A-Za-z0-9_./+-]+"))throw new NextflowProcess.Unavailable("Original CADD unquoted source/Conda shell paths require a separately prepared plain ASCII runtime prefix: "+path+". Original input identifiers and filenames are retained; no biological identifier is renamed. Dependent analysis skipped.");}
    static String action(){return "Prepare the unchanged CADD1.6 source and the complete pinned science316/engine91/manager90 package sets plus the managed Apptainer/image separately where download/install is permitted, then prepare a NEW runtime manifest. If installation is forbidden or an exact prerequisite remains unavailable, retain SKIP3 and skip the dependent analysis. Preserve changed/failed setups; never repair links, substitute versions or disable integrity guards.";}
}
