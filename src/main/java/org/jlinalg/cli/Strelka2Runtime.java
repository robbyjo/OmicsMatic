/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.NextflowFiles.*;

/** Complete unmodified original Strelka payload, isolated Python and selected host closure.
 * Saved verification checks captured declarations; it does not readmit a live host.
 */
final class Strelka2Runtime {
    private Strelka2Runtime() { }
    static final String ROOT="/org/jlinalg/omics/strelka2/";
    static final List<String> ASSETS=List.of("PROFILE.json","prepare_runtime.py","request-example.json","LICENSE.txt","COPYRIGHT.txt");
    record Bound(Path binding,Path strelka,Path python,Pin identity,Map<?,?> declaration) {
        void verify(Runnable check)throws IOException {
            if(!pin(binding,67_108_864,check).equals(identity))throw new IOException("Original Strelka runtime binding changed");
            verifyPayload(declaration,check);
        }
    }
    static byte[] assetBytes(String name)throws IOException {
        try(var in=Strelka2Runtime.class.getResourceAsStream(ROOT+name)){if(in==null)throw new IOException("Missing packaged original Strelka setup asset: "+name);return in.readAllBytes();}
    }
    static Pin asset(String name)throws IOException {byte[] data=assetBytes(name);return new Pin(data.length,sha(data));}
    static Map<?,?> profile()throws IOException {return object(SimpleJson.parse(utf8(assetBytes("PROFILE.json"))));}
    static void requireLinux()throws IOException {
        if(!System.getProperty("os.name","").equalsIgnoreCase("Linux")||!Set.of("amd64","x86_64").contains(System.getProperty("os.arch","")))throw new NextflowProcess.Unavailable("Original Strelka2.9.10 source execution requires permitted Linux x86_64, including WSL; saved native verification supports Windows/Linux");
    }
    static Bound open(Path binding,Runnable check)throws IOException {
        requireLinux();if(!Files.isRegularFile(binding))throw new NextflowProcess.Unavailable("Missing original Strelka runtime binding; run exported separate private setup or retain skipped analysis");
        Pin identity=pin(binding,67_108_864,check);var d=verifyCaptured(binding.getParent(),check);
        if(!identity.equals(pin(binding.getParent().resolve("runtime-binding.json"),67_108_864,check)))throw new IOException("Requested exact Strelka binding differs from the completed setup declaration");
        if(!Files.readString(Path.of("/proc/sys/kernel/osrelease")).strip().equals(text(d.get("kernel"))))throw new NextflowProcess.Unavailable("Exact selected Strelka bound host kernel changed; preserve old setup and create a NEW qualified runtime setup");
        Path python=Path.of(text(d.get("python")));if(!Files.isExecutable(python))throw new NextflowProcess.Unavailable("Private original Python execution missing or forbidden");
        var bound=new Bound(binding,Path.of(text(d.get("strelka_root"))),python,identity,d);bound.verify(check);return bound;
    }
    static void validateDeclaration(Map<?,?> d)throws IOException {
        keys(d,"kind","version","python_version","kernel","strelka_root","strelka_root_mode","strelka_files","python_root","python_root_mode","python","python_files","host_files","profile","preparer","probe","isolation","load_closure","analysis_performed","old_reports_refreshed","whole_goal_complete");
        if(!"BOUND_ORIGINAL_STRELKA2910_PRIVATE_PYTHON_RUNTIME".equals(d.get("kind"))||!"2.9.10".equals(d.get("version"))||!"2.7.15".equals(d.get("python_version"))||!Boolean.FALSE.equals(d.get("analysis_performed"))||!Boolean.FALSE.equals(d.get("old_reports_refreshed")))throw new NextflowProcess.Unavailable("Unqualified exact original Strelka/Python runtime declaration");
        for(String key:List.of("strelka_root","python_root","python"))Strelka2Request.unix(d.get(key));
        if(!text(d.get("python")).equals(text(d.get("python_root"))+"/bin/python2.7"))throw new IOException("Original isolated Python executable/prefix mapping differs");
        if(!asset("PROFILE.json").equals(fingerprint(d.get("profile"),4_194_304))||!asset("prepare_runtime.py").equals(fingerprint(d.get("preparer"),4_194_304)))throw new IOException("Original Strelka profile/setup code differs; never refresh old identities");
        if(!object(d.get("strelka_files")).equals(object(profile().get("payload")))||object(d.get("python_files")).isEmpty()||object(d.get("host_files")).isEmpty())throw new IOException("Incomplete or altered whole original Strelka/private Python/host payload");
    }
    static Map<?,?> verifyCaptured(Path root,Runnable check)throws IOException {
        var d=object(json(root.resolve("runtime-binding.json"),67_108_864));validateDeclaration(d);var complete=object(json(root.resolve("COMPLETED.json"),65536));
        if(!"PREPARED_ORIGINAL_STRELKA2910_FULL_PRIVATE_PYTHON_AND_LOAD_CLOSURE_NO_ANALYSIS".equals(complete.get("status"))||!pin(root.resolve("runtime-binding.json"),67_108_864,check).equals(fingerprint(complete.get("binding"),67_108_864))||Files.exists(root.resolve("FAILURE.json")))throw new IOException("Incomplete/failed original Strelka setup capture");
        for(String field:List.of("probe","isolation","load_closure")) {
            String name=field.equals("load_closure")?"selected-elf-load-closure.json":field+".json";
            if(!pin(root.resolve(name),67_108_864,check).equals(fingerprint(d.get(field),67_108_864)))throw new IOException("Original Strelka setup evidence differs: "+field);
        }
        var isolation=object(json(root.resolve("isolation.json"),4_194_304));
        if(!"COMPLETE_NEW_PRIVATE_PYTHON_COPY_STANDARD_CACHE_INITIALIZED_BEFORE_BINDING".equals(isolation.get("status"))||!Boolean.TRUE.equals(isolation.get("source_unchanged"))||!Boolean.TRUE.equals(isolation.get("no_hardlinks_to_source"))||!Boolean.FALSE.equals(isolation.get("source_code_or_ELF_patches"))||!Boolean.FALSE.equals(isolation.get("scientific_analysis_performed")))throw new IOException("Missing private Python isolation/no-patch proof");
        if(!pin(root.resolve("python-source-before.json"),67_108_864,check).equals(fingerprint(isolation.get("source_manifest"),67_108_864)))throw new IOException("Original complete Python source-prefix manifest differs");
        for(Object name:list(isolation.get("derived_standard_cache_changes")))if(!"lib/python2.7/_sysconfigdata.pyc".equals(name))throw new IOException("Unqualified original Python setup mutation");
        var original=object(json(root.resolve("python-source-before.json"),67_108_864));var privateFiles=object(d.get("python_files"));
        if(!original.keySet().equals(privateFiles.keySet()))throw new IOException("Whole isolated Python source-copy population differs");
        String sourceRoot=Strelka2Request.unix(isolation.get("source")),privateRoot=text(d.get("python_root"));var changes=new HashSet<String>();
        for(var entry:original.entrySet()) {
            String name=member(text(entry.getKey()));var previous=new LinkedHashMap<Object,Object>(object(entry.getValue()));var current=object(privateFiles.get(name));
            if(previous.get("kind").equals("symlink")) {
                String resolved=Strelka2Request.unix(previous.get("resolved"));
                if(!resolved.startsWith(sourceRoot+"/"))throw new IOException("Original copied Python link escaped its full source prefix");
                previous.put("resolved",privateRoot+resolved.substring(sourceRoot.length()));
            }
            if(!previous.equals(current)) {
                if(!name.equals("lib/python2.7/_sysconfigdata.pyc")||!"file".equals(previous.get("kind"))||!"file".equals(current.get("kind"))||!previous.get("mode").equals(current.get("mode")))throw new IOException("Original Python source/ELF or other file differs in isolated copy");
                fingerprint(previous,2_000_000_000L);fingerprint(current,2_000_000_000L);changes.add(name);
            }
        }
        if(!changes.equals(new HashSet<>(list(isolation.get("derived_standard_cache_changes")))))throw new IOException("Complete observed private standard-cache change population differs");
        var probe=object(json(root.resolve("probe.json"),4_194_304));keys(probe,"status","probes","scientific_analysis_performed");
        if(!"ORIGINAL_STRELKA_AND_ISOLATED_PYTHON_LOAD_ONLY".equals(probe.get("status"))||!Boolean.FALSE.equals(probe.get("scientific_analysis_performed"))||list(probe.get("probes")).size()!=2)throw new IOException("Original Strelka load-only probe scope differs");
        var seen=new HashSet<String>();
        for(Object item:list(probe.get("probes"))) {
            var row=object(item);keys(row,"label","argv","exit_code","stdout","stderr");String label=text(row.get("label"));
            if(!Set.of("python","strelka").contains(label)||!seen.add(label)||integer(row.get("exit_code"),0,0)!=0)throw new IOException("Failed/incomplete original Strelka/Python load probe");
            List<String> expected=new ArrayList<>(List.of(text(d.get("python")),"-E","-s","-B"));
            if(label.equals("strelka"))expected.add(text(d.get("strelka_root"))+"/bin/configureStrelkaSomaticWorkflow.py");expected.add("--version");
            if(!expected.equals(list(row.get("argv"))))throw new IOException("Original load probe command differs");
            var command=object(json(root.resolve(label+"-COMMAND.json"),4_194_304));
            if(!expected.equals(list(command.get("argv"))))throw new IOException("Saved original setup command differs");
            for(String stream:List.of("stdout","stderr"))if(!pin(root.resolve(label+"."+stream),4_194_304,check).equals(fingerprint(row.get(stream),4_194_304)))throw new IOException("Original setup stdout/stderr differs");
        }
        if(!utf8(bytes(root.resolve("strelka.stdout"),4_194_304)).strip().equals("2.9.10")||!(utf8(bytes(root.resolve("python.stdout"),4_194_304))+utf8(bytes(root.resolve("python.stderr"),4_194_304))).contains("Python 2.7.15"))throw new IOException("Original selected Strelka/Python version text differs");
        return d;
    }
    private static void state(Path p,Map<?,?> row,Runnable check)throws IOException {
        check.run();String kind=text(row.get("kind"));
        if(kind.equals("symlink")) {
            keys(row,"kind","mode","target","resolved");
            if(!Files.isSymbolicLink(p)||mode(p)!=integer(row.get("mode"),0,0777)||!Files.readSymbolicLink(p).toString().equals(text(row.get("target")))||!p.toRealPath().toString().equals(text(row.get("resolved"))))throw new IOException("Original runtime/helper literal link changed: "+p);
        }else if(kind.equals("directory")) {
            keys(row,"kind","mode");directory(p);if(mode(p)!=integer(row.get("mode"),0,0777))throw new IOException("Original runtime directory mode changed");
        }else if(kind.equals("file")) {
            if(row.containsKey("canonical")) {
                keys(row,"kind","mode","bytes","sha256","canonical");if(!p.toRealPath().toString().equals(text(row.get("canonical"))))throw new IOException("Original helper/library resolution changed");
            }else keys(row,"kind","mode","bytes","sha256");
            if(Files.isSymbolicLink(p)||mode(p)!=integer(row.get("mode"),0,0777)||!pin(p.toRealPath(),2_000_000_000L,check).equals(fingerprint(row,2_000_000_000L)))throw new IOException("Original complete runtime/host file changed: "+p);
        }else throw new IOException("Unsupported complete original runtime entry");
    }
    private static void tree(Path root,Map<?,?> expected,Runnable check)throws IOException {
        directory(root);var seen=new HashSet<String>();
        try(var paths=Files.walk(root)){var iterator=paths.iterator();while(iterator.hasNext()) {
            Path p=iterator.next();if(p.equals(root))continue;if(seen.size()==100000)throw new IOException("Complete original runtime entry capacity exceeded");
            String name=member(root.relativize(p).toString().replace('\\','/'));state(p,object(expected.get(name)),check);seen.add(name);
        }}
        if(!seen.equals(expected.keySet()))throw new IOException("Whole original/private runtime entry population changed");
    }
    static void verifyPayload(Map<?,?> d,Runnable check)throws IOException {
        for(String role:List.of("strelka","python")) {
            Path root=Path.of(text(d.get(role+"_root")));if(mode(root)!=integer(d.get(role+"_root_mode"),0,0777))throw new IOException("Original/private runtime root mode changed");tree(root,object(d.get(role+"_files")),check);
        }
        for(var e:object(d.get("host_files")).entrySet())state(Path.of(Strelka2Request.unix(e.getKey())),object(e.getValue()),check);
    }
}
