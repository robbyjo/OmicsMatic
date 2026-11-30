/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.ByteBuffer;
import java.nio.ByteOrder;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.NextflowFiles.*;

/** Independently checks every original release binary; setup is never an analysis. */
final class GlimpseRuntime {
    private GlimpseRuntime() { }
    private static final String RESOURCE="/org/jlinalg/omics/glimpse/";
    private static final int META=4000000;
    private static final long FILE=16000000;
    record Bound(Path root, String edition, Map<String,Path> executables,
                 Map<Path,Identity> fixed, Map<String,Entry> completeTree) {
        Bound { executables=Map.copyOf(executables);fixed=Map.copyOf(fixed);completeTree=Map.copyOf(completeTree); }
        void verify(Runnable cancel)throws IOException {
            directory(root);directory(root.resolve("bin"));
            if(mode(root)!=0700||mode(root.resolve("bin"))!=0700)
                throw new IOException("GLIMPSE private runtime directory permissions changed");
            for(var file:fixed.entrySet())
                if(!identity(file.getKey(),FILE,cancel).equals(file.getValue()))
                    throw new IOException("Original GLIMPSE runtime identity changed: "+file.getKey());
            if(!tree(root,64,256000000,FILE,cancel).equals(completeTree))
                throw new IOException("Complete original GLIMPSE runtime population changed");
            for(Path executable:executables.values())
                if(mode(executable)!=0500||!Files.isExecutable(executable))
                    throw new IOException("GLIMPSE executable permissions changed");
        }
        List<String> command(String role,String... arguments)throws IOException {
            Path executable=executables.get(role);
            if(executable==null)throw new IOException("Tool is absent from the exact selected GLIMPSE edition: "+role);
            var command=new ArrayList<>(List.of(executable.toString()));command.addAll(List.of(arguments));
            return List.copyOf(command);
        }
    }
    static byte[] asset(String name)throws IOException {
        member(name);
        try(var in=GlimpseRuntime.class.getResourceAsStream(RESOURCE+name)) {
            if(in==null)throw new IOException("Missing packaged GLIMPSE prerequisite asset: "+name);
            byte[] raw=in.readNBytes(META+1);
            if(raw.length>META)throw new IOException("Complete GLIMPSE asset capacity exceeded");
            return raw;
        }
    }
    static Map<?,?> profile(String edition)throws IOException {
        if(!Set.of("1.1.1","2.0.1").contains(edition))
            throw new NextflowProcess.Unavailable("Require explicit original GLIMPSE1.1.1 or2.0.1; no automatic author-version substitution");
        var document=object(NextflowParameters.parse(utf8(asset("PROFILES.json")),META,500000));
        if(integer(document.get("schema_version"),1,1)!=1||!text(document.get("tool")).equals("GLIMPSE"))
            throw new IOException("Packaged original GLIMPSE profile differs");
        return object(object(document.get("profiles")).get(edition));
    }
    static void requireHost()throws IOException {
        if(!System.getProperty("os.name").equals("Linux")||!Set.of("amd64","x86_64").contains(System.getProperty("os.arch")))
            throw new NextflowProcess.Unavailable("Original GLIMPSE requires permitted Linux x86_64 AVX2. Keep local WSL disabled; skip dependent analysis on this host");
        String cpu;
        // procfs reports a zero stat size; it is host capability data, not a
        // captured regular-file prerequisite with a stable filesystem identity.
        try(var in=Files.newInputStream(Path.of("/proc/cpuinfo"))) {
            byte[] raw=in.readNBytes(META+1);
            if(raw.length>META)throw new NextflowProcess.Unavailable("GLIMPSE host capability data exceeds capacity");
            cpu=utf8(raw);
        }
        catch(NoSuchFileException|AccessDeniedException unavailable) {
            throw new NextflowProcess.Unavailable("Cannot establish required GLIMPSE AVX2 host capability");
        }
        if(cpu.lines().filter(s->s.startsWith("flags")).noneMatch(s->Arrays.asList(s.split("\\s+")).contains("avx2")))
            throw new NextflowProcess.Unavailable("Qualified original GLIMPSE release profile requires AVX2; skip dependent analysis");
    }
    /** Structural check adds no source-to-binary reproducibility claim. */
    static void elf(byte[] raw)throws IOException {
        if(raw.length<64||raw[0]!=0x7f||raw[1]!='E'||raw[2]!='L'||raw[3]!='F'||raw[4]!=2||raw[5]!=1)
            throw new IOException("Require original ELF64 little-endian GLIMPSE executable");
        ByteBuffer b=ByteBuffer.wrap(raw).order(ByteOrder.LITTLE_ENDIAN);
        if(Short.toUnsignedInt(b.getShort(16))!=2||Short.toUnsignedInt(b.getShort(18))!=62)
            throw new IOException("Require original x86_64 ET_EXEC");
        long offset=b.getLong(32);int size=Short.toUnsignedInt(b.getShort(54)),count=Short.toUnsignedInt(b.getShort(56));
        if(size!=56||count<1||count>100||offset<64||offset>raw.length-(long)size*count)
            throw new IOException("Invalid complete GLIMPSE ELF program-header table");
        for(int i=0;i<count;i++)if(b.getInt((int)offset+i*size)==3)
            throw new IOException("Qualified original static GLIMPSE binary must have no PT_INTERP");
    }
    private static Object read(Path path)throws IOException {
        return NextflowParameters.parse(utf8(bytes(path,META)),META,500000);
    }
    private static void path(Object value,Path expected)throws IOException {
        if(!text(value).equals(expected.toString()))throw new IOException("GLIMPSE literal prerequisite path differs");
    }
    private static void no(Object value)throws IOException {
        if(!Boolean.FALSE.equals(value))throw new IOException("GLIMPSE setup must not claim analysis, patches or source-build reproduction");
    }
    private static void capture(Path file,Pin expected,Map<Path,Identity> fixed,Runnable cancel)throws IOException {
        Identity value=identity(file,FILE,cancel);
        if(expected!=null&&!expected.equals(value.pin()))throw new IOException("Complete independent GLIMPSE file pin differs: "+file);
        fixed.put(file,value);
    }
    static Bound open(Path binding,String edition,Runnable cancel)throws IOException {
        requireHost();Map<?,?> selected=profile(edition);
        if(!Files.exists(binding,LinkOption.NOFOLLOW_LINKS)||!Files.isReadable(binding))
            throw new NextflowProcess.Unavailable("GLIMPSE binding missing or forbidden; skip dependent analysis and prepare the exact original runtime separately in a NEW path");
        try { return completed(binding,edition,selected,cancel); }
        catch(NoSuchFileException|AccessDeniedException unavailable) {
            throw new NextflowProcess.Unavailable("GLIMPSE prerequisite missing or forbidden. Skip dependent analysis and prepare the exact permitted original runtime separately in a NEW path: "+unavailable);
        }
    }
    private static Bound completed(Path binding,String edition,Map<?,?> selected,Runnable cancel)throws IOException {
        Path root=directory(binding.getParent());
        if(!binding.getFileName().toString().equals("runtime-binding.json")||mode(root)!=0700)
            throw new IOException("Require exact private completed GLIMPSE runtime binding");
        directory(root.resolve("bin"));
        if(mode(root.resolve("bin"))!=0700)throw new IOException("Require private GLIMPSE bin directory");
        var fixed=new LinkedHashMap<Path,Identity>();capture(binding,null,fixed,cancel);
        var declared=object(read(binding));
        keys(declared,"schema_version","tool","edition","root","profile_sha256","setup_completed","executables");
        integer(declared.get("schema_version"),1,1);path(declared.get("root"),root);
        if(!text(declared.get("tool")).equals("GLIMPSE")||!text(declared.get("edition")).equals(edition)
                ||!text(declared.get("profile_sha256")).equals(sha(asset("PROFILES.json"))))
            throw new IOException("Independent selected GLIMPSE prerequisite profile differs");
        Path completion=root.resolve("COMPLETED.json");
        if(!Files.exists(completion,LinkOption.NOFOLLOW_LINKS))throw new NextflowProcess.Unavailable("Incomplete GLIMPSE setup; skip dependent analysis");
        capture(completion,fingerprint(declared.get("setup_completed"),META),fixed,cancel);
        var complete=object(read(completion));
        keys(complete,"schema_version","status","tool","edition","profile_sha256","source_commit",
                "original_binary_patches","analysis_performed","binary_source_build_reproduced","executables");
        integer(complete.get("schema_version"),1,1);
        if(!text(complete.get("status")).equals("PREPARED_ORIGINAL_GLIMPSE_RUNTIME_ONLY")
                ||!text(complete.get("tool")).equals("GLIMPSE")||!text(complete.get("edition")).equals(edition)
                ||!text(complete.get("profile_sha256")).equals(sha(asset("PROFILES.json")))
                ||!text(complete.get("source_commit")).equals(text(selected.get("source_commit")))
                ||!complete.get("executables").equals(declared.get("executables")))
            throw new IOException("Complete original GLIMPSE setup metadata differs");
        no(complete.get("original_binary_patches"));no(complete.get("analysis_performed"));no(complete.get("binary_source_build_reproduced"));
        capture(root.resolve("PROFILES.json"),new Pin(asset("PROFILES.json").length,sha(asset("PROFILES.json"))),fixed,cancel);
        var license=object(selected.get("license"));String licenseName=member(text(license.get("file")));
        capture(root.resolve(licenseName),fingerprint(license,META),fixed,cancel);
        capture(root.resolve("WARNINGS.md"),null,fixed,cancel);
        var expected=object(selected.get("executables"));var installed=object(declared.get("executables"));
        if(!installed.keySet().equals(expected.keySet()))throw new IOException("Whole GLIMPSE executable population differs");
        var executables=new TreeMap<String,Path>();var names=new HashSet<String>();
        for(var entry:expected.entrySet()) {
            String role=text(entry.getKey());var record=object(entry.getValue());String name=member(text(record.get("file")));
            if(name.contains("/")||!names.add(name))throw new IOException("Nonunique original executable filename");
            Path executable=root.resolve("bin").resolve(name);var install=object(installed.get(role));keys(install,"path","bytes","sha256");
            path(install.get("path"),executable);Pin pin=fingerprint(record,FILE);
            if(!fingerprint(install,FILE).equals(pin))throw new IOException("GLIMPSE binding cannot refresh independent binary hashes");
            capture(executable,pin,fixed,cancel);elf(bytes(executable,(int)FILE));
            if(mode(executable)!=0500||!Files.isExecutable(executable))throw new IOException("Require exact executable mode0500");
            executables.put(role,executable);
        }
        var tree=tree(root,64,256000000,FILE,cancel);var allowed=new HashSet<String>();
        for(Path file:fixed.keySet())allowed.add(root.relativize(file).toString().replace('\\','/'));
        if(!tree.keySet().equals(allowed)||tree.values().stream().anyMatch(e->!e.kind().equals("file")))
            throw new IOException("Unexpected, linked or incomplete GLIMPSE runtime files");
        Bound bound=new Bound(root,edition,executables,fixed,tree);bound.verify(cancel);return bound;
    }
}
