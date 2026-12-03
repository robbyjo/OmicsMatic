/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import org.jlinalg.assembly.AssemblyContiguity;
import java.io.*;
import java.nio.channels.FileChannel;
import java.nio.file.*;
import java.util.*;
import java.util.concurrent.TimeUnit;
import static org.jlinalg.cli.FollowupSupport.*;

final class VerkkoCli {
    private VerkkoCli() {}
    private static final Set<String> ASSEMBLE = Set.of("method","out","edition","home","work","reads","hifi","nano",
            "hap1","hap2","local-cpus","local-memory","timeout","resume");
    private static final Set<String> STATS = Set.of("method","out","fasta","gap-min");
    private static final class Unavailable extends IOException {
        private static final long serialVersionUID = 1L;
        Unavailable(String message) { super(message + " Install the matching Linux environment from docs/verkko.md and supply --home."); }
    }

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length==0 || Arrays.asList(args).contains("--help")) {
            out.println("""
                    verkko --method assemble --edition 1.3.1|2.0 --home PREFIX --work NEW_WORK --out NEW_DIR
                      --hifi FILE --nano FILE  (or --reads LIBRARIES.tsv with type and path columns)
                      [--hap1 MATERNAL.meryl --hap2 PATERNAL.meryl] [--local-cpus 8 --local-memory 32]
                      Use --resume true with the same work directory and inputs after an interrupted assembly.
                    verkko --method stats --fasta ASSEMBLY.fa[.gz] [--gap-min 10] --out NEW_DIR
                    """);
            return 0;
        }
        try {
            Set<String> allowed = new HashSet<>(ASSEMBLE);
            allowed.addAll(STATS);
            Map<String,String> o = options(args,allowed);
            String method = required(o,"method");
            boolean assemble = method.equals("assemble");
            if (!assemble && !method.equals("stats")) throw new IOException("Choose assemble or stats");
            for (String key : o.keySet()) if (!(assemble ? ASSEMBLE : STATS).contains(key))
                throw new IOException("--" + key + " is inapplicable to " + method);
            int[] status = {0};
            externalTransaction(o,"verkko-"+method,(dir,manifest)-> {
                try {
                    if (assemble) assemble(o,dir,manifest);
                    else {
                        Path file = Path.of(required(o,"fasta")).toRealPath();
                        Path table = dir.resolve("assembly-statistics.tsv");
                        AssemblyContiguity.write(file,table,integer(o,"gap-min",10,1,Integer.MAX_VALUE));
                        Files.move(table,Files.createDirectory(dir.resolve("results")).resolve(table.getFileName()));
                    }
                    manifest.put("analysis_status","completed");
                } catch (Exception e) {
                    status[0] = e instanceof Unavailable ? 3 : 2;
                    String state = status[0]==3 ? "skipped-dependency-unavailable" : "failed";
                    manifest.put("analysis_status",state);
                    String reason = "VERKKO " + state.toUpperCase(Locale.ROOT) + ". " + e.getMessage();
                    err.println(reason + " See " + Path.of(o.get("out")).resolve("WARNINGS.md"));
                    Files.writeString(dir.resolve("WARNINGS.md"),"# " + reason + "\n\nInspect the named inputs, logs and work directory. Correct the problem and retry with a fresh output directory.\n");
                }
            });
            return status[0];
        } catch (Exception e) {
            err.println("VERKKO FAILED. " + e.getMessage());
            return 2;
        }
    }

    private static Path shellSafe(Path p) throws IOException {
        if (!p.toString().matches("[/A-Za-z0-9._+\\-]+"))
            throw new IOException("The upstream shell workflow requires simple Linux paths. Move or mount this input or prefix under a path without spaces or shell metacharacters: "+p);
        return p;
    }

    private static Path file(Path path, Map<Path,String> hashes) throws IOException {
        Path p = shellSafe(path.toRealPath());
        if (!Files.isRegularFile(p) || Files.size(p)==0) throw new IOException("Expected a nonempty regular file at "+p);
        hashes.put(p,hash(p));
        return p;
    }

    private static void execute(List<String> args, Path bin, Path cwd, Path log, int timeout) throws Exception {
        var pb = new ProcessBuilder(args).directory(cwd.toFile()).redirectErrorStream(true).redirectOutput(log.toFile());
        pb.environment().put("PATH",bin+File.pathSeparator+pb.environment().getOrDefault("PATH",""));
        var process = pb.start();
        try {
            if (!process.waitFor(timeout,TimeUnit.SECONDS)) throw new IOException("Timed out after "+timeout+" seconds. Inspect "+log.getFileName());
            if (process.exitValue()!=0) throw new IOException("Upstream exit "+process.exitValue()+". Inspect "+log.getFileName());
        } finally {
            if (process.isAlive()) {
                OwnedProcesses.descendants(process).forEach(ProcessHandle::destroyForcibly);
                process.destroyForcibly().waitFor();
            }
        }
    }

    private static List<String> libraries(Map<String,String> o, Map<Path,String> hashes) throws IOException {
        Map<String,List<String>> libs = Map.of("hifi",new ArrayList<>(),"nano",new ArrayList<>());
        Set<Path> seen = new HashSet<>();
        if (o.containsKey("reads")) {
            if (o.containsKey("hifi") || o.containsKey("nano")) throw new IOException("Choose --reads or individual library files");
            Path sheet=Path.of(required(o,"reads")).toRealPath();
            hashes.put(sheet,hash(sheet));
            try (var reader=Files.newBufferedReader(sheet)) {
                if (!"type\tpath".equals(reader.readLine())) throw new IOException("Expected type and path TSV columns");
                for (String line; (line=reader.readLine())!=null;) {
                    String[] f=line.split("\t",-1);
                    if (f.length!=2 || !libs.containsKey(f[0]) || f[1].isBlank()) throw new IOException("Invalid library row");
                    Path p=file(sheet.resolveSibling(f[1]),hashes);
                    if (!seen.add(p)) throw new IOException("Duplicate read library "+p);
                    libs.get(f[0]).add(p.toString());
                }
            }
        } else {
            for (String type : List.of("hifi","nano")) {
                Path p=file(Path.of(required(o,type)),hashes);
                if (!seen.add(p)) throw new IOException("Duplicate read library "+p);
                libs.get(type).add(p.toString());
            }
        }
        List<String> argv = new ArrayList<>();
        for (String type : List.of("hifi","nano")) {
            if (libs.get(type).isEmpty()) throw new IOException("Hybrid assembly needs at least one "+type+" library");
            argv.add("--"+type);
            argv.addAll(libs.get(type));
        }
        return argv;
    }

    private static Path hapmers(String value, Map<Path,String> hashes) throws IOException {
        Path db=shellSafe(Path.of(value).toRealPath());
        if (!Files.isRegularFile(db.resolve("merylIndex"))) throw new IOException("Missing merylIndex in "+db);
        try (var files=Files.list(db)) {
            for (Path p : files.sorted().toList()) {
                if (!Files.isRegularFile(p,LinkOption.NOFOLLOW_LINKS)) throw new IOException("Unexpected meryl entry "+p);
                hashes.put(p,hash(p));
            }
        }
        return db;
    }

    private static void assemble(Map<String,String> o, Path dir, Map<String,Object> manifest) throws Exception {
        String edition=required(o,"edition");
        if (!Set.of("1.3.1","2.0").contains(edition)) throw new IOException("Choose edition 1.3.1 or 2.0");
        if (!o.containsKey("home")) throw new Unavailable("Missing runtime prefix.");
        Path exe=Path.of(o.get("home")).toAbsolutePath().normalize().resolve("bin/verkko");
        if (!Files.isRegularFile(exe) || !Files.isExecutable(exe)) throw new Unavailable("Missing executable "+exe+".");
        Path bin=shellSafe(exe.getParent().toRealPath());
        Path versionLog=dir.resolve("version.log");
        try { execute(List.of(exe.toString(),"--version"),bin,dir,versionLog,30); }
        catch (IOException e) { throw new Unavailable(e.getMessage()); }
        String version=Files.readString(versionLog).strip();
        if (!version.equals("bioconda verkko bioconda "+edition)) throw new Unavailable("Unexpected version '"+version+"'.");
        Map<Path,String> hashes = new LinkedHashMap<>();
        hashes.put(exe,hash(exe));
        Path work=Path.of(required(o,"work")).toAbsolutePath().normalize();
        shellSafe(work);
        Path dest=Path.of(required(o,"out")).toAbsolutePath().normalize();
        if (dest.startsWith(work) || work.startsWith(dest)) throw new IOException("Separate the work and output directories");
        var command = new ArrayList<>(List.of(exe.toString(),"-d",work.resolve("assembly").toString()));
        command.addAll(libraries(o,hashes));
        boolean trio=o.containsKey("hap1") || o.containsKey("hap2");
        if (trio) {
            Path h1=hapmers(required(o,"hap1"),hashes), h2=hapmers(required(o,"hap2"),hashes);
            if (h1.equals(h2)) throw new IOException("Supply distinct parental k-mer databases");
            command.addAll(List.of("--hap-kmers",h1.toString(),h2.toString(),"trio"));
        }
        command.addAll(List.of("--local","--local-cpus",""+integer(o,"local-cpus",8,1,1024),
                "--local-memory",""+integer(o,"local-memory",32,1,1048576)));
        int timeout=integer(o,"timeout",604800,1,Integer.MAX_VALUE);
        String resume=o.getOrDefault("resume","false");
        if (!Set.of("true","false").contains(resume)) throw new IOException("Use true or false for --resume");
        var sourceHashes=new TreeMap<String,String>();
        hashes.forEach((p,h)->sourceHashes.put(p.toString(),h));
        manifest.put("source_sha256",sourceHashes);
        manifest.put("argv",command);
        String binding=new org.yaml.snakeyaml.Yaml().dump(List.of(version,command,sourceHashes));
        if (resume.equals("false")) Files.createDirectory(work);
        if (!work.equals(work.toRealPath())) throw new IOException("Use a canonical work directory "+work);
        Path state=work.resolve("request.yaml");
        try (FileChannel channel=FileChannel.open(work.resolve(".lock"),StandardOpenOption.CREATE,StandardOpenOption.WRITE);
             var lock=channel.tryLock()) {
            if (lock==null) throw new IOException("Work directory already in use: "+work);
            if (resume.equals("true")) {
                if (!Files.isRegularFile(state) || !Files.readString(state).equals(binding))
                    throw new IOException("Resume requires the original edition, paths, input content and resource settings. Choose a new --work for a changed request.");
            } else Files.writeString(state,binding,StandardOpenOption.CREATE_NEW);
            execute(command,bin,work,dir.resolve("verkko.log"),timeout);
            RegenieRuntime.verify(hashes);
            Path assembly=work.resolve("assembly");
            if (!Files.isRegularFile(assembly.resolve("assembly.homopolymer-compressed.gfa")) ||
                    Files.size(assembly.resolve("assembly.homopolymer-compressed.gfa"))==0) throw new IOException("Missing assembly graph");
            Map<String,Path> tables=new LinkedHashMap<>();
            for (String name : trio ? List.of("assembly","assembly.haplotype1","assembly.haplotype2") : List.of("assembly")) {
                Path t=dir.resolve(name+"-statistics.tsv");
                AssemblyContiguity.write(assembly.resolve(name+".fasta"),t,10);
                tables.put(name,t);
            }
            // Delay publication until every requested FASTA and the graph have passed their checks.
            Path partial=Files.createDirectory(dir.resolve("collecting"));
            try {
                try (var files=Files.newDirectoryStream(assembly,"assembly.*")) {
                    for (Path p : files) if (Files.isRegularFile(p)) Files.copy(p,partial.resolve(p.getFileName()));
                }
                for (Path p : tables.values()) Files.move(p,partial.resolve(p.getFileName()));
                Files.move(partial,dir.resolve("results"));
            } finally {
                if (Files.exists(partial)) {
                    try (var files=Files.list(partial)) { for (Path p : files.toList()) Files.delete(p); }
                    Files.delete(partial);
                }
            }
        }
    }
}
