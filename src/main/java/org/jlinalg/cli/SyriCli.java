/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.concurrent.TimeUnit;
import static org.jlinalg.cli.FollowupSupport.*;

final class SyriCli {
    private SyriCli() { }
    private static final Set<String> CALL = Set.of("reference","query","alignment","home","threads","timeout","seed");
    private static final Set<String> FILTER = Set.of("calls","l1-bed","exclude-ids","min-exclusive");
    private static final String SETUP = "Install the pinned SyRI 1.6.3 environment following docs/syri.md and supply --home PREFIX.";
    private static final class Unavailable extends IOException {
        private static final long serialVersionUID = 1L;
        Unavailable(String detail) { super(detail + " " + SETUP); }
    }

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || Arrays.asList(args).contains("--help")) {
            out.println("""
                    syri --method call --reference REF.fa --query QUERY.fa --home PREFIX --out NEW_DIR
                    Supply --alignment SORTED.bam or ALIGNED.sam to use existing EQX alignments.
                    Otherwise minimap2 2.21 and samtools 1.10 align, sort and index the two assemblies.
                    syri --method inversions --calls syri.out --out NEW_DIR [--l1-bed MODELS.bed] [--exclude-ids FILE]
                    Filter defaults are reference length >1000 bp and, with an L1 BED, union coverage <95%.
                    All original calls remain in the upstream output. See docs/syri.md for formats and diagnostics.
                    """);
            return 0;
        }
        try {
            var allowed = new HashSet<>(Set.of("method","out"));
            allowed.addAll(CALL);
            allowed.addAll(FILTER);
            var opts = options(args,allowed);
            String method = required(opts,"method");
            boolean call = method.equals("call");
            if (!call && !method.equals("inversions")) throw new IOException("Choose call or inversions.");
            for (String key : opts.keySet()) if (!Set.of("method","out").contains(key) && !(call ? CALL : FILTER).contains(key))
                throw new IOException("--" + key + " is inapplicable to " + method);
            int[] status = {0};
            externalTransaction(opts,"syri-"+method,(dir,manifest)-> {
                Path work = Files.createDirectory(dir.resolve("work"));
                Path result = Files.createDirectory(work.resolve("results"));
                Path warnings = dir.resolve("WARNINGS.md");
                Map<Path,String> hashes = new LinkedHashMap<>();
                try {
                    if (call) original(opts, dir, result, work, hashes, manifest);
                    else {
                        Path bed = opts.containsKey("l1-bed") ? input(opts,"l1-bed",hashes) : null;
                        Path exclude = opts.containsKey("exclude-ids") ? input(opts,"exclude-ids",hashes) : null;
                        SyriInversions.filter(input(opts,"calls",hashes),bed,exclude,integer(opts,"min-exclusive",1000,0,Integer.MAX_VALUE),result,warnings,manifest);
                    }
                    RegenieRuntime.verify(hashes);
                    Map<String,String> inputs = new LinkedHashMap<>();
                    hashes.forEach((p,h)->inputs.put(p.toString(),h));
                    manifest.put("source_sha256",inputs);
                    Files.move(result,dir.resolve("results"));
                    manifest.put("analysis_status",Files.exists(warnings) ? "completed-with-warnings" : "completed");
                    if (Files.exists(warnings)) err.println("SYRI WARNING. Read " + Path.of(opts.get("out")).resolve("WARNINGS.md"));
                } catch (Exception problem) {
                    status[0] = problem instanceof Unavailable ? 3 : 2;
                    String state = status[0] == 3 ? "skipped-dependency-unavailable" : "failed";
                    manifest.put("analysis_status",state);
                    String reason = "SYRI " + state.toUpperCase(Locale.ROOT) + ". " + problem.getMessage();
                    Files.writeString(warnings,"# "+reason+"\n\nInspect the input files and retained logs. Retry with a new output directory.\n");
                    err.println(reason);
                } finally {
                    Path log = work.resolve("syri.log");
                    if (Files.isRegularFile(log)) Files.move(log,dir.resolve("syri.log"));
                    try (var paths=Files.walk(work)) {
                        for (Path p : paths.sorted(Comparator.reverseOrder()).toList()) Files.delete(p);
                    }
                }
            });
            return status[0];
        } catch (Exception e) {
            err.println("SYRI FAILED. " + e.getMessage());
            return 2;
        }
    }

    private static Path input(Map<String,String> opts,String key,Map<Path,String> hashes) throws IOException {
        Path p = Path.of(required(opts,key)).toRealPath();
        if (!Files.isRegularFile(p)) throw new IOException("Expected regular file for --"+key);
        hashes.put(p,hash(p));
        return p;
    }

    private static ProcessBuilder builder(List<String> args,Path bin,Path work,Path log) {
        var builder = new ProcessBuilder(args).directory(work.toFile()).redirectError(log.toFile());
        var env = builder.environment();
        env.put("PATH",bin+File.pathSeparator+env.getOrDefault("PATH",""));
        env.put("OPENBLAS_NUM_THREADS","1");
        env.put("OMP_NUM_THREADS","1");
        return builder;
    }

    private static void execute(List<ProcessBuilder> stages,int timeout) throws Exception {
        List<Process> processes = ProcessBuilder.startPipeline(stages);
        long deadline = System.nanoTime()+TimeUnit.SECONDS.toNanos(timeout);
        try {
            for (int i=0;i<processes.size();i++) {
                Process p = processes.get(i);
                if (!p.waitFor(Math.max(0,deadline-System.nanoTime()),TimeUnit.NANOSECONDS))
                    throw new IOException("Timed out after "+timeout+" seconds. Inspect runtime logs or increase --timeout.");
                if (p.exitValue()!=0) throw new IOException(Path.of(stages.get(i).command().get(0)).getFileName()+" exited "+p.exitValue()+". Inspect the runtime logs.");
            }
        } finally {
            for (Process p : processes) if (p.isAlive()) {
                OwnedProcesses.descendants(p).forEach(ProcessHandle::destroyForcibly);
                p.destroyForcibly();
                p.waitFor();
            }
        }
    }

    private static Path executable(Path bin,String name,String version,Path work,Path dir,Map<Path,String> hashes) throws Exception {
        Path exe = bin.resolve(name);
        if (!Files.isRegularFile(exe) || !Files.isExecutable(exe)) throw new Unavailable("Missing executable "+exe+".");
        Path log = dir.resolve(name+"-version.log");
        var b = builder(List.of(exe.toString(),"--version"),bin,work,log).redirectErrorStream(true).redirectOutput(log.toFile());
        try {
            execute(List.of(b),30);
        } catch (IOException e) {
            throw new Unavailable("Version probe failed for "+name+". Inspect "+log.getFileName()+".");
        }
        try (var lines=Files.lines(log)) {
            if (lines.noneMatch(s->s.strip().equals(version))) throw new Unavailable("Expected "+name+" version "+version+". Inspect "+log.getFileName()+".");
        }
        hashes.put(exe,hash(exe));
        return exe;
    }

    private static void original(Map<String,String> o,Path dir,Path result,Path work,Map<Path,String> hashes,Map<String,Object> manifest) throws Exception {
        String home=o.get("home");
        if (home==null || home.isBlank()) throw new Unavailable("No upstream environment supplied.");
        Path bin = Path.of(home).toAbsolutePath().normalize().resolve("bin");
        Path syri = executable(bin,"syri","1.6.3",work,dir,hashes);
        Path ref = input(o,"reference",hashes), query = input(o,"query",hashes);
        if (Files.isSameFile(ref,query)) throw new IOException("Provide separate reference and query assemblies.");
        int threads=integer(o,"threads",2,1,128), timeout=integer(o,"timeout",7200,1,604800);
        int seed=integer(o,"seed",1,0,Integer.MAX_VALUE);
        Path alignment;
        String format;
        if (o.containsKey("alignment")) {
            alignment=input(o,"alignment",hashes);
            String name=alignment.getFileName().toString().toLowerCase(Locale.ROOT);
            if (!name.endsWith(".sam") && !name.endsWith(".bam")) throw new IOException("Supply an EQX SAM or BAM for --alignment.");
            format=name.endsWith(".bam") ? "B" : "S";
        } else {
            Path minimap=executable(bin,"minimap2","2.21-r1071",work,dir,hashes);
            Path samtools=executable(bin,"samtools","samtools 1.10",work,dir,hashes);
            alignment=work.resolve("alignment.bam");
            var map=List.of(minimap.toString(),"-t",Integer.toString(threads),"-a","--eqx","-x","asm5","--cs","-r2k",ref.toString(),query.toString());
            var sort=List.of(samtools.toString(),"sort","-@",Integer.toString(threads),"-o",alignment.toString(),"-");
            var index=List.of(samtools.toString(),"index",alignment.toString());
            manifest.put("alignment_argv",List.of(map,sort,index));
            execute(List.of(builder(map,bin,work,dir.resolve("minimap2.log")),builder(sort,bin,work,dir.resolve("sort.log")).redirectOutput(ProcessBuilder.Redirect.DISCARD)),timeout);
            execute(List.of(builder(index,bin,work,dir.resolve("index.log")).redirectOutput(ProcessBuilder.Redirect.DISCARD)),timeout);
            format="B";
        }
        var command=List.of(syri.toString(),"-c",alignment.toString(),"-r",ref.toString(),"-q",query.toString(),"-F",format,
                "--cigar","--seed",Integer.toString(seed),"--nc",Integer.toString(threads));
        manifest.put("caller_argv",command);
        Path console=dir.resolve("caller-console.log");
        execute(List.of(builder(command,bin,work,console).redirectErrorStream(true).redirectOutput(console.toFile())),timeout);
        for (String name : List.of("syri.out","syri.vcf","syri.summary")) {
            Path file=work.resolve(name);
            if (!Files.isRegularFile(file) || Files.size(file)==0) throw new IOException("Missing upstream output "+name+". Inspect syri.log and caller-console.log.");
            Files.move(file,result.resolve(name));
        }
        for (Path log : List.of(work.resolve("syri.log"),console)) {
            if (!Files.isRegularFile(log)) continue;
            try (var lines=Files.lines(log)) {
                // 1.6.3 logs its successful completion at WARNING level.
                var notable=new ArrayList<String>();
                for (var iterator=lines.iterator();iterator.hasNext();) {
                    String line=iterator.next();
                    if (line.contains(" - ERROR - ") || line.contains(" - CRITICAL - "))
                        throw new IOException("SyRI reported an error. Inspect "+log.getFileName()+".");
                    if (line.endsWith("No Inverted alignments present."))
                        notable.add("No inverted alignment blocks reached SyRI. Inspect the input alignment and supply a validated split SAM/BAM before interpreting an absence of inversions.");
                    if (line.contains(" - WARNING - ") && !line.endsWith("Finished syri") && notable.size()<8)
                        notable.add(line);
                }
                if (!notable.isEmpty()) Files.writeString(dir.resolve("WARNINGS.md"),"# SyRI upstream diagnostics\n\nReview "+log.getFileName()+" before interpreting the calls.\n\n"+String.join("\n",notable)+"\n",
                        StandardOpenOption.CREATE,StandardOpenOption.APPEND);
            }
        }
    }
}
