/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.concurrent.TimeUnit;
import org.yaml.snakeyaml.LoaderOptions;
import org.yaml.snakeyaml.Yaml;
import org.yaml.snakeyaml.constructor.SafeConstructor;
import static org.jlinalg.cli.FollowupSupport.*;

final class LocityperCli {
    private LocityperCli() {}
    private static final String SETUP="Install the selected Linux x86-64 Locityper edition following docs/locityper.md and pass its prefix with --home.";
    private static final Map<String,Set<String>> OPTIONS=Map.of(
        "trio",Set.of("calls","pedigree","paf","locus"),
        "align",Set.of("home","fasta","threads","timeout"),
        "genotype",Set.of("edition","home","bam","reads1","reads2","database","background","locus","threads","seed","timeout"));
    private static final class Unavailable extends IOException {
        private static final long serialVersionUID = 1L;
        Unavailable(String reason) { super(reason+" "+SETUP); }
    }

    static int run(String[] args,PrintStream out,PrintStream err) {
        if (args.length==0 || Arrays.asList(args).contains("--help")) {
            out.println("""
                    locityper --method genotype --home PREFIX --bam INDEXED.bam --database DB --background SAMPLE_DIR --locus NAME --out NEW_DIR
                    For --edition 0.10.9 use --reads1 R1.fq.gz --reads2 R2.fq.gz and a compatible 0.10.9 panel.
                    locityper --method align --home PREFIX --fasta HAPLOTYPES.fa[.gz] --out NEW_DIR
                    locityper --method trio --calls CALLS.tsv[.gz] --pedigree G1K.ped --paf PANEL.paf[.gz] --locus NAME --out NEW_DIR
                    The default runtime edition is 0.18.0. Defaults are 2 threads, a 3600-second timeout and genotype seed 1977.
                    Trio compares diploid calls against both parents in Java. See docs/locityper.md for input formats and setup.
                    """);
            return 0;
        }
        try {
            var allowed=new HashSet<>(Set.of("method","out"));
            OPTIONS.values().forEach(allowed::addAll);
            Map<String,String> o=options(args,allowed);
            String method=required(o,"method");
            if (!OPTIONS.containsKey(method)) throw new IOException("Choose genotype, align or trio");
            for (String key:o.keySet()) if (!Set.of("method","out").contains(key) && !OPTIONS.get(method).contains(key))
                throw new IOException("--"+key+" is inapplicable to "+method);
            int[] status={0};
            externalTransaction(o,"locityper-"+method,(dir,manifest)->{
                Path work=Files.createDirectory(dir.resolve("work"));
                try {
                    Map<Path,String> snapshot=new LinkedHashMap<>();
                    String locus=method.equals("align") ? "" : required(o,"locus");
                    if (!locus.isEmpty() && !locus.matches("[A-Za-z0-9_][A-Za-z0-9_.-]*")) throw new IOException("Invalid locus name");
                    Path warnings=dir.resolve("WARNINGS.md");
                    if (method.equals("trio")) {
                        LocityperTrio.run(input(o,"calls",snapshot),input(o,"pedigree",snapshot),input(o,"paf",snapshot),locus,work.resolve("trios.tsv"),warnings,manifest);
                    } else {
                        original(o,dir,work,locus,snapshot,manifest);
                    }
                    RegenieRuntime.verify(snapshot);
                    var inputs=new LinkedHashMap<String,String>();
                    snapshot.forEach((p,sha)->inputs.put(p.toString(),sha));
                    manifest.put("source_sha256",inputs);
                    Files.move(work,dir.resolve("results"));
                    manifest.put("analysis_status",Files.exists(warnings) ? "completed-with-warnings" : "completed");
                } catch (Exception e) {
                    status[0]=e instanceof Unavailable ? 3 : 2;
                    String state=status[0]==3 ? "skipped-dependency-unavailable" : "failed";
                    manifest.put("analysis_status",state);
                    Files.writeString(dir.resolve("WARNINGS.md"),"# LOCITYPER "+state.toUpperCase(Locale.ROOT)+"\n\n"+e+"\n\nCheck the inputs and runtime log, then retry in a new output directory.\n");
                } finally {
                    if (Files.exists(work)) try (var files=Files.walk(work)) {
                        for (Path p:files.sorted(Comparator.reverseOrder()).toList()) Files.delete(p);
                    }
                }
            });
            Path dest=Path.of(required(o,"out")).toAbsolutePath().normalize();
            if (Files.exists(dest.resolve("WARNINGS.md"))) err.println("LOCITYPER. Read "+dest.resolve("WARNINGS.md"));
            if (status[0]==0) out.println("Results in "+dest);
            return status[0];
        } catch (Exception e) { err.println("LOCITYPER FAILED. "+e.getMessage()); return 2; }
    }

    private static Path track(Path file,Map<Path,String> snapshot) throws IOException {
        if (!Files.isRegularFile(file)) throw new IOException("Required file missing: "+file);
        Path real=file.toRealPath();
        snapshot.put(real,hash(real));
        return real;
    }
    private static Path input(Map<String,String> o,String key,Map<Path,String> snapshot) throws IOException {
        return track(Path.of(required(o,key)),snapshot);
    }
    private static void execute(List<String> command,Path bin,Path log,int seconds) throws Exception {
        var builder=new ProcessBuilder(command).redirectErrorStream(true).redirectOutput(log.toFile());
        builder.environment().put("PATH",bin+File.pathSeparator+builder.environment().getOrDefault("PATH",""));
        Process process;
        try { process=builder.start(); } catch (IOException e) { throw new Unavailable("Could not start "+command.get(0)+"."); }
        try {
            if (!process.waitFor(seconds,TimeUnit.SECONDS)) throw new IOException("Locityper exceeded --timeout. Inspect "+log.getFileName()+".");
            if (process.exitValue()!=0) throw new IOException("Upstream command exited "+process.exitValue()+". Inspect "+log.getFileName()+".");
        } finally {
            if (process.isAlive()) {
                OwnedProcesses.descendants(process).forEach(ProcessHandle::destroyForcibly);
                process.destroyForcibly(); process.waitFor();
            }
        }
    }
    private static void original(Map<String,String> o,Path dir,Path work,String locus,Map<Path,String> snapshot,Map<String,Object> manifest) throws Exception {
        Path bin=Path.of(required(o,"home")).toAbsolutePath().normalize().resolve("bin");
        boolean genotype=o.get("method").equals("genotype");
        String edition=o.getOrDefault("edition","0.18.0");
        if (!Set.of("0.18.0","0.10.9").contains(edition)) throw new IOException("Supported genotype editions are 0.18.0 and 0.10.9.");
        boolean legacy=edition.equals("0.10.9");
        if (genotype && (legacy ? o.containsKey("bam") : o.containsKey("reads1") || o.containsKey("reads2")))
            throw new IOException("Use paired FASTQ with 0.10.9 and indexed BAM with 0.18.0.");
        for (String name:genotype ? List.of("locityper","strobealign","minimap2","samtools") : List.of("locityper")) {
            Path exe=bin.resolve(name);
            if (!Files.isRegularFile(exe) || !Files.isExecutable(exe)) throw new Unavailable("Missing executable "+exe+".");
            track(exe,snapshot);
        }
        String exe=bin.resolve("locityper").toString();
        Path version=dir.resolve("version.log");
        execute(List.of(exe,"--version"),bin,version,30);
        if (Files.readAllLines(version).stream().noneMatch(s->s.strip().equals("locityper v"+edition))) throw new Unavailable("The supplied prefix does not contain Locityper "+edition+".");
        manifest.put("runtime_edition",edition);
        var cmd=new ArrayList<>(List.of(exe,o.get("method"),"-@",Integer.toString(integer(o,"threads",2,1,256))));
        if (genotype) {
            if (legacy) {
                Path r1=input(o,"reads1",snapshot), r2=input(o,"reads2",snapshot);
                if (Files.isSameFile(r1,r2)) throw new IOException("Supply distinct matching R1 and R2 reads.");
                cmd.addAll(List.of("-i",r1.toString(),r2.toString()));
            } else {
                Path bam=input(o,"bam",snapshot);
                if (!bam.toString().endsWith(".bam")) throw new IOException("Supply a coordinate-sorted .bam with a BAI index.");
                Path bai=Path.of(bam+".bai");
                if (!Files.isRegularFile(bai)) bai=bam.resolveSibling(bam.getFileName().toString().replaceFirst("\\.bam$",".bai"));
                track(bai,snapshot);
                cmd.addAll(List.of("-a",bam.toString()));
            }
            Path db=Path.of(required(o,"database")).toRealPath(), bg=Path.of(required(o,"background")).toRealPath();
            for (String f:List.of("ref.bed","haplotypes.fa.gz","kmers.bin.lz4","success"))
                track(db.resolve("loci").resolve(locus).resolve(f),snapshot);
            if (legacy) track(db.resolve("loci").resolve(locus).resolve("all_haplotypes.fa.gz"),snapshot);
            for (String f:List.of("distr.gz","success")) track(bg.resolve(f),snapshot);
            if (Files.exists(bg.resolve("mapping.json"))) track(bg.resolve("mapping.json"),snapshot);
            cmd.addAll(List.of("-d",db.toString(),"-p",bg.toString(),"--subset-loci",locus,"-s",
                    Integer.toString(integer(o,"seed",1977,0,Integer.MAX_VALUE)),"-o",work.toString()));
            for (String[] pair:List.of(new String[]{"--strobealign","strobealign"},new String[]{"--minimap","minimap2"},new String[]{"--samtools","samtools"}))
                cmd.addAll(List.of(pair[0],bin.resolve(pair[1]).toString()));
        } else {
            cmd.addAll(List.of("-i",input(o,"fasta",snapshot).toString(),"-A","-o",work.resolve("panel.paf").toString()));
        }
        manifest.put("argv",cmd);
        execute(cmd,bin,dir.resolve("runtime.log"),integer(o,"timeout",3600,1,604800));
        if (genotype) {
            Path target=work.resolve("loci").resolve(locus);
            if (!Files.isRegularFile(target.resolve("success"))) throw new IOException("Upstream did not complete "+locus);
            try (var in=LocityperTrio.reader(target.resolve("res.json.gz"))) {
                Object result=new Yaml(new SafeConstructor(new LoaderOptions())).load(in);
                if (!(result instanceof Map<?,?> m) || !(m.get("genotype") instanceof String gt) || gt.isBlank() || gt.equals("*"))
                    throw new IOException("No diploid genotype was reported. Inspect coverage, reference and recruitment in runtime.log.");
                manifest.put("called_genotype",gt);
                if (m.get("warnings")!=null && !List.of().equals(m.get("warnings"))) Files.writeString(dir.resolve("WARNINGS.md"),
                        "# Locityper genotype warnings\n\n"+m.get("warnings")+"\n\nInspect the original result, depth and competing genotypes before interpretation.\n");
            }
        } else try (var lines=Files.lines(work.resolve("panel.paf"))) {
            if (lines.noneMatch(s->!s.isBlank() && !s.startsWith("#"))) throw new IOException("No alignment pairs returned. Supply at least two panel haplotypes.");
        }
        try (var lines=Files.lines(dir.resolve("runtime.log"))) {
            var messages=lines.filter(s->s.contains("WARN") || s.contains("ERROR")).distinct().limit(15).toList();
            if (!messages.isEmpty()) Files.writeString(dir.resolve("WARNINGS.md"),"\nUpstream messages are in runtime.log. Check the reported inputs and locus coverage.\n\n"+String.join("\n",messages)+"\n",StandardOpenOption.CREATE,StandardOpenOption.APPEND);
        }
    }
}
