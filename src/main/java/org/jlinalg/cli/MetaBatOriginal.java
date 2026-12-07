/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.concurrent.TimeUnit;

final class MetaBatOriginal {
    private MetaBatOriginal() {}
    static final String BINNER = "metabat2";
    static final String DEPTH = "jgi_summarize_bam_contig_depths";
    static final Map<String,String> PIN = Map.of(BINNER,"9aeda6ef0b57e97aaf61904a21d65a483c6b2629d0763dad27c6ec36e852c9d6",
        DEPTH,"0c801897c078eb782ab4b5ca66ba33e121627b81e156a38afe355a56cc882d3c");

    static Path input(Path p,String role) throws IOException {
        p = p.toAbsolutePath().normalize();
        if (!Files.exists(p)) throw new NoSuchFileException(role + " is missing at " + p);
        if (!Files.isRegularFile(p) || !Files.isReadable(p)) throw new IOException(role + " must be a readable regular file: " + p);
        return p;
    }
    private static Path input(Map<String,String> opts,String name) throws IOException {
        return input(Path.of(FollowupSupport.required(opts,name)),"--" + name);
    }
    static List<String> options(boolean bin,Map<String,String> opts) throws IOException {
        List<String> flags = new ArrayList<>();
        if (bin) {
            integer(flags,opts,"min-contig","-m",1500,Integer.MAX_VALUE);
            integer(flags,opts,"threads","-t",0,Integer.MAX_VALUE);
            if (opts.containsKey("min-bin-size")) unsigned(flags,"-s",opts.get("min-bin-size"));
            if (opts.containsKey("seed")) unsigned(flags,"--seed",opts.get("seed"));
            for (String key : List.of("min-cv","min-cv-sum")) {
                if (opts.containsKey(key)) {
                    double v = FollowupSupport.number(opts,key,1);
                    if (v < 0) throw new IOException("--" + key + " must be nonnegative");
                    flags.addAll(List.of(key.equals("min-cv") ? "-x" : "--minCVSum",opts.get(key)));
                }
            }
            flags.add("--saveCls");
            if (FollowupSupport.bool(opts,"unbinned",false)) flags.add("--unbinned");
        } else {
            integer(flags,opts,"percent-identity","--percentIdentity",0,100);
            integer(flags,opts,"min-mapq","--minMapQual",0,255);
            integer(flags,opts,"max-edge-bases","--maxEdgeBases",0,Integer.MAX_VALUE);
            integer(flags,opts,"min-contig-length","--minContigLength",0,Integer.MAX_VALUE);
            if (FollowupSupport.bool(opts,"include-edge-bases",false)) flags.add("--includeEdgeBases");
            if (FollowupSupport.bool(opts,"no-variance",false)) flags.add("--noIntraDepthVariance");
        }
        return flags;
    }
    private static void integer(List<String> args,Map<String,String> opts,String key,String flag,int min,int max) {
        if (opts.containsKey(key)) args.addAll(List.of(flag,Integer.toString(FollowupSupport.integer(opts,key,min,min,max))));
    }
    private static void unsigned(List<String> args,String flag,String value) throws IOException {
        try { args.addAll(List.of(flag,Long.toUnsignedString(Long.parseUnsignedLong(value)))); }
        catch (NumberFormatException error) { throw new IOException(flag+" requires an unsigned 64-bit integer",error); }
    }
    static Map<String,Object> run(boolean bin,Map<String,String> opts,Path work,Path output,List<String> warnings) throws Exception {
        List<String> flags = options(bin,opts);
        int timeout = opts.containsKey("timeout-seconds") ? FollowupSupport.integer(opts,"timeout-seconds",1,1,Integer.MAX_VALUE) : 0;
        Path assembly = bin || opts.containsKey("assembly") ? input(opts,"assembly") : null;
        Path list = bin ? null : input(opts,"bams");
        Path depth = bin && opts.containsKey("depth") ? input(opts,"depth") : null;
        var identities = new LinkedHashMap<Path,String>();
        for (Path p : new Path[]{assembly,list,depth}) if (p!=null) identities.put(p,FollowupSupport.hash(p));
        var assemblyRecords = assembly==null ? Map.<String,MetaBatOriginalFiles.Contig>of() : MetaBatOriginalFiles.fasta(assembly);
        if (assembly!=null && assemblyRecords.isEmpty()) throw new IOException("Assembly FASTA contains no contigs");
        var bamFiles = list==null ? List.<Path>of() : MetaBatOriginalFiles.bamFiles(list);
        if (depth!=null) MetaBatOriginalFiles.validateInputDepth(depth,assemblyRecords,warnings);
        Path defaultRuntime = Path.of(System.getProperty("user.home"),".local","opt","omicsmatic","metabat2","2.12.1");
        Path root = Path.of(opts.getOrDefault("runtime-dir",System.getenv().getOrDefault("METABAT2_RUNTIME",defaultRuntime.toString())));
        String program = bin ? BINNER : DEPTH;
        Path exe = input(root.resolve("bin").resolve(program),"MetaBAT2 2.12.1 executable");
        if (!Files.isExecutable(exe) || !FollowupSupport.hash(exe).equals(PIN.get(program)))
            throw new NoSuchFileException("Restore authenticated 2.12.1 " + program + " (SHA-256 " + PIN.get(program) + ") under --runtime-dir/bin");
        List<String> cmd = new ArrayList<>(List.of(exe.toString()));
        var analysis = new LinkedHashMap<String,Object>();
        Path bins = work.resolve("bins"), depthOutput = work.resolve("depth.tsv");
        MetaBatOriginalFiles.BamInfo bamInfo = null;
        if (bin) {
            Files.createDirectory(bins);
            cmd.addAll(List.of("-i",assembly.toString(),"-o",bins.resolve("bin").toString()));
            if (depth!=null) cmd.addAll(List.of("-a",depth.toString()));
            else warnings.add("Original MetaBAT2 ran with assembly composition alone. No abundance table was supplied.");
        } else {
            for (Path bam : bamFiles) identities.put(bam,FollowupSupport.hash(bam));
            bamInfo = MetaBatOriginalFiles.inspectBams(bamFiles,assemblyRecords,assembly!=null);
            cmd.addAll(List.of("--outputDepth",depthOutput.toString()));
            if (assembly!=null) cmd.addAll(List.of("--referenceFasta",assembly.toString()));
        }
        cmd.addAll(flags);
        bamFiles.forEach(p -> cmd.add(p.toString()));
        Path log = output.resolve("runtime.log");
        Process proc = new ProcessBuilder(cmd).directory(work.toFile()).redirectErrorStream(true).redirectOutput(log.toFile()).start();
        int exit;
        try {
            proc.getOutputStream().close();
            if (timeout > 0 && !proc.waitFor(timeout,TimeUnit.SECONDS)) throw new IOException(program + " exceeded --timeout-seconds=" + timeout);
            exit = proc.waitFor();
        } finally {
            if (proc.isAlive()) {
                OwnedProcesses.descendants(proc).forEach(ProcessHandle::destroyForcibly);
                proc.destroyForcibly().waitFor();
            }
        }
        if (exit != 0) throw new IOException(program + " exited " + exit + ". Check BAM/reference agreement, coordinate sort, and source parameters");
        if (bin) {
            analysis.putAll(MetaBatOriginalFiles.verifyBins(bins,log,assemblyRecords,depth==null,
                    FollowupSupport.bool(opts,"unbinned",false),work,warnings));
        } else {
            analysis.putAll(MetaBatOriginalFiles.verifyDepth(depthOutput,log,bamFiles,bamInfo,
                !FollowupSupport.bool(opts,"no-variance",false),FollowupSupport.integer(opts,"min-contig-length",1,0,Integer.MAX_VALUE),warnings));
        }
        for (var in : identities.entrySet()) {
            if (!Files.isRegularFile(in.getKey()) || !in.getValue().equals(FollowupSupport.hash(in.getKey())))
                throw new IOException("Input changed during the original run: " + in.getKey());
        }
        if (!FollowupSupport.hash(exe).equals(PIN.get(program))) throw new IOException("Original executable changed during the run");
        if (bin) {
            Files.move(bins,output.resolve("bins"));
            for (String name : List.of("bin-contigs.tsv","bin-summary.tsv")) Files.move(work.resolve(name),output.resolve(name));
        } else Files.move(depthOutput,output.resolve("depth.tsv"));
        var sources = new LinkedHashMap<String,String>();
        identities.forEach((p,sha) -> sources.put(p.toString(),sha));
        analysis.put("release","2.12.1");
        analysis.put("source_commit","37db58fe3fda88f118dfdf18899d953eeac8e852");
        analysis.put("program",program);
        analysis.put("program_sha256",PIN.get(program));
        analysis.put("original_arguments",cmd.subList(1,cmd.size()));
        analysis.put("source_sha256",sources);
        return analysis;
    }
}
