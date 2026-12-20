/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.concurrent.TimeUnit;
import static org.jlinalg.cli.FollowupSupport.*;

/** PacBio consensus workflows. Revio generates consensus on instrument. */
public final class PacBioCcsCli {
    private PacBioCcsCli() {}

    private static final String HELP = """
            ccs audit --input MOVIE.hifi_reads.bam --edition 7.0.0 --out NEW
            ccs generate --input MOVIE.subreads.bam --edition 6.4.0 --executable PATH --out NEW
                       [--threads 1] [--timeout-seconds 86400]
            audit checks one unaligned movie, ccs program version, read groups and ZMWs.
            It accepts CCS 7.0.0 or 6.4.0. It counts HiFi at rq >= 0.99 using stored floats.
            R032 used Revio CCS 7.0.0 on the instrument. Supply its unsplit output per movie.
            generate runs standalone PacBio CCS 6.4.0 on chemistry-compatible Sequel II subreads.
            It never substitutes an older release for Revio. Keep BAMs and logs private.
            Check WARNINGS.md and analysis-status.json first. NO_RESULT means no HiFi reads.
            SKIP3. Supply missing files, use the instrument's output, or install where permitted.
            FAIL2. Check the edition, BAM or runtime and retry with a new output directory.
            """;

    private static final List<String> OUTPUTS=List.of("summary.tsv","subreads.tsv","reads.ccs.bam",
            "reads.ccs.bam.pbi","reads.ccs_report.txt","reads.ccs_report.json","reads.ccs_report.csv","reads.ccs_report.tsv");

    public static int run(String[] args,PrintStream out,PrintStream err) {
        if (args.length==0 || Arrays.asList(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        try {
            String mode=args[0];
            if (!Set.of("audit","generate").contains(mode)) throw new IOException("Choose audit or generate");
            boolean generate=mode.equals("generate");
            var keys=new HashSet<>(List.of("edition","input","out"));
            if (generate) keys.addAll(List.of("threads","executable","timeout-seconds"));
            var opts=options(Arrays.copyOfRange(args,1,args.length),keys);
            var warnings=new ArrayList<String>();
            int[] code={0};
            externalTransaction(opts,"ccs",(dir,info)-> {
                info.put("mode",mode);
                Path stage=Files.createDirectory(dir.resolve("work"));
                String status;
                try {
                    String edition=required(opts,"edition");
                    if (!Set.of("6.4.0","7.0.0").contains(edition))
                        throw new IOException("Supply --edition 7.0.0 or 6.4.0");
                    info.put("edition",edition);
                    if (generate && edition.equals("7.0.0"))
                        throw new Missing("Revio generates CCS on instrument. Use ccs audit on its unaligned 7.0.0 BAM");
                    Path input=need(opts,"input");
                    var source=generate ? PacBioCcsBam.subreads(input) : null;
                    var raw=generate ? source.subreadStats() : PacBioCcsBam.inspect(input,edition,false);
                    info.put("model",raw.model());
                    if (raw.model().equals("REVIO") && !edition.equals("7.0.0"))
                        throw new IOException("Revio requires --edition 7.0.0 for this audit");
                    if (!generate && raw.model().equals("REVIO"))
                        warnings.add("R032 used on-instrument consensus. This audit checks an existing file. It does not generate reads or verify demultiplexing.");
                    PacBioCcsBam.Stats result=raw;
                    if (generate) {
                        summary(stage.resolve("subreads.tsv"),raw);
                        warnings.add("Standalone Sequel II CCS 6.4.0 uses its own defaults. R032 used Revio CCS 7.0.0.");
                        if (raw.records()==0) throw new IOException("Empty subreads BAM. Supply a complete Sequel II movie");
                        result=generate(opts,input,stage,source,info);
                    }
                    if (!(info.get("input_sha256") instanceof Map<?,?> hashes) || !hash(input).equals(hashes.get("input")))
                        throw new IOException("Input changed. Use a stable BAM");
                    summary(stage.resolve("summary.tsv"),result);
                    info.put("consensus_reads",result.records());
                    info.put("hifi_reads",result.hifi());
                    status=result.hifi()==0 ? "no_result" : "completed";
                    if (result.hifi()==0)
                        warnings.add(0,"NO_RESULT. No HiFi reads passed. Check read yield, chemistry and rq before using this run.");
                    else if (result.records()!=result.hifi())
                        warnings.add("Some records have rq below 0.99. The reported HiFi count excludes those records.");
                    for (String file : OUTPUTS) {
                        Path p=stage.resolve(file);
                        if (Files.isRegularFile(p,LinkOption.NOFOLLOW_LINKS)) Files.move(p,dir.resolve(file));
                    }
                } catch (Exception ex) {
                    if (ex instanceof InterruptedException) Thread.currentThread().interrupt();
                    boolean skip=ex instanceof Missing || ex instanceof AccessDeniedException;
                    code[0]=skip ? 3 : 2;
                    status=skip ? "skipped" : "failed";
                    for (String file : OUTPUTS) Files.deleteIfExists(dir.resolve(file));
                    warnings.clear();
                    warnings.add((skip ? "SKIP3. ANALYSIS SKIPPED. " : "FAIL2. ANALYSIS FAILED. ")
                            +Objects.toString(ex.getMessage(),ex.getClass().getSimpleName())
                            +". See ccs --help and retry in a new directory.");
                } finally {
                    removeTree(stage);
                }
                info.put("analysis_status",status);
                Files.writeString(dir.resolve("analysis-status.json"),
                        "{\"status\":\""+status+"\",\"exit_code\":"+code[0]+"}\n");
                Files.writeString(dir.resolve("WARNINGS.md"),"# PacBio CCS — "+status+"\n\n"
                        +(warnings.isEmpty()?"No warnings.":String.join("\n\n",warnings))+"\n");
            });
            warnings.forEach(err::println);
            out.println("Review WARNINGS.md and analysis-status.json in "+opts.get("out"));
            return code[0];
        } catch (Exception e) {
            err.println("FAIL2. ANALYSIS FAILED. "+e.getMessage()+". Check ccs --help and choose a new output directory.");
            return 2;
        }
    }

    private static final class Missing extends IOException {
        private static final long serialVersionUID=1L;
        Missing(String why) { super(why); }
    }

    private static Path need(Map<String,String> opts,String key) throws IOException {
        Path path=Path.of(opts.getOrDefault(key,"")).toAbsolutePath().normalize();
        boolean exe=key.equals("executable");
        if (!Files.isRegularFile(path) || !Files.isReadable(path) || exe && !Files.isExecutable(path))
            throw new Missing(exe ? "Install PacBio ccs 6.4.0 where permitted and supply --executable"
                    : "Restore the complete unaligned PacBio BAM and supply --input");
        return path;
    }

    private static PacBioCcsBam.Stats generate(Map<String,String> opts,Path input,Path stage,
            PacBioCcsBam source,Map<String,Object> info) throws Exception {
        var raw=source.subreadStats();
        int timeout=integer(opts,"timeout-seconds",86400,1,604800);
        int threads=integer(opts,"threads",1,1,1024);
        Path exe=need(opts,"executable"), target=stage.resolve("reads.ccs.bam");
        invoke(stage,List.of(exe.toString(),"--version"),Math.min(timeout,60),"version");
        Path banner=stage.resolve("version.out");
        if (Files.size(banner)>65536) throw new IOException("Unexpected ccs --version output");
        String first=Files.readString(banner).lines().findFirst().orElse("");
        if (!first.matches("ccs 6\\.4\\.0(?: \\(commit [A-Za-z0-9._-]+\\))?"))
            throw new IOException("Expected PacBio ccs 6.4.0. Check --executable and --version");
        info.put("runtime",first);
        info.put("threads",threads);
        invoke(stage,List.of(exe.toString(),"--num-threads",""+threads,input.toString(),target.getFileName().toString()),
                timeout,"generate");
        if (!(info.get("input_sha256") instanceof Map<?,?> hashes) || !hash(exe).equals(hashes.get("executable")))
            throw new IOException("Executable changed. Supply a stable runtime");
        if (!Files.isRegularFile(target,LinkOption.NOFOLLOW_LINKS))
            throw new IOException("No CCS BAM. Check chemistry, read yield and the runtime");
        var result=source.inspectProduct(target);
        if (!raw.movie().equals(result.movie()) || !raw.model().equals(result.model()) || result.molecules()>raw.molecules())
            throw new IOException("CCS movie, model or molecule count differs from subreads");
        return result;
    }

    private static void invoke(Path stage,List<String> cmd,int timeout,String step) throws Exception {
        var builder=new ProcessBuilder(cmd).directory(stage.toFile())
                .redirectOutput(stage.resolve(step+".out").toFile()).redirectError(stage.resolve(step+".err").toFile());
        builder.environment().put("TMPDIR",stage.toString());
        Process process;
        try { process=builder.start(); }
        catch (IOException e) { throw new Missing("Cannot start PacBio ccs. Restore runtime dependencies and executable permissions"); }
        try {
            if (!process.waitFor(timeout,TimeUnit.SECONDS))
                throw new IOException("CCS timed out. Review workload, disk space and --timeout-seconds");
            if (process.exitValue()!=0)
                throw new IOException("CCS "+step+" exited "+process.exitValue()+". Check chemistry, input and available disk space");
        } finally {
            if (process.isAlive()) {
                process.descendants().forEach(ProcessHandle::destroyForcibly);
                process.destroyForcibly().waitFor();
            }
        }
    }

    private static void summary(Path path,PacBioCcsBam.Stats s) throws IOException {
        try (var w=Files.newBufferedWriter(path)) {
            row(w,"movie model version records molecules bases hifi hifi_bases passes min_length max_length min_passes max_passes".split(" "));
            row(w,new String[]{s.movie(),s.model(),s.version(),""+s.records(),""+s.molecules(),""+s.bases(),
                    ""+s.hifi(),""+s.hifiBases(),""+s.passes(),""+s.minLength(),""+s.maxLength(),""+s.minPasses(),""+s.maxPasses()});
        }
    }
}
