/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;

import static org.jlinalg.cli.FollowupSupport.*;
import org.jlinalg.cli.ArtIlluminaRuntime.Unavailable;
import org.jlinalg.cli.ArtIlluminaSeeds.Run;

/** P247 human HPRC simulation schedule, original ART execution, paired QC and Locityper evaluation. */
public final class ArtIlluminaCli {
    private ArtIlluminaCli() {}
    private static final String HELP="""
            art-illumina plan --seeds sim_seeds.txt.gz [--sample HG00438] --out NEW
            art-illumina run --runtime DIR --seeds sim_seeds.txt.gz --sample HG00438
              --hap1 H1.fa[.gz] --hap2 H2.fa[.gz] [--timeout 21600] --out NEW
            art-illumina check --first reads1.fq --second reads2.fq --out NEW
            art-illumina qv --table loo_sim.csv.gz --out NEW
            P247 human benchmark. Use the original seed table from Zenodo 15879519.
            Only run requires an installation (install_art_illumina.py, Windows or Linux x86-64).
            Run performs 30 serial ART 2.5.8 calls. Timeout is per call in seconds.
            Exact FASTQ reproduction requires the same OS and ART executable as well as the seeds.
            Check free disk space for 60 uncompressed FASTQ files plus both assemblies.
            Keep each pair together. ID strings may repeat across runs.
            Read WARNINGS.md. SKIP3 missing prerequisites, FAIL2 invalid data or run failed.
            NO_RESULT means no usable reads or scores. Never report a partial simulation.
            """;
    private static final String PLAN="sample\thaplotype\treplicate\thex\tseed";
    private static final String STATS="pairs\tbases\tq30\tambiguous";

    public static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length==0 || Arrays.asList(args).contains("--help")) { out.print(HELP); return 0; }
        try {
            String mode=args[0];
            Set<String> allowed=switch(mode) {
                case "plan" -> Set.of("seeds","sample","out");
                case "run" -> Set.of("seeds","sample","runtime","hap1","hap2","timeout","out");
                case "check" -> Set.of("first","second","out");
                case "qv" -> Set.of("table","out");
                default -> throw new IllegalArgumentException("Choose plan, run, check or qv.");
            };
            var opts=options(Arrays.copyOfRange(args,1,args.length),allowed);
            List<String> warnings=new ArrayList<>();
            int[] exit={0};
            externalTransaction(opts,"art-illumina "+mode,(dir,meta)->{
                String status;
                try {
                    boolean ok=execute(mode,opts,dir,meta,warnings);
                    status=ok?"completed":"no_result";
                    if (!ok) warnings.add("NO_RESULT. One or more pairs of files are empty or there are no usable scores. Check coverage, contig lengths and missing QV values.");
                } catch(Unavailable unavailable) {
                    status="skipped";
                    exit[0]=3;
                    warnings.add("SKIP3. ANALYSIS SKIPPED. "+unavailable.getMessage()
                            +" Leave simulation skipped if installation is prohibited. Plan, check and qv use Java alone.");
                } catch(Exception e) {
                    if (e instanceof InterruptedException) Thread.currentThread().interrupt();
                    status="failed";
                    exit[0]=2;
                    warnings.add("FAIL2. ANALYSIS FAILED. "+e.getMessage()
                            +" Check input integrity, available storage and any ART logs. Retry in a new directory.");
                }
                if (exit[0]!=0) {
                    for (String name:List.of("plan.tsv","runs.tsv","check.tsv","summary.tsv"))
                        Files.deleteIfExists(dir.resolve(name));
                    if (Files.exists(dir.resolve("reads"))) removeTree(dir.resolve("reads"));
                }
                meta.put("analysis_status",status);
                Files.writeString(dir.resolve("analysis-status.json"),"{\"status\":\""+status+"\",\"exit_code\":"+exit[0]+"}\n");
                Files.writeString(dir.resolve("WARNINGS.md"),"# ART Illumina "+mode+" — "+status+"\n\n"
                        +(warnings.isEmpty()?"No warnings.":String.join("\n\n",warnings))+"\n");
            });
            warnings.forEach(err::println);
            out.println("Read WARNINGS.md, analysis-status.json and manifest.yaml. Keep human sequencing data private.");
            return exit[0];
        } catch(Exception e) {
            err.println("FAIL2. "+e.getMessage()+" See art-illumina --help and supply a new writable --out directory.");
            return 2;
        }
    }

    private static String fields(Run r) {
        return r.sample()+"\t"+r.hap()+"\t"+r.replicate()+"\t"+r.hex()+"\t"+r.seed();
    }
    private static String fields(ArtIlluminaReads.Stats s) {
        return s.pairs()+"\t"+s.bases()+"\t"+s.q30()+"\t"+s.ambiguous();
    }

    private static Path input(Map<String,String> opts,String key,Map<Path,String> sources) throws IOException {
        String value=opts.get(key);
        if (value==null || value.isBlank() || !Files.isRegularFile(Path.of(value)) || !Files.isReadable(Path.of(value)))
            throw new Unavailable("Supply a readable --"+key+" file.");
        Path path=Path.of(value).toRealPath();
        if (!sources.containsKey(path)) sources.put(path,hash(path));
        return path;
    }

    private static boolean execute(String mode, Map<String,String> opts,Path dir,Map<String,Object> meta,
                                   List<String> warnings) throws Exception {
        var sources=new LinkedHashMap<Path,String>();
        boolean result;
        if (mode.equals("qv")) {
            result=ArtIlluminaQv.summarize(input(opts,"table",sources),dir,warnings);
        } else if (mode.equals("check")) {
            var stats=ArtIlluminaReads.check(input(opts,"first",sources),input(opts,"second",sources));
            Files.writeString(dir.resolve("check.tsv"),STATS+"\n"+fields(stats)+"\n");
            result=stats.pairs()>0;
        } else {
            String sample=opts.get("sample");
            if (mode.equals("run") && (sample==null || sample.isBlank()))
                throw new Unavailable("Select one --sample from the published plan.");
            List<Run> runs=ArtIlluminaSeeds.read(input(opts,"seeds",sources),sample);
            meta.put("seed_source","https://zenodo.org/records/15879519/files/sim_seeds.txt.gz");
            meta.put("published_schedule_sha256",ArtIlluminaSeeds.SHA256);
            meta.put("art_arguments",ArtIlluminaRuntime.PROFILE);
            meta.put("replicates",runs.size());
            if (runs.stream().map(Run::seed).distinct().count()!=runs.size())
                warnings.add("REPEATED SEED. HG02109 haplotype 1 replicate 8 and haplotype 2 replicate 7 both use 20F71720. "
                        +"The original schedule is preserved. Do not assume these draws are independent.");
            try (var w=Files.newBufferedWriter(dir.resolve("plan.tsv"))) {
                w.write(PLAN+"\n");
                for (var r:runs) w.write(fields(r)+"\n");
            }
            result=mode.equals("plan") || simulate(opts,sample,runs,dir,meta,warnings,sources);
        }
        Map<String,String> digests=new LinkedHashMap<>();
        for (var src:sources.entrySet()) {
            if (!hash(src.getKey()).equals(src.getValue())) throw new IOException("An input changed during analysis.");
            digests.put(src.getKey().toString(),src.getValue());
        }
        meta.put("input_sha256",digests);
        return result;
    }

    private static boolean simulate(Map<String,String> opts,String sample,List<Run> runs,Path dir,
                                    Map<String,Object> meta,List<String> warnings, Map<Path,String> sources)
            throws IOException,InterruptedException {
        int timeout=Integer.parseInt(opts.getOrDefault("timeout","21600"));
        if (timeout<1 || timeout>604800) throw new IOException("Set --timeout between 1 and 604800 seconds per replicate.");
        Path bin=ArtIlluminaRuntime.check(opts.get("runtime"));
        Path first=input(opts,"hap1",sources), second=input(opts,"hap2",sources);
        if (Files.isSameFile(first,second)) throw new IOException("Supply two distinct phased assemblies.");
        meta.put("runtime_sha256",hash(bin));
        meta.put("runtime_version",ArtIlluminaRuntime.VERSION);
        meta.put("timeout_seconds_per_replicate",timeout);
        meta.put("platform",System.getProperty("os.name"));
        warnings.add("PLATFORM DIFFERENCES. Windows and Linux ART 2.5.8 can produce different reads with "
                +"identical inputs and seeds. Use the same OS and executable for exact comparisons. "
                +"Record platform and runtime_sha256 from manifest.yaml.");
        warnings.add("SIMULATED PAIRS. Keep the 30 FASTQ pairs separate. ART can reuse read identifiers across "
                +"replicates. Read runs.tsv for mate paths, decimal seeds and observed counts. "
                +"One-fold coverage per replicate is nominal. Masked bases and rounding affect the actual depth.");
        Path reads=Files.createDirectory(dir.resolve("reads"));
        Path logs=Files.createDirectory(dir.resolve("logs"));
        Path copy1=reads.resolve("hap1.fa"),copy2=reads.resolve("hap2.fa");
        int empty=0;
        long pairs=0;
        try {
            meta.put("hap1_bases",ArtIlluminaRuntime.stage(first,copy1,sample,1,warnings));
            meta.put("hap2_bases",ArtIlluminaRuntime.stage(second,copy2,sample,2,warnings));
            try (var w=Files.newBufferedWriter(dir.resolve("runs.tsv"))) {
                w.write(PLAN+"\tfirst\tsecond\t"+STATS+"\n");
                for (var r:runs) {
                    String prefix=ArtIlluminaRuntime.prefix(r);
                    var stats=ArtIlluminaRuntime.run(bin,reads,logs.resolve(prefix+"art.log"),r,timeout);
                    pairs+=stats.pairs();
                    if (stats.pairs()==0) empty++;
                    w.write(fields(r)+"\treads/"+prefix+"1.fq\treads/"+prefix+"2.fq\t"+fields(stats)+"\n");
                }
            }
        } finally {
            Files.deleteIfExists(copy1);
            Files.deleteIfExists(copy2);
        }
        if (!ArtIlluminaRuntime.check(opts.get("runtime")).equals(bin))
            throw new IOException("ART installation changed during analysis.");
        if (empty>0) warnings.add("EMPTY REPLICATES. "+empty+" of "+runs.size()+
                " produced zero read pairs. Inspect logs before using these results.");
        meta.put("read_pairs",pairs);
        meta.put("empty_replicates",empty);
        return empty==0;
    }
}
