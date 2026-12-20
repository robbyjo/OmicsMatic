/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;

import static org.jlinalg.cli.FollowupSupport.*;

/** Sanger unmapped read generation and barcode assignment (R047). */
public final class BambiCli {
    private BambiCli() {}
    private static final Set<String> RELEASES=Set.of("0.11.1","0.11.2","0.12.0","0.12.1","0.12.2","0.13.1","0.14.0");
    private static final String HELP = """
            bambi decode --input reads.bam --barcodes tags.tsv --out NEW
            bambi i2b --intensities RUN/Data/Intensities --lane 1 --edition V --executable PATH --out NEW
            bambi run --intensities RUN/Data/Intensities --lane 1 --edition V --executable PATH
                      --barcodes tags.tsv --out NEW
            decode uses Java on unmapped, template-grouped SAM/BAM with BC and RG tags.
            For the original decoder add --engine upstream --edition V --executable PATH.
            i2b converts one instrument lane to reads.bam. run also demultiplexes to reads.cram.
            Both require trusted local Sanger bambi. Use --no-filter true to keep failed clusters.
            V = 0.11.1, 0.11.2, 0.12.0, 0.12.1, 0.12.2, 0.13.1 or 0.14.0.
            Native default 0.14.0. Use a five-column LF-terminated barcode sheet with header.
            --max-no-calls 2 --max-mismatches 1 --min-mismatch-delta 1
            --convert-low-quality false --max-low-quality-to-convert 15
            --timeout-seconds 86400 limits each external invocation.
            Review assignments.tsv for unassigned group #0, WARNINGS.md and analysis-status.json.
            SKIP3. Restore inputs or install the required version privately where permitted.
            FAIL2. Correct the indicated problem and retry with a new output directory.
            See docs/literature/catalog-20261220/README.md.
            """;

    static final class Missing extends IOException {
        private static final long serialVersionUID=1L;
        Missing(String message) { super(message); }
    }

    public static int run(String[] args, PrintStream output, PrintStream error) {
        if (args.length==0 || Arrays.asList(args).contains("--help")) {
            output.print(HELP);
            return 0;
        }
        try {
            String mode=args[0];
            if (!Set.of("i2b","decode","run").contains(mode)) throw new IOException("Choose i2b, decode or run");
            var allowed=new HashSet<>(Set.of("edition","executable","out","timeout-seconds"));
            if (!mode.equals("i2b")) allowed.addAll(Set.of("barcodes","max-no-calls","max-mismatches",
                    "min-mismatch-delta","convert-low-quality","max-low-quality-to-convert"));
            if (mode.equals("decode")) allowed.addAll(Set.of("input","engine"));
            else allowed.addAll(Set.of("intensities","lane","no-filter"));
            var opts=options(Arrays.copyOfRange(args,1,args.length),allowed);
            int[] exit={0};
            var warnings=new ArrayList<String>();
            externalTransaction(opts,"bambi",(folder,manifest)-> {
                manifest.put("mode",mode);
                manifest.put("study","R047");
                Path scratch=Files.createDirectory(folder.resolve("work"));
                String status;
                try {
                    long count=analyze(mode,opts,folder,scratch,manifest,warnings);
                    status=count==0 ? "no_result" : "completed";
                    manifest.put("records",count);
                    if (count==0) warnings.add(0,"NO_RESULT. Check selected lane, filter settings and read input.");
                } catch (Exception e) {
                    if (e instanceof InterruptedException) Thread.currentThread().interrupt();
                    for (String n : List.of("reads.bam","reads.cram","assignments.tsv"))
                        Files.deleteIfExists(folder.resolve(n));
                    warnings.clear();
                    boolean skip=e instanceof Missing;
                    status=skip ? "skipped" : "failed";
                    exit[0]=skip ? 3 : 2;
                    warnings.add((skip?"SKIP3. ANALYSIS SKIPPED. ":"FAIL2. ANALYSIS FAILED. ")
                            + Objects.toString(e.getMessage(),e.getClass().getSimpleName())
                            + ". See bambi --help. Retry in a new directory.");
                } finally {
                    removeTree(scratch);
                }
                manifest.put("analysis_status",status);
                Files.writeString(folder.resolve("analysis-status.json"),
                        "{\"status\":\""+status+"\",\"exit_code\":"+exit[0]+"}\n");
                Files.writeString(folder.resolve("WARNINGS.md"),"# Sanger bambi — "+status+"\n\n"
                        +(warnings.isEmpty()?"No warnings.":String.join("\n\n",warnings))+"\n");
            });
            warnings.forEach(error::println);
            output.println("Review WARNINGS.md and analysis-status.json in "+opts.get("out"));
            return exit[0];
        } catch (Exception problem) {
            error.println("FAIL2. ANALYSIS FAILED. "+problem.getMessage()
                    +". See bambi --help and choose a new output directory.");
            return 2;
        }
    }

    private static Path need(Map<String,String> opts,String key) throws IOException {
        Path p=Path.of(opts.getOrDefault(key,"")).toAbsolutePath().normalize();
        if (!Files.isRegularFile(p) || !Files.isReadable(p) || (key.equals("executable") && !Files.isExecutable(p)))
            throw new Missing(key.equals("executable") ? "Install the requested Sanger bambi and supply --executable"
                    : "Supply a readable file for --"+key);
        return p;
    }

    private static long analyze(String mode, Map<String,String> opts, Path folder, Path scratch,
                                Map<String,Object> manifest,List<String> warnings) throws Exception {
        boolean conversion=!mode.equals("decode"), decode=!mode.equals("i2b");
        String engine=opts.getOrDefault("engine",conversion ? "upstream" : "native");
        boolean original=engine.equals("upstream");
        if (!original && !engine.equals("native")) throw new IOException("Choose --engine native or upstream");
        if (!original && (opts.containsKey("executable") || opts.containsKey("timeout-seconds")))
            throw new IOException("Use --engine upstream for external executable options");
        String version=original ? required(opts,"edition") : opts.getOrDefault("edition","0.14.0");
        if (!RELEASES.contains(version)) throw new IOException("Choose a listed study version");
        manifest.put("engine",engine);
        manifest.put("edition",version);
        int timeout=integer(opts,"timeout-seconds",86400,1,604800);
        var settings=new BambiBarcode.Settings(version,integer(opts,"max-no-calls",2,0,1000),
                integer(opts,"max-mismatches",1,0,1000),integer(opts,"min-mismatch-delta",1,0,1000),
                bool(opts,"convert-low-quality",false),integer(opts,"max-low-quality-to-convert",15,0,93));
        if (opts.containsKey("max-low-quality-to-convert") && !settings.convertLowQuality())
            throw new IOException("Enable --convert-low-quality true before specifying its threshold");
        Path sheet=decode?need(opts,"barcodes"):null;
        String sheetHash=decode?hash(sheet):null;
        BambiBarcode codes=decode?BambiBarcode.load(sheet,settings):null;
        if (decode) manifest.put("barcodes_sha256",sheetHash);
        BambiOriginal upstream=original
                ? new BambiOriginal(need(opts,"executable"),version,timeout,scratch,manifest) : null;
        Path input;
        if (conversion) {
            int lane=integer(opts,"lane",0,0,999);
            if (lane==0) throw new IOException("Specify one positive --lane number");
            Path intensities=Path.of(required(opts,"intensities")).toAbsolutePath().normalize();
            Path data=intensities.getParent();
            if (data==null || data.getParent()==null || !Files.isDirectory(intensities.resolve("BaseCalls"))
                    || !Files.isReadable(data.getParent().resolve("RunInfo.xml")))
                throw new Missing("Restore RUN/Data/Intensities, BaseCalls and RUN/RunInfo.xml for --intensities");
            input=upstream.convert(intensities,lane,bool(opts,"no-filter",false),manifest);
        } else input=need(opts,"input");
        if (!decode) {
            long count=BambiOriginal.inspect(input);
            upstream.unchanged();
            Files.move(input,folder.resolve("reads.bam"));
            return count;
        }
        Path cram=scratch.resolve("reads.cram");
        BambiReads.Stats stats;
        if (original) {
            stats=BambiReads.preflight(input,codes,warnings);
            upstream.decode(input,sheet,settings,cram);
            upstream.unchanged();
        } else stats=BambiReads.process(input,cram,codes,warnings);
        BambiReads.verify(cram,stats);
        if (!sheetHash.equals(hash(sheet)) || (!conversion
                && !hash(input).equals(((Map<?,?>)manifest.get("input_sha256")).get("input"))))
            throw new IOException("Input or barcode sheet changed. Use stable copies");
        manifest.put("templates",stats.templates());
        try (var writer=Files.newBufferedWriter(folder.resolve("assignments.tsv"))) {
            writer.write("barcode_name\ttemplates\n");
            for (var entry : codes.entries()) writer.write(entry.name()+"\t"+stats.assigned().get(entry.name())+"\n");
        }
        Files.move(cram,folder.resolve("reads.cram"));
        return stats.records();
    }
}
