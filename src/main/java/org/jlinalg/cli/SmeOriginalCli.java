/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayDeque;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.concurrent.TimeUnit;

/** Original P242 SME/smer package for PLINK and the author's sparse interaction-partner masks. */
final class SmeOriginalCli {
    private static final Map<String,String> SOURCES = Map.of(
        "0.0.1","b0efbd0e7091e304e73eea1787732281dc57d3bb4ea447fb840fb93ce87386e8",
        "0.0.3","446d07925ab4b095976ea147df8a3ea073e02147643f3dcdd2d2d23e0c89cc26");
    private static final String SETUP = "Restore the matching sources and run tools/literature/sme/runtime_install.R "
            + "as described in docs/literature/sme/ORIGINAL.md, then set --r-library DIR and --rscript PATH.";
    static final String HELP = """
            sme fit-original --bfile PREFIX --phenotypes FILE --out NEW
              [--trait NAME] [--sample-key fid-iid|fid] [--variants IDS.txt]
              [--mask FILE.h5 --gxg-group gxg --ld-group ld] [--random-vectors 10]
              [--blocks 100] [--threads 1] [--chunk-size N] [--seed N]
              [--version 0.0.1|0.0.3] [--r-library DIR] [--rscript PATH] [--timeout-seconds 86400]
            Uses the source's one-sided test on SNP-major PLINK BED/BIM/FAM and a quantitative trait.
            Phenotype header starts FID IID. Use --trait to choose one of multiple columns.
            A supplied mask contains integer partners in gxg/<zero-based BIM row> and/or ld/<row>.
            Use one focal BIM ID per line. Specify a nonnegative seed to reproduce source trace probes.
            Default sme 0.0.1 is the P242 release. Version 0.0.3 selects CRAN smer.
            Results are in results.tsv and components.tsv. See mask-counts.tsv, original.log and WARNINGS.md.
            """;

    private SmeOriginalCli() {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || args.length == 1 && Set.of("help","-h","--help").contains(args[0])) {
            out.print(HELP);
            return 0;
        }
        try {
            var opts = FollowupSupport.options(args,Set.of("bfile","phenotypes","trait","sample-key","variants","mask",
                    "gxg-group","ld-group","random-vectors","blocks","threads","chunk-size","seed","version",
                    "r-library","rscript","timeout-seconds","out"));
            return VariantScoreAnalysis.execute("sme","fit-original",opts,out,err,
                    (work,manifest,warnings) -> fit(opts,work,manifest,warnings));
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See sme fit-original --help.");
            return 2;
        }
    }

    private static void fit(Map<String,String> opts, Path work, Map<String,Object> manifest, List<String> warnings) throws Exception {
        String version = opts.getOrDefault("version","0.0.1");
        if (!SOURCES.containsKey(version)) throw new IOException("Choose original sme 0.0.1 or smer 0.0.3");
        Path prefix = Path.of(FollowupSupport.required(opts,"bfile")).toAbsolutePath().normalize();
        Path y = file(FollowupSupport.required(opts,"phenotypes"));
        Path mask = opts.containsKey("mask") ? file(opts.get("mask")) : null;
        Path focals = opts.containsKey("variants") ? file(opts.get("variants")) : null;
        String gxg = opts.getOrDefault("gxg-group","gxg"), ld = opts.getOrDefault("ld-group","ld");
        if (mask == null && (opts.containsKey("gxg-group") || opts.containsKey("ld-group")))
            throw new IOException("Supply --mask for named HDF5 groups");
        if (gxg.equals(ld)) throw new IOException("Supply distinct interaction and LD group names");
        String key = opts.getOrDefault("sample-key","fid-iid");
        int vectors = FollowupSupport.integer(opts,"random-vectors",10,1,Integer.MAX_VALUE);
        int blocks = FollowupSupport.integer(opts,"blocks",100,2,Integer.MAX_VALUE);
        int threads = FollowupSupport.integer(opts,"threads",1,1,Integer.MAX_VALUE);
        int seed = FollowupSupport.integer(opts,"seed",-1,-1,Integer.MAX_VALUE);
        String chunk = opts.containsKey("chunk-size") ? Integer.toString(FollowupSupport.integer(opts,"chunk-size",1,1,Integer.MAX_VALUE)) : "auto";
        int timeout = FollowupSupport.integer(opts,"timeout-seconds",86400,1,604800);
        var sources = new LinkedHashMap<String,Path>();
        for (String suffix : List.of("bed","bim","fam")) sources.put(suffix,file(prefix + "." + suffix));
        sources.put("phenotypes",y);
        if (mask != null) sources.put("mask",mask);
        if (focals != null) sources.put("variants",focals);
        var sourceHashes = new LinkedHashMap<String,String>();
        for (var source : sources.entrySet()) sourceHashes.put(source.getKey(),FollowupSupport.hash(source.getValue()));
        manifest.put("input_sha256",sourceHashes);
        manifest.put("original_release",version);
        manifest.put("reference_source_sha256",SOURCES.get(version));
        manifest.put("sample_key",key);
        manifest.put("rand_seed",seed);
        manifest.put("n_randvecs",vectors);
        manifest.put("n_blocks",blocks);
        manifest.put("n_threads",threads);
        manifest.put("chunk_size",chunk);
        manifest.put("gxg_h5_group",gxg);
        manifest.put("ld_h5_group",ld);
        Path stage = Files.createTempDirectory(work,".original-");
        try {
            var data = SmeOriginalInputs.write(prefix,y,opts.get("trait"),key,focals,stage,warnings);
            if (blocks > data.variants()) throw new IOException("--blocks exceeds the number of BIM rows; supply 2 through " + data.variants());
            manifest.put("samples",data.samples()); manifest.put("observed_phenotypes",data.samples()-data.missing());
            manifest.put("trait",data.trait()); manifest.put("background_variants",data.variants());
            manifest.put("focal_variants",data.focal().size());
            if (seed < 0) warnings.add("The source generates time-based trace vectors. Set --seed to a nonnegative integer for reproducible fits.");
            if (mask != null) {
                long ignored = 0;
                int empty = 0;
                try (var source = new SmePartnerMask(mask,data.variants(),gxg,ld);
                     var table = VariantScoreAnalysis.output(work,"mask-counts.tsv","index","usable_partners","source_divisor","ignored_out_of_range")) {
                    for (int index : data.focal()) {
                        var selection = source.select(index-1);
                        int usable = selection.partners().cardinality();
                        if (usable == 0) empty++;
                        ignored += selection.ignoredOutOfRange();
                        table.printRecord(index,usable,selection.divisor(),selection.ignoredOutOfRange());
                    }
                }
                if (ignored > 0) warnings.add("The original mask parser ignores " + ignored + " out-of-range partner entries. Check BIM order and mask indexing.");
                if (empty > 0) warnings.add("The supplied HDF5 mask leaves " + empty + " focal rows without interaction partners. Inspect estimates before interpretation.");
            }
            String supplied = opts.getOrDefault("r-library",System.getenv("SME_R_LIBRARY"));
            String library = supplied == null || supplied.isBlank() ? "" : Path.of(supplied).toAbsolutePath().normalize().toString();
            if (!library.isEmpty() && !Files.isDirectory(Path.of(library)))
                throw new VariantScoreAnalysis.Unavailable("Missing requested R library. " + SETUP);
            String r = opts.getOrDefault("rscript",System.getenv().getOrDefault("SME_RSCRIPT","Rscript"));
            if (r.contains("/") || r.contains("\\")) r = Path.of(r).toAbsolutePath().normalize().toString();
            Path script = stage.resolve("original.R");
            try (var bytes = SmeOriginalCli.class.getResourceAsStream("/org/jlinalg/cli/sme/original.R")) {
                if (bytes == null) throw new IOException("Packaged original SME R bridge missing. Restore the application JAR");
                Files.copy(bytes,script);
            }
            Path log = work.getParent().resolve("original.log");
            var launch = new ProcessBuilder(r,"--vanilla",script.toString(),library,version,stage.toString(),work.toString(),
                    mask == null ? "" : mask.toString(),Integer.toString(vectors),Integer.toString(blocks),Integer.toString(threads),
                    Integer.toString(seed),gxg,ld,chunk).directory(stage.toFile()).redirectErrorStream(true).redirectOutput(log.toFile());
            Process process;
            try { process = launch.start(); }
            catch (IOException ex) { throw new VariantScoreAnalysis.Unavailable("Rscript could not start. " + SETUP); }
            try {
                process.getOutputStream().close();
                if (!process.waitFor(timeout,TimeUnit.SECONDS)) throw new IOException("Original SME timed out. Increase --timeout-seconds or reduce chunk size");
            } finally {
                if (process.isAlive()) { OwnedProcesses.descendants(process).forEach(ProcessHandle::destroyForcibly); process.destroyForcibly(); }
            }
            if (process.exitValue()!=0) {
                var text = new ArrayDeque<String>();
                try (var lines = Files.lines(log)) {
                    lines.filter(l->!l.isBlank()).forEach(l->{if(text.size()==5)text.removeFirst();text.addLast(l.substring(0,Math.min(400,l.length())));});
                }
                String detail = String.join(" ",text);
                if (process.exitValue()==3) throw new VariantScoreAnalysis.Unavailable(detail + ". " + SETUP);
                throw new IOException("Original SME exited " + process.exitValue() + ". " + detail + ". Inspect original.log, HDF5 groups and input dimensions");
            }
            Path notes = work.resolve("source-warnings.txt");
            if (Files.isRegularFile(notes)) Files.readAllLines(notes).forEach(note->warnings.add("Original SME. "+note));
            for (var source : sources.entrySet()) if (!sourceHashes.get(source.getKey()).equals(FollowupSupport.hash(source.getValue())))
                throw new IOException("Input changed during analysis: "+source.getKey()+". Retry using an immutable source");
        } finally { FollowupSupport.removeTree(stage); }
    }

    private static Path file(String name) throws IOException {
        Path path = Path.of(name).toAbsolutePath().normalize();
        if (!Files.isRegularFile(path)) throw new IOException("Supply a readable input file: " + name);
        return path;
    }
}
