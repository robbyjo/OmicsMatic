/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.concurrent.TimeUnit;
import java.util.regex.Pattern;

/** Executes an identified original pedigree simulator on the supplied DEF, map and founder data. */
final class PedSimOriginal {
    private PedSimOriginal() {}
    private static final Map<String,String> FLAGS = Map.of("poisson","--pois","fam","--fam","breakpoints","--bp",
            "retain-phase","--keep_phase","founder-ids","--founder_ids");
    private static final Map<String,String> INPUTS = Map.of("def","-d","map","-m","interference","--intf",
            "fixed-crossovers","--fixed_co","vcf","-i","sexes","--sexes");
    private static final Map<String,String> RATES = Map.of("error-rate","--err_rate","opposite-homozygote-rate",
            "--err_hom_rate","missing-rate","--miss_rate","pseudo-haploid-rate","--pseudo_hap");
    private static final String SETUP = "Build the selected release with tools/literature/ped-sim/install_original.py "
            + "and set --ped-sim PATH or PED_SIM_BIN. See docs/literature/ped-sim/ORIGINAL.md";
    private static final String HELP = """
            ped-sim simulate-original --def FILE --map FILE (--interference FILE | --poisson | --fixed-crossovers FILE) --out NEW
              --release 1.4|1.1.16 (default 1.4) --ped-sim PATH or PED_SIM_BIN
              --seed 0..4294967295 --fam --breakpoints --timeout-seconds N
              --vcf PHASED.vcf[.gz] --sexes FILE --retain-phase --founder-ids
              --error-rate P --opposite-homozygote-rate P --missing-rate P --pseudo-haploid-rate P
            Preserves simulation.seg, original log, and requested FAM, breakpoint and VCF outputs.
            """;

    static int run(String op, String[] args, PrintStream out, PrintStream err) {
        if (!op.equals("simulate-original")) { err.println("FAIL2. Unknown original ped-sim operation " + op); return 2; }
        if (args.length == 0 || (args.length == 1 && Set.of("help","--help","-h").contains(args[0]))) {
            out.print(HELP); return 0;
        }
        try {
            Set<String> keys = new HashSet<>(Set.of("out","release","ped-sim","seed","timeout-seconds"));
            keys.addAll(FLAGS.keySet()); keys.addAll(INPUTS.keySet()); keys.addAll(RATES.keySet());
            var parsed = new ArrayList<String>();
            for (String arg : args) {
                parsed.add(arg);
                if (arg.startsWith("--") && FLAGS.containsKey(arg.substring(2))) parsed.add("true");
            }
            var opts = FollowupSupport.options(parsed.toArray(String[]::new), keys);
            return VariantScoreAnalysis.execute("ped-sim", op, opts, out, err,
                    (dir, manifest, warnings) -> execute(opts, dir, manifest, warnings));
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". Run ped-sim simulate-original --help."); return 2;
        }
    }

    private static void execute(Map<String,String> opts, Path dir, Map<String,Object> manifest,
                                List<String> warnings) throws Exception {
        String release = opts.getOrDefault("release", "1.4");
        if (release.equals("1.0.6")) throw new VariantScoreAnalysis.Unavailable(
                "No authenticated upstream source for supplementary v1.0.6 has been identified. Explicitly select "
                + "1.4 for the article or 1.1.16 for the notebook comparison. " + SETUP);
        if (!Set.of("1.4","1.1.16").contains(release)) throw new IOException("Choose --release 1.4 or 1.1.16");
        String runtime = opts.getOrDefault("ped-sim", System.getenv("PED_SIM_BIN"));
        if (runtime == null || runtime.isBlank()) throw new VariantScoreAnalysis.Unavailable(SETUP);
        Path exe = Path.of(runtime).toAbsolutePath().normalize();
        if (!Files.isRegularFile(exe) || !Files.isExecutable(exe))
            throw new VariantScoreAnalysis.Unavailable("Missing executable for release " + release + ". " + SETUP);
        String executableHash = FollowupSupport.hash(exe);
        Path probe = dir.resolve("release.txt");
        launch(List.of(exe.toString()), dir, probe, 30);
        String usage = Files.readString(probe, StandardCharsets.ISO_8859_1);
        if (!Pattern.compile("(?im)^Pedigree simulator!\\s+v" + Pattern.quote(release) + "\\s+\\(").matcher(usage).find())
            throw new VariantScoreAnalysis.Unavailable("Binary did not identify itself as ped-sim v" + release + ". " + SETUP);
        Files.delete(probe);
        if (List.of("poisson","interference","fixed-crossovers").stream().filter(opts::containsKey).count() != 1)
            throw new IOException("Choose exactly one crossover model using --poisson, --interference or --fixed-crossovers");
        if (!opts.containsKey("vcf") && (RATES.keySet().stream().anyMatch(opts::containsKey)
                || List.of("sexes","retain-phase","founder-ids").stream().anyMatch(opts::containsKey)))
            throw new IOException("Provide a phased --vcf for genotype-specific options");
        FollowupSupport.required(opts,"def"); FollowupSupport.required(opts,"map");
        int timeout = FollowupSupport.integer(opts,"timeout-seconds",3600,1,604800);
        var cmd = new ArrayList<>(List.of(exe.toString(), "-o", "simulation"));
        var sources = new LinkedHashMap<String,Path>();
        var digests = new LinkedHashMap<String,String>();
        for (var input : INPUTS.entrySet()) {
            if (!opts.containsKey(input.getKey())) continue;
            checkOption(usage, input.getValue(), release);
            Path p = Path.of(opts.get(input.getKey())).toAbsolutePath().normalize();
            if (!Files.isRegularFile(p)) throw new VariantScoreAnalysis.Unavailable("Restore --" + input.getKey() + " file " + p);
            sources.put(input.getKey(), p); digests.put(input.getKey(), FollowupSupport.hash(p));
            cmd.addAll(List.of(input.getValue(),p.toString()));
        }
        for (var flag : FLAGS.entrySet()) if (opts.containsKey(flag.getKey())) {
            checkOption(usage, flag.getValue(), release);
            cmd.add(flag.getValue());
        }
        for (var rate : RATES.entrySet()) if (opts.containsKey(rate.getKey())) {
            checkOption(usage, rate.getValue(), release);
            double value = FollowupSupport.number(opts, rate.getKey(), 0);
            if (!(value >= 0 && value <= 1)) throw new IOException("--" + rate.getKey() + " must be in [0,1]");
            cmd.addAll(List.of(rate.getValue(), Double.toString(value)));
        }
        if (opts.containsKey("seed")) {
            long seed = Long.parseLong(opts.get("seed"));
            if (seed < 0 || seed > 4294967295L) throw new IOException("--seed must be an unsigned 32-bit integer");
            cmd.addAll(List.of("--seed", Long.toString(seed)));
        }
        Path screen = dir.resolve("screen.log");
        int status = launch(cmd, dir, screen, timeout);
        if (status != 0) throw new IOException("ped-sim exited " + status + ". " + tail(screen));
        Path segments = dir.resolve("simulation.seg");
        if (!Files.isRegularFile(segments)) throw new IOException("No original simulation.seg. " + tail(screen));
        var types = new TreeMap<String,Long>();
        try (var lines = Files.newBufferedReader(segments)) {
            String line;
            while ((line = lines.readLine()) != null) {
                String[] fields = line.split("\\s+");
                if (fields.length != 9 || !Set.of("IBD1","IBD2","HBD").contains(fields[5]))
                    throw new IOException("Unexpected original segment table format");
                types.merge(fields[5],1L,Long::sum);
            }
        }
        if (types.isEmpty()) warnings.add("The selected relatives shared no reported segments. Check pedigree relationships and requested printed individuals.");
        if (opts.containsKey("vcf")) {
            String suffix = sources.get("vcf").getFileName().toString().endsWith(".gz") ? ".vcf.gz" : ".vcf";
            Path vcf = dir.resolve("simulation" + suffix);
            if (!Files.isRegularFile(vcf) || Files.size(vcf)==0) throw new IOException("Missing requested simulated VCF. " + tail(screen));
            long markers = 0;
            int samples = -1;
            try (var reader = FollowupSupport.textReader(vcf)) {
                for (String line; (line = reader.readLine()) != null;) {
                    if (line.startsWith("#CHROM\t")) samples = line.split("\t",-1).length-9;
                    else if (!line.startsWith("#") && !line.isBlank()) markers++;
                }
            }
            if (samples < 1) throw new IOException("Original VCF lacks a typed sample header");
            manifest.put("simulated_vcf_samples", samples); manifest.put("simulated_vcf_variants", markers);
            if (markers == 0) warnings.add("The simulated VCF contains no variants. Check the founder VCF's assembly, chromosome names and map coverage.");
        }
        for (var output : Map.of("fam","-everyone.fam","breakpoints",".bp","founder-ids",".ids").entrySet())
            if (opts.containsKey(output.getKey()) && !Files.isRegularFile(dir.resolve("simulation"+output.getValue())))
                throw new IOException("Missing requested --" + output.getKey() + " output. " + tail(screen));
        try (var logs = Files.lines(screen, StandardCharsets.ISO_8859_1)) {
            logs.filter(line -> line.stripLeading().toUpperCase(Locale.ROOT).startsWith("WARNING"))
                .distinct().limit(12).forEach(line -> warnings.add("ped-sim: " + line.strip()));
        }
        try (var lines = Files.lines(screen, StandardCharsets.ISO_8859_1)) {
            var seed = lines.map(String::strip).filter(line -> line.startsWith("Random seed:")).findFirst();
            if (seed.isPresent()) manifest.put("actual_seed", Long.parseLong(seed.get().substring("Random seed:".length()).strip()));
        }
        for (var source : sources.entrySet())
            if (!digests.get(source.getKey()).equals(FollowupSupport.hash(source.getValue())))
                throw new IOException("--" + source.getKey() + " changed during simulation");
        if (!executableHash.equals(FollowupSupport.hash(exe))) throw new IOException("ped-sim binary changed during simulation");
        manifest.put("original_release", release); manifest.put("original_executable_sha256",executableHash);
        manifest.put("original_input_sha256",digests); manifest.put("ibd_segment_counts",types);
    }

    private static void checkOption(String usage, String flag, String release) throws IOException {
        if (!Pattern.compile("(?m)^\\s*" + Pattern.quote(flag) + "(?=\\s|$)").matcher(usage).find())
            throw new IOException("ped-sim v" + release + " does not advertise " + flag
                    + ". Omit that option or select a compatible release");
    }

    private static int launch(List<String> command, Path cwd, Path log, int timeout) throws Exception {
        Process process;
        try {
            process = new ProcessBuilder(command).directory(cwd.toFile()).redirectErrorStream(true)
                    .redirectOutput(log.toFile()).start();
        } catch (IOException ex) {
            throw new VariantScoreAnalysis.Unavailable("Could not start the ped-sim binary. " + SETUP);
        }
        try {
            process.getOutputStream().close();
            if (!process.waitFor(timeout,TimeUnit.SECONDS)) throw new IOException("ped-sim exceeded its run timeout");
            return process.exitValue();
        } finally {
            if (process.isAlive()) {
                OwnedProcesses.descendants(process).forEach(ProcessHandle::destroyForcibly);
                process.destroyForcibly();
            }
        }
    }

    private static String tail(Path path) throws IOException {
        try (var log = new RandomAccessFile(path.toFile(),"r")) {
            log.seek(Math.max(0,log.length()-1800));
            byte[] bytes = new byte[(int)(log.length()-log.getFilePointer())]; log.readFully(bytes);
            return new String(bytes,StandardCharsets.ISO_8859_1).strip();
        }
    }
}
