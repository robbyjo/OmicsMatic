/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.security.MessageDigest;
import java.security.NoSuchAlgorithmException;
import java.util.*;

final class VarDictCli {
    private VarDictCli() {}

    private static final String HELP = """
            vardict call --mode single|paired|amplicon --bam SAMPLE.bam --sample SAMPLE
              --reference GENOME.fa --bed TARGETS.bed --out NEW
              [--normal-bam MATCHED.bam --normal-sample MATCHED] [--min-af 0.01] [--threads 1]
              [--profile standard|p036] [--runtime DIR] [--rscript Rscript] [--perl perl] [--timeout-seconds 86400]
            Runs original VarDictJava 1.8.3, its R significance test, and its Perl VCF converter.
            Supply a coordinate-sorted BAM with .bai, uncompressed reference with .fai, and a plain
            tab-delimited zero-based half-open BED. Single and paired modes use four columns
            (chrom, start, end, target). Single-sample amplicon mode uses eight, including insert
            start/end in columns 7/8. Paired mode takes tumor first and matched normal second.
            The p036 single-sample profile reproduces the published pileup and filter arguments,
            including separate caller and converter thresholds. --min-af is for the standard profile.
            Set VARDICT_HOME or --runtime to the original release root containing bin/ and lib/.
            results/variants.vcf holds original calls and filter labels. Consult results/run.json and
            WARNINGS.md. Missing inputs/runtime return 3. Invalid inputs or an incomplete run return 2.
            vardict p036-site-qc --help    Downstream native site eligibility and cohort mask calculations.
            """;

    private static final Set<String> OPTIONS = Set.of("mode","bam","sample","reference","bed","out","normal-bam",
            "normal-sample","min-af","threads","profile","runtime","rscript","perl","timeout-seconds");

    record Settings(String mode, String profile, String sample, String normalSample, String frequency, int threads) {
        boolean paired() { return mode.equals("paired"); }
        boolean amplicon() { return mode.equals("amplicon"); }
        boolean study() { return profile.equals("p036"); }
        String callerAf() { return study() ? "0.000000000000001" : frequency; }
        String converterAf() { return study() ? "0.0000000000000001" : frequency; }

        static Settings parse(Map<String,String> options) {
            String mode = FollowupSupport.required(options, "mode");
            if (!Set.of("single","paired","amplicon").contains(mode)) throw new IllegalArgumentException("Choose --mode single, paired or amplicon.");
            String profile = options.getOrDefault("profile", "standard");
            if (!Set.of("standard","p036").contains(profile)) throw new IllegalArgumentException("Choose --profile standard or p036.");
            if (profile.equals("p036") && (!mode.equals("single") || options.containsKey("min-af"))) {
                throw new IllegalArgumentException("The p036 profile requires single mode and uses fixed, distinct caller and converter thresholds. Omit --min-af.");
            }
            boolean paired = mode.equals("paired");
            if (!paired && (options.containsKey("normal-bam") || options.containsKey("normal-sample"))) {
                throw new IllegalArgumentException("A matched normal is supported only in paired mode with a four-column BED.");
            }
            String sample = label(FollowupSupport.required(options, "sample"));
            String normal = paired ? label(FollowupSupport.required(options, "normal-sample")) : null;
            if (paired) FollowupSupport.required(options, "normal-bam");
            if (sample.equals(normal)) throw new IllegalArgumentException("Use distinct tumor and normal sample labels.");
            double af = FollowupSupport.number(options, "min-af", 0.01);
            if (af < 0 || af > 1) throw new IllegalArgumentException("--min-af must be between zero and one.");
            int threads = FollowupSupport.integer(options, "threads", 1, 1, Integer.MAX_VALUE);
            return new Settings(mode, profile, sample, normal, Double.toString(af), threads);
        }

        private static String label(String s) {
            if (s.chars().anyMatch(c -> Character.isWhitespace(c) || Character.isISOControl(c)
                    || c == '|' || c == '"' || c == '\'' || c == '#')) {
                throw new IllegalArgumentException("Sample labels must be single VCF identifiers without quotes, # or |.");
            }
            return s;
        }

        List<String> caller(Path bin, Path bam, Path normal, Path fasta, Path bed) {
            String bams = paired() ? bam + "|" + normal : bam.toString();
            List<String> args = new ArrayList<>(List.of(bin.resolve("VarDict").toString(), "-N", sample,
                    "-b", bams, "-G", fasta.toString(), "-f", callerAf(), "-z", "-c", "1", "-S", "2", "-E", "3", "-g", "4"));
            if (study()) args.addAll(List.of("-p","-P","0","-Q","10","-r","1","-m","9999"));
            if (amplicon()) args.addAll(List.of("-a","10:0.95"));
            args.addAll(List.of("-th", Integer.toString(threads), bed.toString()));
            return args;
        }

        List<String> statistics(String rscript, Path bin) {
            List<String> args = new ArrayList<>(List.of(rscript, bin.resolve(paired() ? "testsomatic.R" : "teststrandbias.R").toString()));
            // P036 passes a filename argument to the original script, which actually reads stdin.
            if (study()) args.add(sample + ".vardict.vcf.raw.gz");
            return args;
        }

        List<String> converter(String perl, Path bin) {
            List<String> args = new ArrayList<>(List.of(perl, bin.resolve(paired() ? "var2vcf_paired.pl" : "var2vcf_valid.pl").toString(),
                    "-N", paired() ? sample + "|" + normalSample : sample));
            if (!paired()) args.add("-E");
            args.addAll(List.of("-f", converterAf()));
            if (study()) args.addAll(List.of("-r","1","-m","10","-p","1","-Q","10","-d","1","-v","1","-P","0"));
            return args;
        }
    }

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length > 0 && args[0].equals("p036-site-qc")) {
            return VarDictSiteQc.run(Arrays.copyOfRange(args, 1, args.length), out, err);
        }
        if (args.length == 0 || Arrays.asList(args).contains("--help")) { out.print(HELP); return 0; }
        if (!args[0].equals("call")) { err.println("FAIL2. Choose vardict call or vardict p036-site-qc. See --help."); return 2; }
        try {
            var options = FollowupSupport.options(Arrays.copyOfRange(args, 1, args.length), OPTIONS);
            int[] status = {2};
            boolean[] interrupted = {false};
            FollowupSupport.externalTransaction(Map.of("out", FollowupSupport.required(options, "out")), "vardict-call", (destination, manifest) -> {
                manifest.put("options", options);
                List<String> warnings = new ArrayList<>();
                Path work = Files.createTempDirectory(destination, ".vardict-");
                try {
                    call(options, destination, work, manifest, warnings);
                    status[0] = 0;
                } catch (VarDictFiles.Missing failure) {
                    warnings.add("SKIP3. " + failure.getMessage());
                    status[0] = 3;
                } catch (InterruptedException failure) {
                    interrupted[0] = true;
                    warnings.add("FAIL2. VarDict was interrupted. Inspect stage logs and rerun in a new output directory.");
                } catch (IOException | RuntimeException failure) {
                    warnings.add("FAIL2. " + failure.getMessage() + " Inspect the inputs and stage logs, then rerun in a new output directory.");
                } finally {
                    PredictDbTraining.remove(work);
                }
                manifest.put("analysis_status", status[0] == 3 ? "skipped" : status[0] == 2 ? "failed"
                        : warnings.isEmpty() ? "completed" : "completed-with-warnings");
                if (!warnings.isEmpty()) { Files.write(destination.resolve("WARNINGS.md"), warnings); warnings.forEach(err::println); }
            });
            if (interrupted[0]) Thread.currentThread().interrupt();
            if (status[0] == 0) out.println("VarDict VCF: " + Path.of(options.get("out"), "results", "variants.vcf"));
            return status[0];
        } catch (Exception failure) {
            err.println("FAIL2. " + failure.getMessage() + " Check vardict call --help and choose a new writable output directory.");
            return 2;
        }
    }

    private static Path input(Map<String,String> options, String key) throws IOException {
        return VarDictFiles.readable(Path.of(FollowupSupport.required(options, key)), "--" + key);
    }

    private static void call(Map<String,String> options, Path dest, Path work, Map<String,Object> manifest,
                             List<String> warnings) throws IOException, InterruptedException {
        Settings settings = Settings.parse(options);
        int timeout = FollowupSupport.integer(options, "timeout-seconds", 86400, 1, Integer.MAX_VALUE);
        Path bed = input(options, "bed"), fasta = input(options, "reference");
        Path fai = VarDictFiles.readable(Path.of(fasta + ".fai"), "adjacent FASTA index");
        var first = VarDictFiles.Alignment.from(input(options, "bam"));
        var normal = settings.paired() ? VarDictFiles.Alignment.from(input(options, "normal-bam")) : null;
        if (normal != null && Files.isSameFile(first.bam(), normal.bam())) throw new IOException("The tumor and normal must be distinct BAM files.");
        Path home = Path.of(options.getOrDefault("runtime", System.getenv().getOrDefault("VARDICT_HOME",
                Path.of(System.getProperty("user.home"), ".local","opt","omicsmatic","vardict","1.8.3").toString()))).toAbsolutePath().normalize();
        Map<Path,VarDictFiles.Stamp> stamps = VarDictRelease.check(home);
        Path rscript = VarDictRelease.program(options.getOrDefault("rscript","Rscript"));
        Path perl = VarDictRelease.program(options.getOrDefault("perl","perl"));
        Map<String,String> programHashes = new LinkedHashMap<>();
        for (Path executable : List.of(VarDictRelease.launcherJava(), rscript, perl)) {
            stamps.put(executable, VarDictFiles.Stamp.of(executable));
            programHashes.put(executable.toString(), FollowupSupport.hash(executable));
        }
        manifest.put("program_sha256", programHashes);
        List<Path> inputs = new ArrayList<>(List.of(bed, fasta, fai, first.bam(), first.index()));
        if (normal != null) inputs.addAll(List.of(normal.bam(), normal.index()));
        Map<String,String> hashes = new LinkedHashMap<>();
        for (Path path : inputs) {
            stamps.put(path, VarDictFiles.Stamp.of(path));
            hashes.put(path.toString(), FollowupSupport.hash(path));
        }
        manifest.put("input_sha256", hashes);
        var reference = VarDictFiles.reference(fasta, fai);
        var targets = VarDictFiles.bed(bed, settings.amplicon(), reference);
        first.validate(reference, targets.contigs());
        if (normal != null) normal.validate(reference, targets.contigs());
        Path bin = home.resolve("bin");
        var caller = settings.caller(bin, first.bam(), normal == null ? null : normal.bam(), fasta, bed);
        var stats = settings.statistics(rscript.toString(), bin);
        var converter = settings.converter(perl.toString(), bin);
        manifest.put("argv", List.of(caller, stats, converter));
        Path raw = work.resolve("caller.tsv"), tested = work.resolve("fisher.tsv");
        Path results = Files.createDirectory(work.resolve("results")), vcf = results.resolve("variants.vcf");
        VarDictRelease.stage(caller, work, null, raw, dest.resolve("caller.stderr.log"), timeout, warnings);
        VarDictRelease.stage(stats, work, raw, tested, dest.resolve("fisher.stderr.log"), timeout, warnings);
        TableIdentity rawTable = inspectTable(raw);
        TableIdentity fisherTable = inspectTable(tested);
        if (rawTable.rows() != fisherTable.rows()) throw new IOException("Original R did not return one tested row for each caller row.");
        VarDictRelease.stage(converter, work, tested, vcf, dest.resolve("converter.stderr.log"), timeout, warnings);
        List<String> samples = normal == null ? List.of(settings.sample()) : List.of(settings.sample(), settings.normalSample());
        long calls = VarDictFiles.validateVcf(vcf, samples, reference);
        for (Path path : inputs) {
            if (!hashes.get(path.toString()).equals(FollowupSupport.hash(path))) {
                throw new IOException("Input bytes changed during analysis: " + path + ". Restore a stable input.");
            }
        }
        for (var entry : stamps.entrySet()) {
            if (!entry.getValue().equals(VarDictFiles.Stamp.of(entry.getKey()))) throw new IOException("Input or runtime changed: " + entry.getKey());
        }
        if (calls == 0) warnings.add("The original VCF has a valid header and zero records. Review coverage, reference, target intervals and filters before interpreting this result.");
        Map<String,Object> report = new LinkedHashMap<>();
        report.put("version", VarDictRelease.VERSION);
        report.put("mode", settings.mode());
        report.put("profile", settings.profile());
        report.put("samples", samples);
        report.put("target_intervals", targets.intervals());
        report.put("caller_min_af", settings.callerAf());
        report.put("vcf_min_af", settings.converterAf());
        report.put("caller_rows", rawTable.rows());
        report.put("caller_tsv_sha256", rawTable.sha256());
        report.put("fisher_rows", fisherTable.rows());
        report.put("fisher_tsv_sha256", fisherTable.sha256());
        report.put("vcf_records", calls);
        report.put("stderr_logs", List.of("caller.stderr.log","fisher.stderr.log","converter.stderr.log"));
        report.put("warnings", warnings);
        report.put("status", warnings.isEmpty() ? "completed" : "completed-with-warnings");
        report.put("outputs_sha256", Map.of("variants.vcf", FollowupSupport.hash(vcf)));
        Files.writeString(results.resolve("run.json"), RegenieRuntime.json(report) + "\n");
        Files.move(results, dest.resolve("results"));
    }

    record TableIdentity(long rows, String sha256) {}

    static TableIdentity inspectTable(Path file) throws IOException {
        MessageDigest digest;
        try { digest = MessageDigest.getInstance("SHA-256"); }
        catch (NoSuchAlgorithmException impossible) { throw new AssertionError(impossible); }
        long newlines = 0;
        int last = -1;
        byte[] buffer = new byte[65536];
        try (var in = Files.newInputStream(file)) {
            for (int size; (size = in.read(buffer)) != -1;) {
                digest.update(buffer, 0, size);
                for (int i = 0; i < size; i++) if (buffer[i] == '\n') newlines++;
                last = buffer[size - 1];
            }
        }
        return new TableIdentity(newlines + (last != -1 && last != '\n' ? 1 : 0),
                HexFormat.of().formatHex(digest.digest()));
    }
}
