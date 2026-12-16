/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.concurrent.TimeUnit;
import java.util.regex.Pattern;

final class LdlinkrOriginal {
    private LdlinkrOriginal() {}

    private static final String HELP = """
            ldlinkr proxy-original|hap-original --input variants.txt --runtime-version VERSION --out DIR
              [--pop CEU,YRI] [--genome-build grch37|grch38|grch38_high_coverage]
              [--rscript Rscript] [--r-library DIR] [--timeout-seconds 180]
              proxy-original also accepts --measure r2|d and, in 1.4.0, --window 0..1000000
            Supply exactly one variant for proxies or 1-30 for haplotypes, one rsID or coordinate per line.
            Versions: 1.1.2, 1.2.3, 1.3.0, 1.4.0. Version 1.1.2 uses GRCh37.
            Provide your personal NIH LDlink API token through the LDLINK_TOKEN environment variable.
            The original R package sends the query variants and populations to NIH LDlink.
            Successful runs write result.tsv. See WARNINGS.md on exit 3 (skipped) or 2 (failed).
            """;
    private static final Set<String> VERSIONS = Set.of("1.1.2", "1.2.3", "1.3.0", "1.4.0");
    static final Set<String> BUILDS = Set.of("grch37", "grch38", "grch38_high_coverage");
    static final Set<String> POPULATIONS = Set.of("YRI","LWK","GWD","MSL","ESN","ASW","ACB",
            "MXL","PUR","CLM","PEL","CHB","JPT","CHS","CDX","KHV","CEU","TSI","FIN","GBR","IBS",
            "GIH","PJL","BEB","STU","ITU","ALL","AFR","AMR","EAS","EUR","SAS");
    static final Pattern VARIANT = Pattern.compile("rs[0-9]+|chr(?:[1-9]|1[0-9]|2[0-2]|X|Y):[1-9][0-9]{0,8}");

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || Arrays.asList(args).contains("--help") || Arrays.asList(args).contains("-h")) {
            out.print(HELP);
            return 0;
        }
        try {
            boolean proxy = args[0].equals("proxy-original");
            if (!proxy && !args[0].equals("hap-original")) throw new IllegalArgumentException("Choose proxy-original or hap-original");
            var allowed = new HashSet<>(Set.of("input","out","runtime-version","pop","genome-build","rscript","r-library","timeout-seconds"));
            if (proxy) allowed.addAll(Set.of("measure","window"));
            Map<String,String> opts = FollowupSupport.options(Arrays.copyOfRange(args, 1, args.length), allowed);
            return VariantScoreAnalysis.execute("LDlinkR", args[0], opts, out, err,
                    (work, manifest, warnings) -> execute(proxy, opts, work, manifest));
        } catch (IllegalArgumentException invalid) {
            err.println("FAIL2. Invalid LDlinkR operation or options. See ldlinkr --help.");
            return 2;
        }
    }

    private static void execute(boolean proxy, Map<String,String> opts, Path work, Map<String,Object> manifest) throws Exception {
        String version = FollowupSupport.required(opts,"runtime-version");
        if (!VERSIONS.contains(version)) throw new IOException("Select a supported --runtime-version");
        String build = opts.getOrDefault("genome-build","grch37");
        if (!BUILDS.contains(build) || (version.equals("1.1.2") && !build.equals("grch37")))
            throw new IOException("Select a supported --genome-build. Version 1.1.2 accepts grch37 only");
        String measure = opts.getOrDefault("measure","r2");
        if (!Set.of("r2","d").contains(measure)) throw new IOException("Select --measure r2 or d");
        if (opts.containsKey("window") && !version.equals("1.4.0")) throw new IOException("Select version 1.4.0 for an explicit proxy window");
        int window = FollowupSupport.integer(opts,"window",500000,0,1000000);
        String[] populations = opts.getOrDefault("pop","CEU").split(",",-1);
        var seen = new HashSet<String>();
        for (String pop : populations) {
            if (!POPULATIONS.contains(pop) || !seen.add(pop)) throw new IOException("Use distinct 1000 Genomes population codes separated by commas");
        }
        Path input = Path.of(FollowupSupport.required(opts,"input")).toAbsolutePath().normalize();
        List<String> variants;
        try (var reader = Files.lines(input)) {
            variants = reader.limit(31).toList();
        }
        if (variants.isEmpty() || variants.size() > (proxy ? 1 : 30) || variants.stream().anyMatch(s -> !VARIANT.matcher(s).matches())
                || new HashSet<>(variants).size() != variants.size())
            throw new IOException("Supply distinct rsIDs or chromosome coordinates, one per line (one for proxies, up to 30 for haplotypes)");
        String rscript = FollowupSupport.executable(opts.getOrDefault("rscript","Rscript"));
        if (rscript == null) throw new VariantScoreAnalysis.Unavailable("Install R or select it with --rscript");
        String library = opts.containsKey("r-library") ? Path.of(opts.get("r-library")).toAbsolutePath().normalize().toString() : "";
        if (!library.isEmpty() && !Files.isDirectory(Path.of(library))) throw new VariantScoreAnalysis.Unavailable("Restore the selected --r-library");
        int timeout = FollowupSupport.integer(opts,"timeout-seconds",180,1,86400);
        manifest.put("requested_package_version",version);
        manifest.put("function",proxy ? "LDproxy" : "LDhap");
        manifest.put("genome_build",build);
        manifest.put("populations",List.of(populations));
        manifest.put("query_variants",variants.size());
        if (proxy) manifest.put("ld_measure",measure);
        if (proxy && version.equals("1.4.0")) manifest.put("window_bp",window);
        Path script = work.resolve("worker.R");
        try (var embedded = LdlinkrOriginal.class.getResourceAsStream("/org/jlinalg/ldlinkr/worker.R")) {
            if (embedded == null) throw new IOException("Restore a distribution containing the LDlinkR worker");
            Files.copy(embedded,script);
        }
        try {
            var command = new ArrayList<>(List.of(rscript,"--vanilla",script.toAbsolutePath().toString(),
                    proxy ? "proxy" : "hap",version,library,String.join(",",populations),build,measure,Integer.toString(window)));
            command.addAll(variants);
            var builder = new ProcessBuilder(command).directory(work.toFile())
                    .redirectOutput(ProcessBuilder.Redirect.DISCARD).redirectError(ProcessBuilder.Redirect.DISCARD);
            Process child;
            try {
                child = builder.start();
            } catch (IOException missing) {
                throw new VariantScoreAnalysis.Unavailable("Select an accessible R interpreter with --rscript");
            }
            int status;
            try {
                if (!child.waitFor(timeout,TimeUnit.SECONDS)) throw new IOException("LDlinkR timed out. Check service availability or increase --timeout-seconds");
                status = child.exitValue();
            } finally {
                if (child.isAlive()) { child.destroyForcibly(); child.waitFor(); }
            }
            switch (status) {
                case 0 -> {
                    if (!Files.isRegularFile(work.resolve("result.tsv")) || !Files.isRegularFile(work.resolve("runtime.tsv")))
                        throw new IOException("R returned without a complete LDlinkR result. Check the interpreter and selected package");
                    manifest.put("verified_package_version",version);
                }
                case 31 -> throw new VariantScoreAnalysis.Unavailable("Set your personal NIH LDlink token in LDLINK_TOKEN in the launching environment, then retry");
                case 32 -> throw new VariantScoreAnalysis.Unavailable("Install the exact requested LDlinkR version and its httr dependency, or select its --r-library");
                case 33 -> throw new VariantScoreAnalysis.Unavailable("NIH LDlink was unavailable or denied the request. Check service access, your token or rate limit and retry");
                default -> throw new IOException("LDlinkR returned an error or an unrecognized scientific table. Check variants, populations, build and NIH LDlink service status");
            }
        } finally {
            Files.deleteIfExists(script);
        }
    }
}
