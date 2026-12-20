/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;

import static org.jlinalg.cli.FollowupSupport.*;
import org.jlinalg.cli.RtgMergeQc.Stats;

/** RTG Tools 3.12.1 vcfmerge for a pair of human VCFs, with an independent indexed audit. */
public final class RtgMergeCli {
    private RtgMergeCli() {}

    private static final String HELP = """
            rtg-merge --rtg-jar RTG.jar --first FILE --second FILE --out NEW
              [--mode default|preserve|same-alt|separate] [--force-merge ID,ID]
              [--samples same|distinct]
            Use RTG Tools 3.12.1 from the official no-JRE ZIP. See install_rtg.py.
            Supply two sorted single-sample VCFs from one assembly, plain or gzip/BGZF.
            For P247 the sample must be the same in both. Order matters. A default merge
            can keep only the first genotype. Use separate to avoid collapsing records.
            Only force individual header IDs after comparing their meanings. P247 does
            not specify input order, merge flags or header overrides. No consensus step.
            Read WARNINGS.md, collisions.tsv and rtg.log before using merged.vcf.gz.
            SKIP3 missing prerequisite. FAIL2 invalid input or failed merge. NO_RESULT empty.
            """;
    private static final Set<String> OPTIONS = Set.of("first", "second", "rtg-jar", "out", "mode",
            "force-merge", "samples");
    private static final List<String> PRODUCTS = List.of("merged.vcf.gz", "merged.vcf.gz.tbi",
            "collisions.tsv", "summary.tsv");

    public static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || Arrays.asList(args).contains("--help")) { out.print(HELP); return 0; }
        try {
            var opts = options(args, OPTIONS);
            int[] exit = {0};
            var alerts = new ArrayList<String>();
            externalTransaction(opts, "rtg-merge", (dir, meta) -> {
                String status;
                try {
                    status = merge(opts, dir, meta, alerts) ? "completed" : "no_result";
                } catch (Missing missing) {
                    status = "skipped";
                    exit[0] = 3;
                    alerts.add("SKIP3. ANALYSIS SKIPPED. " + missing.getMessage()
                            + " If installation is prohibited, leave the merge skipped.");
                } catch (Exception problem) {
                    if (problem instanceof InterruptedException) Thread.currentThread().interrupt();
                    status = "failed";
                    exit[0] = 2;
                    alerts.add("FAIL2. ANALYSIS FAILED. " + problem.getMessage()
                            + " Check rtg.log, sample names, header compatibility, sort order and disk space."
                            + " Retry in a new output directory.");
                }
                if (exit[0] != 0) for (String f : PRODUCTS) Files.deleteIfExists(dir.resolve(f));
                meta.put("analysis_status", status);
                Files.writeString(dir.resolve("analysis-status.json"),
                        "{\"status\":\"" + status + "\",\"exit_code\":" + exit[0] + "}\n");
                Files.writeString(dir.resolve("WARNINGS.md"), "# RTG merge — " + status + "\n\n"
                        + String.join("\n\n", alerts) + "\n");
            });
            alerts.forEach(err::println);
            out.println("Read WARNINGS.md and analysis-status.json. Keep sample data and logs private.");
            return exit[0];
        } catch (Exception failure) {
            err.println("FAIL2. " + failure.getMessage() + " See rtg-merge --help. Use a new writable --out.");
            return 2;
        }
    }

    private static final class Missing extends IOException {
        private static final long serialVersionUID = 1L;
        Missing(String message) { super(message); }
    }

    private static void check(boolean ok, String reason) throws IOException {
        if (!ok) throw new IOException(reason);
    }

    private static Path input(Map<String, String> opts, String name) throws IOException {
        String s = opts.get(name);
        if (s == null || s.isBlank() || !Files.isRegularFile(Path.of(s)) || !Files.isReadable(Path.of(s)))
            throw new Missing(name.equals("rtg-jar")
                    ? "Supply --rtg-jar from RTG Tools 3.12.1. Use install_rtg.py where permitted."
                    : "Supply a readable --" + name + " VCF.");
        return Path.of(s).toRealPath();
    }

    static List<String> command(String mode, String forced) throws IOException {
        var args = new ArrayList<>(List.of("vcfmerge"));
        switch (mode) {
            case "default" -> { }
            case "preserve" -> args.add("--preserve-formats");
            case "same-alt" -> args.add("--no-merge-alts");
            case "separate" -> args.add("--no-merge-records");
            default -> throw new IOException("Choose --mode default, preserve, same-alt or separate.");
        }
        if (forced != null) {
            Set<String> ids = new HashSet<>();
            for (String id : forced.split(",", -1))
                check(id.matches("[A-Za-z_][A-Za-z0-9_.-]*") && ids.add(id),
                        "Use unique, comma-separated header IDs with --force-merge.");
            args.addAll(List.of("-f", forced));
        }
        args.addAll(List.of("-o", "merged.vcf.gz", "first.vcf.gz", "second.vcf.gz"));
        return args;
    }

    static List<String> samples(Stats first, Stats second, String policy) throws IOException {
        check(first.samples().size() == 1 && second.samples().size() == 1, "Supply one sample per VCF.");
        for (var item : first.contigs().entrySet()) {
            Long other = second.contigs().get(item.getKey());
            check(other == null || other.equals(item.getValue()), "Conflicting contig lengths. Verify the reference assembly.");
        }
        String a = first.samples().get(0), b = second.samples().get(0);
        return switch (policy) {
            case "same" -> {
                check(a.equals(b), "Sample names differ. For P247 use the same individual. "
                        + "Select --samples distinct only for an intentional two-person merge.");
                yield List.of(a);
            }
            case "distinct" -> {
                check(!a.equals(b), "Expected two different sample names. Check --samples.");
                yield List.of(a, b);
            }
            default -> throw new IOException("Choose --samples same or distinct.");
        };
    }

    private static String stats(String name, Stats s) {
        return name + "\t" + s.samples().size() + "\t" + s.records() + "\t" + s.phased() + "\t"
                + s.unphased() + "\t" + s.missing() + "\t" + s.haploid() + "\t" + s.symbolic() + "\t"
                + s.multiallelic() + "\t" + s.repeatedPositions() + "\n";
    }

    private static boolean merge(Map<String, String> opts, Path dir, Map<String, Object> meta, List<String> alerts)
            throws Exception {
        String mode = opts.getOrDefault("mode", "default"), forced = opts.get("force-merge");
        String policy = opts.getOrDefault("samples", "same");
        var args = command(mode, forced);
        Path source = input(opts, "rtg-jar"), first = input(opts, "first"), second = input(opts, "second");
        check(!Files.isSameFile(first, second), "The inputs refer to the same file. Supply separate call sets.");
        var paths = Map.of("rtg-jar", source, "first", first, "second", second);
        var hashes = new TreeMap<String, String>();
        for (var item : paths.entrySet()) hashes.put(item.getKey(), hash(item.getValue()));
        check("3.12.1".equals(RtgEvalCli.RELEASES.get(hashes.get("rtg-jar"))),
                "Use the original RTG.jar from the 3.12.1 no-JRE distribution.");
        meta.put("input_sha256", hashes);
        meta.put("rtg_version", "3.12.1");
        meta.put("rtg_arguments", String.join(" ", args));
        meta.put("sample_policy", policy);
        meta.put("mode", mode);

        Stats a = RtgMergeQc.inspect(first), b = RtgMergeQc.inspect(second);
        List<String> expected = samples(a, b, policy);
        alerts.add("CHECK INPUT ORDER. RTG uses first.vcf.gz before second.vcf.gz. Verify assembly, "
                + "contig names, sample identity and phase conventions. P247 does not report merge flags or order.");
        if (forced != null) alerts.add("HEADER OVERRIDE. Reviewed IDs required for -f " + forced
                + ". Confirm field types, cardinalities and meanings in both files. Inspect the retained definitions.");
        if (a.records() == 0 || b.records() == 0)
            alerts.add("EMPTY INPUT. At least one VCF has no records. Check the input regions.");
        if (a.unphased() + b.unphased() > 0 || a.missing() + b.missing() > 0)
            alerts.add("PHASING. Unphased or missing genotypes are present. No phasing or imputation was performed.");

        Path temp = Files.createTempDirectory(dir, "merge-");
        try {
            Path jar = Files.copy(source, temp.resolve("RTG.jar"));
            check(hash(jar).equals(hashes.get("rtg-jar")), "RTG.jar changed during staging.");
            String left = RtgEvalCli.prepareVcf(temp, jar, first, "first.vcf");
            String right = RtgEvalCli.prepareVcf(temp, jar, second, "second.vcf");
            check(left.equals(a.samples().get(0)) && right.equals(b.samples().get(0)), "Staged samples changed.");
            try {
                RtgEvalCli.execute(temp, jar, args.toArray(String[]::new));
            } catch (IllegalArgumentException failure) {
                throw new IOException(failure.getMessage() + " For header conflicts review each field and "
                        + "use --force-merge only for verified compatible IDs.", failure);
            }
            Path result = temp.resolve("merged.vcf.gz"), index = temp.resolve("merged.vcf.gz.tbi");
            check(Files.isRegularFile(result) && Files.isRegularFile(index) && Files.size(index) > 0,
                    "Incomplete VCF or tabix index.");
            Stats m = RtgMergeQc.inspect(result);
            check(m.samples().equals(expected), "Unexpected sample identity or order in merged VCF.");
            var sites = RtgMergeSites.check(temp.resolve("first.vcf.gz"), temp.resolve("second.vcf.gz"),
                    result, temp.resolve("collisions.tsv"));
            check(sites.first() == a.records() && sites.second() == b.records() && sites.merged() == m.records(),
                    "Tabix queries disagree with sequential VCF counts. Check index range and coordinate order.");
            check(!mode.equals("separate") || sites.collapsedRecords() == 0,
                    "RTG unexpectedly collapsed records in separate mode.");
            meta.put("distinct_positions", sites.sites());
            meta.put("shared_positions", sites.shared());
            meta.put("collapsed_positions", sites.collapsedSites());
            meta.put("collapsed_records", sites.collapsedRecords());
            if (sites.collapsedRecords() > 0) {
                alerts.add("MERGED RECORDS. " + sites.collapsedRecords() + " fewer records at "
                        + sites.collapsedSites() + " positions. RTG can drop allele-dependent annotations."
                        + (policy.equals("same") ? " RTG may keep only the FIRST sample call, even if missing." : "")
                        + " Inspect collisions.tsv and rtg.log. Use --mode separate to retain separate records.");
            }
            if (sites.shared() == 0 && a.records() > 0 && b.records() > 0)
                alerts.add("NO SHARED STARTS. Check assembly and contig naming. Disjoint inputs can be valid.");
            if (m.records() == 0) alerts.add("NO_RESULT. Header only. Check coverage and input filters.");
            alerts.add("Inspect collisions.tsv for repeated CHROM and POS, including repeats within one input. "
                    + "Variants spanning different start positions can also overlap. No consensus filtering was applied.");
            try (var lines = Files.lines(dir.resolve("rtg.log"))) {
                if (lines.anyMatch(s -> !s.isBlank() && !s.startsWith("Creating index for:")))
                    alerts.add("RTG MESSAGES. Read rtg.log before interpreting the merged genotypes.");
            }
            Files.writeString(temp.resolve("summary.tsv"), "source\tsamples\trecords\tphased_gt\tunphased_gt"
                    + "\tmissing_gt\thaploid_gt\tsymbolic\tmultiallelic\trepeated_positions\n"
                    + stats("first", a) + stats("second", b) + stats("merged", m));
            for (var item : paths.entrySet())
                check(hash(item.getValue()).equals(hashes.get(item.getKey())), "An input changed during the merge.");
            for (String f : PRODUCTS) Files.move(temp.resolve(f), dir.resolve(f));
            return m.records() > 0;
        } finally {
            try (var stream = Files.walk(temp)) {
                for (Path path : stream.sorted(Comparator.reverseOrder()).toList()) Files.deleteIfExists(path);
            }
        }
    }
}
