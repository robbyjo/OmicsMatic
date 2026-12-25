/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.*;

/** Audit cross-study burden summaries by original gene key, with an optional R/SQL check. */
final class BurdenTableCli {
    private BurdenTableCli() {}

    private static final String HELP = """
            burden-table audit --input FILE --map FILE --out NEW [--threshold P]
                               [--rscript PATH [--timeout SECONDS]]
            Use unquoted TSV with STUDY Gene Z_score pval and a separate ordered human map
            with Symbol Approved.Symbol. Require at least two studies and unique study/gene keys.
            Hits use pval < P (default 0.001). Suggestions never change the join key.
            --rscript checks all pairs with tibble, gtools, dplyr, dbplyr, DBI and RSQLite.
            Missing prerequisites skip the requested analysis. See docs/literature/wilcox.md.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || Arrays.asList(args).contains("--help") || Arrays.asList(args).contains("-h")) {
            out.print(HELP);
            out.print(WilcoxCli.HELP);
            return 0;
        }
        try {
            if (args[0].equals("likelihood")) {
                var opts=FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),WilcoxCli.OPTIONS);
                return execute("burden-table","likelihood",opts,out,err,
                        (dir,manifest,warnings) -> WilcoxCli.run(opts,dir,manifest,warnings));
            }
            if (!args[0].equals("audit")) throw new IllegalArgumentException("Choose audit or likelihood");
            var opts = FollowupSupport.options(Arrays.copyOfRange(args, 1, args.length),
                    Set.of("input","map","out","threshold","rscript","timeout"));
            if (opts.containsKey("timeout") && !opts.containsKey("rscript"))
                throw new IllegalArgumentException("--timeout requires --rscript");
            return execute("burden-table", "audit", opts, out, err,
                    (dir, manifest, warnings) -> audit(opts, dir, manifest, warnings));
        } catch (IllegalArgumentException e) {
            err.println("FAIL2. " + e.getMessage() + ". See burden-table --help.");
            return 2;
        }
    }

    private record Score(double z, double p) {}
    private record Study(String name, Map<String,Score> scores) {}

    private static List<Study> read(Path file, Set<String> genes, List<String> warnings) throws IOException {
        var studies = new LinkedHashMap<String,Study>();
        int zeros = 0;
        String first = null;
        try (var in = Files.newBufferedReader(file)) {
            if (!"STUDY\tGene\tZ_score\tpval".equals(in.readLine()))
                throw new IOException("Expected STUDY, Gene, Z_score and pval in that order, separated by tabs");
            int line = 1;
            for (String text; (text = in.readLine()) != null; ) {
                line++;
                String[] r = text.split("\t", -1);
                if (r.length != 4 || Arrays.stream(r).anyMatch(s -> s.isBlank() || !s.equals(s.strip())
                        || s.contains("\"") || s.codePoints().anyMatch(Character::isISOControl)))
                    throw new IOException("Expected four unquoted, unpadded fields on line " + line);
                double z = number(r[2], "Z_score"), p = number(r[3], "pval");
                if (p < 0 || p > 1) throw new IOException("Expected 0 <= pval <= 1 on line " + line);
                var study = studies.computeIfAbsent(r[0], k -> new Study(k, new LinkedHashMap<>()));
                if (study.scores.putIfAbsent(r[1], new Score(z, p)) != null)
                    throw new IOException("Duplicate study/gene key " + r[0] + " " + r[1]);
                genes.add(r[1]);
                if (p == 0 && zeros++ == 0) first = r[0] + " " + r[1] + " (Z_score " + r[2] + ")";
            }
        }
        if (studies.size() < 2) throw new Unavailable("Supply results for at least two studies");
        if (zeros > 0) warnings.add("WARNING. Retained " + zeros + " zero p-values, starting with " + first
                + ". Check the source for numerical problems before interpreting these hits.");
        return List.copyOf(studies.values());
    }

    private static void symbols(Path dir, BurdenSymbols map, Set<String> genes, List<String> warnings) throws IOException {
        int invalid = 0, ambiguous = 0, unmapped = 0;
        try (var out = output(dir, "symbols.tsv", "Gene","Approved","Suggested.Symbol")) {
            for (String gene : genes) {
                var r = map.check(gene);
                if (!r.approved()) invalid++;
                if (r.suggested() == null) unmapped++;
                else if (r.suggested().contains(" /// ")) ambiguous++;
                out.printRecord(gene, r.approved() ? "TRUE" : "FALSE", Objects.toString(r.suggested(), "NA"));
            }
        }
        if (invalid > 0) warnings.add("WARNING. " + invalid + " gene labels lack exact approval. "
                + unmapped + " unmapped and " + ambiguous + " with multiple targets. Inspect symbols.tsv "
                + "and the map date. All study comparisons use original labels.");
    }

    // gtools::combinations(n, 2) on 1-based study positions in first-appearance order.
    private static void pairs(Path dir, List<Study> studies, double threshold, boolean verify) throws IOException {
        try (var out = output(dir, "pairs.tsv", "STUDY1","STUDY2","SHARED","HIT1","HIT2","BOTH","CONCORDANT");
             var expected = verify ? output(dir, "expected.tsv", "I","J","SHARED","HIT1","HIT2","BOTH","CONCORDANT") : null) {
            for (int i = 0; i < studies.size(); i++) {
                Study a = studies.get(i);
                for (int j = i + 1; j < studies.size(); j++) {
                    Study b = studies.get(j);
                    int shared = 0, hit1 = 0, hit2 = 0, both = 0, concordant = 0;
                    for (var entry : a.scores.entrySet()) {
                        Score x = entry.getValue(), y = b.scores.get(entry.getKey());
                        if (y == null) continue;
                        shared++;
                        if (x.p < threshold) hit1++;
                        if (y.p < threshold) hit2++;
                        if (x.p < threshold && y.p < threshold) {
                            both++;
                            if ((x.z > 0 && y.z > 0) || (x.z < 0 && y.z < 0)) concordant++;
                        }
                    }
                    out.printRecord(a.name, b.name, shared, hit1, hit2, both, concordant);
                    if (verify) expected.printRecord(i+1, j+1, shared, hit1, hit2, both, concordant);
                }
            }
        }
    }

    private static void checkR(Map<String,String> opts, Path dir, List<Study> studies, double threshold,
                               Map<String,Object> manifest) throws Exception {
        Pin runtime = input(opts, "rscript");
        int seconds = positive(opts.getOrDefault("timeout", "300"), "--timeout");
        Path script = dir.resolve("burden-table.R"), data = dir.resolve("audit-input.tsv");
        try (var resource = BurdenTableCli.class.getResourceAsStream("/org/jlinalg/cli/burden-table.R")) {
            if (resource == null) throw new Unavailable("Rebuild the CLI with the burden-table.R resource");
            Files.copy(resource, script);
        }
        try (var writer = Files.newBufferedWriter(data)) {
            writer.write("study\tgene\tz\tp\n");
            for (int i = 0; i < studies.size(); i++) {
                for (var row : studies.get(i).scores.entrySet()) {
                    Score v = row.getValue();
                    writer.write((i+1) + "\t" + row.getKey() + "\t" + v.z + "\t" + v.p + "\n");
                }
            }
        }
        manifest.put("rscript_sha256", runtime.sha256());
        manifest.put("adapter_sha256", FollowupSupport.hash(script));
        Path log = dir.resolve("audit.log");
        int code = process(List.of(runtime.path().toString(), "--vanilla", script.getFileName().toString(),
                Double.toString(threshold)), log, dir, seconds);
        runtime.check();
        if (code == 3) throw new Unavailable("R dependencies unavailable. " + diagnostic(log));
        if (code != 0) throw new IOException("R audit failed. Check package versions. " + diagnostic(log));
        for (String file : List.of("audit-counts.tsv", "audit.sql", "audit-versions.txt")) {
            if (!Files.isRegularFile(dir.resolve(file)) || Files.size(dir.resolve(file)) == 0)
                throw new IOException("R produced no " + file + ". Check the --rscript executable");
        }
        Path expected = dir.resolve("expected.tsv");
        try (var left = Files.newBufferedReader(expected);
             var right = Files.newBufferedReader(dir.resolve("audit-counts.tsv"))) {
            for (int line = 1; ; line++) {
                String a = left.readLine(), b = right.readLine();
                if (!Objects.equals(a, b))
                    throw new IOException("R and Java differ on pair table line " + line
                            + ". Check the threshold, numeric precision and package versions");
                if (a == null) break;
            }
        }
        Files.delete(expected);
        Files.delete(script);
        Files.delete(data);
        manifest.put("r_pair_check", "matched");
    }

    private static void audit(Map<String,String> opts, Path dir, Map<String,Object> manifest,
                              List<String> warnings) throws Exception {
        double threshold = number(opts.getOrDefault("threshold", "0.001"), "--threshold");
        if (threshold <= 0 || threshold > 1) throw new IOException("Use 0 < --threshold <= 1");
        Pin input = input(opts, "input"), map = input(opts, "map");
        var genes = new LinkedHashSet<String>();
        var studies = read(input.path(), genes, warnings);
        boolean verify = opts.containsKey("rscript");
        manifest.put("input_sha256", input.sha256());
        manifest.put("map_sha256", map.sha256());
        manifest.put("threshold_exclusive", threshold);
        manifest.put("studies", studies.stream().map(Study::name).toList());
        manifest.put("distinct_gene_keys", genes.size());
        manifest.put("r_pair_check", "not requested");
        symbols(dir, BurdenSymbols.read(map.path()), genes, warnings);
        pairs(dir, studies, threshold, verify);
        if (verify) checkR(opts, dir, studies, threshold, manifest);
        input.check();
        map.check();
    }
}
