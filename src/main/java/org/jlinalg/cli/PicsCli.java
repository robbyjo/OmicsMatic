/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Path;
import java.util.*;

import org.apache.commons.csv.CSVRecord;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** R043. Single-signal PICS fine-mapping and optional comparison with external credible sets. */
final class PicsCli {
    private PicsCli() {}

    private static final String HELP = """
            pics finemap --signals FILE (--ld FILE | --dosages FILE) --out NEW
              [--rule farh|gentropy] [--coverage 0.95] [--compare FILE]
            TSV signals: signal, lead, neglog10p (positive -log10 of lead P).
            LD: signal, lead, variant, r2 (squared correlation, include the lead itself).
            Dosages: signal, variant, sample, dosage. Group rows by variant, lead first per signal.
            Use one cohort per signal and complete diploid dosages. Candidate sets must be aligned.
            farh requires r2 > 0.5, gentropy includes 0.5. Both use k=6.4 and one causal variant.
            Optional compare TSV: set, variant. Reports exact-ID overlaps only.
            Check WARNINGS.md and docs/pics.md. SKIP3. Restore missing inputs.
            FAIL2. Correct identifiers, LD or dosage problems and retry in a new directory.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || args[0].equals("help") || Arrays.asList(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        try {
            if (!args[0].equals("finemap")) throw new IllegalArgumentException("Use pics finemap");
            var options = FollowupSupport.options(Arrays.copyOfRange(args, 1, args.length),
                    Set.of("signals", "ld", "dosages", "rule", "coverage", "compare", "out"));
            return VariantScoreAnalysis.execute("pics", "finemap", options, out, err,
                    (dir, manifest, warnings) -> analyze(options, dir, manifest, warnings));
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See pics --help.");
            return 2;
        }
    }

    private static String id(CSVRecord row, String key) throws IOException {
        String s = field(row, key);
        if (!s.equals(s.strip()) || s.chars().anyMatch(Character::isISOControl))
            throw new IOException("Whitespace around or control characters in " + key + " at row " + row.getRecordNumber());
        return s;
    }

    private record Signal(String lead, double score, Map<String,Double> r2) {
        void add(String variant, double value) throws IOException {
            if (value < 0 || value > 1)
                throw new IOException("Use squared LD between 0 and 1 for " + variant);
            if (r2.putIfAbsent(variant, value) != null)
                throw new IOException("Duplicate or noncontiguous variant " + variant + " for lead " + lead);
        }
    }

    private static Map<String,Signal> readSignals(Path file) throws IOException {
        var result = new LinkedHashMap<String,Signal>();
        try (var rows = open(file, "signal", "lead", "neglog10p")) {
            for (var row : rows) {
                String signal = id(row, "signal");
                double score = number(field(row, "neglog10p"), "neglog10p");
                if (score <= 0) throw new IOException("Use positive -log10 of the lead P for " + signal);
                if (result.putIfAbsent(signal, new Signal(id(row, "lead"), score, new LinkedHashMap<>())) != null)
                    throw new IOException("Repeated signal " + signal);
            }
        }
        if (result.isEmpty()) throw new IOException("Provide at least one lead");
        return result;
    }

    private static Signal lookup(Map<String,Signal> signals, String key) throws IOException {
        var signal = signals.get(key);
        if (signal == null) throw new IOException("Undeclared signal " + key);
        return signal;
    }

    private static void readLd(Path file, Map<String,Signal> signals) throws IOException {
        try (var rows = open(file, "signal", "lead", "variant", "r2")) {
            for (var row : rows) {
                String key = id(row, "signal");
                var signal = lookup(signals, key);
                if (!id(row, "lead").equals(signal.lead()))
                    throw new IOException("LD lead mismatch for " + key);
                signal.add(id(row, "variant"), number(field(row, "r2"), "r2"));
            }
        }
    }

    private record Block(String signal, String variant, Map<String,Double> dosages) {
        void finish(Map<String,Signal> signals, Map<String,Map<String,Double>> leads) throws IOException {
            var target = lookup(signals, signal);
            if (variant.equals(target.lead())) leads.putIfAbsent(signal, dosages);
            var lead = leads.get(signal);
            if (lead == null) throw new IOException("Put the lead variant first in dosages for " + signal);
            target.add(variant, PicsModel.dosageR2(lead, dosages, signal + "/" + variant));
        }
    }

    private static Map<String,Integer> readDosages(Path file, Map<String,Signal> signals) throws IOException {
        var leads = new HashMap<String,Map<String,Double>>();
        try (var rows = open(file, "signal", "variant", "sample", "dosage")) {
            Block block = null;
            for (var row : rows) {
                String signal = id(row, "signal"), variant = id(row, "variant");
                if (block == null || !signal.equals(block.signal()) || !variant.equals(block.variant())) {
                    if (block != null) block.finish(signals, leads);
                    block = new Block(signal, variant, new LinkedHashMap<>());
                }
                double value = number(field(row, "dosage"), "dosage");
                if (value < 0 || value > 2)
                    throw new IOException("Supply diploid dosage between 0 and 2 at row " + row.getRecordNumber());
                if (block.dosages().putIfAbsent(id(row, "sample"), value) != null)
                    throw new IOException("Duplicate sample for " + signal + "/" + variant);
            }
            if (block != null) block.finish(signals, leads);
        }
        var sizes = new HashMap<String,Integer>();
        leads.forEach((key, values) -> sizes.put(key, values.size()));
        return sizes;
    }

    private static Map<String,Set<String>> readComparison(Path file) throws IOException {
        var sets = new LinkedHashMap<String,Set<String>>();
        try (var rows = open(file, "set", "variant")) {
            for (var row : rows) {
                String key = id(row, "set");
                if (!sets.computeIfAbsent(key, k -> new LinkedHashSet<>()).add(id(row, "variant")))
                    throw new IOException("Duplicate variant in external set " + key);
            }
        }
        if (sets.isEmpty()) throw new IOException("Provide at least one external set for comparison");
        return sets;
    }

    private static void analyze(Map<String,String> opts, Path dir, Map<String,Object> manifest,
                                List<String> warnings) throws IOException {
        boolean dosage = opts.containsKey("dosages");
        if (dosage == opts.containsKey("ld")) throw new IOException("Supply exactly one of --ld and --dosages");
        String rule = opts.getOrDefault("rule", "farh");
        if (!Set.of("farh", "gentropy").contains(rule)) throw new IOException("Use --rule farh or gentropy");
        double coverage = number(opts.getOrDefault("coverage", "0.95"), "coverage");
        if (coverage <= 0 || coverage >= 1) throw new IOException("Coverage must be strictly between 0 and 1");
        Pin info = input(opts, "signals"), panel = input(opts, dosage ? "dosages" : "ld");
        Pin comparison = opts.containsKey("compare") ? input(opts, "compare") : null;
        var signals = readSignals(info.path());
        Map<String,Integer> sizes = Map.of();
        if (dosage) sizes = readDosages(panel.path(), signals);
        else readLd(panel.path(), signals);
        var sets = comparison == null ? Map.<String,Set<String>>of() : readComparison(comparison.path());
        long missing = 0;
        try (var results = output(dir, "results.tsv", "signal", "lead", "variant", "r2", "likelihood",
                                     "posterior", "rank", "cumulative", "credible");
             var summary = output(dir, "signals.tsv", "signal", "lead", "neglog10p", "samples", "provided",
                                    "eligible", "credible_size", "credible_mass");
             var excluded = output(dir, "excluded.tsv", "signal", "variant", "r2");
             var overlap = comparison == null ? null : output(dir, "overlap.tsv", "signal", "set", "credible_size",
                                    "set_size", "set_variants_in_panel", "shared", "shared_posterior");
             var shared = comparison == null ? null : output(dir, "shared.tsv", "signal", "set", "variant", "posterior")) {
            for (var e : signals.entrySet()) {
                String key = e.getKey();
                Signal signal = e.getValue();
                boolean inclusive = rule.equals("gentropy");
                var fit = PicsModel.fit(signal.lead(), signal.score(), signal.r2(), inclusive, coverage);
                int rank = 0;
                for (var member : fit.members()) {
                    var tag = member.tag();
                    results.printRecord(key, signal.lead(), tag.id(), tag.r2(), tag.likelihood(),
                        member.posterior(), ++rank, member.cumulative(), member.credible());
                }
                for (var row : signal.r2().entrySet()) {
                    if (row.getValue() < 0.5 || (!inclusive && row.getValue() == 0.5))
                        excluded.printRecord(key, row.getKey(), row.getValue());
                }
                summary.printRecord(key, signal.lead(), signal.score(), dosage ? sizes.get(key) : "NA",
                    signal.r2().size(), rank, fit.credible().size(), fit.mass());
                if (rank == 1) warnings.add(key + " has only the lead above the LD cutoff. Check panel coverage.");
                if (fit.underflows() > 0) warnings.add(key + " has " + fit.underflows() +
                    " tail weights below numeric resolution. Treat zeros as numerical limits.");
                if (fit.splitTie()) warnings.add(key +
                    " has equal probabilities across the credible-set boundary. Inspect all tied variants in results.tsv.");
                for (var set : sets.entrySet()) {
                    int observed = 0, count = 0;
                    double mass = 0;
                    for (String id : set.getValue()) if (signal.r2().containsKey(id)) observed++;
                    for (var member : fit.members()) {
                        if (!member.credible() || !set.getValue().contains(member.tag().id())) continue;
                        shared.printRecord(key, set.getKey(), member.tag().id(), member.posterior());
                        count++;
                        mass += member.posterior();
                    }
                    overlap.printRecord(key, set.getKey(), fit.credible().size(), set.getValue().size(), observed,
                        count, mass);
                    missing += set.getValue().size() - observed;
                }
            }
        }
        if (missing > 0) warnings.add(missing + " external set entries across comparisons absent from the supplied panels. " +
                "Check reference build, coverage and variant IDs before interpreting overlap.tsv.");
        manifest.put("signals_sha256", info.sha256());
        manifest.put(dosage ? "dosages_sha256" : "ld_sha256", panel.sha256());
        manifest.put("signals", signals.size());
        manifest.put("ld_rule", rule);
        manifest.put("k", PicsModel.K);
        manifest.put("coverage", coverage);
        info.check();
        panel.check();
        if (comparison != null) {
            comparison.check();
            manifest.put("compare_sha256", comparison.sha256());
        }
    }
}
