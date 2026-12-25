/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.jlinalg.genetics.PopcornLdScores;
import static org.jlinalg.cli.AllcoolsPosteriorCompute.map;
import static org.jlinalg.cli.NextflowFiles.*;
import static org.jlinalg.cli.AllcoolsPosteriorRequest.require;

/** Native score computation and fresh replay against user-retained PLINK inputs. */
final class PopcornNative {
    private PopcornNative() { }
    private static final Set<String> OUTPUTS = Set.of("REQUEST.json", "scores.tsv", "SENSITIVITY.tsv", "AUDIT.json", "WARNINGS.md", "COMPLETED.json");

    static Object example() {
        return map("schema_version", 1, "profile", "Popcorn-1.1-20a29e8c",
                "preparation", "Describe the panel populations, build, chromosome and QC here.",
                "references", List.of("/absolute/population1", "/absolute/population2"),
                "extract", null, "correlation", "genetic-impact", "maf", .05,
                "window_type", "KBP", "window_size", 1000, "store_snps", 10000,
                "use_bias", false, "h2weight", false, "from_bp", null, "to_bp", null);
    }

    static int run(String[] args, PrintStream out, PrintStream err) {
        try {
            require(args.length == 6, "Use --engine native --request JSON --out NEW or --engine native --verify RUN --scratch NEW");
            Path src = Path.of(args[3]).toAbsolutePath().normalize();
            Path dest = Path.of(args[5]).toAbsolutePath().normalize();
            boolean replay = args[2].equals("--verify") && args[4].equals("--scratch");
            require(replay || args[2].equals("--request") && args[4].equals("--out"), "Use popcorn-tools --help");
            if (replay) {
                directory(src);
                require(!dest.startsWith(src), "Use a separate replay directory");
                try (var stream = Files.list(src)) {
                    require(OUTPUTS.equals(new HashSet<>(stream.map(p -> p.getFileName().toString()).toList())),
                            "Extra or missing files in native capture");
                }
                for (String name : OUTPUTS) require(Files.isRegularFile(src.resolve(name), LinkOption.NOFOLLOW_LINKS),
                        "Missing or linked " + name);
            }
            Path request = replay ? src.resolve("REQUEST.json") : src;
            String warnings = compute(request, dest, replay ? src : null);
            err.print(warnings);
            out.println((replay ? "PASS_NATIVE_POPCORN_REPLAY " : "COMPLETE_NATIVE_POPCORN_SCORES ") + dest);
            return 0;
        } catch (PopcornRuntime.Unavailable e) {
            err.println("SKIP3 POPCORN SCORES SKIPPED. " + e.getMessage()
                    + " Supply both PLINK prefixes and all requested input files, then retry with a new output path.");
            return 3;
        } catch (IOException | RuntimeException | OutOfMemoryError e) {
            err.println("FAIL2 NO VERIFIED POPCORN SCORES. " + e.getMessage()
                    + " Check the request, reference QC and output path. Discard incomplete results and retry in a new directory.");
            return 2;
        }
    }

    private static void available(Path p) throws IOException {
        if (Files.notExists(p) || !Files.isReadable(p))
            throw new PopcornRuntime.Unavailable("Missing or unreadable input " + p + ".");
    }

    private static Map<String,Object> pins(List<Path> files) throws IOException {
        Map<String,Object> result = new LinkedHashMap<>();
        for (Path file : files) {
            available(file);
            var value = pin(file, Long.MAX_VALUE, () -> {});
            result.put(file.toString(), map("bytes", value.bytes(), "sha256", value.sha256()));
        }
        return result;
    }

    private static Integer endpoint(Object value) throws IOException {
        return value == null ? null : (int)integer(value, 0, Integer.MAX_VALUE);
    }

    private static String compute(Path request, Path dest, Path replay) throws IOException {
        available(request);
        byte[] raw = bytes(request, 1048576);
        var spec = object(SimpleJson.parse(utf8(raw)));
        keys(spec, "schema_version", "profile", "preparation", "references", "extract", "correlation", "maf",
                "window_type", "window_size", "store_snps", "use_bias", "h2weight", "from_bp", "to_bp");
        integer(spec.get("schema_version"), 1, 1);
        String profile = text(spec.get("profile"));
        var edition = PopcornRuntime.profile(profile);
        PopcornRequest.scalar(spec.get("preparation"));
        var refs = list(spec.get("references"));
        require(refs.size() == 2, "Supply two PLINK prefixes");
        Path a = PopcornRuntime.absolute(refs.get(0)), b = PopcornRuntime.absolute(refs.get(1));
        Path extract = spec.get("extract") == null ? null : PopcornRuntime.absolute(spec.get("extract"));
        boolean weighted = PopcornRequest.bool(spec.get("h2weight"));
        String mode = text(spec.get("correlation"));
        require(Set.of("genetic-impact", "genetic-effect").contains(mode), "Choose genetic-impact or genetic-effect");
        require(!weighted || mode.equals("genetic-impact"), "Use h2weight only with genetic-impact");
        var model = weighted ? PopcornLdScores.Model.H2_WEIGHTED_IMPACT
                : mode.equals("genetic-effect") ? PopcornLdScores.Model.EFFECT : PopcornLdScores.Model.IMPACT;
        var options = new PopcornLdScores.Options(model, PopcornLdScores.Window.valueOf(text(spec.get("window_type"))),
                (int)integer(spec.get("window_size"), 1, Integer.MAX_VALUE), PopcornRequest.real(spec.get("maf"), 0, .5),
                PopcornRequest.bool(spec.get("use_bias")), endpoint(spec.get("from_bp")), endpoint(spec.get("to_bp")),
                (int)integer(spec.get("store_snps"), 1, 10000000));
        require(Files.notExists(dest), "Choose a new output directory");
        directory(dest.getParent());
        List<Path> inputs = new ArrayList<>();
        for (Path prefix : List.of(a, b)) {
            for (String ext : List.of(".bed", ".bim", ".fam")) inputs.add(Path.of(prefix + ext));
            if (weighted) inputs.add(Path.of(prefix + ".h2weight"));
        }
        if (extract != null) inputs.add(extract);
        var original = pins(inputs);
        var result = PopcornLdScores.compute(a, b, extract, options);
        require(original.equals(pins(inputs)) && Arrays.equals(raw, bytes(request, 1048576)), "Input changed during scoring");
        String warnings = "WARNING POPCORN. Scores only. Confirm panel ancestry, chromosome, build and preparation before fitting. "
                + "Use matching " + mode + " summaries and score provenance. Frequencies count A2. "
                + "Keep the inputs and rerun --engine native --verify before downstream use.\n";
        if (options.fromBp() != null)
            warnings += "WARNING RANGE. The frequency pass excludes the final index at or below to_bp in each panel.\n";
        if (result.missingSites() > 0)
            warnings += "WARNING MISSING CALLS. Review the different within-panel and cross-panel normalization and first block diagonal.\n";
        if (!options.useBias() && result.zeroProducts() > 0)
            warnings += "WARNING ZERO LD. " + result.zeroProducts() + " pairs have an exact zero product. Java applies no sign correction there. "
                    + "BLAS rounding may give either sign in Popcorn. Review SENSITIVITY.tsv and compare with your target runtime before fitting.\n";
        Files.createDirectory(dest);
        Files.write(dest.resolve("REQUEST.json"), raw, StandardOpenOption.CREATE_NEW);
        Path scores = dest.resolve("scores.tsv");
        try (var writer = Files.newBufferedWriter(scores, StandardOpenOption.CREATE_NEW)) {
            for (var s : result.scores()) {
                writer.write(s.chromosome() + ".0\t" + s.bp() + ".0\t" + s.id() + "\t" + s.a1() + "\t" + s.a2()
                        + "\t" + s.af1() + "\t" + s.af2() + "\t" + s.score1() + "\t" + s.score2() + "\t" + s.scoreX() + "\n");
            }
        }
        try (var writer = Files.newBufferedWriter(dest.resolve("SENSITIVITY.tsv"), StandardOpenOption.CREATE_NEW)) {
            writer.write("id\tzero_pairs\tmax_abs_cross_change_from_zero_signs\n");
            for (var s : result.scores()) {
                writer.write(s.id() + "\t" + s.zeroPairs() + "\t" + s.signSensitivity() + "\n");
            }
        }
        Files.writeString(dest.resolve("WARNINGS.md"), warnings, StandardOpenOption.CREATE_NEW);
        writeJson(dest.resolve("AUDIT.json"), map("engine", "native", "profile", profile, "revision", edition.get("commit"),
                "correlation", mode, "samples", List.of(result.samples1(), result.samples2()),
                "variants", List.of(result.variants1(), result.variants2()), "shared", result.shared(),
                "eligible", result.eligible(), "reversed", result.reversed(), "retained", result.scores().size(),
                "first_block", result.firstBlock(), "missing_sites", result.missingSites(), "pairs", result.pairs(),
                "exact_zero_products", result.zeroProducts(), "inputs", original));
        Map<String,Object> hashes = new LinkedHashMap<>();
        for (String name : List.of("REQUEST.json", "AUDIT.json", "scores.tsv", "SENSITIVITY.tsv", "WARNINGS.md")) {
            Path saved = dest.resolve(name);
            hashes.put(name, pin(saved, Long.MAX_VALUE, () -> {}).sha256());
            if (replay != null) require(Files.mismatch(saved, replay.resolve(name)) == -1, "Replay differs for " + name);
        }
        String seal = NextflowJson.json(map("schema_version", 1, "sha256", hashes)) + "\n";
        if (replay != null) require(seal.equals(utf8(bytes(replay.resolve("COMPLETED.json"), 4096))), "Replay seal differs");
        Files.writeString(dest.resolve("COMPLETED.json"), seal, StandardOpenOption.CREATE_NEW);
        return warnings;
    }
}
