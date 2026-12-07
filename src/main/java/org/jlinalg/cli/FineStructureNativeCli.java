/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import com.google.gson.Gson;
import org.jlinalg.genetics.FineStructurePosterior;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.NoSuchFileException;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.function.IntToDoubleFunction;
import java.util.function.IntFunction;
import java.util.stream.IntStream;

final class FineStructureNativeCli {
    private FineStructureNativeCli() {}

    private static Long ordinal(Map<String,String> options, String key) throws IOException {
        if (!options.containsKey(key)) return null;
        try {
            long value = Long.parseLong(options.get(key));
            if (value > 0) return value;
        } catch (NumberFormatException invalid) {
            throw new IOException("Expected a positive saved record ordinal for --" + key, invalid);
        }
        throw new IOException("Expected a positive saved record ordinal for --" + key);
    }

    private static void matrix(Path output, String corner, List<String> names, IntFunction<IntToDoubleFunction> values)
            throws IOException {
        try (var writer = Files.newBufferedWriter(output)) {
            writer.write(corner);
            for (String name : names) {
                writer.write('\t');
                writer.write(name);
            }
            writer.newLine();
            for (int i = 0; i < names.size(); i++) {
                writer.write(names.get(i));
                var row = values.apply(i);
                for (int j = 0; j < names.size(); j++) {
                    writer.write('\t');
                    writer.write(Double.toString(row.applyAsDouble(j)));
                }
                writer.newLine();
            }
        }
    }

    private static FineStructurePosterior.SelectedPartition select(Path path, List<String> names, Long index)
            throws IOException {
        try (var input = FollowupSupport.textReader(path)) {
            return FineStructurePosterior.select(input, names, index);
        }
    }

    private static void calculate(String op, Map<String,String> options, Path stage, Map<String,Object> manifest)
            throws IOException {
        boolean coincidence = op.equals("coincidence");
        var inputs = new LinkedHashMap<String,Path>();
        inputs.put("counts", Path.of(FollowupSupport.required(options,"counts")));
        String stateKey = coincidence ? "mcmc" : "state";
        inputs.put(stateKey, Path.of(FollowupSupport.required(options,stateKey)));
        if (options.containsKey("order-state")) inputs.put("order-state", Path.of(options.get("order-state")));
        if (options.containsKey("order-record") && !inputs.containsKey("order-state")) {
            throw new IOException("--order-record requires --order-state");
        }
        var hashes = new LinkedHashMap<String,String>();
        for (var entry : inputs.entrySet()) hashes.put(entry.getKey(), FollowupSupport.hash(entry.getValue()));
        List<String> names;
        try (var input = FollowupSupport.textReader(inputs.get("counts"))) {
            names = FineStructurePosterior.readCountsLabels(input);
        }

        var summary = new LinkedHashMap<String,Object>();
        summary.put("individuals", names.size());
        if (coincidence) {
            FineStructurePosterior.Coincidence result;
            try (var input = FollowupSupport.textReader(inputs.get("mcmc"))) {
                result = FineStructurePosterior.coincidence(input, names);
            }
            int[] order = IntStream.range(0,names.size()).toArray();
            if (inputs.containsKey("order-state")) {
                var state = select(inputs.get("order-state"), names, ordinal(options,"order-record"));
                order = Arrays.stream(state.groups()).flatMapToInt(Arrays::stream).toArray();
                summary.put("ordering_record", state.ordinal());
            }
            int[] indices = order;
            var ordered = Arrays.stream(indices).mapToObj(names::get).toList();
            matrix(stage.resolve("results.tsv"), "coincidence", ordered, i -> j -> result.probability(indices[i],indices[j]));
            summary.put("saved_records", result.records());
        } else {
            var state = select(inputs.get("state"), names, ordinal(options,"record"));
            double[][] x;
            try (var input = FollowupSupport.textReader(inputs.get("counts"))) {
                x = FineStructurePosterior.relativeCopying(input, names, state);
            }
            var groups = IntStream.range(0, x.length).mapToObj(Integer::toString).toList();
            matrix(stage.resolve("results.tsv"), "relXmat", groups, i -> j -> x[i][j]);
            try (var out = Files.newBufferedWriter(stage.resolve("groups.tsv"))) {
                out.write("group\tindividual\n");
                for (int g = 0; g < x.length; g++) {
                    for (int member : state.groups()[g]) {
                        out.write(g + "\t" + names.get(member) + "\n");
                    }
                }
            }
            summary.put("groups", x.length);
            summary.put("selected_record", state.ordinal());
            summary.put("saved_records", state.records());
        }
        for (var entry : inputs.entrySet()) {
            if (!hashes.get(entry.getKey()).equals(FollowupSupport.hash(entry.getValue()))) {
                throw new IOException("Input changed during calculation: " + entry.getValue());
            }
        }
        manifest.put("input_sha256", hashes);
        manifest.put("native_summary", summary);
        Files.writeString(stage.resolve("summary.json"), new Gson().toJson(summary) + "\n");
    }

    static int run(String[] args, PrintStream out, PrintStream err) {
        String op = args[0];
        Set<String> allowed = switch (op) {
            case "coincidence" -> Set.of("counts","mcmc","order-state","order-record","out");
            case "copying-matrix" -> Set.of("counts","state","record","out");
            case "calibration-factor" -> Set.of("paintings","out");
            case "clade-counts" -> Set.of("counts","tree","focus","out");
            default -> throw new IllegalArgumentException("Unknown native operation " + op);
        };
        try {
            var options = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),allowed);
            int[] code = {0};
            FollowupSupport.transaction(options,"finestructure-" + op,(stage,manifest) -> {
                String warning = null;
                try {
                    if (op.equals("clade-counts")) FineStructureClades.calculate(options,stage,manifest);
                    else if (op.equals("calibration-factor")) FineStructureCalibration.calculate(options,stage,manifest);
                    else calculate(op, options, stage, manifest);
                } catch (NoSuchFileException missing) {
                    code[0] = 3;
                    warning = "SKIP3. Missing fineSTRUCTURE input " + missing.getMessage() +
                            ". Restore the named input file and rerun.";
                } catch (IllegalArgumentException | ArithmeticException | IOException invalid) {
                    code[0] = 2;
                    warning = "FAIL2. " + invalid.getMessage() +
                            ". Check the input tables, identifiers and supplied tree or saved partitions, then rerun in a new directory.";
                }
                String status = code[0] == 0 ? "completed" : code[0] == 3 ? "skipped" : "failed";
                if (warning != null) {
                    for (String name : List.of("results.tsv","groups.tsv","summary.json","clades.tsv","focus.tsv")) Files.deleteIfExists(stage.resolve(name));
                    Files.writeString(stage.resolve("WARNINGS.md"), "# fineSTRUCTURE analysis warnings\n\n" + warning + "\n");
                    err.println(warning);
                }
                manifest.put("analysis_status",status);
                Files.writeString(stage.resolve("analysis-status.json"),
                        new Gson().toJson(Map.of("status",status,"exit_code",code[0])) + "\n");
            });
            if (code[0] == 0) out.println("Wrote fineSTRUCTURE " + op + " results to " + options.get("out"));
            return code[0];
        } catch (Exception failure) {
            err.println("FAIL2. " + failure.getMessage() + ". See finestructure --help.");
            return 2;
        }
    }
}
