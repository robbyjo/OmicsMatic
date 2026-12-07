/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.NoSuchFileException;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.LinkedHashMap;
import java.util.LinkedHashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;

final class MixerOriginalInputs {
    private MixerOriginalInputs() {}

    static final Set<String> OPTIONS = Set.of("out", "runtime-dir", "python", "mixer-py", "lib", "timeout-seconds",
            "bim-file", "ld-file", "chr2use", "trait1-file", "trait2-file", "trait1-params", "trait2-params", "load-params",
            "trait1-params-file", "trait2-params-file", "load-params-file", "extract", "exclude", "threads", "seed",
            "kmax", "randprune-n", "randprune-r2", "r2min", "z1max", "z2max", "cubature-rel-error", "cubature-max-evals",
            "fit-sequence", "diffevo-fast-repeats", "downsample-factor", "ci-alpha", "ci-samples", "ci-power-samples",
            "power-curve", "qq-plots");

    static List<String> arguments(String operation, Map<String,String> options, Map<String,Object> evidence) throws IOException {
        Map<String,String> o = new LinkedHashMap<>(options);
        for (String key : List.of("trait1-params", "trait2-params", "load-params")) {
            String alias = o.remove(key + "-file");
            if (alias != null && o.putIfAbsent(key, alias) != null) throw new IOException("Use only one spelling of --" + key);
        }
        boolean two = operation.endsWith("2"), fit = operation.startsWith("fit");
        if (!two) reject(o, "trait2-file", "z2max");
        if (!operation.equals("fit2")) reject(o, "trait1-params", "trait2-params");
        if (fit) reject(o, "load-params");
        if (two) reject(o, "ci-alpha", "ci-samples", "ci-power-samples", "power-curve");
        if (o.containsKey("fit-sequence")) validateSequence(operation, o.get("fit-sequence"));
        for (String key : List.of("bim-file","ld-file","trait1-file")) FollowupSupport.required(o, key);
        if (two) FollowupSupport.required(o, "trait2-file");
        if (!fit) FollowupSupport.required(o, "load-params");
        if (operation.equals("fit2")) {
            FollowupSupport.required(o, "trait1-params");
            FollowupSupport.required(o, "trait2-params");
        }
        var cmd = new ArrayList<String>();
        var hashes = new LinkedHashMap<String,String>();
        evidence.put("input_sha256", hashes);
        String chromosomes = o.getOrDefault("chr2use", "1-22");
        var ids = chromosomes(chromosomes);
        evidence.put("chromosomes", ids);
        add(cmd, "chr2use", chromosomes);
        for (String key : List.of("bim-file", "ld-file")) {
            String pattern = Path.of(o.get(key)).toAbsolutePath().normalize().toString();
            var expanded = new LinkedHashSet<String>();
            for (int chr : ids) expanded.add(pattern.replace("@", Integer.toString(chr)));
            for (String f : expanded) hashInput(Path.of(f), hashes);
            add(cmd, key, pattern);
        }
        for (String key : List.of("trait1-file", "trait2-file", "extract", "exclude", "trait1-params", "trait2-params", "load-params")) {
            if (!o.containsKey(key)) continue;
            Path file = hashInput(Path.of(o.get(key)), hashes);
            if (key.endsWith("params")) {
                String kind = key.equals("load-params") && two ? "bivariate" : "univariate";
                MixerOriginalResults.checkLoadable(file, kind);
            }
            add(cmd, key.endsWith("params") ? key + "-file" : key, file.toString());
        }
        for (String key : List.of("threads","kmax","seed","randprune-n","diffevo-fast-repeats",
                "downsample-factor","ci-samples","ci-power-samples","cubature-max-evals")) {
            if (o.containsKey(key)) add(cmd, key, Integer.toString(FollowupSupport.integer(o, key, 1,
                    Set.of("seed","randprune-n").contains(key) ? 0 : 1, Integer.MAX_VALUE)));
        }
        for (String key : List.of("randprune-r2","r2min","ci-alpha","z1max","z2max","cubature-rel-error")) {
            if (!o.containsKey(key)) continue;
            double value = FollowupSupport.number(o, key, 0);
            if (Set.of("randprune-r2","r2min").contains(key) ? value < 0 || value > 1 :
                    "ci-alpha".equals(key) ? value <= 0 || value >= 1 : value <= 0) {
                throw new IOException("Value outside the supported range for --" + key);
            }
            add(cmd, key, o.get(key));
        }
        if (o.containsKey("fit-sequence")) {
            cmd.add("--fit-sequence");
            cmd.addAll(List.of(o.get("fit-sequence").split(",")));
        }
        for (String key : List.of("power-curve", "qq-plots")) {
            if (!o.containsKey(key)) continue;
            boolean enabled = FollowupSupport.bool(o, key, false);
            if (enabled) cmd.add("--" + key);
            else if (!fit) throw new IOException("The original test command always computes --" + key);
        }
        return cmd;
    }

    private static void reject(Map<String,String> o, String... keys) throws IOException {
        for (String k : keys) if (o.containsKey(k)) throw new IOException("--" + k + " is unsupported for this operation");
    }

    static List<Integer> chromosomes(String text) throws IOException {
        var ids = new LinkedHashSet<Integer>();
        for (String raw : text.split(",", -1)) {
            String token = raw.strip();
            if (!token.matches("[0-9]+(-[0-9]+)?")) throw new IOException("Invalid --chr2use " + text);
            String[] pair = token.split("-");
            int first = Integer.parseInt(pair[0]), last = Integer.parseInt(pair[pair.length-1]);
            if (first < 1 || last < first) throw new IOException("Invalid chromosome range " + token);
            for (long chr = first; chr <= last; chr++)
                if (!ids.add((int)chr)) throw new IOException("Repeated chromosome " + chr);
        }
        return List.copyOf(ids);
    }

    private static void validateSequence(String op, String text) throws IOException {
        List<String> seq = List.of(text.split(",", -1));
        Set<String> allowed = switch(op) {
            case "fit1" -> Set.of("diffevo","diffevo-fast","neldermead","neldermead-fast");
            case "fit2" -> Set.of("diffevo-fast","neldermead-fast","brute1","brute1-fast","brent1","brent1-fast");
            default -> Set.of("load","inflation");
        };
        if (!allowed.containsAll(seq)) throw new IOException("Unsupported --fit-sequence for " + op + ": " + text);
        if (op.startsWith("test") && !seq.get(0).equals("load")) throw new IOException("The original test fit sequence must start with load");
        if (op.startsWith("fit") && !seq.get(0).startsWith("diffevo")) throw new IOException("Start a fresh model with the original differential-evolution fit");
    }

    static Path hashInput(Path path, Map<String,String> hashes) throws IOException {
        Path file = regular(path);
        if (!hashes.containsKey(file.toString())) hashes.put(file.toString(), FollowupSupport.hash(file));
        return file;
    }

    static Path regular(Path path) throws IOException {
        if (!Files.exists(path)) throw new NoSuchFileException(path.toString());
        if (!Files.isRegularFile(path) || Files.size(path) == 0) throw new IOException("Expected a nonempty regular file " + path);
        return path.toRealPath();
    }

    private static void add(List<String> cmd, String key, String value) {
        cmd.add("--" + key);
        cmd.add(value);
    }
}
