/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.util.ArrayList;
import java.util.List;
import java.util.Map;
import java.util.Set;

/** Maps project options to the upstream flags that produce a single output stream. */
final class PmdtoolsArguments {
    static final Set<String> OPTIONS = Set.of("input", "out", "operation", "positions", "min-baseq", "min-mapq",
            "minimum-score", "maximum-score", "library", "context", "existing-score", "range", "edition", "python", "timeout-seconds");
    private static final Set<String> SHARED = Set.of("input", "out", "operation", "library", "min-baseq", "min-mapq",
            "existing-score", "edition", "python", "timeout-seconds");
    private PmdtoolsArguments() {}

    static List<String> flags(Map<String, String> options, String op) {
        Set<String> specific = switch (op) {
            case "terminal" -> Set.of("positions");
            case "score", "first" -> Set.of("context");
            case "filter" -> Set.of("minimum-score", "maximum-score", "context");
            case "deamination" -> Set.of("range", "context");
            default -> throw new IllegalArgumentException("Unknown original PMDtools operation " + op);
        };
        for (String key : options.keySet()) {
            if (!SHARED.contains(key) && !specific.contains(key))
                throw new IllegalArgumentException("--" + key + " does not apply to " + op);
        }
        var args = new ArrayList<String>();
        args.add("--stats");
        switch (options.getOrDefault("library", "double")) {
            case "double" -> { }
            case "single" -> args.add("--ss");
            default -> throw new IllegalArgumentException("Select --library single or double");
        }
        for (String key : List.of("min-baseq", "min-mapq")) {
            int max = key.equals("min-baseq") ? 93 : 255;
            int value = FollowupSupport.integer(options, key, 0, 0, max);
            args.add(key.equals("min-baseq") ? "--requirebaseq" : "--requiremapq");
            args.add(Integer.toString(value));
        }
        switch (options.getOrDefault("existing-score", "reject")) {
            case "reject" -> { }
            case "recompute" -> args.add("--writesamfield");
            default -> throw new IllegalArgumentException("Select --existing-score reject or recompute");
        }
        switch (options.getOrDefault("context", "all")) {
            case "all" -> { }
            case "cpg" -> args.add("--CpG");
            case "exclude-cpg" -> args.add("--noCpG");
            case "udg-half" -> args.add("--UDGhalf");
            default -> throw new IllegalArgumentException("Unknown --context");
        }
        switch (op) {
            case "terminal" -> {
                String positions = options.getOrDefault("positions", "0,1,2,-1,-2,-3");
                for (String field : positions.split(",", -1)) {
                    try { Integer.parseInt(field.strip()); }
                    catch (NumberFormatException ex) {
                        throw new IllegalArgumentException("--positions requires comma-separated signed integers");
                    }
                }
                args.addAll(List.of("--customterminus", positions, "--header"));
            }
            case "score" -> args.add("--printDS");
            case "filter" -> {
                double lo = FollowupSupport.finite(options.getOrDefault("minimum-score", "-20000"), "minimum-score");
                double hi = FollowupSupport.finite(options.getOrDefault("maximum-score", "1000000"), "maximum-score");
                if (lo > hi || (lo <= -10000 && hi >= 1000000))
                    throw new IllegalArgumentException("Supply ordered bounds with --minimum-score above -10000 or --maximum-score below 1000000 to activate the original filter");
                args.addAll(List.of("--header", "--threshold", Double.toString(lo), "--upperthreshold", Double.toString(hi)));
            }
            case "deamination" -> {
                int range = FollowupSupport.integer(options, "range", 30, 1, Integer.MAX_VALUE);
                args.addAll(List.of("--deamination", "--range", Integer.toString(range)));
            }
            case "first" -> args.add("--first");
            default -> throw new AssertionError(op);
        }
        return args;
    }
}
