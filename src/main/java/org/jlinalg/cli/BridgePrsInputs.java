/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedReader;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.NoSuchFileException;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashMap;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;

/** Two ordered populations in the historical BridgePRS Bash workflow. */
final class BridgePrsInputs {
    private BridgePrsInputs() {}
    record Population(String name, Path summary, Path qc, Path genotype, Path ld, Path ids, Path test, Path validation) {}
    static final String HEADER = "population\tsumstats\tqc_snplist\tbfile\tld_bfile\tld_ids\ttest_data\tvalid_data";
    static String token(String value, String label) throws IOException {
        if (!value.matches("[A-Za-z0-9][A-Za-z0-9_.-]*")) throw new IOException("Invalid " + label + ": " + value);
        return value;
    }
    static Path regular(Path file) throws IOException {
        if (!Files.exists(file)) throw new NoSuchFileException(file.toString());
        if (!Files.isRegularFile(file)) throw new IOException("Expected a regular file: " + file);
        return file.toRealPath();
    }
    static List<Population> populations(Path file) throws IOException {
        Path source = regular(file);
        List<Population> result = new ArrayList<>();
        try (BufferedReader reader = Files.newBufferedReader(source)) {
            if (!HEADER.equals(reader.readLine())) throw new IOException("Expected tab-separated header: " + HEADER);
            String line;
            while ((line = reader.readLine()) != null) {
                String[] values = line.split("\t", -1);
                if (values.length != 8) throw new IOException("Expected eight population fields, including valid_data");
                Path[] p = new Path[7];
                for (int j = 1; j < values.length; j++) {
                    if (j == 7 && (values[j].isEmpty() || values[j].equals("NA"))) continue;
                    if (values[j].isBlank()) throw new IOException("Missing population input in " + line);
                    p[j - 1] = source.getParent().resolve(values[j]).normalize();
                }
                result.add(new Population(token(values[0], "population"), p[0],p[1],p[2],p[3],p[4],p[5],p[6]));
            }
        }
        if (result.size() != 2 || result.get(0).name().equals(result.get(1).name()))
            throw new IOException("Supply two distinct populations in discovery and target order");
        return result;
    }

    static boolean split(Map<String,String> options, String name) throws IOException {
        return switch (options.getOrDefault(name, "chromosome")) {
            case "chromosome" -> true;
            case "combined" -> false;
            default -> throw new IOException("--" + name + " must be chromosome or combined");
        };
    }
    static String suffix(Map<String,String> options) throws IOException {
        String suffix = options.getOrDefault("summary-suffix", ".glm.linear.gz");
        if (suffix.equals("combined")) return "0";
        if (!suffix.matches("[.][A-Za-z0-9._-]+")) throw new IOException("--summary-suffix must be a filename suffix or combined");
        return suffix;
    }

    static final class Stage {
        final Path dir;
        final Map<Path,String> hashes = new HashMap<>();
        final List<Map<String,Object>> inputs = new ArrayList<>();
        Stage(Path dir) throws IOException { this.dir = dir; Files.createDirectory(dir.resolve("inputs")); }

        String link(String alias, Path input) throws IOException {
            Path source = regular(input);
            if (!hashes.containsKey(source)) hashes.put(source, FollowupSupport.hash(source));
            Path dest = dir.resolve(alias);
            Files.createSymbolicLink(dest, source);
            Map<String,Object> row = new LinkedHashMap<>();
            row.put("path", source.toString()); row.put("alias", alias);
            row.put("bytes", Files.size(source)); row.put("sha256", hashes.get(source));
            inputs.add(row);
            return alias;
        }

        private String bfiles(String name, Path prefix, boolean suppliedSplit, boolean driverSplit) throws IOException {
            String alias = "inputs/" + name;
            int last = driverSplit ? 22 : 1;
            for (int chr = 1; chr <= last; chr++) {
                for (String ext : List.of(".bed", ".bim", ".fam")) {
                    String input = prefix + (suppliedSplit ? Integer.toString(chr) : "") + ext;
                    link(alias + (driverSplit ? Integer.toString(chr) : "") + ext, Path.of(input));
                }
            }
            return alias;
        }

        void append(List<String> command, Population pop, int index, String suffix, boolean splitLd, boolean splitGenotype)
                throws IOException {
            String base = "inputs/p" + index;
            String tag = "--pop" + index;
            String summary = base + "-summary";
            if (!suffix.equals("0")) {
                for (int chr = 1; chr <= 22; chr++) link(summary + chr + suffix, Path.of(pop.summary() + Integer.toString(chr) + suffix));
            } else {
                if (pop.summary().toString().endsWith(".gz")) summary += ".gz";
                link(summary, pop.summary());
            }
            command.addAll(List.of(tag, pop.name(), tag + "_sumstats", summary, tag + "_qc_snplist", link(base+"-qc", pop.qc()),
                    tag + "_bfile", bfiles("p"+index+"-geno", pop.genotype(), splitGenotype, splitGenotype || splitLd),
                    tag + "_ld_bfile", bfiles("p"+index+"-ld", pop.ld(), splitLd, splitLd),
                    tag + "_ld_ids", link(base+"-ids", pop.ids()), tag + "_test_data", link(base+"-test", pop.test())));
            if (pop.validation() != null) command.addAll(List.of(tag + "_valid_data", link(base+"-validation", pop.validation())));
        }
    }
}
