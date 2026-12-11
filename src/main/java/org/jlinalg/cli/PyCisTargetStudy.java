/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import com.google.gson.GsonBuilder;
import java.io.BufferedWriter;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.NoSuchFileException;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.regex.Pattern;

/** Translates topic and differential-accessibility memberships used by the P008 author notebooks. */
final class PyCisTargetStudy {
    static final String HELP = "pycistarget study --topics MEMBERS.tsv[.gz] [--dars DARs.tsv[.gz]] --out NEW"
            + "\n  Topic input columns: topic, feature. DAR input columns: group, feature. Both inputs use tab separation."
            + "\n  Use one tissue per run. Coordinates have the form chr1:100-200. Supply study-matched, genome-build-compatible inputs.";
    private static final Pattern INTERVAL = Pattern.compile("([^\\s:]+):([0-9]+)-([0-9]+)");
    private static final Pattern DAR_PUNCTUATION = Pattern.compile("[^A-Za-z0-9]+");
    private static final List<String> PRODUCTS = List.of("map-inputs.tsv", "sets.tsv");

    private PyCisTargetStudy() { }

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (Arrays.asList(args).contains("--help")) {
            out.println(HELP);
            return 0;
        }
        try {
            var options = FollowupSupport.options(Arrays.copyOfRange(args, 1, args.length), Set.of("topics", "dars", "out"));
            var topics = Path.of(FollowupSupport.required(options, "topics"));
            var destination = Path.of(FollowupSupport.required(options, "out"));
            int[] exit = {0};
            FollowupSupport.transaction(options, "pycistarget-study", (stage, manifest) -> {
                String warning = "";
                var hashes = new LinkedHashMap<String, String>();
                try (var regions = Files.newBufferedWriter(stage.resolve(PRODUCTS.get(0)));
                     var sets = Files.newBufferedWriter(stage.resolve(PRODUCTS.get(1)))) {
                    regions.write("collection\tset\tchrom\tstart\tend\n");
                    sets.write("collection\tsource_set\tset\tregions\n");
                    read(topics, "Topics", regions, sets, hashes);
                    if (options.containsKey("dars")) {
                        read(Path.of(options.get("dars")), "DARs", regions, sets, hashes);
                    } else {
                        warning = "Only topic memberships were supplied. To analyze differential-accessibility regions, provide --dars with matching group and feature columns.";
                    }
                } catch (NoSuchFileException missing) {
                    exit[0] = 3;
                    warning = "SKIP3. Missing input " + missing.getFile()
                            + ". Restore the topic or DAR membership table and rerun with a new output directory.";
                } catch (IOException | IllegalArgumentException invalid) {
                    exit[0] = 2;
                    warning = "FAIL2. " + invalid.getMessage()
                            + ". Check tab-delimited headers, genomic coordinates, and unique memberships and group names, then rerun.";
                }
                if (exit[0] != 0) {
                    for (String product : PRODUCTS) Files.deleteIfExists(stage.resolve(product));
                }
                String status = switch (exit[0]) {
                    case 2 -> "failed";
                    case 3 -> "skipped";
                    default -> warning.isEmpty() ? "completed" : "completed-with-warnings";
                };
                manifest.put("input_sha256", hashes);
                manifest.put("analysis_status", status);
                manifest.put("warnings", warning.isEmpty() ? List.of() : List.of(warning));
                Files.writeString(stage.resolve("WARNINGS.md"), warning.isEmpty() ? "" : warning + "\n");
                var json = new GsonBuilder().setPrettyPrinting().create();
                Files.writeString(stage.resolve("analysis-status.json"), json.toJson(Map.of("status", status, "exit_code", exit[0])) + "\n");
            });
            String warning = Files.readString(destination.resolve("WARNINGS.md"));
            if (!warning.isEmpty()) err.print(warning);
            if (exit[0] == 0) out.println("Wrote region sets for pycistarget map to " + destination.resolve("map-inputs.tsv"));
            return exit[0];
        } catch (Exception failure) {
            err.println("FAIL2. " + failure.getMessage() + "\n" + HELP);
            return 2;
        }
    }

    private static void read(Path path, String collection, BufferedWriter regions, BufferedWriter sets,
                             Map<String, String> hashes) throws IOException {
        boolean dars = collection.equals("DARs");
        var sourceFor = new LinkedHashMap<String, String>();
        var members = new LinkedHashMap<String, Set<String>>();
        try (var file = FollowupSupport.textReader(path)) {
            String first = file.readLine();
            if (first == null) throw new IOException("Empty " + collection + " input");
            List<String> header = Arrays.asList(first.split("\t", -1));
            int group = header.indexOf(dars ? "group" : "topic");
            int feature = header.indexOf("feature");
            if (group < 0 || feature < 0 || new HashSet<>(header).size() != header.size()) {
                throw new IOException("Expected distinct column names including " + (dars ? "group" : "topic") + " and feature in " + path);
            }
            int line = 1;
            String row;
            while ((row = file.readLine()) != null) {
                line++;
                String[] fields = row.split("\t", -1);
                if (fields.length != header.size() || fields[group].isBlank()) {
                    throw new IOException("Incomplete " + collection + " membership on line " + line);
                }
                String source = fields[group];
                String name = dars ? DAR_PUNCTUATION.matcher(source).replaceAll("_") : source;
                String previous = sourceFor.putIfAbsent(name, source);
                if (previous != null && !previous.equals(source)) {
                    throw new IOException("DAR groups " + previous + " and " + source + " both normalize to " + name);
                }
                var interval = INTERVAL.matcher(fields[feature]);
                if (!interval.matches()) throw new IOException("Invalid interval on line " + line + " in " + path);
                long begin = Long.parseLong(interval.group(2));
                long end = Long.parseLong(interval.group(3));
                if (begin >= end) throw new IOException("Interval must have positive length on line " + line);
                String chrom = interval.group(1);
                if (!members.computeIfAbsent(name, unused -> new HashSet<>()).add(chrom + ":" + begin + "-" + end)) {
                    throw new IOException("Duplicate region in " + collection + " set " + name + " on line " + line);
                }
                regions.write(collection + "\t" + name + "\t" + chrom + "\t" + begin + "\t" + end + "\n");
            }
        }
        if (members.isEmpty()) throw new IOException("No memberships in " + path);
        for (var group : members.entrySet()) {
            sets.write(collection + "\t" + sourceFor.get(group.getKey()) + "\t" + group.getKey() + "\t" + group.getValue().size() + "\n");
        }
        hashes.put(dars ? "dars" : "topics", FollowupSupport.hash(path));
    }
}
