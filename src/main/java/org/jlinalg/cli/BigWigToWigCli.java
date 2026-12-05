/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.io.Writer;
import java.nio.charset.StandardCharsets;
import java.nio.file.AccessDeniedException;
import java.nio.file.FileAlreadyExistsException;
import java.nio.file.Files;
import java.nio.file.LinkOption;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Collections;
import java.util.Comparator;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;
import org.jlinalg.genetics.BigWigToWig;

/** Whole-file or region-selected UCSC WIG export. */
final class BigWigToWigCli {
    private BigWigToWigCli() {}
    private record Region(String chromosome, long start, long end, String name) {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        try {
            if (args.length == 1 && args[0].equals("--help")) {
                out.print("""
                    bigwig-to-wig --input LOCAL.bw --out NEW.wig
                        [--chrom CHR] [--start ZERO_BASED] [--end EXCLUSIVE]
                        | [--range "CHR START END" | --range CHR:START-END] ...
                        | [--bed REGIONS.bed] | [--positions REGIONS.txt]
                    Whole-file output follows chromosome tree order. Selected items retain their complete
                    coordinates, native section encoding and six-significant-digit UCSC values.
                    BED coordinates are zero-based, half-open. Colon ranges have a one-based, inclusive start.
                    Multiple regions sort by chromosome and start. Repeated or overlapping regions can repeat
                    values. A BED4 name suppresses section headers and appears before each value.
                    --skip-chrom-check permits absent chromosomes and bounds beyond chromosome length.
                    Supply a local, readable BigWig v4 and a new output file in an existing writable directory.
                    """);
                return 0;
            }
            Map<String, String> options = new HashMap<>();
            List<String> ranges = new ArrayList<>();
            var allowed = Set.of("--input", "--out", "--chrom", "--start", "--end", "--range", "--bed", "--positions");
            boolean skip = false;
            for (int i = 0; i < args.length; i++) {
                String key = args[i];
                if ("--skip-chrom-check".equals(key) && !skip) { skip = true; continue; }
                if (!allowed.contains(key) || ++i == args.length) throw new IOException("Unknown option or missing value: " + key);
                if ("--range".equals(key)) ranges.add(args[i]);
                else if (options.putIfAbsent(key, args[i]) != null) throw new IOException("Duplicate option: " + key);
            }
            if (!options.containsKey("--input") || !options.containsKey("--out")) throw new IOException("Supply --input and --out");
            Path input = Path.of(options.get("--input")), output = Path.of(options.get("--out")).toAbsolutePath();
            if (Files.exists(output, LinkOption.NOFOLLOW_LINKS)) throw new FileAlreadyExistsException(output.toString());
            try (var file = new BigWigToWig(input)) {
                var regions = regions(options, ranges, file.chromosomes());
                Path temp = Files.createTempFile(output.getParent(), ".bigwig-to-wig-", ".tmp");
                long emitted = 0;
                try {
                    try (Writer writer = Files.newBufferedWriter(temp, StandardCharsets.UTF_8)) {
                        for (Region region : regions) {
                            Long length = file.chromosomes().get(region.chromosome);
                            if (!skip && length == null) throw new IOException("Chromosome absent from BigWig: " + region.chromosome);
                            if (!skip && (region.start > length || region.end > length)) throw new IOException("Region exceeds chromosome size: " + region);
                            if (length != null) emitted += file.write(region.chromosome, region.start, region.end, region.name, writer);
                        }
                    }
                    Files.move(temp, output);
                } finally {
                    Files.deleteIfExists(temp);
                }
                out.println("Wrote " + emitted + " raw BigWig values to " + output);
            }
            return 0;
        } catch (AccessDeniedException denied) {
            err.println("SKIP3 BigWig conversion skipped. Supply readable inputs and a writable output directory. " + denied);
            return 3;
        } catch (IOException | IllegalArgumentException failure) {
            err.println("FAIL2 BigWig conversion failed. Check the local BigWig, coordinates and new output path. " + failure.getMessage());
            return 2;
        }
    }

    private static List<Region> regions(Map<String, String> options, List<String> ranges, Map<String, Long> dictionary) throws IOException {
        int selectors = (ranges.isEmpty() ? 0 : 1) + (options.containsKey("--bed") ? 1 : 0) + (options.containsKey("--positions") ? 1 : 0);
        if (selectors > 1 || selectors > 0 && (options.containsKey("--chrom") || options.containsKey("--start") || options.containsKey("--end")))
            throw new IOException("Use either chromosome bounds, repeated --range, --bed or --positions");
        List<Region> result = new ArrayList<>();
        if (selectors == 0) {
            long start = number(options.getOrDefault("--start", "0"));
            Long end = options.containsKey("--end") ? number(options.get("--end")) : null;
            var names = options.containsKey("--chrom") ? List.of(options.get("--chrom")) : dictionary.keySet();
            for (String name : names) {
                Long size = dictionary.get(name);
                long stop = end == null ? (size == null ? start : size) : end;
                result.add(checked(name, start, stop, null));
            }
            return result;
        }
        if (!ranges.isEmpty()) {
            for (String range : ranges) result.add(range.indexOf(':') >= 0 || range.indexOf('-') >= 0 ? position(range) : bed(range, false));
        } else {
            boolean positions = options.containsKey("--positions");
            Path input = Path.of(options.get(positions ? "--positions" : "--bed"));
            try (var lines = Files.newBufferedReader(input, StandardCharsets.UTF_8)) {
                for (String line; (line = lines.readLine()) != null; ) {
                    String stripped = line.strip();
                    if (!stripped.isEmpty() && !stripped.startsWith("#"))
                        result.add(positions ? position(stripped) : bed(stripped, true));
                }
            }
            // The upstream positions reader builds its list by prepending each row before sorting.
            if (positions) Collections.reverse(result);
        }
        result.sort(Comparator.comparing(Region::chromosome).thenComparingLong(Region::start));
        return result;
    }

    private static Region position(String line) throws IOException {
        int colon = line.indexOf(':'), dash = line.indexOf('-', colon + 1);
        if (colon < 1 || dash < colon + 2) throw new IOException("Expected CHR:START-END: " + line);
        long start = number(line.substring(colon + 1, dash));
        if (start == 0) throw new IOException("Position start must be at least 1: " + line);
        return checked(line.substring(0, colon), start - 1, number(line.substring(dash + 1)), null);
    }

    private static Region bed(String line, boolean allowName) throws IOException {
        String[] fields = line.strip().split("\\s+");
        if (fields.length < 3 || !allowName && fields.length != 3) throw new IOException("Expected BED coordinates: " + line);
        return checked(fields[0], number(fields[1]), number(fields[2]), fields.length > 3 ? fields[3] : null);
    }

    private static long number(String text) throws IOException {
        try {
            long value = Long.parseLong(text);
            if (value >= 0 && value <= 0xffff_ffffL) return value;
        } catch (NumberFormatException ignored) {
            // Report the expected domain along with the supplied value.
        }
        throw new IOException("Expected an unsigned 32-bit coordinate: " + text);
    }

    private static Region checked(String chromosome, long start, long end, String name) throws IOException {
        if (start > end) throw new IOException("Start exceeds end for " + chromosome + ": " + start + " > " + end);
        return new Region(chromosome, start, end, name);
    }
}
