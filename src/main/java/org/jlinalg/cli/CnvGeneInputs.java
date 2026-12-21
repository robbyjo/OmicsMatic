/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;
import org.jlinalg.genetics.CnvGeneCounts.Span;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** PLINK 1.07 segment input and P114 combined-sample admission. */
final class CnvGeneInputs {
    record Id(String fid, String iid) {}
    record Region(int chr, Span span, String label) {}
    record Call(int row, Id id, boolean affected, Span span, int type, String score, int sites) {}
    record Filters(String type, double kb, int sites) {
        Filters {
            if (!Set.of("all", "del", "dup").contains(type))
                throw new IllegalArgumentException("Use --cnv-type all, del or dup");
            if (!Double.isFinite(kb) || kb < 0 || sites < 0)
                throw new IllegalArgumentException("Require finite nonnegative --cnv-kb and --cnv-sites");
        }
        String exclusion(Span span, int copy, int markers) {
            if (type.equals("del") && copy > 1 || type.equals("dup") && copy < 3) return "TYPE";
            if (markers < sites) return "SITES";
            return (span.end() - span.start()) / 1000.0 < kb ? "SIZE" : null;
        }
    }

    private CnvGeneInputs() {}

    private static String[] fields(String line, int count, String file, int row) throws IOException {
        String[] f = line.strip().split("\\s+");
        if (f.length != count) throw new IOException("Expected " + count + " fields in " + file + " row " + row);
        return f;
    }

    private static int chromosome(String label) throws IOException {
        String c = label.toUpperCase(Locale.ROOT);
        if (c.startsWith("CHR")) c = c.substring(3);
        int chr = switch (c) {
            case "X" -> 23;
            case "Y" -> 24;
            case "XY" -> 25;
            case "MT", "M" -> 26;
            default -> Integer.parseInt(c);
        };
        if (chr < 1 || chr > 26) throw new IOException("Use human chromosomes 1-22, X, Y, XY or MT");
        return chr;
    }

    static List<Region> regions(Path path) throws IOException {
        var result = new ArrayList<Region>();
        var seen = new HashSet<String>();
        try (var reader = FollowupSupport.textReader(path)) {
            int row = 0;
            String line;
            while ((line = reader.readLine()) != null) {
                row++;
                if (line.isBlank()) continue;
                String[] f = fields(line, 4, "regions", row);
                if (!seen.add(f[3]) || f[3].contains(","))
                    throw new IOException("Supply unique region IDs without commas. Check row " + row);
                result.add(new Region(chromosome(f[0]), new Span(Integer.parseInt(f[1]), Integer.parseInt(f[2])), f[3]));
            }
        }
        if (result.isEmpty()) throw new IOException("Supply at least one gene region");
        return result;
    }

    static Map<Id, Integer> samples(Path path, List<String> warnings) throws IOException {
        var samples = new HashMap<Id, Integer>();
        var legacy = new HashSet<String>();
        int omitted = 0;
        try (var reader = FollowupSupport.textReader(path)) {
            String line;
            int row = 0;
            while ((line = reader.readLine()) != null) {
                row++;
                if (line.isBlank()) continue;
                String[] f = fields(line, 6, "FAM", row);
                if (!legacy.add(f[0] + "_" + f[1]))
                    throw new IOException("Duplicate or ambiguous PLINK FID/IID in FAM row " + row);
                if (!Set.of("0","1","2").contains(f[4]) || !Set.of("-9","0","1","2").contains(f[5]))
                    throw new IOException("Check FAM sex 0/1/2 and phenotype -9/0/1/2 at row " + row);
                int pheno = f[4].equals("0") ? 0 : Math.max(0, Integer.parseInt(f[5]));
                if (pheno == 0) omitted++;
                samples.put(new Id(f[0], f[1]), pheno);
            }
        }
        if (omitted == samples.size()) throw new VariantScoreAnalysis.Unavailable(
                "No eligible participants. Supply FAM sex 1/2 and case-control phenotype 2/1");
        if (omitted > 0) warnings.add("WARNING. Excluded " + omitted + " FAM samples. Review unknown sex and missing phenotype.");
        return samples;
    }

    static Map<Integer, List<Call>> calls(Path path, Map<Id, Integer> samples, Filters filters,
                                          Path dir, List<String> warnings) throws IOException {
        var admitted = new TreeMap<Integer, List<Call>>();
        var dropped = new TreeMap<String,Integer>();
        try (var reader = FollowupSupport.textReader(path);
             var excluded = output(dir, "excluded.tsv", "row", "reason")) {
            String line = reader.readLine();
            if (line == null || !line.strip().replaceAll("\\s+", " ").equals("FID IID CHR BP1 BP2 TYPE SCORE SITES"))
                throw new IOException("Expected CNV header FID IID CHR BP1 BP2 TYPE SCORE SITES");
            int row = 1;
            while ((line = reader.readLine()) != null) {
                row++;
                if (line.isBlank()) continue;
                String[] f = fields(line, 8, "CNV", row);
                Id id = new Id(f[0], f[1]);
                int chr = chromosome(f[2]);
                Span span = new Span(Integer.parseInt(f[3]), Integer.parseInt(f[4]));
                int type = Integer.parseInt(f[5]), sites = Integer.parseInt(f[7]);
                if (type < 0 || sites < 0 || !Double.isFinite(Double.parseDouble(f[6])))
                    throw new IOException("Check copy number, score and sites in CNV row " + row);
                Integer status = samples.get(id);
                String reason = status == null ? "UNMATCHED" : status == 0 ? "INELIGIBLE" : filters.exclusion(span, type, sites);
                if (reason != null) {
                    excluded.printRecord(row, reason);
                    dropped.merge(reason, 1, Integer::sum);
                } else {
                    admitted.computeIfAbsent(chr, k -> new ArrayList<>())
                            .add(new Call(row, id, status == 2, span, type, f[6], sites));
                }
            }
        }
        if (!dropped.isEmpty()) warnings.add("WARNING. Review excluded.tsv and check identifiers and filters. " + dropped);
        return admitted;
    }
}
