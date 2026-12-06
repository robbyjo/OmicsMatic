/* Copyright (C) 2026 JLinAlg contributors. SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.math.BigDecimal;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashMap;
import java.util.HashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.regex.Matcher;
import java.util.regex.Pattern;

import org.jlinalg.cli.GisticResults.Input;
import org.jlinalg.cli.GisticResults.Output;

import static org.jlinalg.cli.GisticResults.*;

/** Relates the coordinate-ordered lesion rows to independently ordered gene columns by wide peak. */
final class GisticPeaks {
    private static final Pattern COORDINATES = Pattern.compile(
            "([^\\s:]+):([0-9]+)-([0-9]+)(?:\\s*\\(\\s*(?:probes?|markers?)\\s+([0-9]+)\\s*[:-]\\s*([0-9]+)\\s*\\))?",
            Pattern.CASE_INSENSITIVE);
    private static final Pattern NAME = Pattern.compile(
            "(?:(Broad)\\s+)?(Amp(?:lification)?|Del(?:etion)?)\\s+Peak\\s+(\\d+)(?:\\s*-\\s*(.+))?",
            Pattern.CASE_INSENSITIVE);
    private static final List<String> LESION_HEADER = List.of("unique name", "descriptor", "wide peak limits",
            "peak limits", "region limits", "q values", "residual q values", "broad or focal", "amplitude threshold");

    private record Bounds(String chr, String start, String end, String markerStart, String markerEnd) {
        WideKey key(String direction) {
            return new WideKey(direction, chr, Long.parseLong(start), Long.parseLong(end));
        }
    }
    private record WideKey(String direction, String chromosome, long start, long end) {}
    private record Peak(String id, String direction, String number, String band, String q, String residual,
                        String type, Bounds wide, Bounds peak, Bounds region) {}

    private final Map<WideKey, List<Peak>> widePeaks = new HashMap<>();

    private static Bounds coordinates(Input in, String text) throws IOException {
        Matcher m = COORDINATES.matcher(text.strip());
        if (!m.matches()) throw in.error("Unrecognized peak or marker bounds '" + text + "'.");
        String from = m.group(2), to = m.group(3);
        if (integer(in, to) < integer(in, from)) throw in.error("Reversed peak bounds '" + text + "'.");
        boolean probes = m.group(4) != null;
        if (probes && integer(in, m.group(5)) < integer(in, m.group(4))) throw in.error("Reversed probe bounds '" + text + "'.");
        return new Bounds(m.group(1), from, to, probes ? m.group(4) : "", probes ? m.group(5) : "");
    }

    private static int lesionHeader(Input in, String[] h) throws IOException {
        int n = lastField(h);
        if (n < 9) throw in.error("Expected nine lesion metadata fields followed by sample columns.");
        for (int i = 0; i < 9; i++) {
            String actual = label(h[i]).replace('-', ' ');
            String expected = LESION_HEADER.get(i);
            if (i == 6 && actual.startsWith(expected + " after removing ")) continue;
            if (!actual.equals(expected)) throw in.error("Expected field '" + expected + "', found '" + h[i] + "'.");
        }
        Set<String> seen = new HashSet<>();
        for (int i = 9; i < n; i++)
            if (h[i].isBlank() || !seen.add(h[i])) throw in.error("Blank or duplicate sample name '" + h[i] + "'.");
        return n;
    }

    private static String section(Input in, Matcher name, String key) throws IOException {
        String suffix = name.group(4) == null ? "" : label(name.group(4));
        if (name.group(1) != null || suffix.startsWith("broad") || label(key).contains("broad")) return "broad";
        if (label(key).equals("actual copy change given")) return "actual";
        if (!suffix.isEmpty()) throw in.error("Unrecognized lesion section or inconsistent threshold key: " + name.group());
        if (key.isBlank()) throw in.error("Missing amplitude threshold key.");
        return "thresholded";
    }

    void readLesions(Path path, Path dir, Map<String, Long> counts) throws IOException {
        try (var in = new Input(path);
             var lesions = new Output(dir, "lesions.tsv", counts,
                     "peak_id\tdirection\tordinal\tcytoband\tq_value\tresidual_q_value\tbroad_or_focal\tchromosome"
                     + "\twide_start\twide_end\twide_marker_start\twide_marker_end\tpeak_start\tpeak_end\tpeak_marker_start"
                     + "\tpeak_marker_end\tregion_start\tregion_end\tregion_marker_start\tregion_marker_end");
             var samples = new Output(dir, "sample-values.tsv", counts, "peak_id\tsection\tthreshold_key\tsample\tvalue")) {
            String[] header = in.required();
            int n = lesionHeader(in, header);
            Map<String, Peak> byId = new HashMap<>();
            Map<String, Set<String>> sections = new HashMap<>();
            for (String[] row; (row = in.next()) != null;) {
                width(in, row, n);
                Matcher name = NAME.matcher(row[0].strip());
                if (!name.matches()) throw in.error("Unrecognized lesion identifier '" + row[0] + "'.");
                String dirName = direction(in, name.group(2));
                long number = integer(in, name.group(3));
                if (number == 0) throw in.error("Expected a positive lesion ordinal.");
                String id = dirName + ":" + number;
                String section = section(in, name, row[8]);
                if (!sections.computeIfAbsent(section, k -> new HashSet<>()).add(id))
                    throw in.error("Duplicate " + section + " row for " + id + ".");
                Bounds wide = coordinates(in, row[2]), peak = coordinates(in, row[3]), region = coordinates(in, row[4]);
                if (!wide.chr.equals(peak.chr) || !wide.chr.equals(region.chr))
                    throw in.error("Lesion bounds refer to different chromosomes for " + id + ".");
                probability(in, row[5]);
                probability(in, row[6]);
                Peak p = new Peak(id, dirName, Long.toString(number), row[1].strip(), row[5].strip(), row[6].strip(),
                        row[7].strip(), wide, peak, region);
                Peak existing = byId.putIfAbsent(id, p);
                if (existing == null) {
                    widePeaks.computeIfAbsent(wide.key(dirName), k -> new ArrayList<>()).add(p);
                    lesions.row(id, dirName, p.number, p.band, p.q, p.residual, p.type, wide.chr,
                            wide.start, wide.end, wide.markerStart, wide.markerEnd, peak.start, peak.end,
                            peak.markerStart, peak.markerEnd, region.start, region.end, region.markerStart, region.markerEnd);
                } else if (!existing.equals(p)) {
                    throw in.error("Conflicting metadata for " + id + " across lesion sections.");
                }
                for (int i = 9; i < n; i++) {
                    String value = row[i].strip();
                    if (!(value.isEmpty() || value.equals("NA") || value.equals("NaN"))) {
                        if (section.equals("actual")) numeric(in, value, false);
                        else if (!(value.equals("0") || value.equals("1") || section.equals("thresholded") && value.equals("2")))
                            throw in.error("Unexpected " + section + " call '" + value + "' for " + id + ".");
                    }
                    samples.row(id, section, row[8], header[i], value);
                }
            }
            if (sections.containsKey("actual") && sections.containsKey("thresholded") &&
                    !sections.get("actual").equals(sections.get("thresholded")))
                throw in.error("The thresholded and actual copy-change sections contain different lesion IDs.");
        }
    }

    void readGenes(Path amp, Path del, boolean join, Path dir, Map<String, Long> counts) throws IOException {
        try (var peaks = new Output(dir, "gene-peaks.tsv", counts,
                     "peak_id\tdirection\tsource_column\tcytoband\tq_value\tresidual_q_value\tchromosome\twide_start\twide_end");
             var genes = new Output(dir, "peak-genes.tsv", counts, "peak_id\tgene_index\tgene_token\trelation")) {
            if (amp != null) geneMatrix(amp, "AMP", join, peaks, genes);
            if (del != null) geneMatrix(del, "DEL", join, peaks, genes);
        }
    }

    private static String[] metadata(Input in, String expected) throws IOException {
        String[] row = in.required();
        if (!label(row[0]).replace('-', ' ').equals(expected))
            throw in.error("Expected gene table row '" + expected + "', found '" + row[0] + "'.");
        return row;
    }

    private String match(Input in, String direction, Bounds wide, String band, BigDecimal q, BigDecimal residual) throws IOException {
        var candidates = widePeaks.getOrDefault(wide.key(direction), List.of());
        var matched = candidates.stream().filter(p -> p.band.equals(band)
                && new BigDecimal(p.q).compareTo(q) == 0 && new BigDecimal(p.residual).compareTo(residual) == 0).toList();
        if (matched.size() != 1)
            throw in.error("Expected one lesion matching " + direction + " " + band + " " + wide.chr + ":" + wide.start
                    + "-" + wide.end + " and both q-values, found " + matched.size()
                    + ". Supply reports from the same run or inspect the gene table independently.");
        return matched.get(0).id;
    }

    private void geneMatrix(Path path, String direction, boolean join, Output peaks, Output genes) throws IOException {
        try (var in = new Input(path)) {
            String[] bands = metadata(in, "cytoband");
            int n = lastField(bands);
            String[] qs = metadata(in, "q value"), residuals = metadata(in, "residual q value");
            String[] coords = metadata(in, "wide peak boundaries");
            width(in, qs, n);
            width(in, residuals, n);
            width(in, coords, n);
            String[] ids = new String[n];
            int[] geneNumbers = new int[n];
            Set<String> matched = new HashSet<>();
            for (int c = 1; c < n; c++) {
                Bounds b = coordinates(in, coords[c]);
                BigDecimal q = probability(in, qs[c]), residual = probability(in, residuals[c]);
                String band = bands[c].strip();
                if (band.isEmpty()) throw in.error("Missing cytoband in gene column " + c + ".");
                String id = join ? match(in, direction, b, band, q, residual) : direction + ":G" + c;
                if (!matched.add(id)) throw in.error("Two gene columns match the same lesion " + id + ".");
                ids[c] = id;
                peaks.row(id, direction, Integer.toString(c), band, qs[c].strip(), residuals[c].strip(), b.chr, b.start, b.end);
            }
            boolean first = true;
            for (String[] row; (row = in.next()) != null;) {
                if (!label(row[0]).equals(first ? "genes in wide peak" : ""))
                    throw in.error("Unexpected gene row label '" + row[0] + "'.");
                first = false;
                if (lastField(row) > n) throw in.error("Gene appears outside the defined peak columns.");
                for (int c = 1; c < Math.min(n, row.length); c++) {
                    String token = row[c];
                    if (token.isBlank()) continue;
                    String trimmed = token.strip();
                    boolean bracket = trimmed.startsWith("[") && trimmed.endsWith("]");
                    genes.row(ids[c], Integer.toString(++geneNumbers[c]), token, bracket ? "nearest" : "in_peak");
                }
            }
        }
    }
}
