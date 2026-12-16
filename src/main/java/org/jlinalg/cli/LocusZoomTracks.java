/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedReader;
import java.io.IOException;
import java.io.Writer;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Comparator;
import java.util.List;
import java.util.Map;
import java.util.TreeMap;

/** Local refFlat transcripts and rate observations for a one-based association plot. */
final class LocusZoomTracks {
    private record Exon(long first, long last) { }
    private record Gene(String symbol, String transcript, String strand, long first, long last,
                        long cdsStart0, long cdsEnd0, List<Exon> exons) { }
    private record Segment(long start0, long end0, double value) { }
    private record Label(Gene gene, int lane, int labelOffset, String display) { }

    private static final int PANEL_WIDTH = 850;
    private static final int RATE_HEIGHT = 100;
    private final String chromosome;
    private final long start, end;
    private final boolean hasGenes, hasRates;
    private final List<Label> labels = new ArrayList<>();
    private final TreeMap<Long, Double> rates = new TreeMap<>();
    private final TreeMap<Long, Segment> segments = new TreeMap<>();
    private boolean bedGraph;
    private int laneCount;

    private LocusZoomTracks(String chromosome, long start, long end, boolean hasGenes, boolean hasRates) {
        this.chromosome = chromosome;
        this.start = start;
        this.end = end;
        this.hasGenes = hasGenes;
        this.hasRates = hasRates;
    }

    static LocusZoomTracks load(Map<String, String> options, String chromosome, long start, long end)
            throws IOException {
        var result = new LocusZoomTracks(chromosome, start, end, options.containsKey("genes"),
                options.containsKey("recombination"));
        if (result.hasGenes) result.readGenes(Path.of(FollowupSupport.required(options, "genes")));
        if (result.hasRates) result.readRates(Path.of(FollowupSupport.required(options, "recombination")));
        return result;
    }

    private boolean sameChromosome(String other) {
        String requested = chromosome.startsWith("chr") ? chromosome.substring(3) : chromosome;
        return requested.equals(other.startsWith("chr") ? other.substring(3) : other);
    }

    private static boolean validLabel(String text) {
        return !text.isBlank() && text.codePoints().allMatch(cp -> (cp >= 0x20 && cp <= 0xd7ff)
                || (cp >= 0xe000 && cp <= 0xfffd) || (cp >= 0x10000 && cp <= 0x10ffff));
    }

    private static long coordinate(String text, long minimum) {
        long value = Long.parseLong(text);
        if (value < minimum) throw new IllegalArgumentException("Coordinate out of range: " + text);
        return value;
    }

    private void readGenes(Path path) throws IOException {
        var genes = new ArrayList<Gene>();
        try (BufferedReader in = FollowupSupport.textReader(path)) {
            String line;
            long row = 0;
            while ((line = in.readLine()) != null) {
                row++;
                if (line.isBlank() || line.startsWith("#")) continue;
                String[] f = line.split("\t", -1);
                try {
                    if (f.length != 11) throw new IllegalArgumentException("Expected 11 refFlat columns");
                    if (f[0].equals("geneName") && f[1].equals("name") && f[2].equals("chrom")) continue;
                    if (!sameChromosome(f[2])) continue;
                    long txStart0 = coordinate(f[4], 0);
                    long txEnd0 = coordinate(f[5], 1);
                    if (txEnd0 <= txStart0) throw new IllegalArgumentException("Empty transcript");
                    if (txEnd0 < start || txStart0 >= end) continue;
                    if (!validLabel(f[0]) || !validLabel(f[1]) || !(f[3].equals("+") || f[3].equals("-")))
                        throw new IllegalArgumentException("Expected gene, transcript and strand");
                    long cdsStart0 = coordinate(f[6], txStart0);
                    long cdsEnd0 = coordinate(f[7], cdsStart0);
                    if (cdsEnd0 > txEnd0) throw new IllegalArgumentException("CDS outside transcript");
                    String[] starts = f[9].split(",");
                    String[] ends = f[10].split(",");
                    int count = Integer.parseInt(f[8]);
                    if (count < 1 || starts.length != count || ends.length != count)
                        throw new IllegalArgumentException("Exon lists disagree with exonCount");
                    var exons = new ArrayList<Exon>(count);
                    long previousEnd0 = txStart0;
                    for (int i = 0; i < count; i++) {
                        long exonStart0 = coordinate(starts[i], previousEnd0);
                        long exonEnd0 = coordinate(ends[i], 1);
                        if (exonEnd0 <= exonStart0 || exonEnd0 > txEnd0)
                            throw new IllegalArgumentException("Empty, unordered or out-of-transcript exon");
                        exons.add(new Exon(exonStart0 + 1, exonEnd0));
                        previousEnd0 = exonEnd0;
                    }
                    genes.add(new Gene(f[0], f[1], f[3], txStart0 + 1, txEnd0, cdsStart0, cdsEnd0, exons));
                } catch (IllegalArgumentException ex) {
                    throw new IllegalArgumentException(path + " line " + row + ": " + ex.getMessage(), ex);
                }
            }
        }
        genes.sort(Comparator.comparingLong(Gene::first).thenComparingLong(Gene::last)
                .thenComparing(Gene::symbol).thenComparing(Gene::transcript));
        var laneEnds = new ArrayList<Integer>();
        for (Gene gene : genes) {
            String display = gene.symbol.length() > 24 ? gene.symbol.substring(0, 23) + "…" : gene.symbol;
            int textWidth = 8 * display.length() + 6;
            int left = pixel(gene.first, PANEL_WIDTH);
            int textX = Math.min(left, PANEL_WIDTH - textWidth);
            int occupiedStart = Math.min(left, textX);
            int occupiedEnd = Math.max(pixel(gene.last, PANEL_WIDTH), textX + textWidth);
            int lane = 0;
            while (lane < laneEnds.size() && laneEnds.get(lane) + 8 > occupiedStart) lane++;
            if (lane == laneEnds.size()) laneEnds.add(occupiedEnd);
            else laneEnds.set(lane, occupiedEnd);
            labels.add(new Label(gene, lane, textX, display));
        }
        laneCount = laneEnds.size();
    }

    private void readRates(Path path) throws IOException {
        try (BufferedReader in = FollowupSupport.textReader(path)) {
            String line;
            int chr = -1, pos = -1, rate = -1, stop = -1;
            long row = 0;
            while ((line = in.readLine()) != null) {
                row++;
                if (line.isBlank() || line.startsWith("#")) continue;
                String[] f = line.split("\t", -1);
                if (chr < 0) {
                    var header = List.of(f);
                    bedGraph = header.contains("chromStart") || header.contains("chromEnd");
                    chr = column(header, bedGraph ? "chrom" : "chr");
                    pos = column(header, bedGraph ? "chromStart" : "pos");
                    rate = column(header, bedGraph ? "value" : "recomb");
                    if (bedGraph) stop = column(header, "chromEnd");
                    continue;
                }
                try {
                    if (f.length <= Math.max(Math.max(chr, stop), Math.max(pos, rate))) throw new IllegalArgumentException("Short rate row");
                    if (!sameChromosome(f[chr])) continue;
                    long position = coordinate(f[pos], bedGraph ? 0 : 1);
                    long end0 = bedGraph ? coordinate(f[stop], 1) : position;
                    if (bedGraph && end0 <= position) throw new IllegalArgumentException("Empty bedGraph interval");
                    if (end0 < start || (bedGraph ? position >= end : position > end)) continue;
                    double value = Double.parseDouble(f[rate]);
                    if (!Double.isFinite(value) || value < 0) throw new IllegalArgumentException("Invalid rate in cM/Mb");
                    if (bedGraph) {
                        var previous = segments.floorEntry(position);
                        var next = segments.ceilingKey(position);
                        if ((previous != null && previous.getValue().end0 > position) || (next != null && next < end0))
                            throw new IllegalArgumentException("Overlapping rate intervals at " + position);
                        segments.put(position, new Segment(position, end0, value));
                    } else if (rates.putIfAbsent(position, value) != null)
                        throw new IllegalArgumentException("Duplicate recombination position " + position);
                } catch (IllegalArgumentException ex) {
                    throw new IllegalArgumentException(path + " line " + row + ": " + ex.getMessage(), ex);
                }
            }
            if (chr < 0) throw new IllegalArgumentException(path + ": missing rate table header");
        }
    }

    private static int column(List<String> header, String name) {
        int index = header.indexOf(name);
        if (index < 0 || index != header.lastIndexOf(name))
            throw new IllegalArgumentException("Expected unique rate table column " + name);
        return index;
    }

    private int pixel(long position, int width) {
        if (start == end) return width / 2;
        long bounded = Math.max(start, Math.min(end, position));
        return (int) Math.round((bounded - start) / (double)(end - start) * width);
    }

    int extraHeight() {
        return (hasRates ? RATE_HEIGHT : 0) + (hasGenes ? 34 + 32 * Math.max(1, laneCount) : 0);
    }

    void export(Path directory) throws IOException {
        if (hasRates) {
            try (Writer out = Files.newBufferedWriter(directory.resolve("recombination.tsv"))) {
                if (bedGraph) {
                    out.write("chromosome\tfirst\tlast\tvisible_first\tvisible_last\trecombination_cM_per_Mb\n");
                    for (Segment part : segments.values()) {
                        long first = part.start0 + 1;
                        out.write(chromosome + "\t" + first + "\t" + part.end0 + "\t" + Math.max(start, first)
                                + "\t" + Math.min(end, part.end0) + "\t" + part.value + "\n");
                    }
                } else {
                    out.write("chromosome\tposition\trecombination_cM_per_Mb\n");
                    for (var row : rates.entrySet())
                        out.write(chromosome + "\t" + row.getKey() + "\t" + row.getValue() + "\n");
                }
            }
        }
        if (hasGenes) {
            try (Writer out = Files.newBufferedWriter(directory.resolve("genes.tsv"))) {
                out.write("gene\ttranscript\tchromosome\tstrand\ttranscript_first\ttranscript_last\tvisible_first\tvisible_last\texons_first_last\n");
                for (Label label : labels) {
                    Gene g = label.gene;
                    var intervals = g.exons.stream().map(e -> e.first + "-" + e.last).toList();
                    out.write(String.join("\t", g.symbol, g.transcript, chromosome, g.strand,
                            Long.toString(g.first), Long.toString(g.last), Long.toString(Math.max(start, g.first)),
                            Long.toString(Math.min(end, g.last)), String.join(",", intervals)) + "\n");
                }
            }
        }
    }

    private static String xml(String text) {
        return text.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;");
    }

    private static void text(Writer w, int x, int y, String content) throws IOException {
        w.write("<text x=\"" + x + "\" y=\"" + y + "\" font-family=\"sans-serif\" font-size=\"12\" fill=\"#253443\">" + xml(content) + "</text>\n");
    }

    void paint(Writer w, int left, int right, int top) throws IOException {
        int width = right - left;
        if (hasRates) {
            w.write("<g id=\"recombination-track\">\n");
            text(w, left, top + 13, "Recombination rate (cM/Mb)");
            if (rates.isEmpty() && segments.isEmpty()) text(w, left, top + 42, "No observations in this interval");
            else {
                double max = bedGraph ? segments.values().stream().mapToDouble(Segment::value).max().orElseThrow()
                        : rates.values().stream().mapToDouble(Double::doubleValue).max().orElseThrow();
                int base = top + 83;
                w.write("<path stroke=\"#9ba6af\" fill=\"none\" d=\"M" + left + " " + (base - 55) + "V" + base + "H" + right + "\"/>\n");
                if (max > 0) text(w, Math.max(2, left - 63), base - 50, String.format(java.util.Locale.ROOT, "%.3g", max));
                text(w, left - 17, base + 3, "0");
                if (bedGraph) {
                    var shape = new StringBuilder();
                    long previousEnd = -1;
                    for (Segment part : segments.values()) {
                        int x = left + pixel(part.start0 + 1, width);
                        int xEnd = left + pixel(part.end0, width);
                        int y = base - (max == 0 ? 0 : (int)Math.round(55 * (part.value / max)));
                        if (previousEnd == part.start0) shape.append('H').append(x).append('V').append(y);
                        else shape.append('M').append(x).append(' ').append(y);
                        shape.append('H').append(xEnd == x ? x + 0.5 : (double)xEnd);
                        previousEnd = part.end0;
                    }
                    w.write("<path fill=\"none\" stroke=\"#216d9c\" stroke-width=\"1.5\" d=\"" + shape + "\"/>\n");
                } else paintRatePoints(w, left, width, base, max);
            }
            w.write("</g>\n");
            top += RATE_HEIGHT;
        }
        paintGenes(w, left, width, top);
    }

    private void paintRatePoints(Writer w, int left, int width, int base, double max) throws IOException {
        var line = new StringBuilder();
        for (var row : rates.entrySet()) {
            int x = left + pixel(row.getKey(), width);
            int y = base - (max == 0 ? 0 : (int)Math.round(55 * (row.getValue() / max)));
            if (rates.size() == 1) w.write("<circle cx=\"" + x + "\" cy=\"" + y + "\" r=\"3\" fill=\"#216d9c\"/>\n");
            line.append(x).append(',').append(y).append(' ');
        }
        w.write("<polyline fill=\"none\" stroke=\"#216d9c\" stroke-width=\"1.5\" points=\"" + line + "\"/>\n");
    }

    private void paintGenes(Writer w, int left, int width, int top) throws IOException {
        if (!hasGenes) return;
        w.write("<g id=\"gene-track\">\n");
        text(w, left, top + 13, "Transcripts");
        if (labels.isEmpty()) text(w, left, top + 42, "No transcripts in this interval");
        for (Label label : labels) {
            Gene g = label.gene;
            int y = top + 31 + 32 * label.lane;
            int from = left + pixel(g.first, width), to = left + pixel(g.last, width);
            w.write("<g><title>" + xml(g.symbol + "  " + g.transcript + "  " + g.strand) + "</title>\n");
            w.write("<path stroke=\"#37516c\" d=\"M" + from + " " + y + "H" + to + "\"/>\n");
            for (int x = from + 9; x < to - 4; x += 28) {
                int tip = x + (g.strand.equals("+") ? 3 : -3);
                w.write("<path fill=\"none\" stroke=\"#37516c\" d=\"M" + x + " " + (y-2) + "L" + tip + " " + y + "L" + x + " " + (y+2) + "\"/>\n");
            }
            for (Exon exon : g.exons) {
                exonBox(w, left, width, y, exon.first, exon.last, 5);
                if (g.cdsEnd0 > g.cdsStart0) exonBox(w, left, width, y,
                        Math.max(exon.first, g.cdsStart0 + 1), Math.min(exon.last, g.cdsEnd0), 10);
            }
            text(w, left + (int)Math.round(label.labelOffset * (width / (double)PANEL_WIDTH)), y + 16, label.display);
            w.write("</g>\n");
        }
        w.write("</g>\n");
    }

    private void exonBox(Writer w, int left, int width, int y, long first, long last, int height) throws IOException {
        if (Math.max(start, first) > Math.min(end, last)) return;
        int x = left + pixel(first, width), right = left + pixel(last, width);
        w.write("<rect x=\"" + x + "\" y=\"" + (y - height / 2) + "\" width=\"" + Math.max(1, right - x)
                + "\" height=\"" + height + "\" fill=\"#37516c\"/>\n");
    }
}
