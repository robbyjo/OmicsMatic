/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedWriter;
import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.regex.Pattern;

/** Validates local tracks and prepares literal one-based, closed ranges for original Gviz. */
final class GvizTracks {
    private GvizTracks() {}
    static final class Unavailable extends IOException {
        private static final long serialVersionUID = 1L;
        Unavailable(String message) { super(message); }
    }
    record Track(String name, String kind, Path staged, long inputRows, long chromRows, long locusRows) {}
    record Prepared(List<Track> tracks, Map<Path,String> hashes, Path manifest) {}
    private static final Pattern DECIMAL = Pattern.compile("[-+]?(?:[0-9]+\\.?[0-9]*|\\.[0-9]+)(?:[eE][-+]?[0-9]+)?");
    private static final Map<String,String> HEADERS = Map.of(
        "annotation", "chrom\tstart\tend\tid\tstrand",
        "gene", "chrom\tstart\tend\tstrand\tgene\ttranscript\texon\tsymbol\tfeature",
        "signal", "chrom\tstart\tend\tvalue", "points", "chrom\tstart\tend\tvalue",
        "links", "chrom\tstart\tend\tchrom2\tstart2\tend2\tscore",
        "p153-links", "chrom\tstart\tend\tchrom2\tstart2\tend2\tscore",
        "highlights", "chrom\tstart\tend"
    );

    static Path input(Path path) throws IOException {
        Path full = path.toAbsolutePath().normalize();
        if (!Files.isRegularFile(full) || !Files.isReadable(full)) {
            throw new Unavailable("Restore the readable input at " + full + " and rerun.");
        }
        return full;
    }

    static Prepared prepare(Path manifest, String chrom, int from, int to, Path work) throws IOException {
        var hashes = new LinkedHashMap<Path,String>();
        hashes.put(manifest, FollowupSupport.hash(manifest));
        var tracks = new ArrayList<Track>();
        var names = new HashSet<String>();
        try (var reader = FollowupSupport.textReader(manifest)) {
            if (!"name\tkind\tfile".equals(reader.readLine())) throw new IOException("Track manifest header must be name, kind, file (tab-separated).");
            for (String row; (row = reader.readLine()) != null;) {
                String[] fields = row.split("\t", -1);
                if (fields.length != 3 || fields[0].isBlank() || !names.add(fields[0])) {
                    throw new IOException("Each manifest row needs a unique nonblank name, kind, and file field.");
                }
                String name = fields[0], kind = fields[1];
                if (kind.equals("axis")) {
                    if (!fields[2].isEmpty()) throw new IOException("Leave the file field empty for axis " + name);
                    tracks.add(new Track(name, kind, null, 0, 0, 0));
                    continue;
                }
                if (kind.equals("highlights") || (!HEADERS.containsKey(kind) && !Set.of("heatmap","bigwig","alignments","gene-gtf").contains(kind))) {
                    throw new IOException("Unknown Gviz track kind " + kind);
                }
                if (fields[2].isBlank()) throw new IOException("Supply a local input file for track " + name);
                Path source = input(manifest.getParent().resolve(fields[2]));
                if (!hashes.containsKey(source)) hashes.put(source, FollowupSupport.hash(source));
                if (Set.of("bigwig","alignments","gene-gtf").contains(kind)) {
                    if (kind.equals("alignments")) {
                        if (!source.toString().toLowerCase(java.util.Locale.ROOT).endsWith(".bam")) {
                            throw new IOException("Gviz alignments tracks require a coordinate-sorted BAM and its .bai index.");
                        }
                        Path index = htsjdk.samtools.SamFiles.findIndex(source);
                        if (index == null || !index.toString().endsWith(".bai")) {
                            throw new Unavailable("Provide the matching .bai index next to the alignment " + source);
                        }
                        hashes.put(index, FollowupSupport.hash(index));
                    }
                    tracks.add(new Track(name, kind, source, -1, -1, -1));
                } else {
                    Path staged = work.resolve("track-" + tracks.size() + ".tsv");
                    tracks.add(table(name, kind, source, staged, chrom, from, to));
                }
            }
        }
        if (tracks.isEmpty()) throw new IOException("Supply at least one track.");
        Path stagedManifest = work.resolve("track-list.tsv");
        try (var out = Files.newBufferedWriter(stagedManifest, StandardCharsets.UTF_8)) {
            out.write("name\tkind\tfile\tinput_rows\tchrom_rows\tlocus_rows\n");
            for (Track t : tracks) {
                out.write(t.name + "\t" + t.kind + "\t" + (t.staged == null ? "" : t.staged) + "\t"
                    + t.inputRows + "\t" + t.chromRows + "\t" + t.locusRows + "\n");
            }
        }
        return new Prepared(List.copyOf(tracks), hashes, stagedManifest);
    }

    static Track table(String name, String kind, Path source, Path staged,
                               String chrom, int from, int to) throws IOException {
        long total = 0, selected = 0, overlap = 0;
        try (var reader = FollowupSupport.textReader(source);
             BufferedWriter out = Files.newBufferedWriter(staged, StandardCharsets.UTF_8)) {
            String header = reader.readLine();
            String[] columns = header == null ? new String[0] : header.split("\t", -1);
            if (kind.equals("heatmap")) {
                if (columns.length < 4 || !header.startsWith("chrom\tstart\tend\t")
                        || Arrays.stream(columns).anyMatch(String::isBlank)
                        || new HashSet<>(Arrays.asList(columns)).size() != columns.length) {
                    throw new IOException(name + " heatmap requires chrom, start, end, then unique named sample columns.");
                }
            } else if (!HEADERS.get(kind).equals(header) && !(Set.of("links","p153-links").contains(kind)
                    && (HEADERS.get(kind)+"\tstrand\tstrand2").equals(header))) {
                throw new IOException("Expected header in " + name + ": " + HEADERS.get(kind));
            }
            out.write(header);
            out.write('\n');
            for (String line; (line = reader.readLine()) != null;) {
                total++;
                String[] cells = line.split("\t", -1);
                try {
                    if (cells.length != columns.length || cells[0].isBlank()) throw new IllegalArgumentException("column count or chromosome");
                    int start = coordinate(cells[1]), end = coordinate(cells[2]);
                    if (end < start) throw new IllegalArgumentException("end precedes start");
                    boolean visible = start <= to && end >= from;
                    switch (kind) {
                        case "annotation" -> {
                            if (cells[3].isBlank()) throw new IllegalArgumentException("empty annotation id");
                            strand(cells[4]);
                        }
                        case "gene" -> {
                            strand(cells[3]);
                            for (int i : new int[]{4,5,8}) {
                                if (cells[i].isBlank()) throw new IllegalArgumentException("empty " + columns[i]);
                            }
                            for (int i : new int[]{6,7}) {
                                if (!cells[i].isEmpty() && cells[i].isBlank()) {
                                    throw new IllegalArgumentException("use an empty field for a missing " + columns[i]);
                                }
                            }
                        }
                        case "links", "p153-links" -> {
                            if (!cells[0].equals(cells[3])) throw new IllegalArgumentException("cis links require the same chromosome on both ends; use separate annotation tracks for trans breakpoints");
                            int start2 = coordinate(cells[4]), end2 = coordinate(cells[5]);
                            if (end2 < start2) throw new IllegalArgumentException("end2 precedes start2");
                            numeric(cells[6], false);
                            if (cells.length == 9) { strand(cells[7]); strand(cells[8]); }
                            if (kind.equals("p153-links") && (Double.parseDouble(cells[6]) < 0 || Double.parseDouble(cells[6]) > 1)) {
                                throw new IllegalArgumentException("P153 link scores must be in [0,1]");
                            }
                            visible = visible || (start2 <= to && end2 >= from);
                        }
                        default -> {
                            for (int col = 3; col < cells.length; col++) numeric(cells[col], true);
                        }
                    }
                    if (chrom.equals(cells[0])) {
                        out.write(line);
                        out.write('\n');
                        selected++;
                        if (visible) overlap++;
                    }
                } catch (IllegalArgumentException issue) {
                    throw new IOException("Invalid " + kind + " track " + name + ", data row " + total + ": " + issue.getMessage(), issue);
                }
            }
        }
        return new Track(name, kind, staged, total, selected, overlap);
    }

    static int coordinate(String field) {
        int value = Integer.parseInt(field);
        if (value < 1) throw new IllegalArgumentException("coordinates must be positive one-based integers");
        return value;
    }

    private static void strand(String field) {
        if (!Set.of("+","-","*").contains(field)) throw new IllegalArgumentException("strand must be +, - or *");
    }

    private static void numeric(String field, boolean allowMissing) {
        if (allowMissing && field.equals("NA")) return;
        if (!Double.isFinite(Double.parseDouble(field)) || !DECIMAL.matcher(field).matches()) {
            throw new IllegalArgumentException("expected a finite decimal value" + (allowMissing ? " or NA" : ""));
        }
    }
}
