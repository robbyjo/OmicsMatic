/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;

/** Input coordinates and rounded statistics from a Haploview LD export. */
final class HaploviewMapData {
    record Marker(String id, long bp, int ordinal, boolean annotated) {}
    record Pair(int left, int right, double dprime, double lod, double rsq) {}
    record Block(String name, List<Integer> members) {}

    final List<Marker> markers = new ArrayList<>();
    final List<Pair> pairs = new ArrayList<>();
    final List<Block> blocks = new ArrayList<>();
    private final Map<String,Integer> indices = new HashMap<>();
    private final Map<Integer,Integer> ordinals = new HashMap<>();
    String chromosome = "";

    static HaploviewMapData load(Path info, Path ld, Path blocks) throws IOException {
        var data = new HaploviewMapData();
        data.readMarkers(info);
        data.readPairs(ld);
        if (blocks != null) data.readBlocks(blocks);
        return data;
    }

    static Path input(Map<String,String> options, String key) throws IOException {
        Path p = Path.of(FollowupSupport.required(options, key));
        if (!Files.isRegularFile(p) || !Files.isReadable(p))
            throw new VariantScoreAnalysis.Unavailable("Supply a readable --" + key + " file at " + p);
        return p;
    }

    private static Map<String,Integer> columns(String[] header) throws IOException {
        var index = new HashMap<String,Integer>();
        for (int i=0; i<header.length; i++)
            if (index.put(header[i],i) != null) throw new IOException("Duplicate table column " + header[i]);
        return index;
    }

    private static String field(String[] row, Map<String,Integer> header, String key) throws IOException {
        Integer col = header.get(key);
        if (col == null || col >= row.length) throw new IOException("Missing " + key + " in input table");
        return row[col];
    }

    private void readMarkers(Path file) throws IOException {
        var seen = new HashSet<String>();
        try (var in = FollowupSupport.textReader(file)) {
            Map<String,Integer> nativeHeader = null;
            int ordinal = 0;
            for (String line; (line=in.readLine())!=null;) {
                if (line.isBlank() || line.startsWith("#")) continue;
                String[] r = line.strip().split("\\s+");
                if (ordinal == 0 && nativeHeader == null && r.length > 2 && r[0].equals("marker") && r[1].equals("chrom")) {
                    nativeHeader = columns(r);
                    continue;
                }
                ordinal++;
                if (r.length < 2) throw new IOException("Marker info requires ID and base-pair position at row " + ordinal);
                String id = r[0], pos = r[1];
                if (!seen.add(id)) throw new IOException("Duplicate marker ID " + id);
                if (nativeHeader != null) {
                    String keep = field(r,nativeHeader,"included");
                    if ("false".equals(keep)) continue;
                    if (!"true".equals(keep)) throw new IOException("Invalid included flag for " + id);
                    String chr = field(r,nativeHeader,"chrom");
                    if (!chromosome.isEmpty() && !chromosome.equals(chr)) throw new IOException("Select markers from one chromosome per map");
                    chromosome = chr;
                    pos = field(r,nativeHeader,"pos");
                }
                long bp = Long.parseLong(pos);
                if (bp < 0 || (!markers.isEmpty() && bp < markers.get(markers.size()-1).bp))
                    throw new IOException("Positions must be nonnegative and ordered; check " + id);
                indices.put(id,markers.size());
                ordinals.put(ordinal,markers.size());
                markers.add(new Marker(id,bp,ordinal,nativeHeader == null && r.length > 2));
            }
        }
        if (markers.size() < 2) throw new IOException("Supply at least two included markers");
    }

    private static double number(String value, boolean unit) throws IOException {
        if (value.equals(".") || value.equals("NA") || value.equals("NaN") || value.isEmpty()) return Double.NaN;
        double x = Double.parseDouble(value);
        if (!Double.isFinite(x) || (unit && (x < 0 || x > 1))) throw new IOException("Invalid LD statistic " + value);
        return x;
    }

    private void readPairs(Path file) throws IOException {
        var seen = new HashSet<Long>();
        try (var in = FollowupSupport.textReader(file)) {
            String first = in.readLine();
            if (first == null) throw new IOException("Empty LD table. Supply a Haploview .LD export");
            var header = columns(first.strip().split("\\s+"));
            for (String key : List.of("L1","L2","D'","LOD","r^2"))
                if (!header.containsKey(key)) throw new IOException("Missing Haploview column " + key);
            for (String line; (line=in.readLine())!=null;) {
                if (line.isBlank()) continue;
                String[] r = line.indexOf('\t') >= 0 ? line.split("\t",-1) : line.strip().split("\\s+");
                String id1 = field(r,header,"L1"), id2 = field(r,header,"L2");
                Integer a = indices.get(id1), b = indices.get(id2);
                if (a == null || b == null || a.equals(b))
                    throw new IOException("LD pair needs two distinct included marker IDs: " + id1 + ", " + id2);
                int left = Math.min(a,b), right = Math.max(a,b);
                if (!seen.add(((long)left << 32) | right)) throw new IOException("Duplicate LD pair " + id1 + ", " + id2);
                if (header.containsKey("Dist")) {
                    String dist = field(r,header,"Dist");
                    if (!dist.equals(".") && !dist.equals("NA") && Long.parseLong(dist) != markers.get(right).bp - markers.get(left).bp)
                        throw new IOException("Marker positions disagree with LD Dist for " + id1 + ", " + id2);
                }
                pairs.add(new Pair(left,right,number(field(r,header,"D'"),true),
                        number(field(r,header,"LOD"),false),number(field(r,header,"r^2"),true)));
            }
        }
    }

    private void readBlocks(Path file) throws IOException {
        // .GABRIEL / haplotype reports contain numbered BLOCK headers and frequency rows.
        try (var in = FollowupSupport.textReader(file)) {
            int previousLast = -1;
            for (String line; (line=in.readLine())!=null;) {
                if (!line.stripLeading().startsWith("BLOCK ")) continue;
                String[] parts = line.strip().split("\\s+MARKERS:\\s*",2);
                if (parts.length != 2) throw new IOException("Invalid block header: " + line);
                var members = new ArrayList<Integer>();
                for (String token : parts[1].trim().split("\\s+")) {
                    Integer index = ordinals.get(Integer.parseInt(token));
                    if (index == null || index <= previousLast) throw new IOException("Excluded, overlapping or unordered block marker " + token);
                    previousLast = index;
                    members.add(index);
                }
                if (members.size() < 2) throw new IOException("A haplotype block requires two or more markers");
                blocks.add(new Block(parts[0].replaceFirst("\\.$",""),List.copyOf(members)));
            }
        }
        if (blocks.isEmpty() && Files.size(file)>0) throw new IOException("Expected a Haploview BLOCK ... MARKERS: report");
    }
}
