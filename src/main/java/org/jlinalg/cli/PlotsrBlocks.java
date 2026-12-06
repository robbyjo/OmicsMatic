/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;

/** Scientific selection used by plotsr 1.0.0, prior to figure layout. */
final class PlotsrBlocks {
    private PlotsrBlocks() { }
    static final Set<String> TYPES = Set.of("SYN","INV","TRANS","INVTR","DUP","INVDP");
    private static final Set<String> ANCILLARY = Set.of("CPG","CPL","DEL","DUPAL","HDR","INS","INVAL","INVDPAL","INVTRAL","NOTAL","SNP","SYNAL","TDM","TRANSAL");
    record Block(String a, long a0, long a1, String b, long b0, long b1, String type, String style) {
        boolean syn() { return type.equals("SYN"); }
        Block axesSwapped() { return new Block(b,b0,b1,a,a0,a1,type,style); }
        Block coordinates(long x0, long x1, long y0, long y1) { return new Block(a,x0,x1,b,y0,y1,type,style); }
    }
    static final Comparator<Block> REFERENCE = Comparator.comparing(Block::a).thenComparingLong(Block::a0).thenComparingLong(Block::a1);
    private static final Comparator<Block> QUERY = Comparator.comparing(Block::b).thenComparingLong(Block::b0).thenComparingLong(Block::b1);
    record Pair(List<Block> blocks, SortedMap<String,String> homologs) { }
    record Selection(List<PlotsrGenomes.Genome> genomes, List<List<String>> groups, List<List<Block>> pairs) { }

    private static Pair parse(Path file, boolean bedpe, Set<String> warnings) throws IOException {
        var blocks = new ArrayList<Block>();
        var homologs = new TreeMap<String,String>();
        var chromosomes = new TreeSet<String>();
        try (var in = Files.newBufferedReader(file)) {
            String line;
            long n = 0;
            while ((line = in.readLine()) != null) {
                n++;
                int kind = bedpe ? 6 : 10;
                String[] f = line.strip().split("\\s+");
                if (f.length <= kind) throw new IOException("Truncated " + (bedpe ? "BEDPE" : "SyRI") + " row at " + file + ":" + n);
                String type = f[kind];
                if (!TYPES.contains(type)) {
                    if (bedpe || !ANCILLARY.contains(type)) warnings.add("Skipped unrecognized structural annotation " + type + " in " + file.getFileName() + ".");
                    continue;
                }
                int query = bedpe ? 3 : 5;
                int annotation = bedpe ? 7 : 12;
                if (bedpe && f.length > 8) throw new IOException("Expected seven BEDPE columns and one optional style column at " + file + ":" + n);
                String style = f.length == annotation+1 ? f[annotation] : "-";
                try {
                    long offset = bedpe ? 1 : 0;
                    var block = new Block(f[0],Math.addExact(Long.parseLong(f[1]),offset),Long.parseLong(f[2]),
                        f[query],Math.addExact(Long.parseLong(f[query+1]),offset),Long.parseLong(f[query+2]),type,style);
                    blocks.add(block);
                    chromosomes.add(block.a);
                    if (block.syn()) {
                        String previous = homologs.putIfAbsent(block.a,block.b);
                        if (previous != null && !previous.equals(block.b)) {
                            homologs.put(block.a,previous.compareTo(block.b) < 0 ? previous : block.b);
                            warnings.add("Multiple syntenic partners for " + block.a + " in " + file.getFileName() + ". Used the lexically first query chromosome, as in plotsr.");
                        }
                    }
                } catch (NumberFormatException | ArithmeticException error) {
                    throw new IOException("Invalid structural-block coordinate at " + file + ":" + n, error);
                }
            }
        }
        if (blocks.isEmpty()) throw new IOException("No recognized structural regions in " + file);
        for (String chr : chromosomes) if (!homologs.containsKey(chr)) throw new IOException("No SYN anchor for reference chromosome " + chr + " in " + file);
        return new Pair(blocks,homologs);
    }

    static Selection select(PlotsrCli.Request request, Map<String,String> hashes, Set<String> warnings) throws IOException {
        var options = request.options();
        var genomes = PlotsrGenomes.read(Path.of(FollowupSupport.required(options,"genomes")).toAbsolutePath().normalize(),options,hashes);
        var pairs = new ArrayList<Pair>();
        for (Path file : request.pairFiles()) {
            hashes.put(file.toString(),FollowupSupport.hash(file));
            pairs.add(parse(file,request.bedpe(),warnings));
        }
        if (pairs.size()+1 != genomes.size() || pairs.isEmpty()) throw new IOException("Supply one ordered alignment file for each adjacent pair of genomes.");
        var first = pairs.get(0).homologs;
        List<String> ordered = new ArrayList<>(first.keySet());
        if (options.containsKey("chrord")) {
            Path order = Path.of(options.get("chrord"));
            hashes.put(order.toString(),FollowupSupport.hash(order));
            ordered = Files.readAllLines(order).stream().map(String::strip).toList();
            if (ordered.size()!=first.size() || !new HashSet<>(ordered).equals(first.keySet())) throw new IOException("Chromosome order must list each first-genome reference chromosome exactly once.");
        }
        var allGroups = new LinkedHashMap<String,List<String>>();
        for (String firstChr : ordered) {
            String current = firstChr;
            List<String> group = new ArrayList<>(List.of(current));
            for (Pair pair : pairs) {
                String next = pair.homologs.get(current);
                if (next == null) throw new IOException("Missing syntenic chromosome link from " + current + ". Check adjacent alignment order.");
                group.add(next);
                current = next;
            }
            allGroups.put(firstChr,group);
        }
        List<List<String>> groups = new ArrayList<>();
        if (request.chromosomes().isEmpty()) groups.addAll(allGroups.values());
        else for (String chr : request.chromosomes()) {
            if (allGroups.containsKey(chr)) groups.add(allGroups.get(chr));
            else warnings.add("Skipped unknown first-genome chromosome " + chr + ".");
        }
        if (groups.isEmpty()) throw new IOException("No requested first-genome chromosomes are present.");
        long minimum = Long.parseLong(options.getOrDefault("s","10000"));
        List<List<Block>> selected = new ArrayList<>();
        for (int i=0; i<pairs.size(); i++) {
            Pair pair = pairs.get(i);
            var rows = new ArrayList<Block>();
            Set<String> refGroup = new HashSet<>(), queryGroup = new HashSet<>();
            for (var g : groups) {
                refGroup.add(g.get(i));
                queryGroup.add(g.get(i+1));
            }
            for (Block b : pair.blocks) {
                if (!b.syn() && b.a1-b.a0 < minimum && b.b1-b.b0 < minimum) continue;
                if (!options.containsKey("itx") && !b.b.equals(pair.homologs.get(b.a))) continue;
                String flag = switch (b.type) {case "SYN" -> "nosyn"; case "INV" -> "noinv"; case "TRANS","INVTR" -> "notr"; default -> "nodup";};
                if (options.containsKey(flag)) continue;
                bounds(genomes.get(i),b.a,b.a0,b.a1);
                bounds(genomes.get(i+1),b.b,b.b0,b.b1);
                if (request.chromosomes().isEmpty() || refGroup.contains(b.a) && queryGroup.contains(b.b)) rows.add(b);
            }
            rows.sort(REFERENCE.thenComparing(QUERY));
            selected.add(rows);
        }
        if (options.containsKey("reg")) {
            Set<String> visible = PlotsrRegion.select(options.get("reg"),options.containsKey("rtr"),genomes,selected);
            groups.clear();
            for (var entry : new TreeMap<>(allGroups).entrySet()) if (visible.contains(entry.getKey())) groups.add(entry.getValue());
        }
        for (int i=0; i<selected.size(); i++) {
            var rows = selected.get(i);
            if (options.containsKey("R")) rows = ribbons(rows);
            Boolean ascending = null;
            for (int j=0; j<rows.size(); j++) {
                Block b = rows.get(j);
                if (!b.type.contains("INV")) continue;
                boolean increasing = b.b0 < b.b1;
                if (ascending != null && increasing!=ascending) throw new IOException("Inconsistent query orientation among inverted events in pair " + (i+1) + ".");
                ascending = increasing;
                if (increasing) rows.set(j,b.coordinates(b.a0,b.a1,b.b1,b.b0));
            }
            selected.set(i,rows);
        }
        if (selected.stream().allMatch(List::isEmpty)) warnings.add("No blocks pass these selections. Check chromosome IDs, class filters and the minimum block size.");
        return new Selection(genomes,groups,selected);
    }

    private static void bounds(PlotsrGenomes.Genome genome, String chr, long start, long end) throws IOException {
        Long length = genome.lengths().get(chr);
        if (length==null || Math.max(start,end)>length) throw new IOException("Missing or undersized chromosome " + chr + " in genome " + genome.id() + ".");
    }

    /** The release joins consecutive SYN rows in reference-coordinate order (including query gaps). */
    private static List<Block> ribbons(List<Block> rows) {
        var merged = new ArrayList<Block>();
        Block start = null, end = null;
        for (Block b : rows) {
            if (start!=null && (!b.syn() || !start.a.equals(b.a))) {
                merged.add(new Block(start.a,start.a0,end.a1,start.b,start.b0,end.b1,"SYN","-"));
                start = null;
            }
            if (b.syn()) {
                if (start==null) start=b;
                end=b;
            } else merged.add(b);
        }
        if (start!=null) merged.add(new Block(start.a,start.a0,end.a1,start.b,start.b0,end.b1,"SYN","-"));
        merged.sort(REFERENCE);
        return merged;
    }
}
