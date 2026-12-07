/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.apache.commons.csv.*;

/** Validate the selected primary/secondary comparisons before exposing any scientific products. */
final class DrepOutputs {
    private DrepOutputs() {}
    static final List<String> PRODUCTS = List.of("data_tables","figures","dereplicated_genomes","warnings.txt");
    @FunctionalInterface
    private interface Row { void accept(CSVRecord row) throws IOException; }

    static Map<String,Object> inspect(Path work,Map<String,DrepOriginal.Genome> genomes,boolean dereplicate,
            String algorithm,List<String> warnings) throws IOException {
        Path tables = work.resolve("data_tables");
        Set<String> retained = new LinkedHashSet<>();
        rows(tables,"Bdb",List.of("genome","location"),row -> {
            String name = row.get("genome");
            var genome = genomes.get(name);
            if (genome == null || !genome.upstream().equals(Path.of(row.get("location"))) || !retained.add(name))
                throw new IOException("Unexpected or duplicate Bdb genome " + name);
        });
        if (retained.isEmpty() || !dereplicate && !retained.equals(genomes.keySet()))
            throw new IOException("Original Bdb omits required input genomes or is empty");
        if (genomes.size() > retained.size()) warnings.add((genomes.size()-retained.size()) + " input genomes did not pass the original dereplication filters.");
        Map<String,String> primary = new HashMap<>(), secondary = new HashMap<>();
        rows(tables,"Cdb",List.of("genome","primary_cluster","secondary_cluster","comparison_algorithm"),row -> {
            String name = row.get("genome");
            if (!retained.contains(name) || primary.put(name,row.get("primary_cluster")) != null ||
                    !algorithm.equals(row.get("comparison_algorithm")) || row.get("primary_cluster").isBlank() || row.get("secondary_cluster").isBlank())
                throw new IOException("Invalid original Cdb cluster or method for " + name);
            secondary.put(name,row.get("secondary_cluster"));
        });
        if (!primary.keySet().equals(retained)) throw new IOException("Original Cdb did not cluster every admitted genome");
        Map<String,Integer> index = new HashMap<>();
        retained.forEach(name -> index.put(name,index.size()));
        long primaryRows = pairs(tables,index,primary,true);
        long secondaryRows = pairs(tables,index,primary,false);
        if (algorithm.equals("ANImf")) validateDeltaFiles(work.resolve("data"),secondaryRows);

        var report = new LinkedHashMap<String,Object>();
        report.put("input_count",genomes.size());
        report.put("retained_count",retained.size());
        report.put("primary_clusters",new HashSet<>(primary.values()).size());
        report.put("secondary_clusters",new HashSet<>(secondary.values()).size());
        report.put("mash_rows",primaryRows);
        report.put("secondary_rows",secondaryRows);
        if (dereplicate) {
            Map<String,Double> scores = new HashMap<>();
            rows(tables,"Sdb",List.of("genome","score"),row -> {
                if (scores.put(row.get("genome"),number(row,"score")) != null) throw new IOException("Duplicate original Sdb score");
            });
            if (!scores.keySet().equals(retained)) throw new IOException("Original Sdb score roster differs from Bdb");
            Set<String> winners = new HashSet<>(), clusters = new HashSet<>();
            rows(tables,"Wdb",List.of("genome","cluster","score"),row -> {
                String name = row.get("genome"), cluster = row.get("cluster");
                if (!cluster.equals(secondary.get(name)) || !clusters.add(cluster) || !winners.add(name) ||
                        Double.compare(number(row,"score"),scores.get(name)) != 0) throw new IOException("Inconsistent Wdb winner for " + cluster);
            });
            if (!clusters.equals(new HashSet<>(secondary.values()))) throw new IOException("Original Wdb omits a secondary cluster");
            Set<String> detailed = new HashSet<>();
            rows(tables,"Widb",List.of("genome","score"),row -> {
                if (!detailed.add(row.get("genome"))) throw new IOException("Duplicate detailed winner in Widb");
            });
            if (!detailed.equals(winners)) throw new IOException("Detailed Widb and Wdb genome sets differ");
            Path dir = work.resolve("dereplicated_genomes");
            Set<String> saved = new HashSet<>();
            try (var files = Files.newDirectoryStream(dir)) {
                for (Path file : files) {
                    String name = file.getFileName().toString();
                    if (!winners.contains(name) || !Files.isRegularFile(file,LinkOption.NOFOLLOW_LINKS) ||
                            !genomes.get(name).sha256().equals(FollowupSupport.hash(file))) throw new IOException("Unexpected or changed winning FASTA " + name);
                    saved.add(name);
                }
            }
            if (!saved.equals(winners)) throw new IOException("Original winning FASTAs are incomplete");
            report.put("winning_genomes",winners.size());
        }
        Path upstreamWarnings = work.resolve("log/warnings.txt");
        if (!Files.isRegularFile(upstreamWarnings)) throw new IOException("Original dRep evaluation did not write its warnings file");
        long warningCount;
        try (var lines = Files.lines(upstreamWarnings)) { warningCount = lines.filter(line -> !line.isBlank()).count(); }
        report.put("original_warning_lines",warningCount);
        if (warningCount > 0) warnings.add("dRep evaluation wrote " + warningCount + " warning lines. Read warnings.txt.");
        return report;
    }

    private static long pairs(Path tables,Map<String,Integer> index,Map<String,String> primary,boolean mash) throws IOException {
        String file = mash ? "Mdb" : "Ndb";
        String a = mash ? "genome1" : "reference", b = mash ? "genome2" : "querry";
        Map<String,BitSet> seen = new HashMap<>();
        long count = rows(tables,file,List.of(a,b,mash ? "dist" : "ani",mash ? "similarity" : "alignment_coverage"),row -> {
            String left = row.get(a), right = row.get(b);
            if (!index.containsKey(left) || !index.containsKey(right) || !mash && !primary.get(left).equals(primary.get(right)))
                throw new IOException(file + " contains an unknown genome or an unexpected pair");
            BitSet targets = seen.computeIfAbsent(left,key -> new BitSet());
            int column = index.get(right);
            if (targets.get(column)) throw new IOException(file + " contains a duplicate pair");
            targets.set(column);
            double value = number(row,mash ? "dist" : "ani");
            double aligned = number(row,mash ? "similarity" : "alignment_coverage");
            if (!mash && aligned < 0) throw new IOException("Ndb contains negative alignment coverage");
            if (!mash && left.equals(right) && (value <= 0 || aligned <= 0))
                throw new IOException("Original secondary method had no usable self-comparison for " + left);
        });
        Map<String,Long> sizes = new HashMap<>();
        primary.values().forEach(group -> sizes.merge(group,1L,Long::sum));
        long expected = mash ? (long)index.size()*index.size() : sizes.values().stream().mapToLong(n -> n*n).sum();
        if (count != expected) throw new IOException(file + " has " + count + " pairs, expected " + expected);
        return count;
    }

    private static void validateDeltaFiles(Path data,long expected) throws IOException {
        long count = 0;
        try (var walk = Files.walk(data)) {
            var it = walk.filter(p -> p.getFileName().toString().endsWith(".delta.filtered")).iterator();
            while (it.hasNext()) {
                Path p = it.next();
                try (var reader = Files.newBufferedReader(p)) {
                    if (reader.readLine() == null || !"NUCMER".equals(reader.readLine()))
                        throw new IOException("Incomplete original filtered NUCMER alignment " + p.getFileName());
                }
                count++;
            }
        }
        if (count != expected) throw new IOException("Found " + count + " original filtered NUCMER alignments for " + expected + " pairs");
    }
    private static long rows(Path dir,String name,List<String> columns,Row action) throws IOException {
        Path path = dir.resolve(name + ".csv");
        if (!Files.isRegularFile(path)) throw new IOException("Missing original result " + path.getFileName());
        var format = CSVFormat.DEFAULT.builder().setHeader().setSkipHeaderRecord(true).get();
        try (var reader = Files.newBufferedReader(path); var parser = format.parse(reader)) {
            if (!parser.getHeaderNames().containsAll(columns)) throw new IOException(name + " is missing original columns " + columns);
            long n = 0;
            for (var row : parser) {
                if (!row.isConsistent()) throw new IOException("Malformed " + name + " row " + row.getRecordNumber());
                action.accept(row);
                n++;
            }
            return n;
        }
    }
    private static double number(CSVRecord row,String key) throws IOException {
        try {
            double value = Double.parseDouble(row.get(key));
            if (Double.isFinite(value)) return value;
        } catch (NumberFormatException ignored) {}
        throw new IOException("Missing or nonfinite " + key + " at original record " + row.getRecordNumber());
    }

    static void publish(Path work,Path stage,boolean dereplicate) throws IOException {
        List<String> dirs = new ArrayList<>(List.of("data_tables","figures"));
        if (dereplicate) dirs.add("dereplicated_genomes");
        for (String name : dirs) {
            Path src = work.resolve(name), dst = Files.createDirectory(stage.resolve(name));
            try (var entries = Files.newDirectoryStream(src)) {
                for (Path file : entries) {
                    if (!Files.isRegularFile(file,LinkOption.NOFOLLOW_LINKS)) throw new IOException("Unexpected original product " + file);
                    Files.copy(file,dst.resolve(file.getFileName()));
                }
            }
        }
        Files.copy(work.resolve("log/warnings.txt"),stage.resolve("warnings.txt"));
    }
}
