/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Locale;
import java.util.Map;
import org.apache.commons.csv.CSVFormat;
import org.apache.commons.csv.DuplicateHeaderMode;

final class SteinbockInputs {
    private SteinbockInputs() {}
    record Pair(String name, Path image, Path mask) {}

    static List<String> panel(Path file) throws IOException {
        var names = new ArrayList<String>();
        var channels = new HashSet<String>();
        var allNames = new HashSet<String>();
        try (var reader = GwasE2gTsv.open(file)) {
            reader.mark(65536);
            String header = reader.readLine();
            if (header == null) throw new IOException("The panel is empty");
            reader.reset();
            char delimiter = header.contains(",") ? ',' : ';';
            var format = CSVFormat.RFC4180.builder().setDelimiter(delimiter).setHeader().setSkipHeaderRecord(true)
                    .setIgnoreEmptyLines(true).setDuplicateHeaderMode(DuplicateHeaderMode.DISALLOW).get();
            try (var table = format.parse(reader)) {
                if (!table.getHeaderNames().containsAll(List.of("channel", "name")))
                    throw new IOException("The panel needs channel and name columns");
                for (var r : table) {
                    if (!r.isConsistent()) throw new IOException("Wrong number of fields on panel row " + r.getRecordNumber());
                    String channel = r.get("channel"), name = r.get("name");
                    if (channel.isBlank() || !channels.add(channel)) throw new IOException("Missing or duplicate channel on panel row " + r.getRecordNumber());
                    if (!name.isEmpty() && !allNames.add(name)) throw new IOException("Duplicate panel name " + name);
                    if (r.isMapped("keep")) {
                        String keep = r.get("keep").toLowerCase(Locale.ROOT);
                        if (keep.equals("0") || keep.equals("false")) continue;
                        if (!(keep.equals("1") || keep.equals("true"))) throw new IOException("Use 0/1 or true/false for panel keep on row " + r.getRecordNumber());
                    }
                    if (name.isBlank() || name.equals("Object")) throw new IOException("Give each retained marker a distinct name other than Object");
                    names.add(name);
                }
            }
        }
        if (names.isEmpty()) throw new IOException("The panel has no retained channels");
        return List.copyOf(names);
    }

    static String stem(Path file) {
        return file.getFileName().toString().replaceFirst("(?i)(?:\\.ome)?\\.tiff?$", "");
    }

    private static Map<String,Path> files(Map<String,String> opts, String fileKey, String dirKey) throws IOException {
        if (opts.containsKey(fileKey) == opts.containsKey(dirKey))
            throw new IOException("Supply one of --" + fileKey + " or --" + dirKey);
        var result = new LinkedHashMap<String,Path>();
        var outputNames = new HashSet<Path>();
        if (opts.containsKey(fileKey)) {
            Path file = Path.of(FollowupSupport.required(opts, fileKey)).toAbsolutePath().normalize();
            if (!Files.isRegularFile(file)) throw new VariantScoreAnalysis.Unavailable("Supply --" + fileKey + " at " + file);
            result.put(stem(file), file);
        } else {
            Path dir = Path.of(FollowupSupport.required(opts, dirKey)).toAbsolutePath().normalize();
            if (!Files.isDirectory(dir)) throw new VariantScoreAnalysis.Unavailable("Supply --" + dirKey + " at " + dir);
            try (var walk = Files.walk(dir)) {
                for (Path p : walk.filter(Files::isRegularFile).filter(f -> f.getFileName().toString()
                        .matches("(?i)[^.].*\\.tiff?")).sorted().toList()) {
                    String stem = stem(p);
                    if (!outputNames.add(Path.of(stem + ".csv")) || result.putIfAbsent(stem,p) != null) throw new IOException("Two files would write the same result for " + stem + " in " + dir);
                }
            }
            if (result.isEmpty()) throw new VariantScoreAnalysis.Unavailable("Supply TIFF files in " + dir);
        }
        return result;
    }

    static List<Pair> pairs(Map<String,String> opts, boolean needImage, boolean needMask) throws IOException {
        Map<String,Path> images = needImage ? files(opts, "image", "images") : Map.of();
        Map<String,Path> masks = needMask ? files(opts, "mask", "masks") : Map.of();
        var pairs = new ArrayList<Pair>();
        if (needImage && needMask && opts.containsKey("image") && opts.containsKey("mask")) {
            var image = images.entrySet().iterator().next();
            pairs.add(new Pair(image.getKey(), image.getValue(), masks.values().iterator().next()));
        } else {
            for (String name : (needImage ? images : masks).keySet()) {
                if (needMask && !masks.containsKey(name)) throw new VariantScoreAnalysis.Unavailable("Supply the matching mask for " + name);
                pairs.add(new Pair(name, images.get(name), masks.get(name)));
            }
        }
        return List.copyOf(pairs);
    }
}
