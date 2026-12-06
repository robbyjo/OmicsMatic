/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.regex.Pattern;
import java.util.zip.GZIPInputStream;

/** Extracts chromosome lengths without retaining chromosome sequences in memory. */
final class PlotsrGenomes {
    private PlotsrGenomes() { }
    record Genome(String id, Map<String,Long> lengths, String color, double lineWidth) { }
    private static final Pattern BASES = Pattern.compile("[ACGTRYSWKMBDHVNacgtryswkmbdhvn]*");

    static List<Genome> read(Path manifest, Map<String,String> options, Map<String,String> hashes) throws IOException {
        hashes.put(manifest.toString(), FollowupSupport.hash(manifest));
        List<Genome> genomes = new ArrayList<>();
        Set<String> names = new HashSet<>();
        try (var in = Files.newBufferedReader(manifest)) {
            String line;
            while ((line = in.readLine()) != null) {
                if (line.isBlank() || line.startsWith("#")) continue;
                String[] f = line.strip().split("\t", -1);
                if (f.length < 2 || f.length > 3 || f[1].isBlank()) throw new IOException("Expected a tab-separated genome file, genome ID and optional tags in " + manifest);
                if (!names.add(f[1])) throw new IOException("Ambiguous genome ID in manifest: " + f[1]);
                String type = "fa", color = null;
                double lineWidth = 1;
                if (f.length == 3) {
                    for (String tag : f[2].split(";")) {
                        String[] kv = tag.split(":", 2);
                        if (kv.length != 2 || !Set.of("ft", "lc", "lw").contains(kv[0])) throw new IOException("Invalid genome tag: " + tag);
                        switch (kv[0]) {
                            case "ft" -> type = kv[1];
                            case "lc" -> color = kv[1];
                            case "lw" -> lineWidth = Double.parseDouble(kv[1]);
                        }
                    }
                }
                Path source = PlotsrCli.nestedPath(manifest, f[0], options);
                hashes.put(source.toString(), FollowupSupport.hash(source));
                Map<String,Long> lengths = switch (type) {
                    case "fa" -> fasta(source);
                    case "cl" -> sizes(source);
                    default -> throw new IOException("Unknown genome type " + type + ". Use ft:fa or ft:cl.");
                };
                genomes.add(new Genome(f[1], lengths, color, lineWidth));
            }
        }
        return genomes;
    }

    private static Map<String,Long> sizes(Path source) throws IOException {
        var sizes = new LinkedHashMap<String,Long>();
        try (var in = Files.newBufferedReader(source)) {
            String line;
            while ((line = in.readLine()) != null) {
                if (line.isBlank()) continue;
                String[] f = line.strip().split("\\s+", 3);
                if (f.length < 2) throw new IOException("Missing chromosome length in " + source);
                sizes.put(f[0], Long.parseLong(f[1]));
            }
        }
        return sizes;
    }

    private static Map<String,Long> fasta(Path source) throws IOException {
        var lengths = new LinkedHashMap<String,Long>();
        try (var stream = new BufferedInputStream(Files.newInputStream(source))) {
            stream.mark(2);
            boolean compressed = stream.read() == 31 && stream.read() == 139;
            stream.reset();
            try (var in = new BufferedReader(new InputStreamReader(compressed ? new GZIPInputStream(stream) : stream, java.nio.charset.StandardCharsets.UTF_8))) {
                String line, id = null;
                long length = 0;
                while ((line = in.readLine()) != null) {
                    line = line.strip();
                    if (line.startsWith(">")) {
                        if (id != null) lengths.put(id, length);
                        id = line.substring(1).split(" ", 2)[0];
                        if (id.isEmpty() || lengths.containsKey(id)) throw new IOException("Missing or repeated chromosome ID in " + source + ": " + id);
                        length = 0;
                    } else if (!line.isEmpty()) {
                        if (id == null || !BASES.matcher(line).matches()) throw new IOException("Invalid IUPAC DNA sequence in " + source);
                        length += line.length();
                    }
                }
                if (id != null) lengths.put(id, length);
            }
        }
        return lengths;
    }
}
