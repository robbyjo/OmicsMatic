/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import java.util.Map;

final class IsafeInputs {
    private IsafeInputs() {}

    record Region(String chromosome, int start, int end) {
        boolean contains(int position) { return position >= start && position <= end; }
    }
    record Site(int position, byte[] alleles) {}
    static int positive(String value, String name) {
        int n = Integer.parseInt(value);
        if (n < 1) throw new IllegalArgumentException("Expected a positive " + name);
        return n;
    }
    static boolean flag(Map<String,String> options, String key) {
        return switch (options.getOrDefault(key, "false")) {
            case "true" -> true;
            case "false" -> false;
            default -> throw new IllegalArgumentException("--" + key + " expects true or false");
        };
    }
    static Region region(Map<String,String> options) {
        if (options.containsKey("region")) {
            if (options.containsKey("center") || options.containsKey("chrom"))
                throw new IllegalArgumentException("Choose --region or --chrom with --center");
            var m = java.util.regex.Pattern.compile("(.+):([0-9,]+)-([0-9,]+)").matcher(options.get("region"));
            if (!m.matches()) throw new IllegalArgumentException("Use --region chromosome:start-end");
            int start = positive(m.group(2).replace(",", ""), "region start");
            int end = positive(m.group(3).replace(",", ""), "region end");
            if (end < start || end - start > 6_000_000)
                throw new IllegalArgumentException("Specify an ordered region spanning at most 6000000 bp");
            return new Region(m.group(1), start, end);
        }
        if (!options.containsKey("center") && !options.containsKey("chrom")) return null;
        int center = positive(FollowupSupport.required(options, "center"), "center");
        return new Region(FollowupSupport.required(options, "chrom"), Math.max(1, center - 400_000),
                (int)Math.min(Integer.MAX_VALUE, (long)center + 400_000));
    }
    static Path input(Map<String,String> options, String key, Map<String,Object> manifest) throws Exception {
        Path path = Path.of(FollowupSupport.required(options, key)).toAbsolutePath().normalize();
        if (!Files.isRegularFile(path)) throw new VariantScoreAnalysis.Unavailable("Supply the --" + key + " file (" + path + ")");
        manifest.put(key.replace('-', '_') + "_sha256", FollowupSupport.hash(path));
        return path;
    }
    static List<Site> hap(Path path, Region region) throws IOException {
        var result = new ArrayList<Site>();
        try (var reader = GwasE2gTsv.open(path)) {
            int previous = 0, width = 0;
            for (String line; (line = reader.readLine()) != null;) {
                if (line.isBlank() || line.charAt(0) == '#') continue;
                String[] fields = line.split("\\t", -1);
                int pos = positive(fields[0], "HAP coordinate");
                if (pos < previous) throw new IOException("Sort HAP markers by increasing position");
                previous = pos;
                if (fields.length < 3 || (width != 0 && fields.length != width))
                    throw new IOException("Expected a consistent number of at least two haplotypes at " + pos);
                width = fields.length;
                if (region != null && !region.contains(pos)) continue;
                byte[] row = new byte[width - 1];
                for (int j = 1; j < width; j++) {
                    if (!fields[j].equals("0") && !fields[j].equals("1"))
                        throw new IOException("Expected a polarized binary HAP allele at " + pos);
                    row[j - 1] = (byte)(fields[j].charAt(0) - '0');
                }
                result.add(new Site(pos, row));
            }
        }
        return result;
    }
    static int ones(byte[] row) {
        int n = 0;
        for (byte allele : row) n += allele;
        return n;
    }
}
