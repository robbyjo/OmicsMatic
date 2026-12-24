/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;
import java.util.regex.Pattern;
import org.jlinalg.cli.PlinkLdPanels.Site;

/** Undirected haplotype r-squared pairs. Omitted comparisons are never inferred. */
final class PlinkHaplotypeTable {
    private static final Pattern WS = Pattern.compile("\\s+");
    private static final String SIMPLE = "SNP_A SNP_B HAP_R2";
    private static final String PLINK1 = "CHR_A BP_A SNP_A CHR_B BP_B SNP_B R2 DP";
    private static final String PLINK2 = "#CHROM_A POS_A ID_A CHROM_B POS_B ID_B PHASED_R2";
    private final Map<Integer,Map<Integer,Double>> values = new HashMap<>();
    private long retained;
    private final String format;

    PlinkHaplotypeTable(Path path, Map<String,Site> sites, int radius, long capacity) throws IOException {
        try (var reader = FollowupSupport.textReader(path)) {
            String header = reader.readLine();
            if (header == null) throw new IOException("Missing LD table header in " + path);
            String schema = WS.matcher(header.strip()).replaceAll(" ");
            format = switch (schema) {
                case SIMPLE -> "HAP_R2";
                case PLINK1 -> "PLINK_1.9_R2_DPRIME";
                case PLINK2 -> "PLINK_2_PHASED_R2";
                default -> throw new IOException("Require SNP_A SNP_B HAP_R2 or the default PLINK --r2 dprime "
                        + "or --r2-phased table. Check the LD definition in " + path);
            };
            boolean simple = schema.equals(SIMPLE);
            int width = schema.split(" ").length;
            int line = 1;
            for (String row; (row = reader.readLine()) != null;) {
                line++;
                if (row.isBlank()) continue;
                String[] f = WS.split(row.strip());
                if (f.length != width) throw new IOException("Wrong LD field count at " + path + " row " + line);
                Site a = sites.get(f[simple ? 0 : 2]), b = sites.get(f[simple ? 1 : 5]);
                if (a == null || b == null) continue;
                if (!simple) {
                    checkPosition(a, f[0], f[1]);
                    checkPosition(b, f[3], f[4]);
                }
                if (a.chr() != b.chr() || Math.abs((long)a.bp()-b.bp()) > radius) continue;
                if (a == b) throw new IOException("Unexpected self-pair for " + a.id() + " in " + path);
                String token = f[simple ? 2 : 6];
                boolean undefined = token.equals("NA") || (!simple && token.equalsIgnoreCase("nan"));
                double r2 = undefined ? Double.NaN : PlinkClumpTable.parseProbability(token, "haplotype R2 row " + line);
                int lo = Math.min(a.key(), b.key()), hi = Math.max(a.key(), b.key());
                if (++retained > capacity)
                    throw new IOException("LD table exceeds heap budget. Increase -Xmx or process whole chromosomes");
                if (values.computeIfAbsent(lo, k -> new HashMap<>()).putIfAbsent(hi, r2) != null)
                    throw new IOException("Duplicate LD pair " + a.id() + " / " + b.id() + ". Supply each unordered pair once");
            }
        }
    }

    private static void checkPosition(Site site, String chr, String bp) throws IOException {
        if (Integer.parseInt(chr.replaceFirst("(?i)^chr","")) != site.chr() || Integer.parseInt(bp) != site.bp())
            throw new IOException("LD file position disagrees with BIM for " + site.id());
    }

    long size() { return retained; }
    String format() { return format; }

    double value(Site a, Site b, String label) throws IOException {
        var row = values.get(Math.min(a.key(), b.key()));
        Double value = row == null ? null : row.get(Math.max(a.key(), b.key()));
        if (value == null)
            throw new IOException("Panel " + label + " lacks required pair " + a.id() + " / " + b.id()
                    + ". Supply an unfiltered table covering the window. Use explicit NA only for confirmed undefined LD");
        return value;
    }
}
