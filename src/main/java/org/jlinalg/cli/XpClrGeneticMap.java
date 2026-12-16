/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.NavigableMap;
import java.util.TreeMap;

final class XpClrGeneticMap {
    private final NavigableMap<Integer, Double> markers = new TreeMap<>();

    static XpClrGeneticMap read(Path path, String chromosome) throws IOException {
        var map = new XpClrGeneticMap();
        try (var in = FollowupSupport.textReader(path)) {
            String header = in.readLine();
            if (header == null || !(header.equals("CHROM\tPOS\tMORGAN") || header.equals("CHROM\tPOS\tCM")))
                throw new IOException("Use a tab-delimited CHROM, POS, MORGAN or CHROM, POS, CM header");
            boolean centimorgans = header.endsWith("\tCM");
            int previous = 0;
            double last = -1;
            for (String line; (line = in.readLine()) != null;) {
                if (line.isBlank()) continue;
                String[] f = line.split("\t", -1);
                if (f.length != 3) throw new IOException("Expected three genetic map columns");
                if (!f[0].equals(chromosome)) continue;
                int position = Integer.parseInt(f[1]);
                double value = Double.parseDouble(f[2]);
                if (centimorgans) value /= 100;
                if (position < 1 || position <= previous || !Double.isFinite(value) || value < 0 || value < last)
                    throw new IOException("Map positions must increase and finite genetic distances must be nondecreasing on " + chromosome);
                map.markers.put(position, value);
                previous = position;
                last = value;
            }
        }
        if (map.markers.isEmpty()) throw new IOException("No map points on chromosome " + chromosome);
        return map;
    }

    double at(int position) throws IOException {
        var lo = markers.floorEntry(position);
        if (lo != null && lo.getKey() == position) return lo.getValue();
        var hi = markers.ceilingEntry(position);
        if (lo == null || hi == null) throw new IOException("Map does not bracket base " + position + ". Supply a map covering all exported variants.");
        double fraction = (position - lo.getKey()) / (double)(hi.getKey() - lo.getKey());
        return lo.getValue() + fraction * (hi.getValue() - lo.getValue());
    }
}
