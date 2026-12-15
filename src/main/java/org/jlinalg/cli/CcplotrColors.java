/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedReader;
import java.io.IOException;
import java.io.InputStreamReader;
import java.nio.charset.StandardCharsets;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Locale;
import java.util.Map;
import java.util.Set;

/** Expression scale and named cell colors for CCPlotR 0.99.3 option C. */
final class CcplotrColors {
    private CcplotrColors() {}
    // CCPlotR's paletteMartin, in source-cell then target-cell order.
    private static final List<String> MARTIN = List.of("#009292", "#490092", "#6DB6FF", "#920000",
            "#FFB6DB", "#FFFF6D", "#B66DFF", "#006DDB", "#924900", "#FF6DB6", "#004949",
            "#DB6D00", "#B6DBFF", "#24FF24", "#000000");

    static Map<String,String> cells(Set<String> names, Path input, List<String> warnings) throws IOException {
        var result = new LinkedHashMap<String,String>();
        if (input == null) {
            int i = 0;
            for (String name : names) {
                if (i < MARTIN.size()) result.put(name, MARTIN.get(i));
                i++;
            }
        } else {
            try (var table = CcplotrTable.open(input, "cell_type", "color")) {
                for (var row : table) {
                    CcplotrTable.checkWidth(row);
                    String color = row.get("color");
                    if (!color.matches("#[0-9A-Fa-f]{6}([0-9A-Fa-f]{2})?"))
                        throw new IOException("Use #RRGGBB or #RRGGBBAA on cell-color row " + row.getRecordNumber());
                    if (result.putIfAbsent(row.get("cell_type"), color.toUpperCase(Locale.ROOT)) != null)
                        throw new IOException("Duplicate cell-color entry for " + row.get("cell_type"));
                }
            }
        }
        var missing = new ArrayList<String>();
        for (String name : names) {
            if (!result.containsKey(name)) {
                missing.add(name);
                result.put(name, "none");
            }
        }
        if (!missing.isEmpty()) warnings.add("No color for " + String.join(", ", missing)
                + ". Those cell bands are transparent. Supply --cell-colors for all plotted cells.");
        return result;
    }

    static List<Double> breaks(double min, double max) throws IOException {
        double lo = Math.floor(min), hi = Math.ceil(max);
        if (GgraphGradient.zeroRange(lo, hi))
            throw new IOException("The rounded expression range has only one distinct break. CCPlotR needs multiple color breaks");
        // R pretty.default, n=5 and high.u.bias=1.5, on the integer bounds supplied to scales.
        double range = hi - lo;
        double cell = Double.isFinite(range) ? range / 5 : hi / 5 - lo / 5;
        double base = Math.pow(10, Math.floor(Math.log10(cell)));
        double unit = base;
        if (2 * base - cell < 1.5 * (cell - base)) {
            unit = 2 * base;
            if (5 * base - cell < 2.75 * (cell - unit)) {
                unit = 5 * base;
                if (10 * base - cell < 1.5 * (cell - unit)) unit = 10 * base;
            }
        }
        double start = Math.floor(lo / unit + 1e-10);
        double end = Math.ceil(hi / unit - 1e-10);
        int n = (int)Math.rint(end - start) + 1;
        if (!Double.isFinite(unit) || !Double.isFinite(start) || n < 3 || n > 9)
            throw new IOException("The expression range cannot form a sequential ColorBrewer scale of 3 to 9 breaks");
        var result = new ArrayList<Double>(n);
        for (int i = 0; i < n; i++) result.add((start + i) * unit);
        return List.copyOf(result);
    }

    static List<String> stops(String palette, int n) throws IOException {
        var stream = CcplotrColors.class.getResourceAsStream("ccplotr/brewer.tsv");
        if (stream == null) throw new IOException("Reinstall the package with the ColorBrewer palette resource");
        try (var reader = new BufferedReader(new InputStreamReader(stream, StandardCharsets.UTF_8))) {
            for (String line; (line = reader.readLine()) != null;) {
                String[] fields = line.split("\t", 3);
                if (fields[0].equals(palette) && fields[1].equals(Integer.toString(n)))
                    return List.of(fields[2].split(","));
            }
        }
        throw new IOException("Unknown sequential ColorBrewer palette '" + palette + "'. Try BuPu or PuRd");
    }

    static String interpolate(double x, List<Double> breaks, List<String> colors) {
        if (x <= breaks.get(0)) return colors.get(0);
        for (int i = 1; i < breaks.size(); i++) {
            if (x == breaks.get(i)) return colors.get(i);
            if (x < breaks.get(i)) {
                double lo = breaks.get(i - 1);
                double fraction = (x - lo) / (breaks.get(i) - lo);
                return CcplotrLab.from(colors.get(i - 1)).interpolate(CcplotrLab.from(colors.get(i)), fraction);
            }
        }
        return colors.get(colors.size() - 1);
    }
}
