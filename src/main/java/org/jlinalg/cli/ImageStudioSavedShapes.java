/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedReader;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.HashMap;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.Map;
import java.util.Set;

/** Geometry from a native Image Studio Shapes file. Stored quantification rows are ignored. */
final class ImageStudioSavedShapes {
    private ImageStudioSavedShapes() {}

    private record Key(String id, String channel) {}
    private record Definition(String name, long area) {}
    private record Box(int x, int y, int width, int height) {}

    private static String value(String[] row, Map<String,Integer> columns, String key) throws IOException {
        Integer i = columns.get(key);
        if (i == null || i >= row.length || row[i].isBlank()) throw new IOException("Missing shape field " + key);
        return row[i].strip();
    }

    private static Box rectangle(String[] row, Map<String,Integer> columns) throws IOException {
        int points = Integer.parseInt(value(row, columns, "Point Pairs"));
        if (points != 5) throw ImageStudioAcquisition.unsupported("Saved shape is not a closed four-corner rectangle");
        int start = columns.get("Point Pairs") + 1;
        if (row.length != start + 2 * points) throw new IOException("Incomplete saved rectangle coordinates");
        int[] x = new int[points], y = new int[points];
        for (int i = 0; i < points; i++) {
            x[i] = Integer.parseInt(row[start + 2 * i]);
            y[i] = Integer.parseInt(row[start + 2 * i + 1]);
        }
        int left = Arrays.stream(x).min().orElseThrow(), right = Arrays.stream(x).max().orElseThrow();
        int top = Arrays.stream(y).min().orElseThrow(), bottom = Arrays.stream(y).max().orElseThrow();
        if (left < 0 || top < 0 || left == right || top == bottom || x[0] != x[4] || y[0] != y[4])
            throw new IOException("Invalid or unclosed saved rectangle");
        var corners = new HashSet<Integer>();
        for (int i = 0; i < 4; i++) {
            if ((x[i] != left && x[i] != right) || (y[i] != top && y[i] != bottom)
                    || (x[i] == x[i+1]) == (y[i] == y[i+1]))
                throw ImageStudioAcquisition.unsupported("Saved rectangle has a diagonal or degenerate edge");
            corners.add((x[i] == right ? 2 : 0) + (y[i] == bottom ? 1 : 0));
        }
        if (corners.size() != 4) throw new IOException("Saved rectangle repeats a corner");
        return new Box(left, top, right-left, bottom-top);
    }

    static void export(Path shapes, Path out, String imageId, Set<String> channels) throws IOException {
        var definitions = new LinkedHashMap<Key,Definition>();
        var boxes = new HashMap<Key,Box>();
        var metadata = new HashMap<String,String>();
        var columns = new HashMap<String,Integer>();
        try (BufferedReader in = Files.newBufferedReader(shapes)) {
            String line;
            while ((line = in.readLine()) != null) {
                int tab = line.indexOf('\t');
                if (tab < 0) continue;
                String type = line.substring(0, tab);
                if (type.equals("Tag Type")) {
                    String[] header = line.split("\t");
                    columns.clear();
                    for (int i = 1; i < header.length; i++) columns.put(header[i], i);
                } else if (type.equals("Acq. Image Id") || type.equals("Version") || type.equals("Type")) {
                    if (metadata.putIfAbsent(type, line.substring(tab+1).strip()) != null)
                        throw new IOException("Repeated saved shape header " + type);
                } else if (type.equals("Shape Definition") || type.equals("Shape Boundary")) {
                    String[] row = line.split("\t");
                    var key = new Key(value(row,columns,"Id"), value(row,columns,"Channel"));
                    if (!channels.contains(key.channel)) throw new IOException("Shape channel missing from acquisition: " + key.channel);
                    if (type.equals("Shape Definition")) {
                        if (!value(row,columns,"Shape Version").equals("LI-COR PAI SHAPE 1.0")
                                || !value(row,columns,"Shape Type").equals("100") || !value(row,columns,"Shape Quant Type").equals("201")
                                || Double.parseDouble(value(row,columns,"Rotation")) != 0)
                            throw ImageStudioAcquisition.unsupported("Unsupported shape type, quantification class or rotation");
                        var def = new Definition(value(row,columns,"Name"), Long.parseLong(value(row,columns,"Pixel Area")));
                        if (definitions.putIfAbsent(key,def) != null) throw new IOException("Duplicate saved shape definition " + key);
                    } else if (boxes.putIfAbsent(key, rectangle(row,columns)) != null) {
                        throw new IOException("Duplicate saved boundary " + key);
                    }
                }
            }
        }
        if (!imageId.equals(metadata.get("Acq. Image Id"))) throw new IOException("Shape file belongs to a different acquisition");
        if (!"1.0.0".equals(metadata.get("Version")) || !"_shape".equals(metadata.get("Type")))
            throw ImageStudioAcquisition.unsupported("Unrecognized native Shapes file version or type");
        if (definitions.isEmpty()) throw ImageStudioAcquisition.unsupported("Acquisition contains no saved rectangular shapes");
        if (!boxes.keySet().equals(definitions.keySet())) throw new IOException("Saved definitions and boundaries do not match");
        try (var table = VariantScoreAnalysis.output(out,"regions.tsv","lane","band","channel","role","x","y","width","height","saved_name")) {
            for (var entry : definitions.entrySet()) {
                var key = entry.getKey();
                var box = boxes.get(key);
                if ((long)box.width * box.height != entry.getValue().area) throw new IOException("Saved pixel area disagrees with boundary for " + key);
                table.printRecord("shapes",key.id,key.channel,"band",box.x,box.y,box.width,box.height,entry.getValue().name);
            }
        }
    }
}
