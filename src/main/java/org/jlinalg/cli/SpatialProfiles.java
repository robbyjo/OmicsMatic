/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** Ordered human cell observations in calibrated planar coordinates. */
final class SpatialProfiles {
    record Cell(String image, String id, double x, double y, int type) {}
    private record Key(String image, String id) {}

    final List<Cell> cells = new ArrayList<>();
    final List<String> types = new ArrayList<>();
    final Map<String, List<Cell>> images = new LinkedHashMap<>();

    SpatialProfiles(Pin pin) throws IOException {
        var names = new HashMap<String, Integer>();
        var keys = new HashSet<Key>();
        try (var table = open(pin.path(),"image","cell","x","y","phenotype")) {
            for (var row : table) {
                String image = field(row,"image"), id = field(row,"cell");
                if (!keys.add(new Key(image,id)))
                    throw new IOException("Duplicate image and cell at row " + row.getRecordNumber());
                String label = field(row,"phenotype");
                if (!names.containsKey(label)) {
                    names.put(label,types.size());
                    types.add(label);
                }
                double x = number(field(row,"x"),"x"), y = number(field(row,"y"),"y");
                if (Math.max(Math.abs(x),Math.abs(y)) > 1e12)
                    throw new IOException("Check coordinate units at row " + row.getRecordNumber());
                var cell = new Cell(image,id,x,y,names.get(label));
                cells.add(cell);
                images.computeIfAbsent(image, k -> new ArrayList<>()).add(cell);
            }
        }
        if (cells.isEmpty()) throw new IOException("Provide at least one cell");
        pin.check();
    }

    void describe(Map<String,Object> m, Pin pin) {
        m.put("cells_sha256",pin.sha256());
        m.put("cells",cells.size());
        m.put("images",images.size());
        m.put("phenotypes",types.size());
    }
}
