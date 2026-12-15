/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashMap;
import java.util.List;
import java.util.TreeSet;

/** Ordered position and normalization-group assignment from a zCall BPM CSV. */
record ZcallManifest(List<Marker> markers, int groups) {
    record Marker(String id, String chromosome, int position, int group) {}

    static ZcallManifest read(Path file, ZcallCutoffs cutoffs) throws IOException {
        var markers = new ArrayList<Marker>();
        var ids = new TreeSet<Integer>();
        try (var in = GwasE2gTsv.open(file)) {
            var header = GenomeStudioInputs.header(in, file);
            int name = GenomeStudioInputs.require(header.names(), "Name");
            int chr = GenomeStudioInputs.require(header.names(), "Chromosome");
            int pos = GenomeStudioInputs.require(header.names(), "Position");
            int norm = GenomeStudioInputs.require(header.names(), "NormID");
            try (var parser = header.format().parse(in)) {
                for (var row : parser) {
                    if (row.size() != header.names().size())
                        throw new IOException("Wrong zCall manifest field count at record " + row.getRecordNumber());
                    String id = ZcallReport.plinkId(row.get(name), "marker");
                    if (markers.size() >= cutoffs.order.size() || !id.equals(cutoffs.order.get(markers.size())))
                        throw new IOException("Threshold and manifest marker order must match at row " + (markers.size()+1) + " (" + id + ")");
                    int group;
                    try {
                        group = Integer.parseInt(row.get(norm));
                        if (group < 0) throw new NumberFormatException();
                    } catch (NumberFormatException e) {
                        throw new IOException("Invalid manifest normalization ID at " + id);
                    }
                    ids.add(group);
                    markers.add(new Marker(id, ZcallReport.plinkId(row.get(chr), "chromosome"),
                            GenomeStudioInputs.position(row.get(pos), id), group));
                }
            }
        }
        if (markers.isEmpty() || markers.size() != cutoffs.order.size())
            throw new IOException("Manifest and threshold table must contain the same nonzero marker count");
        var lookup = new HashMap<Integer,Integer>();
        for (int group : ids) lookup.put(group, lookup.size());
        markers.replaceAll(m -> new Marker(m.id(), m.chromosome(), m.position(), lookup.get(m.group())));
        return new ZcallManifest(List.copyOf(markers), ids.size());
    }
}
