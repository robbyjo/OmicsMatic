/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;
import static org.jlinalg.cli.AnalysisFileSupport.*;

/** Polygon membership for calibrated, planar image coordinates. */
final class StudyRegions {
    private StudyRegions() {}

    private record XY(double x, double y) {}
    private record Key(String image, String region) {}
    private record Cell(String id, XY center) {}

    private static XY point(org.apache.commons.csv.CSVRecord row, double scale) throws IOException {
        double x = number(field(row,"x"),"x") * scale;
        double y = number(field(row,"y"),"y") * scale;
        if (!Double.isFinite(x) || !Double.isFinite(y))
            throw new IOException("Rescale coordinates to avoid overflow");
        return new XY(x,y);
    }

    // Horizontal rays in both directions distinguish a boundary from an interior.
    private static int code(XY p, List<XY> ring) throws IOException {
        XY prev = ring.get(ring.size()-1);
        boolean left = false, right = false;
        for (XY v : ring) {
            if (v.x == p.x && v.y == p.y) return 3;
            boolean up = (v.y > p.y) != (prev.y > p.y);
            boolean down = (v.y < p.y) != (prev.y < p.y);
            if (up || down) {
                double intercept = ((v.x-p.x)*(prev.y-p.y) - (prev.x-p.x)*(v.y-p.y)) / (prev.y-v.y);
                if (!Double.isFinite(intercept)) throw new IOException("Rescale the polygon and cell coordinates");
                if (up && intercept > 0) right = !right;
                if (down && intercept < 0) left = !left;
            }
            prev = v;
        }
        return left != right ? 2 : right ? 1 : 0;
    }

    static void run(Path path, Path dir, Map<String,String> opts, Map<String,Object> manifest,
                    List<String> warnings) throws IOException {
        var pin = input(opts,"polygons");
        manifest.put("polygons_sha256",pin.sha256());
        double scale = number(opts.getOrDefault("scale","1"),"scale");
        if (!(scale > 0)) throw new IOException("Use a positive number of cell coordinate units per pixel");
        manifest.put("polygon_scale",scale);
        var rings = new LinkedHashMap<Key,List<XY>>();
        try (var table = open(pin.path(),"image","region","x","y")) {
            for (var row : table) {
                Key key = new Key(field(row,"image"),field(row,"region"));
                rings.computeIfAbsent(key,k -> new ArrayList<>()).add(point(row,scale));
            }
        }
        pin.check();
        if (rings.isEmpty()) throw new IOException("Supply ordered vertices for at least one region");
        var cells = new LinkedHashMap<String,List<Cell>>();
        var ids = new HashSet<Key>();
        try (var table = open(path,"image","cell","x","y")) {
            for (var row : table) {
                String image = field(row,"image"), cell = field(row,"cell");
                if (!ids.add(new Key(image,cell))) throw new IOException("Duplicate cell in image " + image);
                cells.computeIfAbsent(image,k -> new ArrayList<>()).add(new Cell(cell,point(row,1)));
            }
        }
        if (cells.isEmpty()) throw new IOException("Supply at least one cell centroid");
        manifest.put("cells",ids.size());
        manifest.put("regions",rings.size());
        var unmatched = new HashSet<>(cells.keySet());
        int empty = 0;
        try (var hits = VariantScoreAnalysis.output(dir,"results.tsv","image","region","cell","code");
             var counts = VariantScoreAnalysis.output(dir,"counts.tsv","image","region","tested","inside",
                     "edge","vertex","total")) {
            for (var entry : rings.entrySet()) {
                Key key = entry.getKey();
                List<XY> ring = entry.getValue();
                double twiceArea = 0;
                XY prev = ring.get(ring.size()-1);
                for (XY v : ring) {
                    twiceArea += prev.x*v.y - prev.y*v.x;
                    prev = v;
                }
                if (ring.size() < 3 || !Double.isFinite(twiceArea) || twiceArea == 0)
                    throw new IOException("Supply one nondegenerate ring in vertex order for " + key);
                unmatched.remove(key.image);
                List<Cell> group = cells.getOrDefault(key.image,List.of());
                if (group.isEmpty()) empty++;
                int[] n = new int[4];
                for (Cell c : group) {
                    int k = code(c.center,ring);
                    n[k]++;
                    if (k != 0) hits.printRecord(key.image,key.region,c.id,k);
                }
                counts.printRecord(key.image,key.region,group.size(),n[1],n[2],n[3],group.size()-n[0]);
            }
        }
        if (empty > 0 || !unmatched.isEmpty())
            warnings.add(empty + " regions have no corresponding cells and " + unmatched.size()
                    + " cell images have no polygons. Check image labels before using totals.");
    }
}
