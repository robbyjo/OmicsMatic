/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;
import org.apache.commons.csv.CSVFormat;
import org.apache.commons.csv.CSVRecord;
import org.jlinalg.cli.ImarisNearestSpots.Frame;
import org.jlinalg.cli.ImarisNearestSpots.Spot;

final class ImarisSpotTables {
    private ImarisSpotTables() {}
    private record Key(Frame frame, String group, String id) {}

    static List<Spot> read(Map<String,String> options, Map<String,Object> manifest) throws IOException {
        if (options.containsKey("spots") == options.containsKey("sets"))
            throw new IOException("Provide exactly one of --spots or --sets");
        List<Spot> spots = new ArrayList<>();
        Map<String,String> sources = new LinkedHashMap<>();
        if (options.containsKey("spots")) {
            Path path = Path.of(FollowupSupport.required(options,"spots"));
            try (var table = IntogenTables.open(path,List.of("image","time","group","id","x","y","z"))) {
                for (var row : table) {
                    if (!row.isConsistent()) throw new IOException("Wrong number of spot fields at row " + row.getRecordNumber());
                    add(spots,row.get("image"),row.get("time"),row.get("group"),row.get("id"),row.get("x"),row.get("y"),row.get("z"),1);
                }
            }
            sources.put(path.toString(),FollowupSupport.hash(path));
        } else {
            Path path = Path.of(FollowupSupport.required(options,"sets")).toAbsolutePath();
            try (var table = IntogenTables.open(path,List.of("image","group","file"))) {
                for (var row : table) {
                    if (!row.isConsistent() || row.get("file").isBlank()) throw new IOException("Invalid position file at row " + row.getRecordNumber());
                    Path file = path.getParent().resolve(row.get("file")).normalize();
                    readExport(file,row.get("image"),row.get("group"),spots);
                    sources.put(file.toString(),FollowupSupport.hash(file));
                }
            }
            sources.put(path.toString(),FollowupSupport.hash(path));
        }
        if (spots.isEmpty()) throw new IOException("No measured spot positions were supplied");
        var used = new HashSet<Key>();
        for (Spot p : spots) {
            if (!used.add(new Key(p.frame(),p.group(),p.id()))) throw new IOException("Duplicate spot ID " + p.id()+" in "+p.frame()+" and group "+p.group());
        }
        manifest.put("input_sha256",sources);
        return spots;
    }

    private static void add(List<Spot> spots, String image, String time, String group, String id,
                            String x, String y, String z, double scale) throws IOException {
        if (image.isBlank() || time.isBlank() || group.isBlank() || id.isBlank())
            throw new IOException("Each spot requires an image, time, group and ID");
        double px = IntogenTables.numeric(x)*scale, py = IntogenTables.numeric(y)*scale, pz = IntogenTables.numeric(z)*scale;
        if (!Double.isFinite(px) || !Double.isFinite(py) || !Double.isFinite(pz))
            throw new IOException("Nonfinite spot coordinate for " + id + " in " + image);
        spots.add(new Spot(new Frame(image,time),group,id,px,py,pz,spots.size()));
    }

    private static void readExport(Path path, String image, String group, List<Spot> spots) throws IOException {
        Map<String,Integer> columns = new HashMap<>();
        int width = 0;
        try (var reader = IntogenTables.reader(path); var csv = CSVFormat.DEFAULT.parse(reader)) {
            for (CSVRecord r : csv) {
                if (width == 0) {
                    columns.clear();
                    for (int i = 0; i < r.size(); i++) columns.put(r.get(i).replace("\uFEFF","").strip(),i);
                    if (!columns.keySet().containsAll(List.of("Position X","Position Y","Position Z"))) continue;
                    if (!columns.keySet().containsAll(List.of("ID","Time"))) throw new IOException("Position export lacks ID or Time in " + path);
                    if (columns.size() != r.size()) throw new IOException("Duplicate header in " + path);
                    width = r.size();
                    continue;
                }
                if (r.size() != width) throw new IOException("Unexpected field count in " + path + " at row " + r.getRecordNumber());
                String unit = columns.containsKey("Unit") ? r.get(columns.get("Unit")).strip() : "um";
                double scale = switch (unit) {
                    case "µm","μm","um" -> 1;
                    case "nm" -> 0.001;
                    case "mm" -> 1000;
                    default -> throw new IOException("Unsupported or missing coordinate unit '" + unit + "' in " + path);
                };
                add(spots,image,r.get(columns.get("Time")),group,r.get(columns.get("ID")),
                    r.get(columns.get("Position X")),r.get(columns.get("Position Y")),r.get(columns.get("Position Z")),scale);
            }
        }
        if (width == 0) throw new IOException("No Imaris Position X/Y/Z header in " + path + ". Supply a Position CSV or use --spots with a normalized TSV.");
    }
}
