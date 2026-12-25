/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;
import org.apache.commons.csv.CSVFormat;
import org.apache.commons.csv.CSVRecord;
import static org.jlinalg.cli.AnalysisFileSupport.*;

/** A single count per phenotype, with one measured area per gland. */
final class GlandMeasurements {
    private GlandMeasurements() {}
    private static final List<String> PANELS = List.of("CD3+ CD4- CD8- TCRgd-", "CD3+ CD4+ TCRgd- CD8-",
            "CD3+ CD8+ TCRgd- CD4-", "CD3+ TCRgd+ CD4- CD8-", "NA");
    record Id(String image, String gland) {}
    record Entry(boolean control, double area, Map<String,Long> counts) {}

    static Map<Id,Entry> read(Path path, String format) throws IOException {
        var rows = new LinkedHashMap<Id,Entry>();
        switch (format) {
            case "r046" -> readCsv(path, rows);
            case "tsv" -> readLong(path, rows);
            default -> throw new IOException("Choose --format r046 or tsv");
        }
        if (rows.isEmpty()) throw new IOException("No gland observations");
        var expected = rows.values().iterator().next().counts.keySet();
        for (var entry : rows.entrySet()) {
            if (!entry.getValue().counts.keySet().equals(expected))
                throw new IOException("Incomplete phenotype grid at " + entry.getKey() + ". Supply explicit zeros for measured zero counts");
        }
        return rows;
    }

    private static void readLong(Path path, Map<Id,Entry> rows) throws IOException {
        try (var data = open(path,"image","gland","group","area_um2","phenotype","count")) {
            for (CSVRecord row : data) {
                Id id = new Id(label(row,"image"),label(row,"gland"));
                boolean control = switch (label(row,"group")) {
                    case "control" -> true;
                    case "MUC6+" -> false;
                    default -> throw new IOException("Expected control or MUC6+ for " + id);
                };
                double area = area(row);
                Entry e = rows.computeIfAbsent(id, k -> new Entry(control,area,new TreeMap<>()));
                if (control != e.control || area != e.area)
                    throw new IOException("Conflicting group or area for " + id);
                String phenotype = label(row,"phenotype");
                if (e.counts.putIfAbsent(phenotype,count(row,"count")) != null)
                    throw new IOException("Duplicate phenotype " + phenotype + " for " + id);
            }
        }
    }

    private static void readCsv(Path path, Map<Id,Entry> rows) throws IOException {
        try (var data = open(path,CSVFormat.RFC4180,"image_name","roi_id","Text","area_um2")) {
            var keys = data.getHeaderNames().stream().filter(k -> k.startsWith("counts_")).toList();
            if (keys.size()!=PANELS.size() || !PANELS.stream().allMatch(p -> keys.contains("counts_"+p)))
                throw new IOException("Supply the five original R046 counts_ columns");
            for (CSVRecord row : data) {
                Id id = new Id(label(row,"image_name"),label(row,"roi_id"));
                String text = label(row,"Text");
                boolean control = text.contains("control");
                if (!control && !text.startsWith("MUC6_"))
                    throw new IOException("Unrecognized R046 gland label for " + id);
                var counts = new LinkedHashMap<String,Long>();
                for (String p : PANELS) counts.put(p,count(row,"counts_"+p));
                counts.put("cell_all",counts.values().stream().mapToLong(Long::longValue).sum());
                counts.put("Tcell_all",PANELS.subList(1,4).stream().mapToLong(counts::get).sum());
                if (rows.putIfAbsent(id,new Entry(control,area(row),counts))!=null)
                    throw new IOException("Duplicate region " + id);
            }
        }
    }

    private static String label(CSVRecord row,String key) throws IOException {
        String s = field(row,key);
        if (!s.equals(s.strip()) || s.chars().anyMatch(Character::isISOControl))
            throw new IOException("Check whitespace in " + key + " at row " + row.getRecordNumber());
        return s;
    }

    private static double area(CSVRecord row) throws IOException {
        double value = number(field(row,"area_um2"),"area_um2");
        if (value<=0) throw new IOException("Expected positive area_um2 at row " + row.getRecordNumber());
        return value;
    }

    private static long count(CSVRecord row,String key) throws IOException {
        String s = field(row,key);
        if (s.matches("[0-9]+")) {
            try { return Integer.parseInt(s); } catch (NumberFormatException ignored) { }
        }
        throw new IOException("Expected nonnegative 32-bit integer " + key + " at row " + row.getRecordNumber());
    }
}
