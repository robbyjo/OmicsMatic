/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;
import org.apache.commons.csv.CSVRecord;

final class ImageStudioBands {
    private ImageStudioBands() {}

    record Key(String image, String lane, String band, String channel) {}
    record Band(Key key, int area, double total, double min, double max, double background, double signal) {}
    private record Lane(String image, String name) {}

    static String field(CSVRecord row, String column) throws IOException {
        String value = row.get(column).strip();
        if (value.isEmpty()) throw new IOException("Missing " + column + " in table row " + row.getRecordNumber());
        return value;
    }

    static List<Band> read(Path path) throws IOException {
        var bands = new ArrayList<Band>();
        try (var table = IntogenTables.open(path, List.of())) {
            boolean vendor = table.getHeaderMap().containsKey("Image Name");
            String[] columns = vendor ? new String[]{"Image Name", "Lane Name", "Name", "Channel", "Signal"}
                    : new String[]{"image", "lane", "band", "channel", "signal"};
            for (String column : columns)
                if ((vendor || !column.equals("image")) && !table.getHeaderMap().containsKey(column))
                    throw new IOException("Band table requires column " + column);
            for (var row : table) {
                var key = new Key(row.isMapped(columns[0]) ? field(row, columns[0]) : "image",
                        field(row, columns[1]), field(row, columns[2]), field(row, columns[3]));
                double signal = IntogenTables.numeric(row.get(columns[4]));
                if (Double.isInfinite(signal)) throw new IOException("Infinite input signal for " + key);
                bands.add(new Band(key, 0, Double.NaN, Double.NaN, Double.NaN, Double.NaN, signal));
            }
        }
        return bands;
    }

    static void write(Path output, List<Band> bands, String reference, boolean measured, List<String> warnings) throws IOException {
        if (bands.isEmpty()) throw new IOException("No band rows. Supply at least one band");
        var keys = new HashSet<Key>();
        var references = new HashMap<Lane,List<Double>>();
        for (var band : bands) {
            Key key = band.key();
            if (!keys.add(key)) throw new IOException("Duplicate image, lane, band and channel: " + key);
            if (key.channel().equals(reference))
                references.computeIfAbsent(new Lane(key.image(),key.lane()), k -> new ArrayList<>()).add(band.signal());
        }
        var maxima = new HashMap<String,Double>();
        references.forEach((lane, values) -> {
            if (values.size()==1 && Double.isFinite(values.get(0))) maxima.merge(lane.image(),values.get(0),Math::max);
        });
        var invalid = new LinkedHashSet<Lane>();
        var columns = new ArrayList<>(List.of("image", "lane", "band", "channel"));
        if (measured) columns.addAll(List.of("area", "total", "min", "max", "mean", "background"));
        columns.add("signal");
        if (reference != null) columns.addAll(List.of("normalization_factor", "normalized_signal"));
        try (var table = VariantScoreAnalysis.output(output,"bands.tsv",columns.toArray(String[]::new))) {
            for (var band : bands) {
                var key = band.key();
                var fields = new ArrayList<Object>(List.of(key.image(), key.lane(), key.band(), key.channel()));
                if (measured) fields.addAll(List.of(band.area(),band.total(),band.min(),band.max(),band.total()/band.area(),band.background()));
                fields.add(band.signal());
                if (reference != null) {
                    var lane = new Lane(key.image(), key.lane());
                    var values = references.getOrDefault(lane, List.of());
                    double maximum = maxima.getOrDefault(key.image(), Double.NaN);
                    double factor = values.size()==1 && maximum!=0 ? values.get(0)/maximum : Double.NaN;
                    if (!Double.isFinite(factor)) factor = Double.NaN;
                    double normalized = factor==0 ? Double.NaN : band.signal()/factor;
                    if (!Double.isFinite(normalized)) normalized = Double.NaN;
                    if (!Double.isFinite(factor) || factor==0) invalid.add(lane);
                    fields.add(factor);
                    fields.add(normalized);
                }
                table.printRecord(fields.toArray());
            }
        }
        if (!invalid.isEmpty()) warnings.add("Normalization unavailable in " + invalid.size() +
                " lane(s). Supply exactly one finite, nonzero reference band in each lane and a nonzero maximum singleton signal within its image. Undefined values are written as NaN.");
        if (!measured && bands.stream().anyMatch(b -> Double.isNaN(b.signal())))
            warnings.add("The exported input contains undefined signals. Review the original image analysis before interpreting the affected bands.");
    }
}
