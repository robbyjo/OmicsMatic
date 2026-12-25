/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPOutputStream;
import org.apache.commons.csv.CSVRecord;
import org.jlinalg.cli.AnalysisFileSupport.Pin;
import org.jlinalg.cli.VariantScoreAnalysis.TableWriter;
import static org.jlinalg.cli.VariantScoreAnalysis.output;
import static org.jlinalg.cli.PhmTables.field;

/** Offline pixel-level IMC quality control on raw, aligned grayscale TIFF planes. */
final class ImcSnr {
    private ImcSnr() {}

    private record Page(Path file, int index) {
        static Page parse(Path root, CSVRecord row, String file, String index) throws IOException {
            return new Page(root.resolve(field(row,file)).normalize(),
                    PhmTables.positive(field(row,index),index));
        }

        CellProfilerTiff read(Map<Path,Pin> pins) throws IOException {
            if (!pins.containsKey(file)) pins.put(file, Pin.read(file));
            try {
                return CellProfilerTiff.read(file,index);
            } catch (IOException | RuntimeException ex) {
                throw new IOException("Check TIFF " + file + " page " + index + " (" + ex.getMessage() + ")", ex);
            }
        }
    }

    private record Plane(String id, String marker, Page image, Page mask) {}
    private record Geometry(int width, int height, Page mask) {}

    private static List<Plane> readPlanes(Path input) throws IOException {
        var planes = new ArrayList<Plane>();
        var seen = new HashMap<String,Set<String>>();
        try (var t = PhmTables.open(input,"image_id","marker","image","page")) {
            boolean masks = t.getHeaderMap().containsKey("mask");
            if (masks != t.getHeaderMap().containsKey("mask_page"))
                throw new IOException("Include both mask and mask_page or omit both");
            Path root = input.getParent();
            for (var row : t) {
                String id = field(row,"image_id"), marker = field(row,"marker");
                if (!seen.computeIfAbsent(id,k -> new HashSet<>()).add(marker))
                    throw new IOException("Duplicate image_id and marker " + id + " / " + marker);
                planes.add(new Plane(id,marker,Page.parse(root,row,"image","page"),
                        masks ? Page.parse(root,row,"mask","mask_page") : null));
            }
        }
        if (planes.isEmpty()) throw new IOException("Supply at least one TIFF plane");
        return planes;
    }

    private static TableWriter cellTable(Path dir) throws IOException {
        var stream = new GZIPOutputStream(Files.newOutputStream(dir.resolve("cells.tsv.gz")),65536);
        var table = new TableWriter(new BufferedWriter(new OutputStreamWriter(stream,StandardCharsets.UTF_8),65536));
        try {
            table.printRecord("image_id","marker","cell_id","threshold","pixels","signal_pixels","noise_pixels",
                    "signal_mean","noise_mean","snr","status");
            return table;
        } catch (IOException ex) {
            table.close();
            throw ex;
        }
    }

    private static void warn(String name, Map<String,Long> counts, List<String> warnings) {
        if (counts.keySet().stream().anyMatch(k -> !k.equals("OK")))
            warnings.add("WARNING. " + name + " " + counts + ". Inspect status before interpreting SNR. "
                    + "Check uniform channels, label alignment and zero backgrounds. "
                    + "NaN indicates an undefined split or missing group, Inf indicates zero noise mean.");
    }

    static void run(Map<String,String> options, Path dir, Map<String,Object> manifest,
                    List<String> warnings) throws IOException {
        var source = AnalysisFileSupport.input(options,"input");
        var requests = readPlanes(source.path());
        var pins = new LinkedHashMap<Path,Pin>();
        var geometries = new HashMap<String,Geometry>();
        var summaries = new LinkedHashMap<String,ImcPixelStats.Marker>();
        var planeCounts = new TreeMap<String,Long>();
        var cellCounts = new TreeMap<String,Long>();
        var emptyMasks = new HashSet<String>();
        boolean masked = requests.get(0).mask != null;
        try (var planes = output(dir,"planes.tsv","image_id","marker","threshold","pixels","signal_pixels",
                     "noise_pixels","signal_mean","noise_mean","snr","status");
             var cells = masked ? cellTable(dir) : null;
             var markers = output(dir,"markers.tsv","marker","images","finite","mean_snr","log2_mean_snr",
                     "finite_mean_snr","mean_signal","log2_mean_signal")) {
            Geometry cached = null;
            ImcPixelStats.Mask labels = null;
            for (var r : requests) {
                var image = r.image.read(pins);
                var geometry = new Geometry(image.width(),image.height(),r.mask);
                var previous = geometries.putIfAbsent(r.id,geometry);
                if (previous != null && !previous.equals(geometry))
                    throw new IOException("Keep dimensions and mask page consistent across markers for " + r.id);
                if (masked && !geometry.equals(cached)) {
                    var mask = r.mask.read(pins);
                    if (mask.width() != image.width() || mask.height() != image.height())
                        throw new IOException("Align mask dimensions with the image for " + r.id);
                    labels = new ImcPixelStats.Mask(mask.labels());
                    cached = geometry;
                }
                if (masked && labels.labels.length == 0) emptyMasks.add(r.id);
                var summary = summaries.computeIfAbsent(r.marker,k -> new ImcPixelStats.Marker());
                try {
                    ImcPixelStats.measure(r.id,r.marker,image.samples(),labels,summary,planes,cells,planeCounts,cellCounts);
                } catch (IllegalArgumentException ex) {
                    throw new IOException("Check " + r.id + " / " + r.marker + ". " + ex.getMessage(),ex);
                }
            }
            for (var item : summaries.entrySet()) item.getValue().write(item.getKey(),markers);
        }
        Map<String,String> files = new LinkedHashMap<>();
        for (Pin pin : pins.values()) {
            pin.check();
            files.put(pin.path().toString(),pin.sha256());
        }
        source.check();
        manifest.put("input_sha256",source.sha256());
        manifest.put("tiff_sha256",files);
        manifest.put("threshold_scope","whole image per marker, EBImage 4.52.0 profile, 65536 levels");
        manifest.put("images",geometries.size());
        manifest.put("plane_status",planeCounts);
        if (masked) manifest.put("cell_status",cellCounts);
        if (!emptyMasks.isEmpty())
            warnings.add("WARNING. No labeled objects in " + emptyMasks.size() + " images. Check the mask pages.");
        warn("Planes",planeCounts,warnings);
        warn("Cell-marker pairs",cellCounts,warnings);
    }
}
