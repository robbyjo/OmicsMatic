/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import io.jhdf.HdfFile;
import io.jhdf.api.Dataset;
import io.jhdf.api.Group;
import java.awt.Rectangle;
import java.io.IOException;
import java.nio.file.*;
import java.util.*;
import javax.imageio.ImageIO;
import org.apache.commons.csv.CSVFormat;
import org.apache.commons.csv.CSVRecord;

/** Inspect scientific output payloads, including empty object tables and exported multichannel images. */
final class CellProfilerExports {
    private CellProfilerExports() { }

    static List<Map<String,Object>> audit(Path root) throws IOException {
        var results=new ArrayList<Map<String,Object>>();
        boolean measured=false;
        try (var paths=Files.walk(root)) {
            for (Path p:paths.sorted().toList()) {
                if (Files.isSymbolicLink(p)) throw new IOException("Export contains a symbolic link: "+p);
                if (p.equals(root) || Files.isDirectory(p)) continue;
                if (!Files.isRegularFile(p)) throw new IOException("Unsupported special file in exports: "+p);
                String name=p.getFileName().toString().toLowerCase(Locale.ROOT);
                Map<String,Object> details;
                if (name.matches(".*\\.(tiff?|png|jpe?g|bmp|gif)$")) details=image(p);
                else if (name.matches(".*\\.(csv|tsv|txt)$")) details=table(p);
                else if (name.matches(".*\\.(h5|hdf5)$")) details=measurements(p);
                else details=Map.of("kind","other","scientific",false);
                var entry=new LinkedHashMap<>(details);
                entry.put("file",root.relativize(p).toString()); entry.put("bytes",Files.size(p));
                results.add(entry); measured|=Boolean.TRUE.equals(entry.get("scientific"));
            }
        }
        if (!measured) throw new IOException("No verified image or measurement result. Enable SaveImages or ExportToSpreadsheet for the intended endpoints and confirm that the supplied files matched NamesAndTypes.");
        return results;
    }

    static void publish(Path exports,Path transaction) throws IOException {
        Path target=transaction.resolve("results");
        try {
            Files.move(exports,target,StandardCopyOption.ATOMIC_MOVE);
        } catch (AtomicMoveNotSupportedException differentStore) {
            Path copy=Files.createTempDirectory(transaction,".copy-");
            try {
                try (var tree=Files.walk(exports)) {
                    for (Path item:(Iterable<Path>)tree::iterator) {
                        if (item.equals(exports)) continue;
                        Path next=copy.resolve(exports.relativize(item));
                        if (Files.isDirectory(item)) Files.createDirectory(next);
                        else Files.copy(item,next);
                    }
                }
                Files.move(copy,target);
            } finally {
                if (Files.exists(copy)) PredictDbTraining.remove(copy);
            }
        }
    }

    private static Map<String,Object> image(Path p) throws IOException {
        try (var input=ImageIO.createImageInputStream(p.toFile())) {
            if (input==null) throw new IOException("Unreadable image export: "+p);
            var readers=ImageIO.getImageReaders(input);
            if (!readers.hasNext()) throw new IOException("Unrecognized image export: "+p);
            var reader=readers.next();
            try {
                reader.setInput(input);
                int pages=reader.getNumImages(true);
                if (pages<1) throw new IOException("Empty image export: "+p);
                int width=reader.getWidth(0),height=reader.getHeight(0);
                var params=reader.getDefaultReadParam();
                for (int page=0;page<pages;page++) {
                    params.setSourceRegion(new Rectangle(reader.getWidth(page)-1,reader.getHeight(page)-1,1,1));
                    if (reader.read(page,params).getWidth()!=1) throw new IOException("Could not decode image plane: "+p);
                }
                return Map.of("kind","image","scientific",true,"width",width,"height",height,"planes",pages);
            } finally { reader.dispose(); }
        }
    }

    private static boolean feature(List<String> names) {
        return names.stream().anyMatch(s->s.startsWith("Intensity_") || s.startsWith("AreaShape_") ||
                s.startsWith("Count_") || s.startsWith("Neighbors_") || s.startsWith("Texture_") ||
                s.startsWith("Granularity_") || s.startsWith("Correlation_") ||
                s.equals("ObjectNumber") || s.equals("Number_Object_Number"));
    }

    private static Map<String,Object> table(Path p) throws IOException {
        char delimiter;
        try (var source=Files.newBufferedReader(p)) {
            String first=source.readLine();
            if (first==null) return Map.of("kind","empty-text","scientific",false);
            delimiter=first.indexOf('\t')>=0?'\t':',';
        }
        var format=CSVFormat.DEFAULT.builder().setDelimiter(delimiter).get();
        try (var input=Files.newBufferedReader(p); var parser=format.parse(input)) {
            var iterator=parser.iterator();
            if (!iterator.hasNext()) return Map.of("kind","empty-text","scientific",false);
            List<String> columns=iterator.next().toList(); long rows=0;
            // Combined-object tables have an additional object-name header before the measurement names.
            if (!feature(columns) && iterator.hasNext()) {
                var second=iterator.next().toList();
                if (feature(second)) columns=second;
                else rows=1;
            }
            boolean measurement=feature(columns);
            int image=columns.indexOf("ImageNumber"), object=columns.indexOf("ObjectNumber");
            var observedImages=new HashSet<Long>();
            long objectRows=0,finiteObservations=0;
            var numeric=new ArrayList<Integer>();
            for (int i=0;i<columns.size();i++) if (feature(List.of(columns.get(i)))) numeric.add(i);
            while (iterator.hasNext()) {
                CSVRecord record=iterator.next();
                if (measurement && record.size()!=columns.size()) throw new IOException("Inconsistent exported table row in "+p);
                if (measurement) {
                    if (image>=0) observedImages.add(positiveIndex(p,record.get(image)));
                    if (object>=0 && !record.get(object).isBlank()) {positiveIndex(p,record.get(object));objectRows++;}
                    for (int i:numeric) {
                        String raw=record.get(i).strip();
                        if (raw.isEmpty() || raw.equalsIgnoreCase("nan") || raw.equalsIgnoreCase("na") ||
                                raw.equalsIgnoreCase("inf") || raw.equalsIgnoreCase("-inf")) continue;
                        try {if (Double.isFinite(Double.parseDouble(raw))) finiteObservations++;}
                        catch (NumberFormatException bad) {throw new IOException("Nonnumeric "+columns.get(i)+" in "+p+": "+raw,bad);}
                    }
                }
                rows++;
            }
            return Map.of("kind","table","columns",columns,"rows",rows,"distinct_image_sets",observedImages.size(),
                    "object_rows",objectRows,"finite_observations",finiteObservations,"scientific",measurement && rows>0);
        }
    }

    private static long positiveIndex(Path p,String text) throws IOException {
        try {
            double v=Double.parseDouble(text);
            if (v>=1 && v<Long.MAX_VALUE && v==Math.rint(v)) return (long)v;
        } catch (NumberFormatException invalid) {throw new IOException("Invalid image/object number in "+p+": "+text,invalid);}
        throw new IOException("Invalid image/object number in "+p+": "+text);
    }

    private static Map<String,Object> measurements(Path p) throws IOException {
        try (var hdf=new HdfFile(p.toFile())) {
            if (!(hdf.getChildren().get("Measurements") instanceof Group runs))
                return Map.of("kind","hdf5","scientific",false);
            int observed=0; long entries=0;
            for (var run:runs.getChildren().values()) if (run instanceof Group group) {
                for (var object:group.getChildren().entrySet()) {
                    if (object.getKey().equals("Experiment") || !(object.getValue() instanceof Group obj)) continue;
                    for (var item:obj.getChildren().entrySet()) {
                        if (!feature(List.of(item.getKey())) || !(item.getValue() instanceof Group variable)) continue;
                        if (variable.getChildren().get("data") instanceof Dataset data && data.getSize()>0) {
                            entries=Math.addExact(entries,data.getSize()); observed++;
                        }
                    }
                }
            }
            return Map.of("kind","measurement-hdf5","observed_features",observed,"measurement_values",entries,
                    "scientific",observed>0);
        }
    }
}
