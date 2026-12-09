/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.NoSuchFileException;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;
import javax.imageio.ImageIO;
import javax.imageio.plugins.tiff.TIFFDirectory;
import javax.imageio.stream.FileImageInputStream;

/** Remeasure the rectangular Shapes saved in an unmodified native Image Studio Acquisition folder. */
final class ImageStudioAcquisition {
    private ImageStudioAcquisition() {}

    static VariantScoreAnalysis.Unavailable unsupported(String message) {
        return new VariantScoreAnalysis.Unavailable(message + ". Export calibrated channel pixels and ROIs for image-studio measure, or a computed Western Bands table for image-studio normalize");
    }

    private static String required(Map<String,String> values, String key) throws IOException {
        String s = values.get(key);
        if (s == null || s.isBlank()) throw new IOException("Missing acquisition field " + key);
        return s;
    }

    private static Map<String,String> metadata(Path file) throws IOException {
        var values = new LinkedHashMap<String,String>();
        try (var in = Files.newBufferedReader(file)) {
            String line;
            while ((line = in.readLine()) != null) {
                int equal = line.indexOf('=');
                if (equal < 1) continue;
                String key = line.substring(0,equal).strip();
                if (values.putIfAbsent(key,line.substring(equal+1).strip()) != null) throw new IOException("Duplicate acquisition field " + key);
            }
        }
        if (!"LI-COR Image Studio Acquisition File".equals(values.get("FileType")) || !"ACQ VERSION 2.0".equals(values.get("FileVersion")))
            throw unsupported("Unrecognized acquisition format");
        if (!"Shapes".equals(values.get("AnalysisType"))) throw unsupported("This acquisition has no supported saved Shapes analysis");
        if (!values.getOrDefault("Orientation","").isEmpty() || !values.getOrDefault("ImageModifications","").isEmpty())
            throw unsupported("This acquisition has a saved orientation or image modification");
        return values;
    }

    private static Path member(Path folder, String name) throws IOException {
        if (name.isBlank() || name.contains("/") || name.contains("\\") || name.contains(":") || name.equals("..") || name.equals("."))
            throw new IOException("Invalid acquisition member filename");
        Path path = folder.resolve(name).toRealPath();
        if (!folder.equals(path.getParent()) || !Files.isRegularFile(path)) throw new IOException("Invalid acquisition member " + name);
        return path;
    }

    private static String encoding(Path path, String declared) throws IOException {
        try (var input = new FileImageInputStream(path.toFile())) {
            var readers = ImageIO.getImageReaders(input);
            if (!readers.hasNext()) throw new IOException("Cannot identify acquisition TIFF " + path.getFileName());
            var reader = readers.next();
            try {
                if (!reader.getFormatName().equalsIgnoreCase("tiff") && !reader.getFormatName().equalsIgnoreCase("tif")) throw new IOException("Acquisition channel is not TIFF");
                reader.setInput(input,false,false);
                if (reader.getNumImages(true) != 1) throw unsupported("Choose an explicit page for a multi-page channel");
                var tags = TIFFDirectory.createFromMetadata(reader.getImageMetadata(0));
                var field = tags.getTIFFField(339);
                int format = field == null ? 1 : field.getAsInt(0);
                var bits = tags.getTIFFField(258);
                if (bits == null) throw new IOException("Missing TIFF BitsPerSample");
                if (format == 3) return bits.getAsInt(0) == 16 ? "binary16" : "linear";
                if (declared == null) throw new VariantScoreAnalysis.Unavailable("Integer acquisition pixels have ambiguous intensity encoding. Confirm the instrument export, then provide --encoding linear or --encoding binary16-bits");
                return declared;
            } finally {
                reader.dispose();
            }
        }
    }

    static int run(String[] args, PrintStream out, PrintStream err) {
        try {
            var opts = FollowupSupport.options(args,Set.of("directory","encoding","out"));
            return VariantScoreAnalysis.execute("image-studio","acquisition",opts,out,err,(dir, manifest, warnings) -> {
                Path folder = Path.of(FollowupSupport.required(opts,"directory")).toRealPath();
                if (!Files.isDirectory(folder)) throw new IOException("--directory requires an extracted acquisition folder");
                String override = opts.get("encoding");
                if (override != null && !Set.of("linear","binary16-bits").contains(override))
                    throw new IOException("--encoding must be linear or binary16-bits for integer channels");
                List<Path> candidates;
                try (var files = Files.list(folder)) {
                    candidates = files.filter(p -> p.getFileName().toString().endsWith("_acq.txt")).limit(2).toList();
                }
                if (candidates.isEmpty()) throw new NoSuchFileException("No *_acq.txt in " + folder);
                if (candidates.size() != 1) throw new IOException("Select one acquisition folder containing one *_acq.txt");
                var inputs = new ImageStudioRegions.Inputs();
                String file = candidates.get(0).getFileName().toString();
                var meta = metadata(inputs.track(member(folder,file)));
                String id = required(meta,"ImageId");
                Path shapes = inputs.track(member(folder,file.substring(0,file.length()-8) + "_shape.txt"));
                var names = Arrays.stream(required(meta,"ChannelNames").split(",",-1)).map(String::strip).toList();
                var paths = Arrays.stream(required(meta,"ChannelFileNames").split(",",-1)).map(String::strip).toList();
                if (names.size() != paths.size() || names.contains("") || new HashSet<>(names).size() != names.size())
                    throw new IOException("Acquisition channel names and filenames are inconsistent");
                try (var table = VariantScoreAnalysis.output(dir,"channels.tsv","channel","path","page","encoding")) {
                    for (int i = 0; i < names.size(); i++) {
                        Path path = inputs.track(member(folder,paths.get(i)));
                        table.printRecord(names.get(i),path,1,encoding(path,override));
                    }
                }
                ImageStudioSavedShapes.export(shapes,dir,id,Set.copyOf(names));
                String mode = switch (required(meta,"BackgroundMethod")) {
                    case "Average" -> "average";
                    case "Median" -> "median";
                    case "None" -> "none";
                    default -> throw unsupported("Saved Shapes background method requires manual export");
                };
                String sides = "all";
                int width = 0;
                if (!mode.equals("none")) {
                    sides = switch (required(meta,"BackgroundSegments")) {
                        case "Top/Bottom" -> "top-bottom";
                        case "Left/Right" -> "left-right";
                        case "All" -> "all";
                        default -> throw unsupported("Saved background segments are unrecognized");
                    };
                    width = Integer.parseInt(required(meta,"BackgroundWidth"));
                    if (width < 1 || width > 5) throw unsupported("Saved background width is outside the supported range 1 through 5");
                } else {
                    warnings.add("Saved background None leaves Signal undefined. Total contains the uncorrected pixel sum.");
                }
                String name = meta.getOrDefault("ImageName",id);
                var measured = ImageStudioRegions.measure(dir.resolve("channels.tsv"),dir.resolve("regions.tsv"),inputs,mode,width,sides);
                var renamed = measured.stream().map(b -> new ImageStudioBands.Band(
                        new ImageStudioBands.Key(name,b.key().lane(),b.key().band(),b.key().channel()),
                        b.area(),b.total(),b.min(),b.max(),b.background(),b.signal())).toList();
                ImageStudioBands.write(dir,renamed,null,true,warnings);
                manifest.put("acquisition_id",id);
                manifest.put("geometry","Saved rectangular Shapes, top-left origin, half-open bounds; band is the saved shape ID");
                manifest.put("background",mode);
                manifest.put("border_width",width);
                manifest.put("border_sides",sides);
                manifest.put("source_files_sha256",inputs.verify());
                manifest.put("band_rows",measured.size());
            });
        } catch (IllegalArgumentException e) {
            err.println("FAIL2. " + e.getMessage() + ". See image-studio --help.");
            return 2;
        }
    }
}
