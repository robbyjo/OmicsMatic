/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import com.google.gson.GsonBuilder;
import io.jhdf.HdfFile;
import io.jhdf.api.Attribute;
import io.jhdf.api.Dataset;
import io.jhdf.api.Group;
import io.jhdf.api.Node;
import io.jhdf.object.datatype.FixedPoint;
import io.jhdf.object.datatype.FloatingPoint;
import io.jhdf.object.datatype.StringData;
import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.NoSuchFileException;
import java.nio.file.Path;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;

final class ImarisImageExport {
    static final Set<String> OPTIONS = Set.of("input","out","resolution","timepoint","channel","projection");
    static final String HELP = """
            imaris export-image --input FILE.ims --out NEW [--resolution 0 --timepoint 0 --channel 0]
              [--projection stack|max]   Each index starts at zero. The default is a full Z stack.
              Writes image.tif and image-metadata.json. Large stacks use BigTIFF.
            """;
    private ImarisImageExport() {}

    static void run(Map<String,String> opts, Path dir, Map<String,Object> manifest, List<String> warnings)
            throws IOException {
        Path file = Path.of(FollowupSupport.required(opts,"input"));
        if (!Files.exists(file)) throw new NoSuchFileException(file.toString());
        int level = index(opts,"resolution"), time = index(opts,"timepoint"), channel = index(opts,"channel");
        String projection = opts.getOrDefault("projection","stack");
        if (!projection.equals("stack") && !projection.equals("max"))
            throw new IOException("Choose stack or max for --projection");
        try (HdfFile hdf = new HdfFile(file)) {
            String imageGroup = text(hdf, "DataSetDirectoryName");
            String infoGroup = text(hdf, "DataSetInfoDirectoryName");
            Group dataRoot = group(hdf, imageGroup.isBlank() ? "DataSet" : imageGroup);
            if (dataRoot == null)
                throw new IOException("Missing the IMS DataSet group; supply an Imaris 5.5 HDF5 image");
            Group info = group(hdf, infoGroup.isBlank() ? "DataSetInfo" : infoGroup);
            Group resolution = group(dataRoot,"ResolutionLevel " + level);
            if (resolution == null) resolution = group(dataRoot,"Resolution Level " + level);
            if (resolution == null) throw new IOException("No resolution " + level + " in the selected IMS");
            Group t = group(resolution,"TimePoint " + time);
            if (t == null) throw new IOException("No timepoint " + time + " at resolution " + level);
            Group c = group(t,"Channel " + channel);
            if (c == null) throw new IOException("No channel " + channel + " at the selected timepoint and resolution");
            if (!(c.getChildren().get("Data") instanceof Dataset data))
                throw new IOException("Missing image Data array at " + c.getPath());
            int bytes = data.getDataType().getSize();
            boolean floating = data.getDataType() instanceof FloatingPoint;
            boolean uint = data.getDataType() instanceof FixedPoint f && !f.isSigned()
                    && f.getBitOffset() == 0 && f.getBitPrecision() == 8 * bytes;
            if (!((uint && (bytes == 1 || bytes == 2 || bytes == 4)) || (floating && bytes == 4)))
                throw new VariantScoreAnalysis.Unavailable("Unsupported image sample type at " + data.getPath()
                        + "; supply IMS uint8, uint16, uint32 or float32 pixels");
            long[] stored = data.getDimensionsAsLong();
            if (stored.length != 3) throw new IOException("Expected Z,Y,X image dimensions at " + data.getPath());
            Group image = group(info,"Image");
            int[] dimensions = new int[3];
            for (int i = 0; i < 3; i++) {
                String axis = "XYZ".substring(i,i+1);
                String extent = text(c,"ImageSize" + axis);
                if (extent.isEmpty() && level == 0) extent = text(image,axis);
                if (extent.isEmpty()) throw new IOException("Missing logical ImageSize" + axis + " at " + c.getPath());
                int size = Integer.parseInt(extent);
                if (size < 1 || size > stored[2-i])
                    throw new IOException("Invalid logical ImageSize" + axis + " " + size + " for stored extent " + stored[2-i]);
                dimensions[i] = size;
            }
            Map<String,Object> metadata = new LinkedHashMap<>();
            metadata.put("hdf5_dataset",data.getPath());
            metadata.put("resolution",level);
            metadata.put("timepoint",time);
            metadata.put("channel",channel);
            metadata.put("projection",projection);
            metadata.put("source_size_xyz",dimensions);
            metadata.put("storage_shape_zyx",stored);
            metadata.put("pixel_type",(floating ? "float" : "uint") + bytes * 8);
            metadata.put("channel_attributes",attributes(group(info,"Channel " + channel),
                    "Name","Description","Color","ColorMode","ColorRange","ColorOpacity",
                    "LSMEmissionWavelength","LSMExcitationWavelength"));
            metadata.put("image_attributes",attributes(image,"Name","Description","RecordingDate","Unit",
                    "ExtMin0","ExtMin1","ExtMin2","ExtMax0","ExtMax1","ExtMax2"));
            String instant = text(group(info,"TimeInfo"),"TimePoint" + (time + 1L));
            if (!instant.isBlank()) metadata.put("timepoint_timestamp",instant);
            if (instant.isBlank()) warnings.add("The IMS has no timestamp for the selected timepoint. Its zero-based index is recorded.");
            calibration(image,dimensions,metadata,warnings);
            boolean maximum = projection.equals("max");
            var layout = ImarisImageTiff.write(dir.resolve("image.tif"),data,dimensions[0],dimensions[1],
                    dimensions[2],bytes,floating,maximum);
            metadata.put("output_size_xyz",new int[]{dimensions[0],dimensions[1],maximum ? 1 : dimensions[2]});
            metadata.put("tiff_format",layout.big() ? "BigTIFF" : "TIFF");
            String json = new GsonBuilder().disableHtmlEscaping().setPrettyPrinting().create().toJson(metadata);
            Files.writeString(dir.resolve("image-metadata.json"),json + "\n");
            manifest.put("image_dataset",data.getPath());
            manifest.put("image_metadata","image-metadata.json");
        }
    }

    private static int index(Map<String,String> opts, String key) throws IOException {
        int value = Integer.parseInt(opts.getOrDefault(key,"0"));
        if (value < 0) throw new IOException("--" + key + " must be a nonnegative integer");
        return value;
    }

    private static Group group(Group parent, String key) {
        return parent != null && parent.getChildren().get(key) instanceof Group g ? g : null;
    }

    private static String text(Node node, String key) {
        Attribute a = node == null ? null : node.getAttributes().get(key);
        if (a == null) return "";
        if (a.getDataType() instanceof StringData && a.getDataType().getSize() == 1) {
            var b = a.getBuffer().duplicate();
            byte[] raw = new byte[b.remaining()];
            b.get(raw);
            int length = 0;
            while (length < raw.length && raw[length] != 0) length++;
            return new String(raw,0,length,StandardCharsets.UTF_8).strip();
        }
        Object v = a.getData();
        if (v instanceof String[] parts) return String.join("",parts).strip();
        if (v instanceof byte[] raw) return new String(raw,StandardCharsets.UTF_8).replace("\u0000","").strip();
        return String.valueOf(v).strip();
    }

    private static Map<String,String> attributes(Group group, String... keys) {
        Map<String,String> result = new LinkedHashMap<>();
        for (String key : keys) {
            String value = text(group,key);
            if (!value.isBlank()) result.put(key,value);
        }
        return result;
    }

    private static void calibration(Group image, int[] dimensions, Map<String,Object> metadata, List<String> warnings) {
        double[] origin = new double[3], spacing = new double[3];
        try {
            for (int i = 0; i < 3; i++) {
                origin[i] = Double.parseDouble(text(image,"ExtMin" + i));
                double upper = Double.parseDouble(text(image,"ExtMax" + i));
                spacing[i] = (upper - origin[i]) / dimensions[i];
                if (!Double.isFinite(origin[i]) || !Double.isFinite(spacing[i]) || spacing[i] <= 0)
                    throw new NumberFormatException();
            }
        } catch (NumberFormatException invalid) {
            warnings.add("Spatial extents are missing or invalid. Use the raw image attributes for calibration.");
            return;
        }
        metadata.put("lower_edge_xyz",origin);
        metadata.put("voxel_spacing_xyz",spacing);
        String unit = text(image,"Unit");
        if (unit.isBlank()) warnings.add("The IMS omits the unit of its spatial coordinates. Confirm the unit before measuring distances.");
        else metadata.put("spatial_unit",unit);
    }
}
