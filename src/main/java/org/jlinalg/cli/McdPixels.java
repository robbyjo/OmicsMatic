/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.*;
import java.nio.channels.FileChannel;
import java.nio.file.Path;
import java.util.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;
import org.jlinalg.cli.McdSchema.Acquisition;

/** Dense planar images from interleaved Fluidigm MCD float records. */
final class McdPixels {
    private McdPixels() {}

    static void inventory(Path path,Path dir,Map<String,Object> manifest,List<String> warnings) throws IOException {
        List<Acquisition> records=McdSchema.read(path);
        try (var fields=output(dir,"acquisitions.tsv","acquisition_id","slide_id","roi_id","width","height",
                    "channels","pitch_x","pitch_y","start_offset","end_offset");
             var layout=output(dir,"channels.tsv","acquisition_id","page","metal_tag","label")) {
            for (var a:records) {
                fields.printRecord(a.id(),a.slide(),a.roi(),a.width(),a.height(),a.channels().size(),a.pitchX(),
                        a.pitchY(),a.start(),a.end());
                int page=0;
                for (var c:a.channels()) layout.printRecord(a.id(),++page,c.tag(),c.label());
            }
        }
        manifest.put("acquisitions",records.size());
        warnings.add("Metadata only. Use export or convert with an acquisition_id to verify the pixel grid.");
    }

    static ImcPrepareCli.Image select(Path path,Map<String,String> options,Map<String,Object> m,
                                     List<String> warnings) throws IOException {
        if (!options.containsKey("acquisition"))
            throw new IOException("Choose --acquisition ID from imc-prepare list for this MCD file");
        int id=FollowupSupport.integer(options,"acquisition",0,0,Integer.MAX_VALUE);
        var a=McdSchema.read(path).stream().filter(v->v.id()==id).findFirst().orElseThrow(()->
                new IOException("Unknown MCD acquisition "+id+". Choose an acquisition_id from imc-prepare list"));
        m.put("acquisition_id",a.id());
        m.put("slide_id",a.slide());
        m.put("roi_id",a.roi());
        m.put("mcd_shot_distances_xy",List.of(a.pitchX(),a.pitchY()));
        m.put("size_xy",List.of(a.width(),a.height()));
        m.put("measurement_channels",a.channels().size());
        if (!options.containsKey("pixel-um"))
            warnings.add("No physical scale written. Confirm square pixel size and set --pixel-um for calibrated output.");
        else if (a.pitchX()!=a.pitchY())
            throw new IOException("Unequal MCD shot distances. Omit --pixel-um and --crop-um to retain the original grid");
        return read(path,a);
    }

    static ImcPrepareCli.Image read(Path path,Acquisition a) throws IOException {
        int channels=a.channels().size();
        long n=(long)a.width()*a.height();
        if (n>Integer.MAX_VALUE/4 || n*(4L*channels+40)>Runtime.getRuntime().maxMemory()/2)
            throw new IOException("MCD image exceeds the memory estimate. Select a smaller acquisition or increase the Java heap");
        float[][] planes=new float[channels][(int)n];
        var occupied=new BitSet((int)n);
        // Batch complete records only. Coordinates locate each pixel independently of record order and Z.
        int stride=(3+channels)*Float.BYTES;
        int batch=Math.max(1,65536/stride);
        var buffer=ByteBuffer.allocate(batch*stride).order(ByteOrder.LITTLE_ENDIAN);
        try (var in=FileChannel.open(path)) {
            in.position(a.start());
            while (in.position()<a.end()) {
                buffer.clear().limit((int)Math.min(a.end()-in.position(),buffer.capacity()));
                while (buffer.hasRemaining())
                    if (in.read(buffer)<0) throw new EOFException("Incomplete MCD acquisition. Check the source file");
                buffer.flip();
                while (buffer.hasRemaining()) {
                    float x=buffer.getFloat(),y=buffer.getFloat(),z=buffer.getFloat();
                    if (x<0 || y<0 || x>=a.width() || y>=a.height() || x!=(int)x || y!=(int)y || !Float.isFinite(z))
                        throw new IOException("Invalid MCD coordinate. Expected finite Z and integer X,Y inside the acquisition");
                    int index=(int)y*a.width()+(int)x;
                    if (occupied.get(index)) throw new IOException("Duplicate MCD coordinate "+(int)x+","+(int)y);
                    occupied.set(index);
                    for (int j=0;j<channels;j++) {
                        float signal=buffer.getFloat();
                        if (!Float.isFinite(signal))
                            throw new IOException("Nonfinite MCD intensity for "+a.channels().get(j).tag()+" at "+(int)x+","+(int)y);
                        planes[j][index]=signal;
                    }
                }
            }
        }
        if (occupied.cardinality()!=n) throw new IOException("Incomplete MCD pixel grid");
        return new ImcPrepareCli.Image(a.width(),a.height(),a.channels(),planes);
    }
}
