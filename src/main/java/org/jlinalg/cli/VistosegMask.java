/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import io.jhdf.HdfFile;
import io.jhdf.api.Dataset;
import io.jhdf.object.datatype.FixedPoint;
import java.awt.Rectangle;
import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import javax.imageio.ImageIO;

record VistosegMask(int width, int height, BitSet[] rows) {
    interface Consumer { void read(String name, VistosegMask mask) throws IOException; }

    private static VistosegMask empty(int width,int height) throws IOException {
        if (width<1 || height<1 || width==Integer.MAX_VALUE || height==Integer.MAX_VALUE)
            throw new IOException("Mask dimensions exceed the supported two-dimensional raster");
        BitSet[] rows=new BitSet[height];
        for (int y=0;y<height;y++) rows[y]=new BitSet();
        return new VistosegMask(width,height,rows);
    }

    static void read(Path path,String channel,Consumer consumer) throws IOException {
        byte[] header;
        try (var in=Files.newInputStream(path)) { header=in.readNBytes(128); }
        String prefix=new String(header,StandardCharsets.ISO_8859_1);
        if (prefix.startsWith("MATLAB 7.3 MAT-file")) {
            try (var file=new HdfFile(path)) {
                if (channel!=null && !file.getChildren().containsKey(channel))
                    throw new IOException("MAT channel " + channel + " is absent; available fields: " + file.getChildren().keySet());
                boolean found=false;
                for (var entry:file.getChildren().entrySet()) {
                    String name=entry.getKey();
                    if (name.startsWith("#") || (channel!=null && !name.equals(channel))) continue;
                    if (!(entry.getValue() instanceof Dataset d) || !(d.getDataType() instanceof FixedPoint))
                        throw new IOException("Channel " + name + " must be a dense two-dimensional integer or logical MAT variable. Select a mask with --channel");
                    int[] dims=d.getDimensions();
                    if (dims.length!=2) throw new IOException("MAT channel " + name + " is not a two-dimensional mask");
                    consumer.read(name,fromMat(d,dims[0],dims[1]));
                    found=true;
                }
                if (!found) throw new IOException("No logical or integer mask channel found in MAT file");
            }
            return;
        }
        if (path.toString().toLowerCase(Locale.ROOT).endsWith(".mat") || prefix.startsWith("MATLAB"))
            throw new VariantScoreAnalysis.Unavailable("Export the mask to a MATLAB v7.3 dense logical/integer variable or a single-band lossless TIFF");
        try (var stream=ImageIO.createImageInputStream(path.toFile())) {
            if (stream==null) throw new IOException("Unable to open mask " + path);
            var readers=ImageIO.getImageReaders(stream);
            if (!readers.hasNext()) throw new IOException("Mask must be a MATLAB v7.3 file, TIFF or PNG");
            var reader=readers.next();
            try {
                reader.setInput(stream);
                String format=reader.getFormatName().toLowerCase(Locale.ROOT);
                if (!Set.of("png","tif","tiff").contains(format) || reader.getNumImages(true)!=1)
                    throw new IOException("Supply a single-plane, single-band TIFF or PNG mask");
                int w=reader.getWidth(0), h=reader.getHeight(0);
                VistosegMask mask=empty(w,h);
                int step=format.equals("png") ? h : Math.max(1,Math.min(h,1048576/w));
                for (int y=0;y<h;) {
                    int dy=Math.min(step,h-y);
                    var param=reader.getDefaultReadParam();
                    param.setSourceRegion(new Rectangle(0,y,w,dy));
                    var raster=reader.read(0,param).getRaster();
                    if (raster.getNumBands()!=1) throw new IOException("Supply the binary nuclei mask; RGB previews contain multiple bands");
                    for (int j=0;j<dy;j++) {
                        int[] values=raster.getSamples(0,j,w,1,0,(int[])null);
                        for (int x=0;x<w;x++) if (values[x]!=0) mask.rows[y+j].set(x);
                    }
                    y+=dy;
                }
                consumer.read(channel==null ? "nuclei" : channel,mask);
            } finally { reader.dispose(); }
        }
    }

    /** MATLAB reverses the stored HDF5 dimension order. Read bounded horizontal bands. */
    private static VistosegMask fromMat(Dataset d,int w,int h) throws IOException {
        VistosegMask mask=empty(w,h);
        int band=Math.max(1,1048576/w);
        // An even band avoids repeatedly decoding boundary chunks of the public DLPFC mask.
        if (band>1) band-=band%2;
        for (int y=0;y<h;) {
            int dy=Math.min(band,h-y);
            Object data=d.getDataFlat(new long[]{0,y},new int[]{w,dy});
            if (!(data instanceof byte[] || data instanceof short[] || data instanceof int[] || data instanceof long[]))
                throw new IOException("Unsupported MAT mask integer representation");
            for (int x=0,k=0;x<w;x++) {
                for (int j=0;j<dy;j++,k++) {
                    boolean set=data instanceof byte[] a ? a[k]!=0 : data instanceof short[] a ? a[k]!=0
                            : data instanceof int[] a ? a[k]!=0 : ((long[])data)[k]!=0;
                    if (set) mask.rows[y+j].set(x);
                }
            }
            y+=dy;
        }
        return mask;
    }
}
