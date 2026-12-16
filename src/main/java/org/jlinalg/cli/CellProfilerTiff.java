/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.awt.image.Raster;
import java.io.IOException;
import java.nio.file.Path;
import javax.imageio.ImageIO;
import javax.imageio.plugins.tiff.TIFFDirectory;

/** Lossless one-sample grayscale TIFF planes. Page numbers in the CLI are one-based. */
record CellProfilerTiff(Raster raster,int bits,int format) {
    static CellProfilerTiff read(Path file,int page) throws IOException {
        if (page<1) throw new IOException("TIFF plane numbers start at 1");
        try (var stream=ImageIO.createImageInputStream(file.toFile())) {
            if (stream==null) throw new IOException("Could not open "+file);
            var readers=ImageIO.getImageReaders(stream);
            if (!readers.hasNext()) throw new IOException("Unrecognized TIFF image: "+file);
            var reader=readers.next();
            try {
                if (!reader.getFormatName().equalsIgnoreCase("tiff") && !reader.getFormatName().equalsIgnoreCase("tif"))
                    throw new IOException("Supply a grayscale TIFF for "+file);
                // Request only pixel-decoding metadata. Some Phenix images carry a longer optional
                // DateTime tag than baseline TIFF specifies. Essential tags include 258, 262, 277 and 339.
                reader.setInput(stream,false,true);
                var tags=TIFFDirectory.createFromMetadata(reader.getImageMetadata(page-1));
                int bits=tags.containsTIFFField(258)?tags.getTIFFField(258).getAsInt(0):1;
                int format=tags.containsTIFFField(339)?tags.getTIFFField(339).getAsInt(0):1;
                int photo=tags.containsTIFFField(262)?tags.getTIFFField(262).getAsInt(0):1;
                if (photo!=1 || (tags.containsTIFFField(277) && tags.getTIFFField(277).getAsInt(0)!=1))
                    throw new IOException("Export a single-channel BlackIsZero grayscale TIFF plane: "+file);
                if ((format!=1 && format!=2 && format!=3) || bits>64 || bits<1)
                    throw new IOException("Unsupported TIFF sample format or bit depth: "+file);
                if (format!=3 && bits>32) throw new IOException("Export integer samples in a lossless supported 8-, 16- or 32-bit TIFF.");
                var raster=reader.read(page-1).getRaster();
                if (raster.getNumBands()!=1) throw new IOException("Expected one sample per pixel: "+file);
                return new CellProfilerTiff(raster,bits,format);
            } finally {reader.dispose();}
        }
    }

    int width() { return raster.getWidth(); }
    int height() { return raster.getHeight(); }

    double[] samples() {
        double[] data=raster.getSamples(raster.getMinX(),raster.getMinY(),width(),height(),0,(double[])null);
        return correctSampleStorage(data);
    }

    double[] sampleRow(int row, double[] buffer) {
        double[] data = raster.getSamples(raster.getMinX(), raster.getMinY() + row, width(), 1, 0, buffer);
        return correctSampleStorage(data);
    }

    private double[] correctSampleStorage(double[] data) {
        if (bits==8 && format==2 && raster.getDataBuffer().getDataType()==java.awt.image.DataBuffer.TYPE_BYTE) {
            // The JDK exposes signed-byte TIFF samples through its unsigned byte raster.
            for (int i=0;i<data.length;i++) if (data[i]>=128) data[i]-=256;
        }
        if (bits==32 && format==1) {
            for (int i=0;i<data.length;i++) if (data[i]<0) data[i]+=0x1.0p32;
        }
        return data;
    }

    int[] labels() throws IOException {
        double[] data=samples();
        int[] result=new int[data.length];
        for (int i=0;i<data.length;i++) {
            double v=data[i];
            if (v<0 || v>Integer.MAX_VALUE || v!=Math.rint(v) || !Double.isFinite(v))
                throw new IOException("Object labels must be nonnegative integers at pixel "+i);
            result[i]=(int)v;
        }
        return result;
    }

    boolean[] mask() throws IOException {
        double[] data=samples();
        boolean[] mask=new boolean[data.length];
        for (int i=0;i<data.length;i++) {
            if (!Double.isFinite(data[i])) throw new IOException("Nonfinite ROI mask at pixel "+i);
            mask[i]=data[i]!=0;
        }
        return mask;
    }

    float[] intensity(String divisor) {
        boolean auto=divisor.equals("auto");
        double scale=auto?(format==3?1:Math.scalb(1.0,bits)-1):Double.parseDouble(divisor);
        if (!Double.isFinite(scale) || scale<=0 || !Float.isFinite((float)scale) || (float)scale==0)
            throw new IllegalArgumentException("Intensity divisor must be auto or a positive finite float");
        boolean signed=auto && format==2;
        float shift=signed?(float)Math.scalb(1.0,bits-1):0;
        double[] data=samples();
        float[] signal=new float[data.length];
        for (int i=0;i<signal.length;i++) {
            float value=((float)data[i]+shift)/(float)scale;
            signal[i]=signed?Math.max(0f,Math.min(1f,value)):value;
        }
        return signal;
    }
}
