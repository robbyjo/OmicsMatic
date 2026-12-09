/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.ByteOrder;
import java.nio.file.Path;
import javax.imageio.ImageIO;
import javax.imageio.plugins.tiff.TIFFDirectory;
import javax.imageio.stream.FileImageInputStream;

/** Quantitative channel values, including uncompressed IEEE half-float acquisition TIFFs. */
record ImageStudioPlane(int width, int height, double[] samples) {
    static ImageStudioPlane read(ImageStudioRegions.Channel channel) throws IOException {
        var plane=channel.plane();
        if (channel.encoding().equals("binary16")) return readHalf(plane.file(),plane.page());
        var tiff=CellProfilerTiff.read(plane.file(),plane.page());
        var values=tiff.samples();
        if (channel.encoding().equals("binary16-bits")) {
            if (tiff.bits()!=16 || tiff.format()!=1) throw new IOException("binary16-bits requires 16-bit unsigned TIFF storage");
            for (int i=0;i<values.length;i++) values[i]=ImageStudioRegions.fromBinary16((int)values[i]);
        }
        return new ImageStudioPlane(tiff.width(),tiff.height(),values);
    }

    private static int tag(TIFFDirectory tags, int number, int fallback) {
        var field=tags.getTIFFField(number);
        return field==null ? fallback : field.getAsInt(0);
    }

    private static ImageStudioPlane readHalf(Path file, int page) throws IOException {
        try (var input=new FileImageInputStream(file.toFile())) {
            var readers=ImageIO.getImageReaders(input);
            if (!readers.hasNext()) throw new IOException("Unrecognized TIFF: " + file);
            var reader=readers.next();
            try {
                if (!reader.getFormatName().equalsIgnoreCase("tiff") && !reader.getFormatName().equalsIgnoreCase("tif")) throw new IOException("binary16 requires a grayscale TIFF");
                reader.setInput(input,false,false);
                var tags=TIFFDirectory.createFromMetadata(reader.getImageMetadata(page-1));
                if (tag(tags,339,1)!=3 || tag(tags,258,1)!=16 || tag(tags,277,1)!=1 || tag(tags,262,1)!=1)
                    throw new IOException("binary16 requires IEEE floating-point 16-bit single-channel BlackIsZero TIFF samples");
                if (tag(tags,259,1)!=1 || tag(tags,317,1)!=1)
                    throw new VariantScoreAnalysis.Unavailable("This binary16 layout needs an uncompressed TIFF or a calibrated floating-point export");
                if (tag(tags,274,1)!=1 || tag(tags,266,1)!=1) throw new IOException("Export a top-left TIFF with standard bit order");
                int w=reader.getWidth(page-1), h=reader.getHeight(page-1);
                boolean tiled=tags.containsTIFFField(324);
                long rowsPerStrip=tags.containsTIFFField(278) ? tags.getTIFFField(278).getAsLong(0) : h;
                int blockWidth=tiled ? tag(tags,322,0) : w;
                int blockHeight=tiled ? tag(tags,323,0) : (int)Math.min(h,rowsPerStrip);
                var offsets=tags.getTIFFField(tiled ? 324 : 273);
                var counts=tags.getTIFFField(tiled ? 325 : 279);
                if (blockWidth<1 || blockHeight<1 || offsets==null || counts==null)
                    throw new IOException("Invalid half-float TIFF block dimensions or locations");
                int across=1+(w-1)/blockWidth, down=1+(h-1)/blockHeight;
                if (offsets.getCount()!=(long)across*down || counts.getCount()!=offsets.getCount())
                    throw new IOException("Invalid half-float TIFF block table");
                input.seek(0);
                int first=input.readUnsignedByte(), second=input.readUnsignedByte();
                if (first!=second || (first!='I' && first!='M')) throw new IOException("Invalid TIFF byte-order marker");
                input.setByteOrder(first=='I' ? ByteOrder.LITTLE_ENDIAN : ByteOrder.BIG_ENDIAN);
                var values=new double[Math.multiplyExact(w,h)];
                var row=new short[Math.min(w,blockWidth)];
                for (int i=0;i<offsets.getCount();i++) {
                    int x0=(i%across)*blockWidth, y0=(i/across)*blockHeight;
                    int nRows=Math.min(blockHeight,h-y0), nCols=Math.min(blockWidth,w-x0);
                    long rowBytes=2L*blockWidth;
                    long bytes=Math.multiplyExact(rowBytes,tiled ? blockHeight : nRows);
                    long offset=offsets.getAsLong(i);
                    if (counts.getAsLong(i)!=bytes || offset<0 || offset>input.length()-bytes)
                        throw new IOException("Incomplete or malformed half-float TIFF block");
                    for (int y=0;y<nRows;y++) {
                        input.seek(offset+y*rowBytes);
                        input.readFully(row,0,nCols);
                        int start=(y0+y)*w+x0;
                        for (int x=0;x<nCols;x++) values[start+x]=ImageStudioRegions.fromBinary16(row[x] & 0xffff);
                    }
                }
                return new ImageStudioPlane(w,h,values);
            } finally { reader.dispose(); }
        }
    }
}
