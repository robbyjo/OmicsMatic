/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.awt.image.Raster;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;
import java.util.Map;
import javax.imageio.ImageIO;
import javax.imageio.ImageReader;
import javax.imageio.stream.ImageInputStream;
import static org.jlinalg.cli.FollowupSupport.*;

final class IlastikColocalization {
    private IlastikColocalization() {}

    static boolean run(Map<String,String> args, Path dir, Map<String,Object> manifest) throws Exception {
        Path given = Path.of(required(args,"given-mask")).toRealPath();
        Path target = Path.of(required(args,"target-mask")).toRealPath();
        int givenValue = integer(args,"given-value",1,1,65535);
        int targetValue = integer(args,"target-value",1,1,65535);
        String givenHash = hash(given), targetHash = hash(target);
        long pixels = 0, givenPositive = 0, targetPositive = 0, both = 0;
        try (ImageInputStream a = ImageIO.createImageInputStream(given.toFile());
             ImageInputStream b = ImageIO.createImageInputStream(target.toFile())) {
            ImageReader left = reader(a);
            try {
                ImageReader right = reader(b);
                try {
                    int pages = left.getNumImages(true);
                    if (pages < 1 || pages != right.getNumImages(true)) throw new IOException("Mask page counts differ or are empty");
                    for (int i=0; i<pages; i++) {
                        if (left.getWidth(i)!=right.getWidth(i) || left.getHeight(i)!=right.getHeight(i))
                            throw new IOException("Masks must have the same pixel grid on page "+(i+1));
                        Raster x = left.read(i).getRaster(), y = right.read(i).getRaster();
                        validate(x,givenValue); validate(y,targetValue);
                        for (int row=0; row<x.getHeight(); row++) {
                            int[] xa = x.getSamples(x.getMinX(),row+x.getMinY(),x.getWidth(),1,0,(int[])null);
                            int[] ya = y.getSamples(y.getMinX(),row+y.getMinY(),y.getWidth(),1,0,(int[])null);
                            for (int col=0; col<xa.length; col++) {
                                boolean g = xa[col]==givenValue, t = ya[col]==targetValue;
                                if (g) givenPositive++;
                                if (t) targetPositive++;
                                if (g && t) both++;
                            }
                            pixels = Math.addExact(pixels,xa.length);
                        }
                    }
                    manifest.put("pages",pages);
                } finally { right.dispose(); }
            } finally { left.dispose(); }
        }
        if (!givenHash.equals(hash(given)) || !targetHash.equals(hash(target))) throw new IOException("Input masks changed during counting");
        manifest.put("given_sha256",givenHash); manifest.put("target_sha256",targetHash);
        manifest.put("given_label",givenValue); manifest.put("target_label",targetValue);
        String probability = givenPositive==0 ? "NA" : Double.toString((double)both/givenPositive);
        table(dir.resolve("colocalization.tsv"),List.of("pixels","given_positive","target_positive","dual_positive","p_target_given_condition"),
                List.<String[]>of(new String[]{""+pixels,""+givenPositive,""+targetPositive,""+both,probability}));
        if (givenPositive==0) Files.writeString(dir.resolve("WARNINGS.md"),"# Undefined conditional probability\n\nThe conditioning mask has zero pixels with the selected label. Check the label and the reference image. The probability is reported as NA.\n");
        return givenPositive!=0;
    }

    private static ImageReader reader(ImageInputStream in) throws IOException {
        if (in==null) throw new IOException("Cannot open mask");
        var readers=ImageIO.getImageReaders(in);
        if (!readers.hasNext()) throw new IOException("No image reader for mask. Supply a losslessly stored integer PNG or TIFF.");
        var reader=readers.next();
        if (!List.of("png","tif","tiff").contains(reader.getFormatName().toLowerCase(java.util.Locale.ROOT))) {
            reader.dispose(); throw new IOException("Masks must be integer PNG or TIFF images");
        }
        reader.setInput(in,false,true);
        return reader;
    }

    private static void validate(Raster raster,int label) throws IOException {
        int type = raster.getTransferType();
        if (raster.getNumBands()!=1 || (type!=java.awt.image.DataBuffer.TYPE_BYTE && type!=java.awt.image.DataBuffer.TYPE_USHORT))
            throw new IOException("Masks must contain one unsigned integer label plane per page");
        int bits = raster.getSampleModel().getSampleSize(0);
        if (label >= (1L<<bits)) throw new IOException("Selected label exceeds the stored bit depth");
    }
}
