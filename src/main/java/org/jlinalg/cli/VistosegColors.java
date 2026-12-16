/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.awt.color.ColorSpace;
import java.awt.image.*;
import java.io.IOException;
import java.nio.file.*;
import javax.imageio.ImageIO;

final class VistosegColors {
    record RGB(int width,int height,int[] pixels) {}
    private static final double[] LINEAR=new double[256];
    static {
        for(int i=0;i<256;i++) {
            double value=i/255.0;
            LINEAR[i]=value<=0.04045 ? value/12.92 : Math.pow((value+0.055)/1.055,2.4);
        }
    }
    private VistosegColors() {}
    static BufferedImage read(Path file) throws IOException {
        if(!Files.isRegularFile(file)) throw new NoSuchFileException(file.toString());
        var img=ImageIO.read(file.toFile());
        if(img==null) throw new IOException("No supported image reader for "+file+". Supply an unencrypted TIFF or PNG");
        return img;
    }
    static RGB rgb(Path path) throws IOException {
        var img=read(path);var model=img.getColorModel();var raster=img.getRaster();
        if(model.getColorSpace().getType()!=ColorSpace.TYPE_RGB || model.hasAlpha() || raster.getNumBands()!=3 ||
                java.util.Arrays.stream(raster.getSampleModel().getSampleSize()).anyMatch(n->n!=8))
            throw new IOException("VistoSeg requires an 8-bit RGB image with three channels and no alpha. Supply the capture-area RGB image");
        int w=img.getWidth(),h=img.getHeight();int[] all=new int[Math.multiplyExact(w,h)],line=new int[Math.multiplyExact(w,3)];
        for(int y=0;y<h;y++) {
            raster.getPixels(0,y,w,1,line);
            for(int x=0;x<w;x++) all[y*w+x]=(line[x*3]<<16)|(line[3*x+1]<<8)|line[3*x+2];
        }
        img.flush();return new RGB(w,h,all);
    }
    private static double labFunction(double x) {return x>216./24389 ? Math.cbrt(x) : ((24389./27)*x+16)/116;}
    static double luminance(int rgb) {
        return 116*labFunction(.2126729*LINEAR[rgb>>16]+.7151522*LINEAR[(rgb>>8)&255]+.072175*LINEAR[rgb&255])-16;
    }
    static void chroma(int rgb,float[] a,float[] b,int pos) {
        double r=LINEAR[rgb>>16],g=LINEAR[(rgb>>8)&255],blue=LINEAR[rgb&255];
        double x=labFunction((.4124564*r+.3575761*g+.1804375*blue)/.95047);
        double y=labFunction(.2126729*r+.7151522*g+.072175*blue);
        double z=labFunction((.0193339*r+.119192*g+.9503041*blue)/1.08883);
        a[pos]=(float)(500*(x-y));b[pos]=(float)(200*(y-z));
    }
    static int[] enhance(RGB image) {
        int radius=8,size=17,w=image.width(),h=image.height();double[] kernel=new double[size];
        double sum=0;
        for(int k=-radius;k<=radius;k++) {kernel[k+radius]=Math.exp(-k*k/32.);sum+=kernel[k+radius];}
        for(int k=0;k<size;k++) kernel[k]/=sum;
        double[][] ring=new double[size][w*3];int[] result=new int[w*h];int next=0;
        for(int y=0;y<h;y++) {
            while(next<h && next<=y+radius) {
                double[] row=ring[next%size];
                for(int x=0;x<w;x++) {
                    double r=0,g=0,b=0;
                    for(int k=-radius;k<=radius;k++) {
                        int rgb=image.pixels()[next*w+Math.max(0,Math.min(w-1,x+k))];
                        double weight=kernel[k+radius];
                        r+=weight*(rgb>>16);g+=weight*((rgb>>8)&255);b+=weight*(rgb&255);
                    }
                    row[3*x]=r;row[3*x+1]=g;row[3*x+2]=b;
                }
                next++;
            }
            double[] line=new double[3*w];
            for(int k=-radius;k<=radius;k++) {
                int row=Math.max(0,Math.min(h-1,y+k));
                double[] horizontal=ring[row%size];double weight=kernel[k+radius];
                for(int i=0;i<line.length;i++) line[i]+=weight*horizontal[i];
            }
            for(int x=0;x<w;x++) {
                int r=adjust((int)Math.round(line[3*x]),.2,.6);
                int g=adjust((int)Math.round(line[3*x+1]),.3,.7);
                result[y*w+x]=(r<<16)|(g<<8)|(int)Math.round(line[3*x+2]);
            }
        }
        return result;
    }
    private static int adjust(int value,double low,double high) {
        return (int)Math.round(Math.max(0,Math.min(1,(value/255.-low)/(high-low)))*255);
    }
    static void writeGray(Path file,int w,int h,byte[] data) throws IOException {
        var img=new BufferedImage(w,h,BufferedImage.TYPE_BYTE_GRAY);
        img.getRaster().setDataElements(0,0,w,h,data);write(file,img);
    }
    static void writeMasked(Path file,RGB rgb,byte[] labels,int value) throws IOException {
        var img=new BufferedImage(rgb.width(),rgb.height(),BufferedImage.TYPE_3BYTE_BGR);
        int w=rgb.width();int[] scan=new int[w*3];
        for(int y=0;y<rgb.height();y++) {
            for(int x=0;x<w;x++) {
                int pos=y*w+x,c=(labels[pos]&255)==value ? rgb.pixels()[pos] : 0;
                scan[3*x]=c>>16;scan[3*x+1]=(c>>8)&255;scan[3*x+2]=c&255;
            }
            img.getRaster().setPixels(0,y,w,1,scan);
        }
        write(file,img);
    }
    private static void write(Path file,BufferedImage image) throws IOException {
        var writers=ImageIO.getImageWritersByFormatName("TIFF");
        if(!writers.hasNext()) throw new IOException("TIFF writer unavailable in this Java runtime");
        var writer=writers.next();
        try(var stream=ImageIO.createImageOutputStream(file.toFile())) {
            writer.setOutput(stream);var settings=writer.getDefaultWriteParam();
            settings.setCompressionMode(javax.imageio.ImageWriteParam.MODE_EXPLICIT);settings.setCompressionType("Deflate");
            writer.write(null,new javax.imageio.IIOImage(image,null,null),settings);
        } finally {writer.dispose();image.flush();}
    }
}
