/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.awt.image.Raster;
import java.io.BufferedOutputStream;
import java.io.IOException;
import java.nio.ByteBuffer;
import java.nio.ByteOrder;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.List;

/** Bounded-memory, monochrome 3D fusion on an integer voxel-center grid. */
final class MacsiqFusion {
    private MacsiqFusion() {}
    enum Blend { MEAN, LINEAR, MAX }
    record Volume(long x, long y, long z, int width, int height, int depth, boolean bigTiff, long emptyVoxels) {}
    private static long start(double position) { return (long)Math.ceil(position-0.5); }

    static Volume write(Path file,List<MacsiqTile> tiles,double[][] poses,MacsiqTile.Cache cache,Blend blend) throws IOException {
        long[] lo={Long.MAX_VALUE,Long.MAX_VALUE,Long.MAX_VALUE},hi={Long.MIN_VALUE,Long.MIN_VALUE,Long.MIN_VALUE};
        for(int i=0;i<tiles.size();i++) {
            var t=tiles.get(i);
            int[] shape={t.width(),t.height(),t.depth()};
            for(int d=0;d<3;d++) {
                long at=start(poses[i][d]);lo[d]=Math.min(lo[d],at);hi[d]=Math.max(hi[d],at+shape[d]);
            }
        }
        int w=Math.toIntExact(hi[0]-lo[0]),h=Math.toIntExact(hi[1]-lo[1]),depth=Math.toIntExact(hi[2]-lo[2]);
        int bytes=tiles.get(0).bits()/8;
        var layout=ImarisImageTiff.Layout.forImage(w,h,depth,bytes);
        int block=(int)Math.min(262144L,(long)w*h);
        double[] values=new double[block],weights=new double[block];
        var encoded=ByteBuffer.allocate(block*bytes).order(ByteOrder.LITTLE_ENDIAN);
        long empty=0;
        try(var out=new BufferedOutputStream(Files.newOutputStream(file),1<<17)) {
            ImarisImageTiff.directories(out,layout,w,h,depth,bytes*8,false);
            for(int z=0;z<depth;z++) {
                for(int y=0;y<h;) {
                    int height=Math.min(h-y,Math.max(1,block/w));
                    for(int x=0;x<w;) {
                        int width=Math.min(w-x,block),size=height*width;
                        Arrays.fill(values,0,size,0);Arrays.fill(weights,0,size,0);
                        for(int i=0;i<tiles.size();i++)
                            contribute(tiles,i,poses[i],cache,lo[0]+x,lo[1]+y,lo[2]+z,width,height,blend,values,weights);
                        encoded.clear();
                        for(int k=0;k<size;k++) {
                            int v=0;
                            if(weights[k]==0) empty++;
                            else v=(int)Math.round(blend==Blend.MAX?values[k]:values[k]/weights[k]);
                            if(bytes==1) encoded.put((byte)v); else encoded.putShort((short)v);
                        }
                        out.write(encoded.array(),0,encoded.position());x+=width;
                    }
                    y+=height;
                }
                for(long n=layout.planeBytes();n<layout.planeStride();n++) out.write(0);
            }
        }
        if(Files.size(file)!=layout.fileBytes()) throw new IOException("Incomplete stitched TIFF");
        return new Volume(lo[0],lo[1],lo[2],w,h,depth,layout.big(),empty);
    }

    private static void contribute(List<MacsiqTile> tiles,int index,double[] pose,MacsiqTile.Cache cache,
                                   long x,long y,long z,int width,int height,Blend blend,double[] values,double[] weights) throws IOException {
        var t=tiles.get(index);
        long startX=start(pose[0]),startY=start(pose[1]),startZ=start(pose[2]);
        long left=Math.max(x,startX),right=Math.min(x+width,startX+t.width());
        long top=Math.max(y,startY),bottom=Math.min(y+height,startY+t.height());
        if (z<startZ || z>=startZ+t.depth() || left>=right || top>=bottom) return;
        double tz=clamp(z-pose[2],t.depth());int iz=(int)tz;
        Raster a=cache.plane(tiles,index,iz),b=tz==iz?a:cache.plane(tiles,index,iz+1);
        for(long yy=top;yy<bottom;yy++) {
            double ty=clamp(yy-pose[1],t.height());
            for(long xx=left;xx<right;xx++) {
                double tx=clamp(xx-pose[0],t.width());
                double v=bilinear(a,tx,ty);
                if(a!=b) v+=(tz-iz)*(bilinear(b,tx,ty)-v);
                int k=(int)((yy-y)*width+(xx-x));
                if(blend==Blend.MAX) { values[k]=Math.max(values[k],v);weights[k]=1; }
                else {
                    double weight=1;
                    if(blend==Blend.LINEAR) {
                        weight=Math.min(edge(tx,t.width()),edge(ty,t.height()));
                        if(t.depth()>1) weight=Math.min(weight,edge(tz,t.depth()));
                    }
                    weights[k]+=weight;values[k]+=weight*v;
                }
            }
        }
    }

    private static double edge(double v,int length) { return Math.min(v+1,length-v); }
    private static double clamp(double v,int length) { return Math.max(0,Math.min(length-1,v)); }
    private static double bilinear(Raster r,double x,double y) {
        int ix=(int)x,iy=(int)y;
        double a=r.getSample(ix,iy,0);
        if(x!=ix) a+=(x-ix)*(r.getSample(ix+1,iy,0)-a);
        if(y==iy) return a;
        double b=r.getSample(ix,iy+1,0);
        if(x!=ix) b+=(x-ix)*(r.getSample(ix+1,iy+1,0)-b);
        return a+(y-iy)*(b-a);
    }
}
