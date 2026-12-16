/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.util.Arrays;
import java.util.List;

/** Translation search on a common sampled support so every candidate sees the same reference pixels. */
final class MacsiqRegistration {
    private MacsiqRegistration() {}
    record Edge(int i, int j, double dx, double dy, double dz, double score,
                double runnerUp, int samples, boolean atBoundary, String status) {
        boolean usable() { return status.equals("accepted"); }
    }

    static Edge compare(List<MacsiqTile> tiles, int i, int j, MacsiqTile.Cache cache,
                        int xy, int zRange, int budget, double minimum, boolean subpixel) throws IOException {
        var a = tiles.get(i);
        var b = tiles.get(j);
        long tx = Math.round(b.x() - a.x()), ty = Math.round(b.y() - a.y()), tz = Math.round(b.z() - a.z());
        // Non-neighbors never contribute an edge to the pose graph.
        if (tx >= a.width() || tx <= -b.width() || ty >= a.height() || ty <= -b.height()
                || tz >= a.depth() || tz <= -b.depth()) return null;
        int dx = (int)tx, dy = (int)ty, dz = (int)tz;
        int rz = a.depth() == 1 && b.depth() == 1 ? 0 : zRange;
        int x0 = (int)Math.max(0, tx + xy), x1 = (int)Math.min(a.width(), tx + b.width() - xy);
        int y0 = (int)Math.max(0, ty + xy), y1 = (int)Math.min(a.height(), ty + b.height() - xy);
        int z0 = (int)Math.max(0, tz + rz), z1 = (int)Math.min(a.depth(), tz + b.depth() - rz);
        if (x1 <= x0 || y1 <= y0 || z1 <= z0) return rejected(i,j,dx,dy,dz,0,"insufficient-common-overlap");
        List<PlaneGrid> samples = sampleGrid(x0,x1,y0,y1,z0,z1,budget);
        int n = samples.stream().mapToInt(g -> g.xs().length * g.ys().length).sum();
        if (n < 16) return rejected(i,j,dx,dy,dz,n,"fewer-than-16-samples");
        int side = 2*xy + 1, layer = Math.multiplyExact(side,side);
        int count = Math.multiplyExact(layer,2*rz+1);
        double[] sums = new double[count], squares = new double[count], products = new double[count];
        // Center before accumulating products to preserve contrast near saturation.
        int baselineA = -1;
        int[] baselineB = new int[count];
        double sumA=0, sqA=0;
        for (PlaneGrid grid : samples) {
            int z = grid.z();
            int[] xs = grid.xs(), ys = grid.ys();
            var ar = cache.plane(tiles,i,z);
            boolean firstPlane = baselineA < 0;
            if (firstPlane) baselineA = ar.getSample(xs[0],ys[0],0);
            int[] reference = new int[xs.length * ys.length];
            int t=0;
            for (int y:ys) for(int x:xs) {
                int v=ar.getSample(x,y,0)-baselineA;
                reference[t++]=v; sumA+=v; sqA+=(double)v*v;
            }
            for (int kz=0;kz<2*rz+1;kz++) {
                var br=cache.plane(tiles,j,z-dz-(kz-rz));
                for (int ky=0;ky<side;ky++) for (int kx=0;kx<side;kx++) {
                    int offset=kz*layer+ky*side+kx, bx=dx+kx-xy, by=dy+ky-xy;
                    if (firstPlane) baselineB[offset] = br.getSample(xs[0]-bx,ys[0]-by,0);
                    int base = baselineB[offset];
                    double s=0, q=0, cross=0; t=0;
                    for (int y:ys) for(int x:xs) {
                        int v=br.getSample(x-bx,y-by,0)-base;
                        s+=v; q+=(double)v*v; cross+=(double)v*reference[t++];
                    }
                    sums[offset]+=s; squares[offset]+=q; products[offset]+=cross;
                }
            }
        }
        double varianceA = sqA-sumA*sumA/n;
        double[] scores=new double[count];
        Arrays.fill(scores,Double.NaN);
        int best=-1;
        double peak=Double.NEGATIVE_INFINITY, second=Double.NEGATIVE_INFINITY;
        for (int k=0;k<count;k++) {
            double denomB=squares[k]-sums[k]*sums[k]/n;
            if (varianceA<=0 || denomB<=0) continue;
            scores[k]=Math.max(-1,Math.min(1,(products[k]-sumA*sums[k]/n)/Math.sqrt(varianceA*denomB)));
            if (scores[k]>peak) {second=peak; peak=scores[k]; best=k;}
            else if (scores[k]>second) second=scores[k];
        }
        if(best<0) return rejected(i,j,dx,dy,dz,n,"constant-overlap");
        int ix=best%side, iy=(best/side)%side, iz=best/layer;
        String status=peak<minimum ? "low-correlation" : peak-second<1e-10 ? "ambiguous-maximum" : "accepted";
        boolean boundary=(xy>0 && (ix==0 || ix==side-1 || iy==0 || iy==side-1))
                || (rz>0 && (iz==0 || iz==2*rz));
        boolean refine=subpixel && peak<1-1e-12;
        return new Edge(i,j,dx+ix-xy+refine(scores,best,1,refine && ix>0 && ix<side-1),
                dy+iy-xy+refine(scores,best,side,refine && iy>0 && iy<side-1),
                dz+iz-rz+refine(scores,best,layer,refine && iz>0 && iz<2*rz),peak,
                Double.isFinite(second)?second:Double.NaN,n,boundary,status);
    }

    private static Edge rejected(int i,int j,int x,int y,int z,int samples,String reason) {
        return new Edge(i,j,x,y,z,Double.NaN,Double.NaN,samples,false,reason);
    }

    private record PlaneGrid(int z, int[] xs, int[] ys) {}

    private static List<PlaneGrid> sampleGrid(int x0, int x1, int y0, int y1,
                                               int z0, int z1, int budget) {
        int width = x1-x0, height = y1-y0;
        int nz = Math.min(12, z1-z0);
        int[] zs = centers(z0,z1,nz);
        double stride = Math.sqrt(Math.max(1.0,(double)width*height*nz/budget));
        int nx = Math.min(budget/nz, Math.min(width, Math.max(1,(int)(width/stride))));
        int ny = Math.min(budget/(nz*nx), Math.min(height, Math.max(1,(int)(height/stride))));
        var grids = new java.util.ArrayList<PlaneGrid>();
        if ((long)nx*ny*nz >= 16) {
            int[] xs = centers(x0,x1,nx), ys = centers(y0,y1,ny);
            for (int z : zs) grids.add(new PlaneGrid(z,xs,ys));
            return grids;
        }

        // A rounded rectangular grid can contain fewer than 16 voxels even when the
        // overlap and budget allow 16. Stratify individual voxels in that case.
        long area = (long)width*height;
        long capacity = Math.multiplyExact(area,nz);
        int count = (int)Math.min(16L,capacity);
        for (int j=0;j<count;j++) {
            long index = (long)(((j+0.5)/count)*capacity);
            int x = x0+(int)(index%width), y = y0+(int)((index%area)/width);
            grids.add(new PlaneGrid(zs[(int)(index/area)],new int[]{x},new int[]{y}));
        }
        return grids;
    }

    private static int[] centers(int lo,int hi,int n) {
        int[] points=new int[n];
        for (int j=0;j<n;j++) points[j]=lo+(int)(((j+0.5)/n)*(hi-lo));
        return points;
    }

    private static double refine(double[] a,int index,int stride,boolean use) {
        if (!use) return 0;
        double left=a[index-stride], right=a[index+stride], curvature=left+right-2*a[index];
        return curvature < 0 ? Math.max(-0.5,Math.min(0.5,0.5*(left-right)/curvature)) : 0;
    }
}
