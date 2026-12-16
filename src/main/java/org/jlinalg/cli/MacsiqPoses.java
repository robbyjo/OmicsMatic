/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.util.ArrayList;
import java.util.List;
import static org.jlinalg.cli.MacsiqRegistration.Edge;

/** Weighted least squares over all accepted overlaps, anchored at the first tile. */
final class MacsiqPoses {
    private MacsiqPoses() {}

    static double[][] nominal(List<MacsiqTile> tiles) {
        double[][] poses = new double[tiles.size()][3];
        for (int i=0; i<tiles.size(); i++) {
            var tile=tiles.get(i);
            poses[i]=new double[]{tile.x(),tile.y(),tile.z()};
        }
        return poses;
    }

    static double[][] solve(List<MacsiqTile> tiles, List<Edge> comparisons) throws IOException {
        int n=tiles.size();
        double[][] poses=nominal(tiles);
        if(n==1) return poses;
        var edges=comparisons.stream().filter(Edge::usable).toList();
        var neighbors = new ArrayList<List<Integer>>(n);
        for(int i=0;i<n;i++) neighbors.add(new ArrayList<>());
        for(var e:edges) {neighbors.get(e.i()).add(e.j()); neighbors.get(e.j()).add(e.i());}
        boolean[] seen = new boolean[n];
        int[] queue = new int[n];
        int tail=1; seen[0]=true;
        for(int k=0;k<tail;k++) for(int other:neighbors.get(queue[k])) if(!seen[other]) {
            seen[other]=true; queue[tail++]=other;
        }
        if(tail!=n) {
            int missing=0; while(seen[missing]) missing++;
            throw new IOException("No reliable path from " + tiles.get(0).id() + " to " + tiles.get(missing).id()
                    + ". Inspect stage positions, common overlap, search radius and tissue contrast; use fuse for verified poses");
        }
        double[] degree=new double[n];
        double[][] rhs=new double[3][n];
        for(var e:edges) {
            double w=weight(e);
            degree[e.i()]+=w;degree[e.j()]+=w;
            double[] step={e.dx(),e.dy(),e.dz()};
            for(int d=0;d<3;d++) {
                double residual=step[d]-(poses[e.j()][d]-poses[e.i()][d]);
                rhs[d][e.i()]-=w*residual;
                rhs[d][e.j()]+=w*residual;
            }
        }
        for(int d=0;d<3;d++) {
            double[] correction=conjugateGradient(edges,degree,rhs[d]);
            for(int i=1;i<n;i++) poses[i][d]+=correction[i];
        }
        return poses;
    }

    private static double weight(Edge edge) {
        return Math.max(1e-6, edge.score()*edge.score());
    }

    private static double[] conjugateGradient(List<Edge> edges,double[] degree,double[] rhs) throws IOException {
        int n=rhs.length;
        double[] x=new double[n], r=rhs.clone(), p=new double[n], ap=new double[n];
        r[0]=0;
        double rz=0, norm=0;
        for(int i=1;i<n;i++) {p[i]=r[i]/degree[i]; rz+=r[i]*p[i];norm+=r[i]*r[i];}
        if(norm==0) return x;
        double tolerance=Math.max(1e-24,norm*1e-20);
        for(int iteration=0;iteration<Math.max(32,2L*n);iteration++) {
            java.util.Arrays.fill(ap,0);
            for(var e:edges) {
                double delta=weight(e)*(p[e.i()]-p[e.j()]);
                ap[e.i()]+=delta;ap[e.j()]-=delta;
            }
            double pap=0;
            for(int i=1;i<n;i++) pap+=p[i]*ap[i];
            if(!(pap>0)) throw new IOException("Tile pose system is singular");
            double alpha=rz/pap, next=0, residual=0;
            for(int i=1;i<n;i++) {
                x[i]+=alpha*p[i];r[i]-=alpha*ap[i];residual+=r[i]*r[i];next+=r[i]*r[i]/degree[i];
            }
            if(residual<=tolerance) return x;
            for(int i=1;i<n;i++) p[i]=r[i]/degree[i]+next/rz*p[i];
            rz=next;
        }
        throw new IOException("Could not resolve tile poses at numerical tolerance");
    }
}
