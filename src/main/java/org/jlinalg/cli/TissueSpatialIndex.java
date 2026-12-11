/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.util.*;

/** Squidpy 1.2.3 / scikit-learn 1.1 KDTree search, including its bounded distance heap.
 * Exact boundary ties depend on leaf order; the pinned Linux build partitions using libstdc++ nth_element. */
final class TissueSpatialIndex {
    private record Node(int begin,int end,double[] min,double[] max,Node left,Node right) {}
    record Neighbors(List<TissueGraph.Edge> entries,boolean tied) {}
    private final double[][] xy;
    private final int[] order;
    private final Node root;
    TissueSpatialIndex(double[][] xy) {
        this.xy=xy;this.order=new int[xy.length];Arrays.setAll(order,i->i);
        int levels=31-Integer.numberOfLeadingZeros(Math.max(1,(xy.length-1)/30));
        root=build(0,xy.length,levels);
    }

    private Node build(int from,int end,int depth) {
        double[] lo={Double.POSITIVE_INFINITY,Double.POSITIVE_INFINITY},hi={Double.NEGATIVE_INFINITY,Double.NEGATIVE_INFINITY};
        for (int i=from;i<end;i++) for (int j=0;j<2;j++) {
            lo[j]=Math.min(lo[j],xy[order[i]][j]);hi[j]=Math.max(hi[j],xy[order[i]][j]);
        }
        if (depth==0) return new Node(from,end,lo,hi,null,null);
        int axis=hi[1]-lo[1]>hi[0]-lo[0]?1:0, mid=(from+end)>>>1;
        select(from,end,mid,axis);
        return new Node(from,end,lo,hi,build(from,mid,depth-1),build(mid,end,depth-1));
    }

    private boolean less(int x,int y,int axis) {
        return xy[x][axis]<xy[y][axis] || xy[x][axis]==xy[y][axis] && x<y;
    }

    private void swap(int a,int b) {int v=order[a];order[a]=order[b];order[b]=v;}

    private void select(int lo,int hi,int nth,int axis) {
        int depth=2*(31-Integer.numberOfLeadingZeros(hi-lo));
        while (hi-lo>3) {
            if (depth--==0) {
                // All points are retained by the tree. Sorting this rare pathological leaf
                // still gives exact distances; the graph diagnostic identifies boundary ties.
                Integer[] sorted=new Integer[hi-lo];
                for (int i=0;i<sorted.length;i++) sorted[i]=order[lo+i];
                Arrays.sort(sorted,(a,b)->less(a,b,axis)?-1:less(b,a,axis)?1:0);
                for (int i=0;i<sorted.length;i++) order[lo+i]=sorted[i];
                return;
            }
            int a=lo+1,b=(lo+hi)>>>1,c=hi-1;
            int median;
            if (less(order[a],order[b],axis))
                median=less(order[b],order[c],axis)?b:less(order[a],order[c],axis)?c:a;
            else median=less(order[a],order[c],axis)?a:less(order[b],order[c],axis)?c:b;
            swap(lo,median);
            int pivot=order[lo],left=lo+1,right=hi;
            while (true) {
                while (less(order[left],pivot,axis)) left++;
                do {right--;} while (less(pivot,order[right],axis));
                if (left>=right) break;
                swap(left++,right);
            }
            if (left<=nth) lo=left;else hi=left;
        }
        for (int i=lo+1;i<hi;i++) {
            int value=order[i],j=i;
            while (j>lo && less(value,order[j-1],axis)) {order[j]=order[j-1];j--;}
            order[j]=value;
        }
    }

    private static final class Heap {
        final double[] values;final int[] ids;
        Heap(int length){values=new double[length];ids=new int[length];Arrays.fill(values,Double.POSITIVE_INFINITY);}
        void offer(int id,double d) {
            if (d>=values[0]) return;
            int pos=0,n=values.length;
            while (2*pos+1<n) {
                int child=2*pos+1;
                if (child+1<n && values[child+1]>values[child]) child++;
                if (values[child]<=d) break;
                values[pos]=values[child];ids[pos]=ids[child];pos=child;
            }
            values[pos]=d;ids[pos]=id;
        }
    }

    /** Euclidean distance to the nearest indexed point, including points at the query coordinates. */
    double nearestDistance(double[] point) {
        return Math.sqrt(nearestSquared(root,point,Double.POSITIVE_INFINITY));
    }

    private double nearestSquared(Node node,double[] point,double best) {
        if (bound(node,point)>=best) return best;
        if (node.left==null) {
            for (int j=node.begin;j<node.end;j++) {
                double[] candidate=xy[order[j]];
                double dx=candidate[0]-point[0],dy=candidate[1]-point[1];
                best=Math.min(best,dx*dx+dy*dy);
            }
            return best;
        }
        boolean leftFirst=bound(node.left,point)<=bound(node.right,point);
        best=nearestSquared(leftFirst?node.left:node.right,point,best);
        return nearestSquared(leftFirst?node.right:node.left,point,best);
    }

    Neighbors neighbors(int i,int k) {
        Heap actual=new Heap(k+1),extra=new Heap(Math.min(xy.length,k+2));
        visit(root,xy[i],actual,extra,0);
        var list=new ArrayList<TissueGraph.Edge>(k+1);
        for (int t=0;t<actual.ids.length;t++)
            if (actual.ids[t]!=i) list.add(new TissueGraph.Edge(actual.ids[t],1,Math.sqrt(actual.values[t])));
        if (list.size()>k) list.remove(0);
        boolean tied=xy.length>k+1 && actual.values[0]==extra.values[0];
        return new Neighbors(list,tied);
    }

    private void visit(Node node,double[] point,Heap actual,Heap extra,double bound) {
        if (bound>extra.values[0]) return;
        if (node.left==null) {
            for (int j=node.begin;j<node.end;j++) {
                int id=order[j];double x=point[0]-xy[id][0],y=point[1]-xy[id][1],dist=x*x+y*y;
                actual.offer(id,dist);extra.offer(id,dist);
            }
            return;
        }
        double l=bound(node.left,point),r=bound(node.right,point);
        if (l<=r) {visit(node.left,point,actual,extra,l);visit(node.right,point,actual,extra,r);}
        else {visit(node.right,point,actual,extra,r);visit(node.left,point,actual,extra,l);}
    }

    private static double bound(Node node,double[] point) {
        double x=Math.max(0,Math.max(node.min[0]-point[0],point[0]-node.max[0]));
        double y=Math.max(0,Math.max(node.min[1]-point[1],point[1]-node.max[1]));
        return x*x+y*y;
    }
}
