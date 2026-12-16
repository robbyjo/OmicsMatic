/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.util.*;
import java.util.function.Consumer;

/** Integer-pixel Euclidean disks and eight-connected component measurements. */
final class VistosegGeometry {
    record Spot(int x, int y) {}
    record Result(int[] fragments, double[] coverage, int[] centroids, int[] intersecting) {}
    private record Span(int left, int right, int owner) {}
    private final List<List<Span>> disks;
    private final List<Spot> spots;
    private final long[] areas;
    private final int[] parent;
    private final int radius;
    private final Map<Long,List<Integer>> centerBins = new HashMap<>();

    VistosegGeometry(List<Spot> spots, int radius, int width, int height) throws IOException {
        this.spots = spots;
        this.radius = radius;
        this.areas = new long[spots.size()];
        this.parent = new int[spots.size()];
        disks = new ArrayList<>(height);
        for (int y = 0; y < height; y++) disks.add(new ArrayList<>());
        for (int i = 0; i < spots.size(); i++) {
            parent[i] = i;
            Spot s = spots.get(i);
            if (s.x < 0 || s.x >= width || s.y < 0 || s.y >= height)
                throw new IOException("Spot " + (i+1) + " is outside the full-resolution mask. Check pixel coordinates and image orientation");
            centerBins.computeIfAbsent(key(s.x / radius, s.y / radius), k -> new ArrayList<>()).add(i);
            int lastY = (int)Math.min(height-1L, (long)s.y+radius);
            for (int y = Math.max(0,s.y-radius); y <= lastY; y++) {
                long dy = y-s.y;
                int dx = (int)Math.sqrt((long)radius*radius - dy*dy);
                disks.get(y).add(new Span(Math.max(0,s.x-dx), (int)Math.min(width-1L,(long)s.x+dx), i));
            }
        }
        // Touching disks share one region in the original bwdist / bwlabel grid.
        List<Span> previous = List.of();
        for (int y = 0; y < height; y++) {
            List<Span> row = disks.get(y);
            row.sort(Comparator.comparingInt(Span::left));
            List<Span> merged = new ArrayList<>();
            for (Span s : row) {
                Span last = merged.isEmpty() ? null : merged.get(merged.size()-1);
                if (last == null || (long)s.left > last.right+1L) merged.add(s);
                else {
                    join(last.owner, s.owner);
                    merged.set(merged.size()-1, new Span(last.left, Math.max(last.right,s.right),last.owner));
                }
            }
            int first = 0;
            for (Span s : merged) {
                while (first < previous.size() && previous.get(first).right < s.left-1) first++;
                for (int k=first; k<previous.size() && previous.get(k).left <= s.right+1L; k++)
                    join(s.owner, previous.get(k).owner);
            }
            disks.set(y, merged);
            previous = merged;
        }
        for (List<Span> row : disks)
            for (Span s : row) areas[root(s.owner)] += 1L+s.right-s.left;
    }
    private int root(int n) {
        while (parent[n] != n) { parent[n] = parent[parent[n]]; n=parent[n]; }
        return n;
    }
    private void join(int a, int b) { parent[root(b)] = root(a); }
    private static long key(int x,int y) { return ((long)y << 32) | (x & 0xffffffffL); }

    Result measure(VistosegMask mask, boolean withCentroids, boolean legacy) {
        int n=spots.size();
        long[] pixels=new long[n];
        int[] fragments=new int[n], counts=new int[n], intersecting=new int[n];
        double[] coverage=new double[n];
        var clipped=new Components(c -> {
            int id=root(c.owner);
            fragments[id]++;
            pixels[id]+=c.area;
        });
        var full=(withCentroids || legacy) ? new Components(c -> {
            if (legacy) {
                if (c.firstSpot != -1) intersecting[c.firstSpot]++;
                if (c.moreSpots != null) for (int id : c.moreSpots) intersecting[id]++;
                return;
            }
            double x=c.sumX/c.area, y=c.sumY/c.area;
            int bx=(int)x/radius, by=(int)y/radius;
            for (int iy=Math.max(0,by-1); iy<=by+1; iy++)
                for (int ix=Math.max(0,bx-1); ix<=bx+1; ix++) {
                    List<Integer> nearby=centerBins.get(key(ix,iy));
                    if (nearby==null) continue;
                    for (int i : nearby) {
                        Spot s=spots.get(i);
                        double dx=x-s.x, dy=y-s.y;
                        if (dx*dx+dy*dy <= (long)radius*radius) counts[i]++;
                    }
                }
        }) : null;
        for (int y=0; y<mask.height(); y++) {
            BitSet bits=mask.rows()[y];
            if (!legacy) {
                for (Span s : disks.get(y)) clipped.addRuns(bits,y,s.left,s.right,s.owner);
                clipped.endRow();
            }
            if (full!=null) {
                full.addRuns(bits,y,0,mask.width()-1,-1);
                if (legacy) {
                    List<Span> spotRow=disks.get(y);
                    int first=0;
                    for (Run r : full.current) {
                        while (first<spotRow.size() && spotRow.get(first).right < r.left) first++;
                        Component component=r.component.root();
                        for (int k=first;k<spotRow.size() && spotRow.get(k).left<=r.right;k++)
                            component.touch(root(spotRow.get(k).owner));
                    }
                }
                full.endRow();
            }
        }
        clipped.endRow();
        if (full!=null) full.endRow();
        int[] perSpot=new int[n];
        for (int i=0;i<n;i++) {
            int id=root(i);
            perSpot[i]=fragments[id];
            intersecting[i]=intersecting[id];
            coverage[i]=(double)pixels[id]/areas[id];
        }
        return new Result(perSpot,coverage,counts,intersecting);
    }

    private static final class Component {
        Component parent=this;
        final int owner;
        long area;
        double sumX,sumY;
        int firstSpot=-1;
        Set<Integer> moreSpots;
        void touch(int id) {
            if (firstSpot==-1) firstSpot=id;
            else if (id!=firstSpot) {
                if (moreSpots==null) moreSpots=new HashSet<>();
                moreSpots.add(id);
            }
        }
        Component(int owner) { this.owner=owner; }
        Component root() {
            Component n=this;
            while (n!=n.parent) { n.parent=n.parent.parent; n=n.parent; }
            return n;
        }
        void merge(Component other) {
            other=other.root();
            if (other==this) return;
            if (other.firstSpot!=-1) touch(other.firstSpot);
            if (other.moreSpots!=null) other.moreSpots.forEach(this::touch);
            other.parent=this;
            area+=other.area;
            sumX+=other.sumX;
            sumY+=other.sumY;
        }
    }
    private record Run(int left,int right,Component component) {}
    /** Finalize components as they leave the scan line, bounding working memory by image width. */
    private static final class Components {
        final Consumer<Component> finished;
        List<Run> previous=new ArrayList<>(), current=new ArrayList<>();
        int first;
        Components(Consumer<Component> finished) { this.finished=finished; }
        void addRuns(BitSet bits,int y,int left,int right,int owner) {
            for (int x=bits.nextSetBit(left); x>=0 && x<=right;) {
                int end=Math.min(right,bits.nextClearBit(x)-1);
                while (first<previous.size() && previous.get(first).right<x-1) first++;
                Component c=null;
                for (int k=first;k<previous.size() && previous.get(k).left<=end+1L;k++) {
                    Component p=previous.get(k).component.root();
                    if (c==null) c=p; else c.merge(p);
                }
                if (c==null) c=new Component(owner);
                long length=1L+end-x;
                c.area+=length;
                c.sumX+=((long)x+end)*0.5*length;
                c.sumY+=(long)y*length;
                current.add(new Run(x,end,c));
                x=bits.nextSetBit(end+1);
            }
        }
        void endRow() {
            var ended=new HashSet<Component>();
            for (Run run : previous) ended.add(run.component.root());
            for (Run run : current) ended.remove(run.component.root());
            ended.forEach(finished);
            previous.clear();
            List<Run> swap=previous; previous=current; current=swap;
            first=0;
        }
    }
}
