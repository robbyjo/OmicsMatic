/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import com.google.gson.*;
import java.io.*;
import java.nio.file.*;
import java.util.*;

/** Interpolated sample sizes from the upstream univariate discovery-yield curve. */
final class MixerPower {
    static final class Unavailable extends IOException {
        private static final long serialVersionUID = 1L;
        Unavailable() { super("The input contains no univariate power curve. Supply a test1 result with power enabled, or a combination of such replicates."); }
    }

    private record Point(double x,double y) { }
    private record Estimate(double currentFraction,double targetN,int knots) { }
    private MixerPower() { }

    static void write(Path source, Path dir, double target, Map<String,Object> manifest) throws IOException {
        if (target<0 || target>1) throw new IllegalArgumentException("Target fraction must be in [0,1]");
        var data=MixerCombine.read(source);
        if (!data.has("analysis") || !data.get("analysis").getAsString().equals("univariate"))
            throw new IllegalArgumentException("MiXeR power requires a univariate result");
        if (!data.has("power") || data.get("power").isJsonNull() || data.getAsJsonObject("power").size()==0)
            throw new Unavailable();
        double current=MixerArchitecture.number(MixerArchitecture.object(data,"options"),"trait1_nval");
        if (!(current>0) || !Double.isFinite(current)) throw new IllegalArgumentException("Expected a finite positive current sample size");
        var main=evaluate(data.getAsJsonObject("power"),current,target);
        var replicates=new ArrayList<Estimate>();
        if (data.has("power_ci")) {
            for (var item:data.getAsJsonArray("power_ci")) {
                if (!item.isJsonNull() && item.getAsJsonObject().size()!=0)
                    replicates.add(evaluate(item.getAsJsonObject(),current,target));
            }
        }
        try (var out=Files.newBufferedWriter(dir.resolve("power.tsv"))) {
            out.write("current_n\tcurrent_explained_fraction\ttarget_fraction\tn_at_target\tgrid_points\treplicates\treplicate_n_at_target_sd\n");
            out.write(current+"\t"+main.currentFraction+"\t"+target+"\t"+main.targetN+"\t"+main.knots+"\t"+replicates.size()+"\t"+sd(replicates)+"\n");
        }
        if (!replicates.isEmpty()) {
            try (var out=Files.newBufferedWriter(dir.resolve("power-replicates.tsv"))) {
                out.write("replicate\tcurrent_explained_fraction\tn_at_target\tgrid_points\n");
                for (int i=0;i<replicates.size();i++) {
                    var e=replicates.get(i);
                    out.write((i+1)+"\t"+e.currentFraction+"\t"+e.targetN+"\t"+e.knots+"\n");
                }
            }
        }
        manifest.put("curve_points",main.knots);
        manifest.put("replicate_curves",replicates.size());
        manifest.put("target_fraction",target);
    }

    private static Estimate evaluate(JsonObject curve,double current,double target) {
        JsonArray n=curve.getAsJsonArray("nvec"), s=curve.getAsJsonArray("svec");
        if (n==null || s==null || n.size()<2 || n.size()!=s.size())
            throw new IllegalArgumentException("Power requires matching nvec and svec with at least two knots");
        Point[] forward=new Point[n.size()], inverse=new Point[n.size()];
        for (int i=0;i<n.size();i++) {
            double size=n.get(i).getAsDouble(), fraction=s.get(i).getAsDouble();
            if (!(size>0) || !Double.isFinite(size) || !Double.isFinite(fraction))
                throw new IllegalArgumentException("Invalid sample size or explained variance at curve knot "+(i+1));
            double log=Math.log10(size);
            forward[i]=new Point(log,fraction);
            inverse[i]=new Point(fraction,log);
        }
        return new Estimate(interpolate(forward,Math.log10(current),"current sample size"),
                Math.pow(10,interpolate(inverse,target,"target fraction")),n.size());
    }

    /** scipy interp1d sorts each independent axis; its one-dimensional float path uses numpy.interp. */
    private static double interpolate(Point[] points,double x,String label) {
        Arrays.sort(points,Comparator.comparingDouble(Point::x));
        if (x<points[0].x || x>points[points.length-1].x)
            throw new IllegalArgumentException(label+" is outside the available power curve; choose an in-range value or supply a curve spanning it");
        int low=0,high=points.length;
        while (low<high) {
            int mid=low+(high-low)/2;
            if (points[mid].x<=x) low=mid+1; else high=mid;
        }
        var left=points[low-1];
        if (left.x==x) return left.y;
        var right=points[low];
        return left.y+(x-left.x)*(right.y-left.y)/(right.x-left.x);
    }

    private static String sd(List<Estimate> estim) {
        if (estim.isEmpty()) return "NA";
        double mean=estim.stream().mapToDouble(Estimate::targetN).average().orElseThrow();
        double variance=estim.stream().mapToDouble(x->{double d=x.targetN-mean;return d*d;}).average().orElseThrow();
        return Double.toString(Math.sqrt(variance));
    }
}
