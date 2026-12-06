/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.spatial;

import java.util.Arrays;
import java.util.HashMap;
import java.util.List;
import java.util.Map;

/** Intensity-category measurements from CellProfiler 4.2.x MeasureObjectIntensity, for non-overlapping 2D labels. */
public final class CellProfilerIntensity {
    private CellProfilerIntensity() { }

    public static final List<String> FEATURES = List.of("IntegratedIntensity","MeanIntensity","StdIntensity","MinIntensity",
            "MaxIntensity","IntegratedIntensityEdge","MeanIntensityEdge","StdIntensityEdge","MinIntensityEdge",
            "MaxIntensityEdge","MassDisplacement","LowerQuartileIntensity","MedianIntensity","MADIntensity","UpperQuartileIntensity");

    public record ObjectMeasurement(int pixels, int edgePixels, double[] values) { }

    /** Absent IDs through the maximum label have the zero-filled measurements of the source object container. */
    public record Result(int maximumLabel, Map<Integer,ObjectMeasurement> objects, int nonfinitePixels) {
        public Result { objects=Map.copyOf(objects); }
    }

    /** Signal values must use the same intensity scale as the upstream image. The mask covers the signal plane. */
    public static Result measure(int[] labels,int labelWidth,int labelHeight,float[] signal,int imageWidth,int imageHeight,
                                 boolean[] mask) {
        if (labelWidth<1 || labelHeight<1 || imageWidth<1 || imageHeight<1 ||
                Math.multiplyExact(labelWidth,labelHeight)!=labels.length || Math.multiplyExact(imageWidth,imageHeight)!=signal.length ||
                (mask!=null && mask.length!=signal.length)) throw new IllegalArgumentException("Invalid label, image or ROI dimensions");
        int maximum=0;
        Map<Integer,ObjectPixels> groups=new HashMap<>();
        for (int label:labels) {
            if (label<0) throw new IllegalArgumentException("Object labels must be nonnegative");
            if (label!=0) groups.computeIfAbsent(label,k->new ObjectPixels());
            maximum=Math.max(maximum,label);
        }
        // The module crops label and image arrays to their common origin and extent before finding boundaries.
        int width=Math.min(labelWidth,imageWidth),height=Math.min(labelHeight,imageHeight);
        boolean any=false,anyEdges=false;
        int nonfinite=0;
        for (int y=0;y<height;y++) for (int x=0;x<width;x++) {
            int lp=y*labelWidth+x,ip=y*imageWidth+x,label=labels[lp];
            if (label==0 || (mask!=null && !mask[ip])) continue;
            any=true;
            float v=signal[ip];
            if (!Float.isFinite(v)) nonfinite++;
            var g=groups.get(label);
            g.inside.add(v);
            g.x+=x; g.y+=y;
            g.weightedX+=x*(double)v;
            g.weightedY+=y*(double)v;
            g.weightedZ+=0.0*v;
            // find_boundaries(mode="inner", connectivity=1) ignores neighbors beyond the image border.
            if ((x>0 && labels[lp-1]!=label) || (x+1<width && labels[lp+1]!=label) ||
                    (y>0 && labels[lp-labelWidth]!=label) || (y+1<height && labels[lp+labelWidth]!=label)) {
                g.edge.add(v);
                anyEdges=true;
            }
        }
        var output=new HashMap<Integer,ObjectMeasurement>();
        for (var entry:groups.entrySet()) output.put(entry.getKey(),entry.getValue().finish(any,anyEdges));
        return new Result(maximum,output,nonfinite);
    }

    private static final class ObjectPixels {
        final Samples inside=new Samples(),edge=new Samples();
        double x,y,weightedX,weightedY,weightedZ;
        ObjectMeasurement finish(boolean any,boolean anyEdges) {
            double[] out=new double[FEATURES.size()];
            inside.summarize(out,0,any);
            edge.summarize(out,5,anyEdges);
            if (any) {
                double dx=x/inside.size-weightedX/inside.sum,dy=y/inside.size-weightedY/inside.sum,dz=weightedZ/inside.sum;
                out[10]=Math.sqrt(dx*dx+dy*dy+dz*dz);
            }
            if (inside.size>0) {
                out[11]=inside.quantile(.25);
                double median=inside.quantile(.5);
                out[12]=median;
                out[14]=inside.quantile(.75);
                double[] deviations=new double[inside.size];
                for (int i=0;i<deviations.length;i++) deviations[i]=Math.abs(inside.values[i]-median);
                Arrays.sort(deviations);
                out[13]=quantile(deviations,deviations.length,.5);
            }
            return new ObjectMeasurement(inside.size,edge.size,out);
        }
    }

    private static final class Samples {
        double[] values={};
        int size;
        double sum;
        void add(double v) {
            if (size==values.length) values=Arrays.copyOf(values,Math.max(4,Math.addExact(size,size/2)));
            values[size++]=v;
            sum+=v;
        }
        void summarize(double[] out,int offset,boolean active) {
            if (!active) return;
            out[offset]=sum;
            double mean=sum/size;
            out[offset+1]=mean;
            double residual=0;
            for (int i=0;i<size;i++) {
                double diff=values[i]-mean;
                residual+=diff*diff;
            }
            out[offset+2]=Math.sqrt(residual/size);
            if (size>0) {
                Arrays.sort(values,0,size);
                out[offset+3]=values[0];
                out[offset+4]=values[size-1];
            }
        }
        double quantile(double fraction) { return CellProfilerIntensity.quantile(values,size,fraction); }
    }

    // Upstream uses N*p (not the common (N-1)*p convention) and clamps only at the last sample.
    private static double quantile(double[] sorted,int size,double fraction) {
        double position=size*fraction;
        int i=(int)position;
        if (i>=size-1) return sorted[size-1];
        double f=position-i;
        return sorted[i]*(1-f)+sorted[i+1]*f;
    }
}
