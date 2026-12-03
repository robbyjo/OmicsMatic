/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;

final class LoupeAlignment {
    record Grid(int row,int col) {}
    record Marker(Grid grid,Map<String,Object> values) {
        double get(String key) throws IOException { return number(values.get(key),key); }
        void put(String key,double value) throws IOException {
            if (!Double.isFinite(value)) throw new IOException("Nonfinite fitted "+key);
            values.put(key,value);
        }
        boolean tissue() throws IOException {
            Object flag=values.getOrDefault("tissue",false);
            if (!(flag instanceof Boolean b)) throw new IOException("Expected a Boolean tissue flag at "+grid);
            return b;
        }
    }
    record Fit(int landmarks,double rms,double max) {}
    final Map<String,Object> root;
    final Map<Grid,Marker> spots,fiducials;

    LoupeAlignment(Path path) throws IOException {
        root=object(json(path));
        if (root.containsKey("cytAssistInfo") || root.containsKey("hd_slide_info") || !(root.get("oligo") instanceof List<?>))
            throw new IOException("A classic Visium alignment with explicit spots is required. Use the original HD or CytAssist registration workflow for this file.");
        for (String key:List.of("serialNumber","area","checksum"))
            if (!(root.get(key) instanceof String s) || s.isBlank()) throw new IOException("Missing alignment "+key);
        spots=markers(root.get("oligo")); fiducials=markers(root.get("fiducial"));
    }
    static Object json(Path p) throws IOException {
        if (Files.size(p)>96_000_000) throw new IOException("Spatial JSON exceeds 96 MB");
        return NextflowParameters.parse(Files.readString(p),96_000_000,3_000_000);
    }
    @SuppressWarnings("unchecked")
    static Map<String,Object> object(Object v) throws IOException {
        if (!(v instanceof Map<?,?>)) throw new IOException("Expected a JSON object");
        return (Map<String,Object>)v;
    }
    static List<?> array(Object v) throws IOException {
        if (!(v instanceof List<?> list)) throw new IOException("Expected a JSON array");
        return list;
    }
    static double number(Object n,String key) throws IOException {
        if (!(n instanceof NextflowParameters.NumberToken || n instanceof Number)) throw new IOException("Expected numeric "+key);
        double d=n instanceof NextflowParameters.NumberToken t ? Double.parseDouble(t.text()) : ((Number)n).doubleValue();
        if (!Double.isFinite(d)) throw new IOException("Nonfinite "+key);
        return d;
    }
    private static int index(Object n) throws IOException {
        double d=number(n,"grid index");
        if (d!=(int)d || d<0) throw new IOException("Expected a nonnegative integer grid index");
        return (int)d;
    }
    private static Map<Grid,Marker> markers(Object data) throws IOException {
        Map<Grid,Marker> out=new LinkedHashMap<>();
        for (Object o:array(data)) {
            var m=object(o); var key=new Grid(index(m.get("row")),index(m.get("col"))); var marker=new Marker(key,m);
            if (out.putIfAbsent(key,marker)!=null) throw new IOException("Duplicate array coordinate "+key);
            for (String k:List.of("x","y","imageX","imageY")) marker.get(k);
            if (!(marker.get("dia")>0)) throw new IOException("Invalid marker diameter");
        }
        if (out.isEmpty()) throw new IOException("Empty marker array");
        return out;
    }
    /** Fit a planar similarity with the handedness of the existing classic slide. */
    Fit register(Path path) throws IOException {
        var t=array(root.get("transform"));
        if (t.size()!=3) throw new IOException("Expected a 3 by 3 slide transform");
        double[][] old=new double[3][3];
        for (int i=0;i<3;i++) {
            var r=array(t.get(i)); if (r.size()!=3) throw new IOException("Invalid transform row");
            for (int j=0;j<3;j++) old[i][j]=number(r.get(j),"transform");
        }
        double a0=old[0][0],b0=old[1][0],scale0=Math.hypot(a0,b0);
        double sign=Math.signum(a0*old[1][1]-b0*old[0][1]);
        if (!(scale0>0) || sign==0 || Math.abs(old[0][1]+sign*b0)>1e-8*scale0 || Math.abs(old[1][1]-sign*a0)>1e-8*scale0 ||
                old[2][0]!=0 || old[2][1]!=0 || old[2][2]!=1) throw new IOException("Landmark fitting requires a classic similarity transform");
        var pairs=new ArrayList<double[]>();
        var used=new HashSet<Grid>();
        double mx=0,my=0,mu=0,mv=0;
        try (var reader=Files.newBufferedReader(path)) {
            if (!"row\tcol\timage_x\timage_y".equals(reader.readLine())) throw new IOException("Landmark header must be row, col, image_x, image_y separated by tabs");
            for (String line;(line=reader.readLine())!=null;) {
                String[] f=line.split("\t",-1); if(f.length!=4) throw new IOException("Expected four landmark columns");
                var key=new Grid(Integer.parseInt(f[0]),Integer.parseInt(f[1])); var m=fiducials.get(key);
                if (m==null || !used.add(key)) throw new IOException("Unknown or duplicate fiducial "+key);
                double x=m.get("x"),y=sign*m.get("y"),u=FollowupSupport.finite(f[2],"image_x"),v=FollowupSupport.finite(f[3],"image_y");
                pairs.add(new double[]{x,y,u,v}); mx+=x;my+=y;mu+=u;mv+=v;
            }
        }
        int n=pairs.size(); if(n<2) throw new IOException("At least two distinct matched fiducials are needed");
        mx/=n;my/=n;mu/=n;mv/=n;
        double aa=0,bb=0,den=0;
        for (var p:pairs) {
            double x=p[0]-mx,y=p[1]-my,u=p[2]-mu,v=p[3]-mv;
            aa+=x*u+y*v; bb+=x*v-y*u; den+=x*x+y*y;
        }
        double a=aa/den,b=bb/den,scale=Math.hypot(a,b),tx=mu-a*mx+b*my,ty=mv-b*mx-a*my;
        if (!(scale>0) || !Double.isFinite(scale)) throw new IOException("Degenerate fiducial configuration");
        double ss=0,max=0;
        for (var p:pairs) {double e=Math.hypot(a*p[0]-b*p[1]+tx-p[2],b*p[0]+a*p[1]+ty-p[3]);ss+=e*e;max=Math.max(max,e);}
        for (var group:List.of(spots,fiducials)) for (var m:group.values()) {
            double x=m.get("x"),y=m.get("y");
            if (Math.hypot(a0*x+old[0][1]*y+old[0][2]-m.get("imageX"), b0*x+old[1][1]*y+old[1][2]-m.get("imageY"))>1)
                throw new IOException("Existing per-marker positions differ from the global transform by over one pixel. Preserve local alignment with the original workflow.");
            m.put("imageX",a*x-sign*b*y+tx); m.put("imageY",b*x+sign*a*y+ty); m.put("dia",m.get("dia")*scale/scale0);
        }
        root.put("transform",List.of(List.of(a,-sign*b,tx),List.of(b,sign*a,ty),List.of(0,0,1)));
        return new Fit(n,Math.sqrt(ss/n),max);
    }
}
