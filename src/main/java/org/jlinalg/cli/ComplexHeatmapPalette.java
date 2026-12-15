/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.util.*;

/** circlize-compatible opaque sRGB knots and piecewise interpolation in D65 CIE Lab. */
final class ComplexHeatmapPalette {
    private static final double KAPPA=24389.0/27, EPS=216.0/24389;
    static final String NA="#BEBEBE";
    final double[] breaks;
    final String[] colors;
    private final double[][] lab;

    ComplexHeatmapPalette(double[] breaks,String[] colors) throws IOException {
        if(breaks.length!=colors.length || breaks.length<2) throw new IOException("Supply at least two distinct color stops");
        this.breaks=breaks.clone(); this.colors=colors.clone(); lab=new double[breaks.length][];
        for(int i=0;i<breaks.length;i++) {
            if(!Double.isFinite(breaks[i]) || (i>0 && breaks[i]<=breaks[i-1]))
                throw new IOException("Color stops must be finite and strictly increasing");
            this.colors[i]=hex(colors[i]);
            int rgb=Integer.parseInt(this.colors[i].substring(1),16);
            double r=linear(rgb>>16),g=linear((rgb>>8)&255),b=linear(rgb&255);
            double x=transform((.412453*r+.357580*g+.180423*b)/.95047);
            double y=transform(.212671*r+.715160*g+.072169*b);
            double z=transform((.019334*r+.119193*g+.950227*b)/1.08883);
            lab[i]=new double[]{116*y-16,500*(x-y),200*(y-z)};
        }
    }
    static String hex(String color) throws IOException {
        if(!color.matches("#[a-fA-F0-9]{6}")) throw new IOException("Supply opaque #RRGGBB colors: "+color);
        return color.toUpperCase(Locale.ROOT);
    }
    private static double linear(int channel) {
        double u=channel/255.0;
        return u>.03928?Math.pow((u+.055)/1.055,2.4):u/12.92;
    }
    private static double transform(double t) {return t>EPS?Math.cbrt(t):(KAPPA*t+16)/116;}
    private static double inverse(double f) {return f>6.0/29?f*f*f:(116*f-16)/KAPPA;}
    private static int channel(double x) {
        double u=x>.00304?1.055*Math.pow(x,1/2.4)-.055:12.92*x;
        return (int)Math.round(255*Math.max(0,Math.min(1,u)));
    }
    String color(double v) {
        if(Double.isNaN(v)) return NA;
        if(v<=breaks[0]) return colors[0];
        if(v>=breaks[breaks.length-1]) return colors[colors.length-1];
        int hi=Arrays.binarySearch(breaks,v);
        if(hi>=0) return colors[hi];
        hi=-hi-1;
        double t=(v-breaks[hi])/(breaks[hi]-breaks[hi-1]);
        double[] a=lab[hi-1],b=lab[hi];
        double fy=((b[0]+t*(b[0]-a[0]))+16)/116;
        double x=.95047*inverse(fy+(b[1]+t*(b[1]-a[1]))/500);
        double y=inverse(fy);
        double z=1.08883*inverse(fy-(b[2]+t*(b[2]-a[2]))/200);
        int rgb=(channel(3.240479*x-1.537150*y-.498535*z)<<16)
            |(channel(-.969256*x+1.875992*y+.041556*z)<<8)|channel(.055648*x-.204043*y+1.057311*z);
        return "#"+HexFormat.of().withUpperCase().toHexDigits(rgb,6);
    }
}
