/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.nio.file.Files;
import java.nio.file.Path;
import java.io.IOException;
import java.util.ArrayList;
import java.util.List;
import java.util.Base64;
import java.io.ByteArrayOutputStream;
import java.awt.image.BufferedImage;
import javax.imageio.ImageIO;
import java.util.Locale;
import javax.xml.stream.XMLOutputFactory;
import javax.xml.stream.XMLStreamException;
import javax.xml.stream.XMLStreamWriter;

/** LDheatmap default greys, right-closed bins and unflipped physical map geometry. */
final class LdHeatmapSvg {
    private LdHeatmapSvg() {}
    static final String[] COLORS={"#4D4D4D","#5D5D5D","#6B6B6B","#767676","#818181","#8A8A8A","#939393","#9C9C9C",
            "#A3A3A3","#ABABAB","#B2B2B2","#B8B8B8","#BFBFBF","#C5C5C5","#CBCBCB","#D0D0D0","#D6D6D6","#DBDBDB","#E0E0E0","#E6E6E6"};
    static String[] palette(Path path) throws IOException {
        if (path==null) return COLORS.clone();
        var result=new ArrayList<String>();
        try (var in=FollowupSupport.textReader(path)) {
            for (String line; (line=in.readLine())!=null; ) {
                String color=line.strip().toUpperCase(Locale.ROOT);
                if (!color.matches("#[0-9A-F]{6}")) throw new IOException("Supply one #RRGGBB hex color per line, starting with high LD");
                result.add(color);
            }
        }
        if (result.isEmpty()) throw new IOException("Empty color palette. Supply at least one #RRGGBB color");
        return result.toArray(String[]::new);
    }
    static int bin(double ld,int colors) {
        if (!(ld>=0 && ld<=1)) return -1;
        // First break at or above 1-LD gives the right-closed cut interval.
        int lo=1, hi=colors;
        while (lo<hi) {
            int mid=lo+(hi-lo)/2;
            if ((double)mid/colors >= 1-ld) hi=mid;
            else lo=mid+1;
        }
        return lo-1;
    }
    private static void attrs(XMLStreamWriter x,String... pairs) throws XMLStreamException {
        for (int i=0;i<pairs.length;i+=2) x.writeAttribute(pairs[i],pairs[i+1]);
    }
    private static void line(XMLStreamWriter x,double x1,double y1,double x2,double y2,String color) throws XMLStreamException {
        x.writeEmptyElement("line");
        attrs(x,"x1",Double.toString(x1),"y1",Double.toString(y1),"x2",Double.toString(x2),"y2",Double.toString(y2),"stroke",color);
    }
    private static void text(XMLStreamWriter x,int px,int py,int size,String label) throws XMLStreamException {
        x.writeStartElement("text");
        attrs(x,"x",Integer.toString(px),"y",Integer.toString(py),"font-size",Integer.toString(size));
        x.writeCharacters(label); x.writeEndElement();
    }
    static void write(Path path,LdHeatmapData data,String measure,boolean flip,String[] palette) throws Exception {
        write(path, data, measure, flip, palette, List.of(), false);
    }

    static void write(Path path,LdHeatmapData data,String measure,boolean flip,String[] palette,
                      List<int[]> blocks,boolean compact) throws Exception {
        int n=data.markers.size();
        int height=flip ? 570 : 735;
        String label=measure.equals("r2") ? "r²" : "|D′|";
        double side=540, base=600, left=48, cell=side/n;
        long lo=data.markers.stream().mapToLong(LdHeatmapData.Marker::position).min().orElseThrow();
        long hi=data.markers.stream().mapToLong(LdHeatmapData.Marker::position).max().orElseThrow();
        try (var out=Files.newBufferedWriter(path)) {
            var x=XMLOutputFactory.newFactory().createXMLStreamWriter(out);
            x.writeStartDocument("UTF-8","1.0"); x.writeStartElement("svg");
            x.writeDefaultNamespace("http://www.w3.org/2000/svg");
            attrs(x,"viewBox","0 0 750 "+height,"width","750","height",Integer.toString(height),"role","img","font-family","sans-serif","fill","#242424");
            x.writeStartElement("title"); x.writeCharacters("Pairwise linkage disequilibrium, "+label); x.writeEndElement();
            text(x,48,34,22,"Pairwise linkage disequilibrium ("+label+")");
            x.writeStartElement("g"); attrs(x,"id","heatmap","shape-rendering","crispEdges");
            // Rotate and reflect the original square into a horizontal map with diamonds below it.
            double flippedWidth=650, flippedLeft=50, flippedTop=162;
            if (flip) {
                double a=flippedWidth/(2*side);
                x.writeAttribute("transform","matrix("+a+" "+(-a)+" "+(-a)+" "+(-a)+" "
                        +(flippedLeft+a*(base-left))+" "+(flippedTop+a*(base+left))+")");
            }
            if (compact && n>300) {
                var image=new BufferedImage(n,n,BufferedImage.TYPE_INT_ARGB);
                int[] colors=new int[palette.length];
                for (int k=0;k<colors.length;k++) colors[k]=0xff000000 | Integer.parseInt(palette[k].substring(1),16);
                for (int i=0;i<n;i++) for (int j=i+1;j<n;j++) {
                    int bin=bin(data.values[i][j-i-1],palette.length);
                    if (bin>=0) image.setRGB(i,n-1-j,colors[bin]);
                }
                var encoded=new ByteArrayOutputStream();
                ImageIO.write(image,"PNG",encoded);
                x.writeEmptyElement("image");
                attrs(x,"x",Double.toString(left),"y",Double.toString(base-side),
                        "width",Double.toString(side),"height",Double.toString(side),
                        "preserveAspectRatio","none","image-rendering","pixelated",
                        "href","data:image/png;base64,"+Base64.getEncoder().encodeToString(encoded.toByteArray()));
            } else {
                for (int i=0;i<n;i++) for (int j=i+1;j<n;j++) {
                    int bin=bin(data.values[i][j-i-1],palette.length);
                    x.writeEmptyElement("rect");
                    attrs(x,"x",Double.toString(left+i*cell),"y",Double.toString(base-(j+1)*cell),
                            "width",Double.toString(cell),"height",Double.toString(cell),
                            "data-i",Integer.toString(i+1),"data-j",Integer.toString(j+1),"fill",bin<0 ? "none" : palette[bin]);
                }
            }
            for (int[] bounds : blocks) {
                double start=left+bounds[0]*cell, end=left+(bounds[1]+1)*cell;
                double top=base-(bounds[1]+1)*cell, bottom=base-bounds[0]*cell;
                x.writeEmptyElement("polygon");
                attrs(x,"points",start+","+top+" "+end+","+top+" "+start+","+bottom,
                        "fill","none","stroke","#262626","stroke-width","1.5");
            }
            x.writeEndElement();
            x.writeStartElement("g"); attrs(x,"id","map");
            double offset=0.075*side, first=cell/2, span=side-cell;
            double flipFirst=flippedLeft+flippedWidth/(2*n), flipSpan=flippedWidth*(1-1.0/n);
            if (hi>lo) {
                if (flip) line(x,flipFirst,100,flipFirst+flipSpan,100,"#252525");
                else line(x,left+first+offset,base-first+offset,left+first+span+offset,base-first-span+offset,"#252525");
            }
            for (int i=0;i<n;i++) {
                var m=data.markers.get(i);
                double fraction=hi==lo ? 0.5 : (double)(m.position()-lo)/(hi-lo);
                double mapped=first+fraction*span;
                x.writeStartElement("g"); attrs(x,"data-marker",m.id(),"data-position",Long.toString(m.position()));
                x.writeStartElement("title"); x.writeCharacters(m.id()+" at "+m.position()); x.writeEndElement();
                if (flip) line(x,flippedLeft+(i+0.5)*flippedWidth/n,flippedTop,flipFirst+fraction*flipSpan,100,"#8A8A8A");
                else line(x,left+(i+0.5)*cell,base-(i+0.5)*cell,left+mapped+offset,base-mapped+offset,"#8A8A8A");
                x.writeEndElement();
            }
            x.writeEndElement();
            String spanLabel=String.format(Locale.ROOT,"%.1f kb", (hi-lo)/1000.0);
            text(x,48,flip ? 75 : 660,15,(data.assumedMap ? "Assumed 1 kb spacing" : "Physical map")
                    +" · "+lo+"–"+hi+" bp ("+spanLabel+")");
            text(x,48,height-41,15,label);
            for (int k=0;k<palette.length;k++) {
                x.writeEmptyElement("rect");
                attrs(x,"x",Double.toString(95+320.0*k/palette.length),"y",Integer.toString(height-54),"width",Double.toString(320.0/palette.length),"height","14","fill",palette[palette.length-k-1]);
            }
            text(x,93,height-21,12,"0"); text(x,250,height-21,12,"0.5"); text(x,410,height-21,12,"1");
            text(x,448,height-41,13,"Uncolored cells: missing or outside scale");
            x.writeEndElement(); x.writeEndDocument(); x.close();
        }
    }
}
