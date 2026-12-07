/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import java.util.Map;
import javax.xml.stream.XMLOutputFactory;
import javax.xml.stream.XMLStreamException;
import javax.xml.stream.XMLStreamWriter;

/** Standalone vector display using the same data coordinates as the native ggtree tables. */
final class GgtreeNativeSvg {
    private GgtreeNativeSvg() { }
    private static final class Frame {
        final double min, max, dx, dy;
        final int height;
        Frame(GgtreeNative.Layout g,GgtreeNativeAnnotations a) {
            double left=g.minX,right=g.maxX;
            for (var t:a.tiles) { left=Math.min(left,t.x()-t.width()/2);right=Math.max(right,t.x()+t.width()/2); }
            min=left;max=right;dx=860/(left==right?1:right-left);
            height=Math.max(260,Math.min(18000,40+18*g.tips)); dy=(height-55.0)/g.tips;
        }
        double x(double v) { return 35+(v-min)*dx; }
        double y(double v) { return height-35-(v-.5)*dy; }
    }
    private record Swatch(String label,String fill,double x,double y) { }
    private record Guide(GgtreeNativeAnnotations.Legend legend,double top,List<Swatch> swatches) { }

    private static int textWidth(String value) { return 9*value.codePointCount(0,value.length()); }

    private static List<Guide> guides(GgtreeNativeAnnotations a,int width,int top) {
        List<Guide> result=new ArrayList<>();
        for (var legend:a.legends) {
            var scale=legend.scale();
            int x=35,y=top+23;
            List<Swatch> swatches=new ArrayList<>();
            List<Map.Entry<String,String>> labels=new ArrayList<>(scale.levels.entrySet());
            if (scale.continuous && Double.isFinite(scale.min) && scale.min==scale.max)
                labels.add(Map.entry(Double.toString(scale.min),scale.colour(Double.toString(scale.min))));
            if (scale.continuous && Double.isFinite(scale.min) && scale.min!=scale.max) x+=310;
            if (scale.hasMissing || (scale.continuous && !Double.isFinite(scale.min)))
                labels.add(Map.entry(!scale.hasObserved ? "No observed values" :
                        scale.continuous && !Double.isFinite(scale.min) ? "No finite values" : "Missing",scale.missing));
            for (var entry:labels) {
                int span=40+textWidth(entry.getKey());
                if (x>35 && x+span>width-20) { x=35;y+=23; }
                swatches.add(new Swatch(entry.getKey(),entry.getValue(),x,y));
                x+=span;
            }
            result.add(new Guide(legend,top,swatches));
            top=y+35;
        }
        return result;
    }

    private static void drawGuide(XMLStreamWriter w,Guide guide) throws XMLStreamException {
        var scale=guide.legend.scale();
        w.writeStartElement("g");attrs(w,"class","legend","data-scale",guide.legend.title());
        text(w,guide.legend.title(),35,guide.top,"start","black","legend-title");
        if (scale.continuous && Double.isFinite(scale.min) && scale.min!=scale.max) {
            int steps=64;
            for (int i=0;i<=steps;i++) {
                w.writeEmptyElement("rect");
                attrs(w,"class","legend-ramp","x",""+(35+3*i),"y",""+(guide.top+9),"width","3.1","height","10",
                        "fill",scale.at(i/(double)steps));
            }
            text(w,Double.toString(scale.min),35,guide.top+34,"start","black","legend-minimum");
            text(w,Double.toString(scale.max),230,guide.top+34,"end","black","legend-maximum");
        }
        for (var s:guide.swatches) {
            w.writeEmptyElement("rect");attrs(w,"class","legend-swatch","data-value",s.label,"x",""+s.x,"y",""+(s.y-10),
                    "width","13","height","11","fill",s.fill,"stroke","#777777","stroke-width",".6");
            text(w,s.label,s.x+18,s.y,"start","black","legend-label");
        }
        w.writeEndElement();
    }

    static void write(Path file,GgtreeNative.Layout g,GgtreeNativeAnnotations a,boolean labels) throws IOException {
        Frame f=new Frame(g,a);
        try (var out=Files.newBufferedWriter(file)) {
            XMLStreamWriter w=XMLOutputFactory.newFactory().createXMLStreamWriter(out);
            try {
                w.writeStartElement("svg");w.writeDefaultNamespace("http://www.w3.org/2000/svg");
                int labelChars=0;
                if (labels) for (String value:a.display) if (value!=null) labelChars=Math.max(labelChars,value.codePointCount(0,value.length()));
                int canvasWidth=Math.max(960,930+9*labelChars);
                for (var legend:a.legends) {
                    canvasWidth=Math.max(canvasWidth,80+textWidth(legend.title()));
                    for (String s:legend.scale().levels.keySet()) canvasWidth=Math.max(canvasWidth,100+textWidth(s));
                }
                List<Guide> guides=guides(a,canvasWidth,f.height+12);
                int canvasHeight=f.height;
                for (var guide:guides) {
                    canvasHeight=(int)guide.top+48;
                    for (var sw:guide.swatches) canvasHeight=Math.max(canvasHeight,(int)sw.y+16);
                }
                attrs(w,"width",""+canvasWidth,"height",""+canvasHeight,"viewBox","0 0 "+canvasWidth+" "+canvasHeight,
                        "font-family","sans-serif","font-size","11");
                w.writeStartElement("title");w.writeCharacters("Rectangular phylogenetic tree");w.writeEndElement();
                w.writeEmptyElement("rect");attrs(w,"width","100%","height","100%","fill","white");
                for (String layer:new String[]{"horizontal","vertical"}) for (var n:g.rows) {
                    var p=g.rows[n.parent()-1];boolean h=layer.equals("horizontal");
                    w.writeEmptyElement("line");
                    attrs(w,"class",layer,"data-node",""+n.node(),"stroke","black","stroke-linecap","round",
                            "x1",""+f.x(p.x()),"y1",""+f.y(h?n.y():p.y()),"x2",""+f.x(h?n.x():p.x()),"y2",""+f.y(n.y()));
                }
                for (var t:a.tiles) {
                    w.writeStartElement("rect");attrs(w,"class","tile","data-label",t.label(),"data-variable",t.variable(),
                            "x",""+f.x(t.x()-t.width()/2),"y",""+f.y(t.y()+.5),"width",""+(f.dx*t.width()),
                            "height",""+f.dy,"fill",t.fill(),"stroke","white","stroke-width",".6");
                    w.writeStartElement("title");w.writeCharacters(t.label()+" · "+t.variable()+": "+t.value());w.writeEndElement();w.writeEndElement();
                }
                if (!a.tiles.isEmpty()) {
                    String last=null;
                    for (var t:a.tiles) if (!t.variable().equals(last)) {
                        text(w,t.variable(),f.x(t.x()),f.height-12,"middle","black","column");
                        last=t.variable();
                    }
                }
                for (var n:g.rows) if (n.tip()) {
                    int i=n.node()-1;
                    if (a.tipColours!=null) {
                        w.writeEmptyElement("circle");attrs(w,"class","tip","data-node",""+n.node(),
                                "cx",""+f.x(n.x()),"cy",""+f.y(n.y()),"r","2.5","fill",a.tipColours[i]);
                    }
                    String s=a.display[i];
                    if (labels && s!=null && !s.isEmpty() && !s.equals("NA"))
                        text(w,s,f.x(a.hasHeatmap?f.max:n.x())+4,f.y(n.y())+3,"start",a.tipColours==null?"black":a.tipColours[i],"tip-label");
                }
                for (var guide:guides) drawGuide(w,guide);
                w.writeEndElement();
            } finally { w.close(); }
        } catch (XMLStreamException e) { throw new IOException("Could not write ggtree vector figure",e); }
    }
    private static void attrs(XMLStreamWriter w,String... attr) throws XMLStreamException {
        for (int i=0;i<attr.length;i+=2) w.writeAttribute(attr[i],attr[i+1]);
    }
    private static void text(XMLStreamWriter w,String s,double x,double y,String align,String color,String css) throws XMLStreamException {
        w.writeStartElement("text");attrs(w,"x",""+x,"y",""+y,"text-anchor",align,"fill",color,"class",css);
        w.writeCharacters(s);w.writeEndElement();
    }
}
