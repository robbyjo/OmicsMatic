/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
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
    static void write(Path file,GgtreeNative.Layout g,GgtreeNativeAnnotations a,boolean labels) throws IOException {
        Frame f=new Frame(g,a);
        try (var out=Files.newBufferedWriter(file)) {
            XMLStreamWriter w=XMLOutputFactory.newFactory().createXMLStreamWriter(out);
            try {
                w.writeStartElement("svg");w.writeDefaultNamespace("http://www.w3.org/2000/svg");
                int labelChars=0;
                if (labels) for (String value:a.display) if (value!=null) labelChars=Math.max(labelChars,value.codePointCount(0,value.length()));
                int canvasWidth=Math.max(960,930+9*labelChars);
                attrs(w,"width",""+canvasWidth,"height",""+f.height,"viewBox","0 0 "+canvasWidth+" "+f.height,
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
