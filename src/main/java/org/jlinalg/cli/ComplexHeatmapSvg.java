/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.ComplexHeatmapOrder.*;
import static org.jlinalg.cli.ComplexHeatmapAnnotations.Strip;

final class ComplexHeatmapSvg {
    private static final int CELL=18, GAP=15;
    private final BufferedWriter w;
    private ComplexHeatmapSvg(BufferedWriter writer){w=writer;}
    static String esc(String s) throws IOException {
        if(s.codePoints().anyMatch(c->(c<32 && c!=9 && c!=10 && c!=13) || c==65534 || c==65535))
            throw new IOException("Labels and titles must use valid XML characters");
        return s.replace("&","&amp;").replace("<","&lt;").replace(">","&gt;").replace("\"","&quot;");
    }
    private void rect(int x,int y,int width,int height,String color) throws IOException {
        w.write("<rect x=\""+x+"\" y=\""+y+"\" width=\""+width+"\" height=\""+height+"\" fill=\""+color+"\"/>\n");
    }
    private void label(int x,int y,String s,boolean rotated) throws IOException {
        w.write("<text x=\""+x+"\" y=\""+y+"\""+(rotated?" transform=\"rotate(90 "+x+" "+y+")\"":"")+">"+esc(s)+"</text>\n");
    }
    static void write(Path dest,String title,ComplexHeatmapNative.Frame m,double[][] x,Axis rows,Axis cols,
            ComplexHeatmapPalette palette,List<Strip> ra,List<Strip> ca) throws IOException {
        try(var out=Files.newBufferedWriter(dest)) {new ComplexHeatmapSvg(out).draw(title,m,x,rows,cols,palette,ra,ca);}
    }
    private static int maxLabel(List<String> names) {return names.stream().mapToInt(String::length).max().orElse(0)*9+10;}
    private static int[] starts(Axis axis,int origin) {
        int[] y=new int[axis.order().size()];
        for(Slice s:axis.slices()){
            for(int id:s.indices()){y[id]=origin;origin+=CELL;}
            origin+=GAP;
        }
        return y;
    }
    private void draw(String title,ComplexHeatmapNative.Frame m,double[][] x,Axis rows,Axis cols,
                      ComplexHeatmapPalette palette,List<Strip> ra,List<Strip> ca) throws IOException {
        int left=94+CELL*ra.size(), top=126+CELL*ca.size();
        int[] y=starts(rows,top), xx=starts(cols,left);
        int bottom=top+CELL*y.length+GAP*(rows.slices().size()-1);
        int right=left+CELL*xx.length+GAP*(cols.slices().size()-1);
        int legendX=right+maxLabel(m.ids())+32;
        int legendLines=palette.colors.length+5;
        int legendWidth=160;
        List<Strip> strips=new ArrayList<>(ra); strips.addAll(ca);
        for(Strip s:strips) {
            legendLines+=s.legend().size()+2;
            legendWidth=Math.max(legendWidth,Math.max(maxLabel(new ArrayList<>(s.legend().keySet())),s.name().length()*9)+48);
        }
        int width=Math.max(legendX+legendWidth,title.length()*13+32);
        int height=Math.max(bottom+maxLabel(m.names())+24,64+legendLines*18);
        w.write("<svg xmlns=\"http://www.w3.org/2000/svg\" viewBox=\"0 0 "+width+" "+height+"\" width=\""+width+"\" height=\""+height+"\">\n<title>"+esc(title.isEmpty()?"Expression heatmap":title)+"</title>\n");
        rect(0,0,width,height,"#FFFFFF");
        w.write("<g font-family=\"sans-serif\" font-size=\"12\" fill=\"#222222\">\n");
        if(!title.isEmpty()) label(16,22,title,false);
        for(Slice s:rows.slices()) {
            tree(s.tree(),y,left-CELL*ra.size()-4,false);
            for(int i:s.indices()) {
                for(int j:cols.order()) rect(xx[j],y[i],CELL,CELL,palette.color(x[i][j]));
                label(right+5,y[i]+13,m.ids().get(i),false);
                for(int k=0;k<ra.size();k++) rect(left-CELL*(ra.size()-k),y[i],CELL-2,CELL,ra.get(k).fills()[i]);
            }
        }
        for(Slice s:cols.slices()) {
            tree(s.tree(),xx,top-CELL*ca.size()-4,true);
            for(int j:s.indices()) {
                label(xx[j]+5,bottom+5,m.names().get(j),true);
                for(int k=0;k<ca.size();k++) rect(xx[j],top-CELL*(ca.size()-k),CELL,CELL-2,ca.get(k).fills()[j]);
            }
        }
        int ly=44; label(legendX,ly,"Matrix value",false);
        for(int k=0;k<palette.breaks.length;k++) {
            ly+=18;rect(legendX,ly-11,16,12,palette.colors[k]);label(legendX+22,ly,Double.toString(palette.breaks[k]),false);
        }
        for(int k=0;k<strips.size();k++) {
            Strip strip=strips.get(k);ly+=28;
            label(legendX,ly,(k<ra.size()?"Row":"Column")+" "+(k<ra.size()?k+1:k-ra.size()+1)+"  "+strip.name(),false);
            for(var e:strip.legend().entrySet()){ly+=18;rect(legendX,ly-11,16,12,e.getValue());label(legendX+22,ly,e.getKey(),false);}
        }
        for(int k=0;k<ra.size();k++)label(left-CELL*(ra.size()-k),bottom+14,Integer.toString(k+1),false);
        for(int k=0;k<ca.size();k++)label(right+5,top-CELL*(ca.size()-k)+13,Integer.toString(k+1),false);
        for(Slice slice:rows.slices()) if(!slice.group().isEmpty()) {
            int a=y[slice.indices().get(0)], b=y[slice.indices().get(slice.indices().size()-1)];
            w.write("<title>"+esc(slice.group())+"</title>\n");
            label(9,(a+b)/2+9,slice.group(),true);
        }
        for(Slice slice:cols.slices()) if(!slice.group().isEmpty()) label(xx[slice.indices().get(0)],44,slice.group(),false);
        w.write("</g></svg>\n");
    }
    private record Point(double along,double depth) {}
    private void tree(Node root,int[] pos,int base,boolean columns) throws IOException {
        if(root==null || root.leaf()>=0) return;
        var stack=new ArrayDeque<Node>(); var visited=new ArrayDeque<Node>(); stack.push(root);
        while(!stack.isEmpty()) {
            Node n=stack.pop(); visited.push(n);
            if(n.leaf()<0) {stack.push(n.left());stack.push(n.right());}
        }
        Map<Node,Point> points=new IdentityHashMap<>();
        while(!visited.isEmpty()) {
            Node n=visited.pop();
            if(n.leaf()>=0) {points.put(n,new Point(pos[n.leaf()]+CELL*.5,base));continue;}
            Point a=points.remove(n.left()),b=points.remove(n.right());
            double h=base-(root.height()==0?0:64*n.height()/root.height());
            w.write("<path fill=\"none\" stroke=\"#555\" d=\"");
            if(columns) w.write("M"+a.along+" "+a.depth+" V"+h+" H"+b.along+" V"+b.depth);
            else w.write("M"+a.depth+" "+a.along+" H"+h+" V"+b.along+" H"+b.depth);
            w.write("\"/>\n");
            points.put(n,new Point((a.along+b.along)/2,h));
        }
    }
}
