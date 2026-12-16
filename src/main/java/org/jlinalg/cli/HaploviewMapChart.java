/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.awt.BasicStroke;
import java.awt.Color;
import java.awt.Font;
import java.awt.Graphics2D;
import java.awt.Polygon;
import java.awt.RenderingHints;
import java.awt.font.FontRenderContext;
import java.awt.geom.AffineTransform;
import java.nio.file.Path;
import java.io.IOException;
import java.util.List;
import java.util.Locale;
import org.knowm.xchart.internal.chartpart.IChart;
import org.knowm.xchart.ChartEncoder;

/** Diamond LD maps using the full-size Haploview 4.2 exported pair statistics. */
final class HaploviewMapChart implements IChart {
    static final Color EMPTY = new Color(212,208,200);
    private static final Font LABEL = new Font("SansSerif",Font.PLAIN,12);
    private static final Font TITLE = new Font("SansSerif",Font.BOLD,16);
    private static final FontRenderContext METRICS = new FontRenderContext(null,true,true);
    private final HaploviewMapData data;
    private final String title, scheme, values, highlight;
    private final int width, height, left, trackY, base, pitch, radius;

    HaploviewMapChart(HaploviewMapData data, String title, String scheme, String values, int pitch, String highlight) throws IOException {
        this.highlight=highlight;
        if (highlight != null && data.markers.stream().noneMatch(m -> m.id().equals(highlight)))
            throw new IOException("Highlighted marker absent from included markers: " + highlight);
        this.data=data; this.title=title; this.scheme=scheme; this.values=values; this.pitch=pitch;
        radius = switch (pitch) { case 50 -> 24; case 24 -> 11; default -> 6; };
        int longest = 0;
        if (pitch != 12)
            for (var m : data.markers) longest = Math.max(longest,textWidth(m.id(),LABEL));
        long span = ((long)data.markers.size()-1)*pitch;
        int separation=0;
        for (var p : data.pairs) separation=Math.max(separation,p.right()-p.left());
        for (var b : data.blocks) separation=Math.max(separation,b.members().get(b.members().size()-1)-b.members().get(0));
        long w=Math.max(Math.max(380L,textWidth(title,TITLE)+50L),span+2L*(radius+32));
        if (w > Integer.MAX_VALUE/2) throw new IOException("Plot dimensions exceed the graphics range. Select a smaller interval");
        width=(int)w;
        left=(width-(int)span)/2;
        trackY=80;
        base=trackY+65+longest;
        height=Math.toIntExact(base+(long)separation*pitch/2+radius+40);
    }

    private static int textWidth(String value,Font font) {
        return (int)Math.ceil(font.getStringBounds(value,METRICS).getWidth());
    }

    @Override public String getTitle(){ return title; }
    @Override public int getWidth(){ return width; }
    @Override public int getHeight(){ return height; }
    int markerX(int i){ return left+i*pitch; }
    int centerX(HaploviewMapData.Pair p){ return left+(p.left()+p.right())*(pitch/2); }
    int centerY(HaploviewMapData.Pair p){ return base+(p.right()-p.left())*(pitch/2); }
    int physicalX(int i){
        int last=data.markers.size()-1;
        long min=data.markers.get(0).bp(), max=data.markers.get(last).bp();
        double prop=max==min ? .5 : (double)(data.markers.get(i).bp()-min)/(max-min);
        return left+(int)Math.round(prop*(last*pitch));
    }

    Color fill(HaploviewMapData.Pair p) {
        if (scheme.equals("rsq")) {
            if (!Double.isFinite(p.rsq())) return null;
            int gray=(int)(255*(1-p.rsq()));
            return new Color(gray,gray,gray);
        }
        if (!Double.isFinite(p.dprime()) || !Double.isFinite(p.lod())) return null;
        if (p.lod() <= 2) return p.dprime() > .99 ? new Color(192,192,240) : Color.WHITE;
        int channel = p.dprime() < .5 ? 224 : (int)(446*(1-p.dprime()));
        return new Color(255,channel,channel);
    }

    String label(HaploviewMapData.Pair p) {
        double v=switch (values) {case "rsq" -> p.rsq(); case "dprime" -> p.dprime(); default -> Double.NaN;};
        int percent=(int)(v*100);
        if (pitch<50 || !Double.isFinite(v) || percent==100 || fill(p)==null) return "";
        return Integer.toString(percent);
    }

    void save(Path output,String format) throws IOException {
        // Raster encoding requires both the drawing surface and the encoded output in memory.
        if (format.equals("png") && (long)width*height > Math.min(Integer.MAX_VALUE/4L,Runtime.getRuntime().maxMemory()/12))
            throw new IOException("PNG exceeds the available raster memory. Select --format svg, reduce --zoom, or restrict the interval");
        java.nio.file.Files.write(output,ChartEncoder.getBytes(this,format));
    }

    @Override public void paint(Graphics2D source,int drawWidth,int drawHeight) {
        Graphics2D g=(Graphics2D)source.create();
        try {
            g.scale((double)drawWidth/width,(double)drawHeight/height);
            g.setRenderingHint(RenderingHints.KEY_ANTIALIASING,RenderingHints.VALUE_ANTIALIAS_ON);
            g.setColor(Color.WHITE);g.fillRect(0,0,width,height);
            g.setColor(Color.BLACK);g.setFont(TITLE);g.drawString(title,18,24);
            g.setFont(LABEL);
            String statistic=values.equals("dprime")?"D′":values.equals("rsq")?"r²":"off";
            g.drawString("Color  "+(scheme.equals("rsq")?"r²":"D′ / LOD")+"     Cell values  "+(pitch<50?"off":statistic),18,45);
            int last=data.markers.size()-1;
            long start=data.markers.get(0).bp(),end=data.markers.get(last).bp();
            g.drawString((data.chromosome.isEmpty()?"":data.chromosome+"  ")+String.format(Locale.ROOT,"%,d–%,d bp",start,end),18,65);
            g.setColor(Color.DARK_GRAY);g.drawLine(left,trackY,markerX(last),trackY);
            for(int i=0;i<=last;i++) drawMarker(g,i);
            // A missing pair keeps the background of the triangle. A measured zero has its own fill.
            java.awt.Shape previousClip=g.getClip();
            g.clipRect(0,base,width,height-base);
            int tipY=base+last*(pitch/2)+radius;
            g.setColor(EMPTY);g.fillPolygon(new int[]{left-radius,left+last*(pitch/2),markerX(last)+radius},
                    new int[]{base,tipY,base},3);
            for(var p:data.pairs) drawPair(g,p);
            g.setClip(previousClip);
            for(var b:data.blocks) drawBlock(g,b);
        } finally {g.dispose();}
    }

    boolean highlighted(int i) {
        var m=data.markers.get(i);
        return m.annotated() || m.id().equals(highlight);
    }

    private void drawMarker(Graphics2D g,int i) {
        int x=markerX(i),px=physicalX(i);
        var m=data.markers.get(i);
        boolean selected=highlighted(i);
        g.setColor(selected?new Color(0,150,0):Color.DARK_GRAY);g.setStroke(new BasicStroke(1));
        g.drawLine(px,trackY-3,px,trackY+3);g.drawLine(px,trackY+3,x,trackY+13);
        if (pitch>12) {
            if (selected) g.drawLine(x,trackY+13,x,base-25-textWidth(m.id(),LABEL));
            AffineTransform previous=g.getTransform();
            g.translate(x+4,base-22);g.rotate(-Math.PI/2);g.setColor(Color.BLACK);
            g.drawString(m.id(),0,0);
            if (selected) {
                g.setColor(new Color(0,150,0));
                g.drawRect(-2,-g.getFontMetrics().getAscent(),textWidth(m.id(),LABEL)+4,g.getFontMetrics().getHeight());
            }
            g.setTransform(previous);
        }
        if (pitch>=24) {
            g.setColor(Color.DARK_GRAY);String value=Integer.toString(m.ordinal());
            g.drawString(value,x-g.getFontMetrics().stringWidth(value)/2,base-4);
        }
    }

    private void drawPair(Graphics2D g,HaploviewMapData.Pair p) {
        Color color=fill(p);
        if(color==null)return;
        int x=centerX(p),y=centerY(p);
        g.setColor(color);
        g.fill(new Polygon(new int[]{x,x+radius,x,x-radius},new int[]{y-radius,y,y+radius,y},4));
        String text=label(p);
        if(text.isEmpty())return;
        boolean dark=color.getRed()<175 && color.getGreen()<175 && color.getBlue()<175;
        g.setColor(dark?Color.WHITE:Integer.parseInt(text)<50?Color.GRAY:Color.BLACK);
        g.drawString(text,x-g.getFontMetrics().stringWidth(text)/2,y+g.getFontMetrics().getAscent()/2);
    }

    private void drawBlock(Graphics2D g,HaploviewMapData.Block block) {
        List<Integer> members=block.members();
        int first=members.get(0),last=members.get(members.size()-1);
        int x1=markerX(first)-radius,x2=markerX(last)+radius;
        int tipX=left+(first+last)*(pitch/2),tipY=base+(last-first)*(pitch/2)+radius;
        g.setColor(Color.BLACK);g.setStroke(new BasicStroke(2.5f));
        g.drawLine(x1,base,tipX,tipY);g.drawLine(tipX,tipY,x2,base);
        for(int member:members)g.drawLine(markerX(member)-radius,base,markerX(member)+radius,base);
    }
}
