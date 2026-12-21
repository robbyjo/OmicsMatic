/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.awt.*;
import java.awt.image.BufferedImage;
import java.io.IOException;
import java.nio.file.Path;
import java.util.*;
import java.util.List;
import javax.imageio.ImageIO;

/** Java2D renderer. Coalesce repeated pixels in the same series, never the exported coordinates. */
final class QqmanPlot implements AutoCloseable {
    private static final Color INK=new Color(0x152C40), MUTED=new Color(0x435E70),
            RED=new Color(0xC13242), BLUE=new Color(0x1169B9), TEAL=new Color(0x00665F);
    private static final int LEFT=156, TOP=205;
    private final int width,height,right,bottom,radius;
    private final BufferedImage image;
    private final Graphics2D g;
    private final double xmin,xmax,ymin,ymax;
    private final BitSet pixels;
    private int lastTickEnd=-1;
    private final List<Label> chromosomes=new ArrayList<>();
    private record Label(int x,int y,String text) {}
    private final List<Label> labels=new ArrayList<>();

    QqmanPlot(String title,int n,boolean qq,double low,double high,double max,String axis) {
        width=qq?1400:2400;
        height=qq?1400:1240;
        right=width-76;
        bottom=height-142;
        radius=n>100000?2:n>2000?3:5;
        // QQ uses the usual R plot expansion. Manhattan uses internal axes.
        xmin=qq?-.04*high:low;
        xmax=qq?1.04*high:high;
        ymin=max==0?-1:qq?-.04*max:0;
        ymax=max==0?1:qq?1.04*max:max;
        image=new BufferedImage(width,height,BufferedImage.TYPE_INT_RGB);
        pixels=new BitSet(width*height);
        g=image.createGraphics();
        g.setRenderingHint(RenderingHints.KEY_ANTIALIASING,RenderingHints.VALUE_ANTIALIAS_ON);
        g.setRenderingHint(RenderingHints.KEY_TEXT_ANTIALIASING,RenderingHints.VALUE_TEXT_ANTIALIAS_ON);
        g.setColor(Color.WHITE);
        g.fillRect(0,0,width,height);
        g.setColor(TEAL);
        g.fillRect(LEFT,46,42,6);
        text(qq?"QUANTILE–QUANTILE":"MANHATTAN",LEFT+60,58,24,true,TEAL,0);
        String count=String.format(Locale.ROOT,"%,d %s",n,n==1?"variant":"variants");
        text(count,right,58,25,false,MUTED,1);
        int size=48;
        while (size>12 && g.getFontMetrics(font(size,true)).stringWidth(title)>right-LEFT) size--;
        text(title,LEFT,125,size,true,INK,0);
        text(axis,(LEFT+right)/2,height-42,32,true,INK,.5);
        g.rotate(-Math.PI/2);
        text(qq?"Observed −log₁₀(p)":"−log₁₀(p)",-(TOP+bottom)/2,53,32,true,INK,.5);
        g.rotate(Math.PI/2);
        numberAxis(false);
        if (qq) numberAxis(true);
        g.setColor(new Color(0x89A0AC));
        g.setStroke(new BasicStroke(2));
        g.drawLine(LEFT,TOP,LEFT,bottom);
        g.drawLine(LEFT,bottom,right,bottom);
    }

    private static Font font(int size,boolean bold) {
        return new Font(Font.SANS_SERIF,bold?Font.BOLD:Font.PLAIN,size);
    }

    private void text(String s,int x,int y,int size,boolean bold,Color c,double align) {
        g.setColor(c);
        g.setFont(font(size,bold));
        g.drawString(s,x-(int)Math.round(align*g.getFontMetrics().stringWidth(s)),y);
    }

    private int x(double v) { return LEFT+(int)Math.round((right-LEFT)*(v-xmin)/(xmax-xmin)); }
    private int y(double v) { return bottom-(int)Math.round((bottom-TOP)*(v-ymin)/(ymax-ymin)); }

    private void numberAxis(boolean horizontal) {
        double max=horizontal?xmax:ymax;
        double base=Math.pow(10,Math.floor(Math.log10(max/7)));
        double step=base;
        for (double m:new double[]{1,2,2.5,5,10}) if ((step=base*m)>=max/9) break;
        for (int i=0;i*step<=max;i++) {
            double at=i*step;
            String s=at==Math.rint(at)?Long.toString(Math.round(at))
                    :at<.001?String.format(Locale.ROOT,"%.1e",at)
                    :java.math.BigDecimal.valueOf(at).setScale(5,java.math.RoundingMode.HALF_UP)
                        .stripTrailingZeros().toPlainString();
            if (horizontal) tick(at,s);
            else {
                int row=y(at);
                g.setColor(new Color(0xDFE7EB));
                g.setStroke(new BasicStroke(1.4f));
                g.drawLine(LEFT,row,right,row);
                text(s,LEFT-18,row+9,s.length()>5?19:26,false,MUTED,1);
            }
        }
    }

    void tick(double value,String name) {
        int at=x(value);
        g.setClip(null);
        int half=g.getFontMetrics(font(25,false)).stringWidth(name)/2;
        if (at-half<lastTickEnd+5) return;
        lastTickEnd=at+half;
        text(name,at,bottom+43,25,false,MUTED,.5);
        g.setColor(new Color(0x89A0AC));
        g.drawLine(at,bottom,at,bottom+11);
    }

    void chromosomeTick(double value,String name) {
        chromosomes.add(new Label(x(value),bottom,name));
    }

    // Keep the tick at the median. Spread text locally on crowded chromosomes
    // and join each label to its tick. Very large sets use every kth label.
    private void chromosomeAxis() {
        int w=chromosomes.stream().mapToInt(l->g.getFontMetrics(font(24,false)).stringWidth(l.text)).max().orElse(0)+10;
        int stride=Math.max(1,(int)Math.ceil((double)w*chromosomes.size()/(right-LEFT)));
        int lastLeft=LEFT-w;
        for (int i=0;i<chromosomes.size();i++) {
            Label tick=chromosomes.get(i);
            g.setColor(new Color(0x89A0AC));
            g.drawLine(tick.x,bottom,tick.x,bottom+9);
            if (i%stride!=0) continue;
            int remaining=(chromosomes.size()-i-1)/stride;
            int at=Math.max(lastLeft+w,Math.min(tick.x,right-remaining*w));
            g.drawLine(tick.x,bottom+9,at,bottom+24);
            text(tick.text,at,bottom+53,24,false,MUTED,.5);
            lastLeft=at;
        }
    }

    void series(int index) {
        pixels.clear();
        g.setClip(LEFT,TOP,right-LEFT+1,bottom-TOP+1);
        g.setColor(index%2==0?new Color(0x1A1A1A):new Color(0x999999));
    }

    void point(double pos,double score) {
        int cx=x(pos),cy=y(score),k=cy*width+cx;
        if (pixels.get(k)) return;
        pixels.set(k);
        g.fillOval(cx-radius,cy-radius,2*radius+1,2*radius+1);
    }

    void label(double pos,double score,String name) { labels.add(new Label(x(pos),y(score),name)); }

    private void line(Color color,int x1,int y1,int x2,int y2) {
        g.setColor(color);
        g.setStroke(new BasicStroke(2.5f));
        g.drawLine(x1,y1,x2,y2);
    }

    private void annotate() throws IOException {
        var used=new ArrayList<Rectangle>();
        for (Label label:labels) {
            int w=24+g.getFontMetrics(font(23,true)).stringWidth(label.text);
            Rectangle box=null;
            search:
            for (int offset:new int[]{-68,28,-122,82,-176,136,-230,190,-284,244}) {
                for (int shift:new int[]{0,-w/3,w/3}) {
                    int left=Math.max(LEFT+4,Math.min(right-w-4,label.x-w/2+shift));
                    var r=new Rectangle(left,label.y+offset,w,42);
                    if (r.y<TOP+1 || r.y+42>bottom || used.stream().anyMatch(r::intersects)
                            || labels.stream().anyMatch(l->r.intersects(l.x-10,l.y-10,20,20))) continue;
                    box=r;
                    break search;
                }
            }
            if (box==null) throw new IOException("Too many labels overlap. Choose fewer lead variants");
            used.add(box);
            line(TEAL,label.x,label.y,box.x+box.width/2,box.y+21);
            g.setColor(Color.WHITE);
            g.fillOval(label.x-11,label.y-11,22,22);
            g.setColor(TEAL);
            g.fillOval(label.x-8,label.y-8,16,16);
            g.fillRoundRect(box.x,box.y,box.width,box.height,12,12);
            text(label.text,box.x+12,box.y+29,23,true,Color.WHITE,0);
        }
    }

    void manhattan(Path file,boolean single,double suggestive) throws IOException {
        g.setClip(null);
        if (single) numberAxis(true); else chromosomeAxis();
        double genome=-Math.log10(5e-8);
        int at=LEFT;
        for (double level:new double[]{suggestive,genome}) {
            Color c=level==suggestive?BLUE:RED;
            if (level<=ymax) line(c,LEFT,y(level),right,y(level));
            line(c,at,166,at+46,166);
            String key=level==genome?"Genome-wide  5 × 10⁻⁸":level==6?"Suggestive  10⁻⁶":"Suggestive  10⁻⁵";
            text(key,at+60,174,24,false,c,0);
            at+=392;
        }
        annotate();
        save(file);
    }

    void qq(Path file) throws IOException {
        double lo=Math.max(xmin,ymin),hi=Math.min(xmax,ymax);
        line(RED,x(lo),y(lo),x(hi),y(hi));
        g.setClip(null);
        line(RED,LEFT,166,LEFT+46,166);
        text("Expected under the null",LEFT+60,174,24,false,RED,0);
        save(file);
    }

    private void save(Path file) throws IOException {
        if (!ImageIO.write(image,"png",file.toFile())) throw new IOException("Install a Java PNG writer");
    }

    @Override public void close() { g.dispose(); }
}
