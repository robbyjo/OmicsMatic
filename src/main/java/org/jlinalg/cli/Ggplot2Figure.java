/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.awt.*;
import java.awt.geom.*;
import java.awt.image.BufferedImage;
import java.io.IOException;
import java.nio.file.Path;
import java.util.*;
import java.util.List;
import javax.imageio.ImageIO;
import org.jlinalg.plot.PlotOptions;
import static org.jlinalg.cli.Ggplot2Layer.Mark;

/** Draws a Cartesian layer from the same coordinates exported in layer.tsv. */
final class Ggplot2Figure {
    private static final Color INK=new Color(38,45,49),GRID=new Color(221,225,228);
    private static final Color[] PALETTE=PlotOptions.defaults().colors();
    private static final class Range {
        double min=Double.POSITIVE_INFINITY,max=Double.NEGATIVE_INFINITY;
        void add(double... values){for(double n:values) if(Double.isFinite(n)){min=Math.min(min,n);max=Math.max(max,n);}}
        void expand(){if(!Double.isFinite(min)){min=0;max=1;}else{double pad=max==min?.5:.05*(max-min);min-=pad;max+=pad;}}
        double fraction(double v){return (v-min)/(max-min);}
    }
    private record Panel(double left,double top,double width,double height,Range x,Range y){
        double px(double v){return left+width*x.fraction(v);}
        double py(double v){return top+height*(1-y.fraction(v));}
    }
    static Color colour(String code) {
        if(code.equalsIgnoreCase("white"))return Color.WHITE;
        if(code.equalsIgnoreCase("black"))return Color.BLACK;
        if(!code.matches("#[A-Fa-f0-9]{6}"))throw new IllegalArgumentException("Supply white, black or a #RRGGBB colour: "+code);
        return Color.decode(code);
    }
    static final class Colours {
        final Ggplot2Table.Axis axis;
        final Range range=new Range();
        final GgraphGradient.Lab low,high;
        final Color[] palette;
        Colours(Ggplot2Table.Axis axis,List<Mark> marks,boolean fill,Map<String,String> options) {
            this.axis=axis;
            String key=fill?"fill":"colour";
            String specified=options.get(key+"-values");
            if(specified!=null && (!axis.factor || axis.name==null))throw new IllegalArgumentException("Manual "+key+" values require a mapped factor");
            palette=specified==null?PALETTE:Arrays.stream(specified.split(",",-1)).map(Ggplot2Figure::colour).toArray(Color[]::new);
            if(specified!=null && palette.length!=axis.levels.size())throw new IllegalArgumentException("Supply one "+key+" value per observed factor level");
            low=GgraphGradient.Lab.from(options.getOrDefault(key+"-low","#132B43"));
            high=GgraphGradient.Lab.from(options.getOrDefault(key+"-high","#56B1F7"));
            if(!axis.factor && axis.name!=null) for(Mark m:marks){
                String v=fill?m.fill:m.colour;if(Ggplot2Table.Axis.numeric(v))range.add(Double.parseDouble(v));
            }
        }
        Color get(String label,Color fallback) {
            if(axis.name==null)return fallback;
            if(axis.factor){Integer i=axis.codes.get(label);return i==null?Color.GRAY:palette[(i-1)%palette.length];}
            if(!Ggplot2Table.Axis.numeric(label))return Color.GRAY;
            double f=range.max==range.min?.5:Math.max(0,Math.min(1,range.fraction(Double.parseDouble(label))));
            return Color.decode(low.interpolate(high,f));
        }
        int legend(Graphics2D g,int x,int y){
            if(axis.name==null)return y;
            g.setColor(INK);g.setFont(new Font("SansSerif",Font.BOLD,12));g.drawString(axis.name,x,y);
            g.setFont(new Font("SansSerif",Font.PLAIN,11));y+=18;
            if (!axis.factor) {
                if (!Double.isFinite(range.min)) return y;
                if (range.min==range.max) {
                    g.setColor(get(Double.toString(range.min),INK)); g.fillRect(x,y-9,13,10);
                    g.setColor(INK); g.drawString(label(range.min),x+19,y);
                    return y+18;
                }
                int top=y-8, height=72;
                for(int row=0;row<height;row++) {
                    g.setColor(Color.decode(low.interpolate(high,1-row/(double)(height-1))));
                    g.drawLine(x,top+row,x+12,top+row);
                }
                g.setColor(INK);
                g.drawString(label(range.max),x+19,top+4);
                g.drawString(label(range.min/2+range.max/2),x+19,top+height/2+4);
                g.drawString(label(range.min),x+19,top+height+2);
                return top+height+20;
            }
            for(String entry:axis.levels){g.setColor(get(entry,INK));g.fillRect(x,y-9,11,11);g.setColor(INK);g.drawString(entry,x+16,y);y+=16;}
            return y+10;
        }
    }
    static void render(Path out,String geom,Ggplot2Table table,List<Mark> marks,int width,int height,Map<String,String> options,Colours stroke,Colours fill) throws IOException {
        var xr=new Range();var yr=new Range();
        for(Mark m:marks){xr.add(m.x,m.xmin,m.xmax);yr.add(m.y,m.ymin,m.ymax);for(double v:m.outliers)yr.add(v);}
        if(table.x.factor)xr.add(.5,table.x.levels.size()+.5);
        if(table.y.factor)yr.add(.5,table.y.levels.size()+.5);
        if(geom.equals("density"))yr.add(0);
        addLimits(xr,table.x);addLimits(yr,table.y);
        xr.expand();yr.expand();
        int count=table.panels.size(),cols=count<=3?count:(int)Math.ceil(Math.sqrt(count)),rows=(count+cols-1)/cols;
        boolean labels=table.colour.name!=null||table.fill.name!=null;
        int right=labels?Math.min(175,width/4):20;
        int cellW=(width-right-10)/cols,cellH=(height-55)/rows;
        if(cellW<110||cellH<90)throw new IOException("Increase --width or --height for "+count+" facet panels");
        var image=new BufferedImage(width,height,BufferedImage.TYPE_INT_RGB);
        var g=image.createGraphics();try{
            g.setRenderingHint(RenderingHints.KEY_ANTIALIASING,RenderingHints.VALUE_ANTIALIAS_ON);
            g.setColor(Color.WHITE);g.fillRect(0,0,width,height);
            g.setFont(new Font("SansSerif",Font.BOLD,15));g.setColor(INK);
            g.drawString(options.getOrDefault("title",""),14,22);
            Color border=options.containsKey("tile-border")?colour(options.get("tile-border")):null;
            for(int i=0;i<count;i++){
                int pid=i+1;double x=10+(i%cols)*cellW,y=28+(i/cols)*cellH;
                var p=new Panel(x+51,y+19,cellW-62,cellH-55,xr,yr);
                g.setColor(INK);g.setFont(new Font("SansSerif",Font.BOLD,12));
                g.drawString(table.panels.get(i),(int)p.left,(int)y+13);
                ticks(g,p,table.x,true);ticks(g,p,table.y,false);
                Shape clip=g.getClip();g.clip(new Rectangle2D.Double(p.left-1,p.top-1,p.width+2,p.height+2));
                paint(g,p,geom,marks.stream().filter(m->m.panel==pid).toList(),stroke,fill,border);
                g.setClip(clip);
            }
            g.setColor(INK);g.setFont(new Font("SansSerif",Font.PLAIN,13));
            String xlabel=options.getOrDefault("x-label",table.x.name),ylabel=options.getOrDefault("y-label",table.y.name);
            g.drawString(xlabel,Math.max(4,(width-right-g.getFontMetrics().stringWidth(xlabel))/2),height-6);
            g.rotate(-Math.PI/2);g.drawString(ylabel,-(height+g.getFontMetrics().stringWidth(ylabel))/2,12);g.rotate(Math.PI/2);
            if(labels){int y=stroke.legend(g,width-right+4,44);fill.legend(g,width-right+4,y);}
        }finally{g.dispose();}
        if(!ImageIO.write(image,"png",out.toFile()))throw new IOException("No PNG encoder");
    }
    private static void addLimits(Range r,Ggplot2Table.Axis a) throws IOException{
        if(Double.isFinite(a.lo)){r.min=Double.POSITIVE_INFINITY;r.max=Double.NEGATIVE_INFINITY;r.add(a.value(String.valueOf(a.lo)),a.value(String.valueOf(a.hi)));}
    }
    private static String label(double value) {
        if(value==0)return "0";
        var rounded=java.math.BigDecimal.valueOf(value).round(new java.math.MathContext(4)).stripTrailingZeros();
        return Math.abs(value)>=1e6||Math.abs(value)<1e-3?rounded.toString():rounded.toPlainString();
    }
    /** Tick values are in source units. The panel maps each through the axis transform. */
    static List<Double> tickValues(Ggplot2Table.Axis axis,double start,double end) {
        var values=new ArrayList<Double>();
        if((axis.transform.equals("log2")||axis.transform.equals("log10")) && end-start>=2) {
            int first=(int)Math.ceil(start),last=(int)Math.floor(end);
            int stride=Math.max(1,(int)Math.ceil((last-first)/6.0));
            for(int e=first;e<=last;e+=stride) {
                double value=axis.inverse(e);
                if(Double.isFinite(value) && value>0)values.add(value);
            }
            return values;
        }
        double a=axis.inverse(start),b=axis.inverse(end),lo=Math.min(a,b),hi=Math.max(a,b);
        double unit=(hi-lo)/4;
        if(!(unit>0)||!Double.isFinite(unit)) return values;
        double power=Math.pow(10,Math.floor(Math.log10(unit)));
        if(power==0)return values;
        double mantissa=unit/power/(1+1e-12);
        double spacing=power*(mantissa<=1?1:mantissa<=2?2:mantissa<=2.5?2.5:mantissa<=5?5:10);
        double first=Math.ceil(lo/spacing-1e-12);
        for(int i=0;i<10;i++) {
            double v=(first+i)*spacing;
            if(v>hi+spacing*1e-12)break;
            if(Double.isFinite(axis.tickPosition(v)))values.add(v);
        }
        return values;
    }
    private static void ticks(Graphics2D g,Panel p,Ggplot2Table.Axis a,boolean horizontal) {
        Range range=horizontal?p.x:p.y;
        List<Double> original=a.factor?List.of():tickValues(a,range.min,range.max);
        int n=a.factor?a.levels.size():original.size();
        int stride=a.factor?Math.max(1,(int)Math.ceil(n/(horizontal?Math.max(1,p.width/70):Math.max(1,p.height/18)))):1;
        g.setFont(new Font("SansSerif",Font.PLAIN,10));
        for(int i=0;i<n;i+=stride){
            double value=a.factor?i+1:a.tickPosition(original.get(i));
            String text=a.factor?a.levels.get(i):label(original.get(i));
            g.setColor(GRID);
            if(horizontal){double x=p.px(value);line(g,x,p.top,x,p.top+p.height);g.setColor(INK);g.drawString(text,(int)x-g.getFontMetrics().stringWidth(text)/2,(int)(p.top+p.height+14));}
            else{double y=p.py(value);line(g,p.left,y,p.left+p.width,y);g.setColor(INK);g.drawString(text,(int)p.left-4-g.getFontMetrics().stringWidth(text),(int)y+3);}
        }
    }
    private static void paint(Graphics2D g,Panel p,String geom,List<Mark> marks,Colours stroke,Colours fill,Color border){
        if(Set.of("line","step","density","violin").contains(geom)){
            Map<Integer,List<Mark>> groups=new LinkedHashMap<>();
            for(Mark m:marks)groups.computeIfAbsent(m.group,k->new ArrayList<>()).add(m);
            for(var rows:groups.values()){
                if(geom.equals("violin")){
                    rows.sort(Comparator.comparingDouble(m->m.y));Path2D poly=new Path2D.Double();
                    for(int i=0;i<rows.size();i++){Mark m=rows.get(i);double x=p.px(m.x-(m.x-m.xmin)*m.violinwidth);
                        if(i==0)poly.moveTo(x,p.py(m.y));else poly.lineTo(x,p.py(m.y));}
                    for(int i=rows.size()-1;i>=0;i--){Mark m=rows.get(i);poly.lineTo(p.px(m.x+(m.xmax-m.x)*m.violinwidth),p.py(m.y));}
                    poly.closePath();g.setColor(fill.get(rows.get(0).fill,Color.WHITE));g.fill(poly);g.setColor(stroke.get(rows.get(0).colour,INK));g.draw(poly);
                }else{
                    rows.sort(Comparator.comparingDouble(m->m.x));Mark last=null;
                    for(Mark m:rows){if(!Double.isFinite(m.x)||!Double.isFinite(m.y)){last=null;continue;}
                        if(last!=null){g.setColor(stroke.get(last.colour,INK));
                            if(geom.equals("step")){line(g,p.px(last.x),p.py(last.y),p.px(m.x),p.py(last.y));line(g,p.px(m.x),p.py(last.y),p.px(m.x),p.py(m.y));}
                            else line(g,p.px(last.x),p.py(last.y),p.px(m.x),p.py(m.y));}
                        last=m;}
                }
            }
            return;
        }
        for(Mark m:marks){
            if(!Double.isFinite(m.x))continue;
            if(geom.equals("boxplot")){
                double x=p.px(m.x),l=p.px(m.xmin),r=p.px(m.xmax);
                g.setColor(stroke.get(m.colour,INK));line(g,x,p.py(m.ymin),x,p.py(m.lower));line(g,x,p.py(m.upper),x,p.py(m.ymax));
                var box=new Rectangle2D.Double(l,p.py(m.upper),r-l,p.py(m.lower)-p.py(m.upper));
                g.setColor(fill.get(m.fill,Color.WHITE));g.fill(box);g.setColor(stroke.get(m.colour,INK));g.draw(box);line(g,l,p.py(m.middle),r,p.py(m.middle));
                for(double v:m.outliers)dot(g,x,p.py(v));
            }else if(Double.isFinite(m.y)){
                if(geom.equals("tile")){
                    var rectangle=new Rectangle2D.Double(p.px(m.xmin),p.py(m.ymax),p.px(m.xmax)-p.px(m.xmin),p.py(m.ymin)-p.py(m.ymax));
                    g.setColor(fill.get(m.fill,Color.DARK_GRAY));g.fill(rectangle);
                    Color line=border==null?stroke.get(m.colour,null):border;
                    if(line!=null){g.setColor(line);g.draw(rectangle);}
                }
                else{
                    g.setColor(stroke.get(m.colour,INK));dot(g,p.px(m.x),p.py(m.y));
                    if(Double.isFinite(m.xmin)&&Double.isFinite(m.xmax))line(g,p.px(m.xmin),p.py(m.y),p.px(m.xmax),p.py(m.y));
                    if(Double.isFinite(m.ymin)&&Double.isFinite(m.ymax))line(g,p.px(m.x),p.py(m.ymin),p.px(m.x),p.py(m.ymax));
                }
            }
        }
    }
    private static void dot(Graphics2D g,double x,double y){g.fill(new Ellipse2D.Double(x-2.4,y-2.4,4.8,4.8));}
    private static void line(Graphics2D g,double x1,double y1,double x2,double y2){g.draw(new Line2D.Double(x1,y1,x2,y2));}
}
