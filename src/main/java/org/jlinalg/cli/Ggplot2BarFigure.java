/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.awt.*;
import java.awt.geom.*;
import java.awt.image.BufferedImage;
import java.io.IOException;
import java.math.BigDecimal;
import java.math.MathContext;
import java.nio.file.Path;
import java.util.*;
import java.util.List;
import javax.imageio.ImageIO;
import org.jlinalg.cli.Ggplot2Figure.Colours;
import org.jlinalg.cli.Ggplot2Layer.Mark;

/** Fixed-scale bar panels. All rectangles and total points use the exported layer coordinates. */
final class Ggplot2BarFigure {
    private static final Color INK=new Color(38,45,49), GRID=new Color(221,225,228);
    private static final Font TEXT=new Font("SansSerif",Font.PLAIN,12);
    private static final Font LABEL=TEXT.deriveFont(Font.BOLD,13f);
    private final Graphics2D g;
    private final int width,height;
    private final List<String> warnings;
    private final Map<String,String> options;
    private final Color total;
    private int skipped;

    private Ggplot2BarFigure(Graphics2D g,int width,int height,Map<String,String> options,List<String> warnings) {
        this.g=g;this.width=width;this.height=height;this.options=options;this.warnings=warnings;
        total=Ggplot2Figure.colour(options.getOrDefault("total-colour","#EE0000"));
    }
    static void render(Path out,String geom,Ggplot2Table table,List<Mark> marks,int width,int height,
                       Map<String,String> options,Colours stroke,Colours fill,List<String> warnings) throws IOException {
        var image=new BufferedImage(width,height,BufferedImage.TYPE_INT_RGB);
        var g=image.createGraphics();
        try {
            g.setRenderingHint(RenderingHints.KEY_ANTIALIASING,RenderingHints.VALUE_ANTIALIAS_ON);
            g.setRenderingHint(RenderingHints.KEY_TEXT_ANTIALIASING,RenderingHints.VALUE_TEXT_ANTIALIAS_ON);
            g.setColor(Color.WHITE);g.fillRect(0,0,width,height);
            new Ggplot2BarFigure(g,width,height,options,warnings).draw(geom,table,marks,stroke,fill);
        } finally {g.dispose();}
        if(!ImageIO.write(image,"png",out.toFile()))throw new IOException("No PNG encoder");
    }

    private record Tick(double position,String label) {}
    private record Panel(double left,double top,double w,double h,double xmin,double xmax,double ymin,double ymax) {
        double px(double x){return left+w*(x-xmin)/(xmax-xmin);}
        double py(double y){return top+h*(ymax-y)/(ymax-ymin);}
    }
    private static String fmt(double v) {
        if(v==0)return "0";
        var n=BigDecimal.valueOf(v).round(new MathContext(6)).stripTrailingZeros();
        return Math.abs(v)>=1e7||Math.abs(v)<1e-4?n.toString():n.toPlainString();
    }
    private static List<Tick> ticks(Ggplot2Table.Axis axis,double low,double high) {
        var result=new ArrayList<Tick>();
        if(axis.factor){
            for(int i=0;i<axis.levels.size();i++)result.add(new Tick(i+1,axis.levels.get(i)));
        }else{
            for(double v:Ggplot2Figure.tickValues(axis,low,high))result.add(new Tick(axis.tickPosition(v),fmt(v)));
            result.sort(Comparator.comparingDouble(Tick::position));
        }
        return result;
    }
    private List<Tick> totals(Ggplot2Table.Axis axis,double low,double high,double multiplier) {
        if(!Double.isFinite(multiplier))return List.of();
        List<Double> breaks=options.containsKey("total-breaks")
                ?Arrays.stream(options.get("total-breaks").split(",",-1)).map(Double::valueOf).toList()
                :Ggplot2Figure.tickValues(axis,low*multiplier,high*multiplier);
        var result=new ArrayList<Tick>();
        for(double b:breaks)if(b>=low*multiplier&&b<=high*multiplier)result.add(new Tick(b/multiplier,fmt(b)));
        if(result.isEmpty())warnings.add("No total ticks are within the plotted range. Omit --total-breaks to generate ticks automatically.");
        return result;
    }

    private void draw(String geom,Ggplot2Table table,List<Mark> marks,Colours stroke,Colours fill) throws IOException {
        double x0=Double.POSITIVE_INFINITY,x1=Double.NEGATIVE_INFINITY,y0=0,y1=0,multiplier=Double.NaN;
        var panels=new ArrayList<List<Mark>>();
        for(String ignored:table.panels)panels.add(new ArrayList<>());
        for(Mark m:marks) {
            panels.get(m.panel-1).add(m);
            x0=Math.min(x0,m.xmin);x1=Math.max(x1,m.xmax);
            if(Double.isFinite(m.ymin)&&Double.isFinite(m.ymax)){
                y0=Math.min(y0,m.ymin);y1=Math.max(y1,m.ymax);
            }
            if(Double.isFinite(m.barPoint)){
                y0=Math.min(y0,m.barPoint);y1=Math.max(y1,m.barPoint);multiplier=m.barMultiplier;
            }
        }
        if(table.x.factor){x0=Math.min(x0,.5);x1=Math.max(x1,table.x.levels.size()+.5);}
        if(Double.isFinite(table.x.lo)){
            double a=table.x.value(Double.toString(table.x.lo)),b=table.x.value(Double.toString(table.x.hi));
            x0=Math.min(a,b);x1=Math.max(a,b);
        }
        if(marks.isEmpty() && !(x0<x1)){x0=0;x1=1;}
        if(y0==y1)y1=1;
        if(!(x1>x0)||!Double.isFinite(x1-x0)||!Double.isFinite(y1-y0))
            throw new IOException("Bar ranges cannot be displayed. Rescale extreme values or increase the bar width.");
        var xt=ticks(table.x,x0,x1);var yt=ticks(table.y,y0,y1);var rt=totals(table.y,y0,y1,multiplier);
        boolean secondary=Double.isFinite(multiplier);
        int count=panels.size(),cols=count<=3?count:(int)Math.ceil(Math.sqrt(count)),rows=(count+cols-1)/cols;
        int top=12;
        String title=options.getOrDefault("title","");
        if(!title.isEmpty()){
            g.setFont(LABEL.deriveFont(17f));g.setColor(INK);
            g.drawString(fit(title,width-30),15,top+15);top+=29;
        }
        top=legend(top,fill,marks,true);
        top=legend(top,stroke,marks,false);
        String xlabel=options.getOrDefault("x-label",table.x.name);
        String ylabel=options.getOrDefault("y-label","fill".equals(options.get("position"))?"Proportion":table.y.name);
        String right=options.getOrDefault("total-label","Total");
        int outerLeft=ylabel.isEmpty()?5:25,outerRight=secondary&&!right.isEmpty()?25:5;
        int cellW=(width-outerLeft-outerRight)/cols,cellH=(height-top-(xlabel.isEmpty()?5:28))/rows;
        int strip=table.panels.get(0).isEmpty()?0:24;
        g.setFont(TEXT);
        int left=widest(yt)+13,margin=secondary?widest(rt)+13:10;
        int w=cellW-left-margin;
        int longest=widest(xt);
        double spacing=w;
        for(int i=1;i<xt.size();i++)spacing=Math.min(spacing,w*(xt.get(i).position-xt.get(i-1).position)/(x1-x0));
        boolean vertical=longest+5>spacing;
        if(!xt.isEmpty()){
            double first=w*(xt.get(0).position-x0)/(x1-x0),last=w*(x1-xt.get(xt.size()-1).position)/(x1-x0);
            vertical|=longest/2.>Math.min(left+first,margin+last)-3;
        }
        int xText=vertical?Math.min(longest,Math.max(18,cellH/3)):16;
        int h=cellH-strip-xText-30;
        if(w<50||h<40)throw new IOException("Increase --width or --height to fit the legends and "+count+" bar panels.");
        if(w<120||h<90)warn("Small bar panels. Increase --width and --height for clearer labels.");
        double pad=.05*(y1-y0);
        for(int i=0;i<count;i++){
            int x=outerLeft+(i%cols)*cellW+left,y=top+(i/cols)*cellH+strip+8;
            var p=new Panel(x,y,w,h,x0,x1,y0<0?y0-pad:y0,y1>0?y1+pad:y1);
            if(strip>0){
                g.setColor(new Color(240,243,245));g.fillRect(x,y-30,w,22);
                g.setColor(INK);g.setFont(LABEL);centre(fit(table.panels.get(i),w-6),x+w/2.,y-14);
            }
            axes(p,xt,yt,rt,vertical,xText);
            bars(p,panels.get(i),stroke,fill);
        }
        g.setFont(LABEL);g.setColor(INK);
        double midY=top+strip+8+(h+(rows-1)*cellH)/2.;
        int span=h+(rows-1)*cellH;
        centre(fit(xlabel,width-16),outerLeft+left+(w+(cols-1)*cellW)/2.,height-10);
        rotated(fit(ylabel,span),17,midY);
        if(secondary){g.setColor(total);rotated(fit(right,span),width-9,midY);}
        if(skipped>0)warnings.add("Omitted "+skipped+" bar labels that did not fit. Increase --width or --height, or read the raw values in layer.tsv.");
    }

    private int legend(int top,Colours scale,List<Mark> marks,boolean fill) throws IOException {
        if(scale.axis.name==null)return top;
        String name=fill?options.getOrDefault("fill-label",scale.axis.name):scale.axis.name;
        g.setFont(LABEL);g.setColor(INK);
        name=fit(name,width-32);int x=16,y=top+13;
        if(!name.isEmpty()){g.drawString(name,x,y);x+=extent(name)+17;}
        g.setFont(TEXT);
        if(scale.axis.factor){
            for(String level:scale.axis.levels){
                String label=fit(level,width-54);
                if(x+19+extent(label)>width-15){x=16;y+=21;}
                if(y>=height)throw new IOException("Increase --width or --height for the bar legend.");
                g.setColor(scale.get(level,INK));
                if(fill)g.fillRect(x,y-11,13,13);else g.drawRect(x,y-11,12,12);
                g.setColor(INK);g.drawString(label,x+19,y);x+=extent(label)+36;
            }
        }else{
            var range=marks.stream().map(m->fill?m.fill:m.colour).filter(Ggplot2Table.Axis::numeric)
                    .mapToDouble(Double::parseDouble).summaryStatistics();
            if(range.getCount()==0)return top+24;
            double a=range.getMin(),b=range.getMax();
            String low=fmt(a),high=fmt(b);
            int labels=extent(low)+extent(high)+14;
            if(x+labels+60>width-16){x=16;y+=21;}
            int len=Math.min(150,width-16-x-labels);
            if(len<15)throw new IOException("Increase --width for the continuous bar legend.");
            g.drawString(low,x,y);x+=extent(low)+7;
            for(int i=0;i<len;i++){
                double t=i/(double)(len-1);
                g.setColor(scale.get(Double.toString(a+t*(b-a)),INK));
                g.drawLine(x+i,y-10,x+i,y+1);
            }
            if(a!=b){g.setColor(INK);g.drawString(high,x+len+7,y);}
        }
        return y+13;
    }

    private void axes(Panel p,List<Tick> xt,List<Tick> yt,List<Tick> rt,boolean vertical,int length) {
        g.setFont(TEXT);
        for(boolean secondary:new boolean[]{false,true}){
            double last=Double.POSITIVE_INFINITY;
            for(Tick t:secondary?rt:yt){
                double y=p.py(t.position);
                if(last-y<16){warn("Some y ticks are too close. Increase --height or use fewer --total-breaks.");continue;}
                if(secondary){
                    g.setColor(total);line(p.left+p.w,y,p.left+p.w+4,y);
                    g.drawString(t.label,(float)(p.left+p.w+8),(float)y+4);
                }else{
                    g.setColor(GRID);line(p.left,y,p.left+p.w,y);
                    g.setColor(INK);g.drawString(t.label,(float)(p.left-7-extent(t.label)),(float)y+4);
                }
                last=y;
            }
        }
        g.setColor(new Color(119,130,137));line(p.left,p.py(0),p.left+p.w,p.py(0));
        double last=Double.NEGATIVE_INFINITY,bottom=p.top+p.h;
        g.setColor(INK);
        for(Tick t:xt){
            double x=p.px(t.position);
            if(x-last<16){warn("Some x ticks are too close. Increase --width to show more labels.");continue;}
            line(x,bottom,x,bottom+4);
            if(vertical){
                String text=fit(t.label,length);
                rotated(text,x+4,bottom+8+extent(text)/2.);
            }else centre(t.label,x,bottom+18);
            last=x;
        }
    }

    private void bars(Panel p,List<Mark> marks,Colours stroke,Colours fill) {
        Shape clip=g.getClip();g.clip(new Rectangle2D.Double(p.left,p.top,p.w,p.h));
        boolean labels=Boolean.parseBoolean(options.getOrDefault("bar-labels","false"));
        g.setFont(TEXT.deriveFont(Font.BOLD,11f));
        var points=new LinkedHashMap<Double,Ellipse2D>();
        for(Mark m:marks)if(Double.isFinite(m.barPoint)){
            double r=Math.min(4.5,Math.max(2,p.w/120));
            points.put(m.barX,new Ellipse2D.Double(p.px(m.barX)-r,p.py(m.barPoint)-r,2*r,2*r));
        }
        for(Mark m:marks){
            if(!Double.isFinite(m.ymin)||!Double.isFinite(m.ymax))continue;
            double left=p.px(m.xmin),top=p.py(m.ymax),w=p.px(m.xmax)-left,h=p.py(m.ymin)-top;
            if(w<1)warn("Some columns are narrower than one pixel. Increase --width for a clearer figure.");
            var box=new Rectangle2D.Double(left,top,w,h);
            Color face=fill.get(m.fill,Color.DARK_GRAY),edge=stroke.get(m.colour,null);
            g.setColor(face);g.fill(box);
            if(edge!=null){g.setColor(edge);g.draw(box);}
            if(labels){
                String text=fmt(m.barValue);
                double x=box.getCenterX(),y=box.getCenterY();
                var area=new Rectangle2D.Double(x-extent(text)/2.-2,y-8,extent(text)+4,16);
                var point=points.get(m.barX);
                if(!box.contains(area)||!g.getClip().contains(area)||point!=null&&point.intersects(area)){skipped++;continue;}
                double light=.299*face.getRed()+.587*face.getGreen()+.114*face.getBlue();
                g.setColor(light>150?INK:Color.WHITE);centre(text,x,y+4);
            }
        }
        for(var point:points.values()){
            g.setColor(total);g.fill(point);
            g.setColor(Color.WHITE);g.draw(point);
        }
        g.setClip(clip);
    }

    private void warn(String message){if(!warnings.contains(message))warnings.add(message);}
    private int extent(String text){return g.getFontMetrics().stringWidth(text);}
    private int widest(List<Tick> ticks){return ticks.stream().mapToInt(t->extent(t.label)).max().orElse(0);}
    private String fit(String text,int limit){
        if(extent(text)<=limit)return text;
        warn("Long figure labels were shortened. Increase --width or --height, or supply shorter labels.");
        int n=Math.min(text.length(),limit);
        while(n>0 && extent(text.substring(0,n)+"\u2026")>limit)n--;
        return text.substring(0,n)+"\u2026";
    }
    private void line(double x1,double y1,double x2,double y2){g.draw(new Line2D.Double(x1,y1,x2,y2));}
    private void centre(String label,double x,double y){g.drawString(label,(float)(x-extent(label)/2.),(float)y);}
    private void rotated(String text,double x,double y){
        var saved=g.getTransform();g.translate(x,y);g.rotate(-Math.PI/2);
        centre(text,0,0);g.setTransform(saved);
    }
}
