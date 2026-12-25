/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.awt.Color;
import java.awt.Font;
import java.awt.Graphics2D;
import java.awt.RenderingHints;
import java.awt.Shape;
import java.awt.geom.*;
import java.awt.image.BufferedImage;
import java.io.*;
import java.nio.file.*;
import java.util.List;
import java.util.Locale;
import javax.imageio.ImageIO;
import static org.jlinalg.cli.GatkSegmentPlot.*;

/** One shared layout for raster and vector export, plus an offline explorer with full precision data. */
final class GatkSegmentChart {
    private static final int WIDTH=1200, HEIGHT=350, LEFT=78, SPAN=1094, DEPTH=224;
    private static final String INK="#143441", MUTED="#49616a", ODD="#1467a1", EVEN="#ca5926";
    private final Graphics2D g;
    private final BufferedWriter svg;
    private final long length;

    private GatkSegmentChart(Graphics2D g,BufferedWriter svg,long length) {
        this.g=g;
        this.svg=svg;
        this.length=length;
    }

    static void render(Path dir,List<Axis> axes,List<Panel> panels,List<String> warnings) throws IOException {
        int h=HEIGHT*panels.size();
        BufferedImage image=new BufferedImage(3*WIDTH,3*h,BufferedImage.TYPE_INT_RGB);
        Graphics2D g=image.createGraphics();
        try (var svg=Files.newBufferedWriter(dir.resolve("segments.svg"))) {
            g.scale(3,3);
            g.setRenderingHint(RenderingHints.KEY_ANTIALIASING, RenderingHints.VALUE_ANTIALIAS_ON);
            long length=axes.stream().mapToLong(Axis::length).sum();
            var chart=new GatkSegmentChart(g,svg,length);
            svg.write("<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"1200\" height=\""+h
                    +"\" viewBox=\"0 0 1200 "+h+"\" font-family=\"Arial,sans-serif\">\n"
                    +"<title>Modeled segments and observations in dictionary order</title>\n");
            chart.rect(0,0,WIDTH,h,"#ffffff");
            int top=0;
            for (Panel panel:panels) {
                chart.draw(axes,panel,top);
                top+=HEIGHT;
            }
            svg.write("</svg>\n");
        } finally {
            g.dispose();
        }
        if (!ImageIO.write(image,"png",dir.resolve("segments.png").toFile()))
            throw new IOException("No PNG encoder");
        interactive(dir,axes,panels,warnings);
    }

    private static String xml(String s) {
        return s.replace("&","&amp;").replace("<","&lt;").replace(">","&gt;")
                .replace("\"","&quot;").replace("'","&#39;");
    }

    private static String num(double x) { return Double.toString(Math.rint(x*1000)/1000); }
    private double x(long position) { return LEFT+SPAN*(double)position/length; }

    private void rect(double x,double y,double width,double height,String color) throws IOException {
        g.setColor(Color.decode(color));
        g.fill(new Rectangle2D.Double(x,y,width,height));
        svg.write("<rect x=\""+num(x)+"\" y=\""+num(y)+"\" width=\""+num(width)
                +"\" height=\""+num(height)+"\" fill=\""+color+"\"/>\n");
    }

    private void text(double x,int y,String s,String color,int size,String align) throws IOException {
        g.setColor(Color.decode(color));
        g.setFont(new Font(Font.SANS_SERIF,Font.PLAIN,size));
        int w=g.getFontMetrics().stringWidth(s);
        g.drawString(s,(float)(x-(align.equals("middle") ? w/2. : align.equals("end") ? w : 0)),y);
        svg.write("<text x=\""+num(x)+"\" y=\""+y+"\" fill=\""+color+"\" font-size=\""+size
                +"\" text-anchor=\""+align+"\">"+xml(s)+"</text>\n");
    }

    private static String title(Panel p) {
        return p.track()==Track.COPY_RATIO ? "Denoised copy ratio" : "Alternate-allele fraction";
    }

    private void draw(List<Axis> axes,Panel p,int y0) throws IOException {
        int top=y0+63, bottom=top+DEPTH;
        text(LEFT,y0+32,title(p),INK,21,"start");
        text(LEFT+SPAN,y0+32,"Posterior median and 10th to 90th percentiles",MUTED,14,"end");
        int i=0;
        for (Axis a:axes) {
            double u=x(a.offset()), v=x(a.offset()+a.length());
            rect(u,top,v-u,DEPTH,i%2==0 ? "#f1f6f8" : "#e1edf1");
            if (v-u>Math.max(10,a.name().length()*4) || axes.size()<=2)
                text((u+v)/2,bottom+20+i%2*14,a.name(),INK,14,"middle");
            i++;
        }
        for (int j=0;j<=4;j++) {
            int yy=bottom-DEPTH*j/4;
            rect(LEFT,yy,SPAN,.65,"#beccd3");
            double tick=p.max()*(j/4.);
            text(LEFT-10,yy+5,String.format(Locale.ROOT,"%.3g",tick),MUTED,13,"end");
        }
        text(LEFT+SPAN/2.,bottom+53,"Contig",MUTED,14,"middle");
        String clip="panel"+y0;
        svg.write("<clipPath id=\""+clip+"\"><rect x=\""+LEFT+"\" y=\""+top+"\" width=\""+SPAN
                +"\" height=\""+DEPTH+"\"/></clipPath><g clip-path=\"url(#"+clip+")\">\n");
        Shape saved=g.getClip();
        g.clipRect(LEFT,top,SPAN,DEPTH);
        double radius=p.size()*4;
        Color odd=Color.decode(ODD), even=Color.decode(EVEN);
        for (Point point:p.points()) {
            if (point.y()>p.max()) continue;
            double u=x(point.x()), v=bottom-DEPTH*(point.y()/p.max());
            boolean first=point.segment()%2==1;
            g.setColor(first ? odd : even);
            g.fill(new Ellipse2D.Double(u-radius,v-radius,2*radius,2*radius));
            svg.write("<circle cx=\""+num(u)+"\" cy=\""+num(v)+"\" r=\""+num(radius)
                    +"\" fill=\""+(first ? ODD : EVEN)+"\"/>\n");
        }
        for (Band band:p.bands()) {
            if (band.lo()>p.max()) continue;
            double u=x(band.left()), w=Math.max(1,x(band.right())-u);
            double hi=bottom-DEPTH*Math.min(1,band.hi()/p.max()),lo=bottom-DEPTH*(band.lo()/p.max());
            rect(u,hi,w,.8,MUTED);
            rect(u,lo,w,.8,MUTED);
            rect(u,hi,.8,lo-hi,MUTED);
            rect(u+w-.8,hi,.8,lo-hi,MUTED);
            if (band.median()<=p.max()) rect(u,bottom-DEPTH*(band.median()/p.max())-1,w,2,INK);
        }
        svg.write("</g>\n");
        g.setClip(saved);
    }

    private static void interactive(Path dir,List<Axis> axes,List<Panel> panels,List<String> warnings) throws IOException {
        try (var out=Files.newBufferedWriter(dir.resolve("segments.html"))) {
            out.write(START);
            for (String s:warnings) out.write("<li>"+xml(s)+"</li>");
            out.write("</ul></details><nav><label>Contig <select id=axis><option>All contigs</option>");
            for (Axis a:axes) out.write("<option data-x=\""+a.offset()+"\" data-len=\""+a.length()+"\">"+xml(a.name())+"</option>");
            out.write(BODY);
            for (Panel p:panels) {
                out.write("{name:'"+title(p)+"',max:"+p.max()+",radius:"+(4*p.size())+",points:[");
                for (Point point:p.points())
                    out.write("["+point.segment()+","+point.x()+","+point.y()+"],");
                out.write("],bands:[");
                for (Band b:p.bands())
                    out.write("["+b.segment()+",'"+b.kind()+"',"+b.left()+","+b.right()+","
                            +b.lo()+","+b.median()+","+b.hi()+"],");
                out.write("]},\n");
            }
            out.write(END);
        }
    }


    private static final String START="""
        <!doctype html><html lang=en><meta charset=utf-8><meta name=viewport content="width=device-width, initial-scale=1">
        <title>Modeled segments | OmicsMatic</title>
        <style>
        *{box-sizing:border-box}body{margin:auto;max-width:1220px;padding:3vw;color:#163647;background:#f2f6f7;
        font:15px/1.48 system-ui,sans-serif}h1,h2{line-height:1.2;margin:8px 0}h1{font-size:clamp(26px,4vw,37px)}
        h2{font-size:18px}header{font-weight:700;color:#076867;letter-spacing:2px;font-size:12px}p{margin:8px 0}
        details{padding:11px 18px;background:#fff4d8;border-left:4px solid #da8615;margin:18px 0}
        summary{font-weight:650;cursor:pointer}ul{margin:6px 0;padding-left:18px}li{margin-top:5px}
        nav{display:flex;align-items:center;flex-wrap:wrap;gap:10px;margin:12px 0}
        button,select{border:1px solid #bacdd2;border-radius:6px;background:white;color:inherit;
        padding:6px 12px;font:inherit;cursor:pointer;max-width:250px}button:hover{background:#e6f3f2}
        #reset{background:#086a68;color:white}input{accent-color:#086a68}
        article,section{background:white;border-radius:12px;margin:12px 0;padding:12px 18px;overflow:auto}
        canvas{display:block;cursor:crosshair;width:100%;height:215px;touch-action:none}
        #loc,output,small{font-variant-numeric:tabular-nums;color:#425f6b}output{display:block;min-height:22px}
        table{border-collapse:collapse;width:100%;font-variant-numeric:tabular-nums;white-space:nowrap}
        th,td{text-align:right;border-bottom:1px solid #dde6e9;padding:6px}th:first-child,td:first-child{text-align:left}
        </style><body><header>OMICSMATIC &nbsp; / &nbsp; COPY NUMBER</header><h1>Modeled segments</h1>
        <p>Drag across a track to zoom both panels. Select a segment below for its full interval.
        Colors alternate by model segment. Boxes span the 10th to 90th percentiles with a line at the median.</p>
        <details open><summary>Review before interpreting</summary><ul>
        """;
    private static final String BODY="""
        </select></label><button id=reset>Reset view</button><button id=back>Zoom out</button>
        <label><input id=dots type=checkbox checked> Observations</label>
        <label><input id=boxes type=checkbox checked> Posterior intervals</label></nav>
        <div id=loc></div><main></main>
        <section><h2>Posterior summaries</h2><p id=note></p>
        <table><thead><tr><th>Segment</th><th>Quantity</th><th>Contig</th><th>Start</th><th>End</th>
        <th>10%</th><th>Median</th><th>90%</th></tr></thead><tbody></tbody></table>
        <button id=more>Show more rows</button></section>
        <script>
        const panels=[
        """;
    private static final String END="""
        ];
        const $=id=>document.getElementById(id),fmt=n=>n.toLocaleString('en-US'),num=v=>Number(v.toPrecision(6));
        const axes=Array.from($('axis').options).slice(1).map(o=>({name:o.text,x:+o.dataset.x,end:+o.dataset.x+(+o.dataset.len)}));
        const total=axes[axes.length-1].end,where=x=>axes.find(a=>x<=a.end)||axes[axes.length-1];
        const coord=x=>{const a=where(x);return a.name+' / '+fmt(Math.max(1,x-a.x))};
        let start=0,end=total,rows=30;
        function view(l,r){
          start=Math.max(0,Math.min(total-1,Math.floor(l)));end=Math.max(start+1,Math.min(total,Math.ceil(r)));
          $('axis').selectedIndex=1+axes.findIndex(a=>a.x===start&&a.end===end);
          rows=30;paint();
        }
        $('axis').onchange=()=>{const a=axes[$('axis').selectedIndex-1];a?view(a.x,a.end):view(0,total)};
        $('reset').onclick=()=>view(0,total);
        $('back').onclick=()=>view(start-(end-start)/2,end+(end-start)/2);
        $('dots').onchange=$('boxes').onchange=()=>paint();
        $('more').onclick=()=>{rows+=100;summaries()};
        for(const p of panels){
          const a=document.createElement('article');
          a.innerHTML='<h2></h2><small></small><canvas></canvas><output></output>';
          a.querySelector('h2').textContent=p.name;
          p.c=a.querySelector('canvas');p.c.setAttribute('aria-label',p.name);
          document.querySelector('main').append(a);
          let origin=null;
          const pos=e=>Math.round(start+Math.max(0,Math.min(1,(e.clientX-p.c.getBoundingClientRect().x-60)/p.width))*(end-start));
          p.c.onpointerdown=e=>{origin=pos(e);p.c.setPointerCapture(e.pointerId)};
          p.c.onpointermove=e=>{
            const x=pos(e),v=p.max*(185-(e.clientY-p.c.getBoundingClientRect().y))/160;
            a.querySelector('output').textContent=origin===null?'Pointer at '+coord(x)+'  ·  '+num(v):coord(origin)+' to '+coord(x);
          };
          p.c.onpointercancel=()=>{origin=null};
          p.c.onpointerup=e=>{
            const x=pos(e);
            if(origin!==null&&Math.abs(x-origin)*p.width/(end-start)>4)view(Math.min(origin,x),Math.max(origin,x));
            origin=null;
          };
        }
        function track(p){
          const c=p.c,w=c.clientWidth,d=devicePixelRatio||1,g=c.getContext('2d');
          c.width=w*d;c.height=215*d;g.scale(d,d);g.font='12px system-ui';
          p.width=Math.max(1,w-74);
          const X=x=>60+(x-start)/(end-start)*p.width,Y=y=>185-160*Math.min(1,y/p.max);
          axes.forEach((a,i)=>{
            const l=X(Math.max(start,a.x)),r=X(Math.min(end,a.end));
            if(l>=r)return;
            g.fillStyle=i%2?'#e1edf1':'#f1f6f8';g.fillRect(l,25,r-l,160);
            g.textAlign='center';g.fillStyle='#163647';
            if(r-l>15)g.fillText(a.name,(l+r)/2,18,r-l-6);
          });
          g.textAlign='right';
          for(let j=0;j<=4;j++){
            const y=185-j*40;
            g.fillStyle='#49616a';g.fillText(num(p.max*(j/4)),54,y+4,50);
            g.fillStyle='#beccd3';g.fillRect(60,y,p.width,.6);
          }
          g.save();g.beginPath();g.rect(60,25,p.width,160);g.clip();
          let count=0;
          for(const [k,x,y] of p.points){
            if(x<=start||x>end||y>p.max)continue;
            count++;
            if(!$('dots').checked)continue;
            g.fillStyle=k%2?'#1467a1':'#ca5926';
            g.beginPath();g.arc(X(x),Y(y),p.radius,0,Math.PI*2);g.fill();
          }
          if($('boxes').checked)for(const [k,type,x,r,l,m,h] of p.bands){
            if(r<=start||x>end||l>p.max)continue;
            const u=X(x),width=Math.max(1,X(r)-u);
            g.strokeStyle='#49616a';g.strokeRect(u,Y(h),width,Y(l)-Y(h));
            g.fillStyle='#143441';if(m<=p.max)g.fillRect(u,Y(m)-1,width,2);
          }
          g.restore();c.previousSibling.textContent=fmt(count)+' observations in range';
          c.nextSibling.textContent='';
        }
        function summaries(){
          const body=document.querySelector('tbody');body.replaceChildren();let n=0;
          for(const p of panels)for(const [k,type,x,r,l,m,h] of p.bands){
            if(r<=start||x>end||++n>rows)continue;
            const a=where(x),tr=body.insertRow(),button=document.createElement('button');
            button.textContent='Segment '+k;button.onclick=()=>view(x-1,r);
            tr.insertCell().append(button);
            for(const v of [type,a.name,fmt(x-a.x),fmt(r-a.x),num(l),num(m),num(h)])tr.insertCell().textContent=v;
          }
          $('note').textContent=fmt(Math.min(rows,n))+' of '+fmt(n)+' intervals overlapping this view. Values rounded to six significant digits.';
          $('more').hidden=n<=rows;
        }
        function paint(){
          $('loc').textContent=coord(start+1)+'  —  '+coord(end)+'   ·   '+fmt(end-start)+' bp';
          panels.forEach(track);summaries();
        }
        window.addEventListener('resize',paint);paint();
        </script></body></html>
        """;
}
