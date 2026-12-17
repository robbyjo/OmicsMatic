/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.apache.commons.csv.*;
import static org.jlinalg.cli.AnalysisFileSupport.*;

/** R045. Native point view of previously decoded transcripts on one slide. */
final class XeniumViewCli {
    private XeniumViewCli() {}
    private static final String[] COLUMNS={"transcript_id","feature_name","x_location","y_location","qv"};
    private static final String LOW="#9caab4";
    private static final String[] PALETTE={"#46dcc7","#ffbf69","#bb9bff","#ff879f","#89caff","#d2e86a","#f99e79"};
    private static final String HELP="""
            xenium-view map --input TABLE.tsv[.gz] --out NEW [--genes A,B]
              [--view xmin,ymin,xmax,ymax] [--show-low true|false]
            Supply transcript_id, feature_name, x_location, y_location and qv from one slide.
            Use tab-separated UTF-8 and micrometres with a top-left origin. View edges are inclusive.
            Defaults show all features with QV >= 20. Use --show-low true to include lower scores in grey.
            Outputs are map.svg, points.tsv and counts.tsv. This is a native point view of prepared data.
            SKIP3 restore a missing table. FAIL2 correct the input or options. See docs/literature/xenium-view.md.""";

    static int run(String[] args,PrintStream out,PrintStream err) {
        if (args.length==0 || args[0].equals("--help")) { out.println(HELP); return 0; }
        try {
            if (!args[0].equals("map")) throw new IOException("Select map");
            var opts=FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),
                    Set.of("input","out","genes","view","show-low"));
            return VariantScoreAnalysis.execute("xenium-view","map",opts,out,err,
                    (dir,m,w)->map(opts,dir,m,w));
        } catch (Exception ex) {
            err.println("FAIL2. "+ex.getMessage()+". See xenium-view --help.");
            return 2;
        }
    }

    private record View(double left,double top,double right,double bottom) {
        static View parse(String value) throws IOException {
            String[] v=value.split(",",-1);
            if (v.length!=4) throw new IOException("Use --view xmin,ymin,xmax,ymax");
            return new View(number(v[0],"xmin"),number(v[1],"ymin"),number(v[2],"xmax"),number(v[3],"ymax"));
        }
        View {
            if (!(right>left && bottom>top && Double.isFinite(right-left) && Double.isFinite(bottom-top)))
                throw new IllegalArgumentException("Use finite view spans with increasing x and y limits");
        }
        boolean contains(Spot p) {
            return left<=p.x && p.x<=right && top<=p.y && p.y<=bottom;
        }
    }

    private record Spot(String id,String gene,double x,double y,double qv) {
        static Spot read(CSVRecord row) throws IOException {
            String id=field(row,"transcript_id"), gene=field(row,"feature_name");
            label(id);
            label(gene);
            double q=number(field(row,"qv"),"qv");
            if (q<0) throw new IOException("Negative qv at row "+row.getRecordNumber());
            return new Spot(id,gene,number(field(row,"x_location"),"x_location"),
                    number(field(row,"y_location"),"y_location"),q);
        }
    }

    private static void label(String text) throws IOException {
        if (text.isBlank() || !text.equals(text.strip()) || text.codePoints().anyMatch(
                c->Character.isISOControl(c)||c==0xfffe||c==0xffff||c==0xfffd))
            throw new IOException("Use nonblank identifiers and feature names without control or invalid characters");
    }

    private static final class Feature {
        long observed,high,low;
        String color;
        long visible(boolean showLow) { return high+(showLow?low:0); }
    }

    private static void map(Map<String,String> opts,Path dir,Map<String,Object> m,List<String> warnings)
            throws Exception {
        Pin table=input(opts,"input");
        boolean showLow=FollowupSupport.bool(opts,"show-low",false);
        View view=opts.containsKey("view")?View.parse(opts.get("view")):null;
        boolean select=opts.containsKey("genes");
        var features=new LinkedHashMap<String,Feature>();
        if (select) {
            for (String gene:opts.get("genes").split(",",-1)) {
                label(gene);
                if (features.put(gene,new Feature())!=null) throw new IOException("Duplicate gene selection");
            }
        }
        double left=Double.POSITIVE_INFINITY, top=left, right=-left, bottom=-top;
        long rows=0;
        try (var csv=open(table.path(),COLUMNS)) {
            var seen=new HashSet<String>();
            for (var row:csv) {
                Spot p=Spot.read(row);
                if (!seen.add(p.id)) throw new IOException("Duplicate transcript_id at row "+row.getRecordNumber());
                rows++;
                left=Math.min(left,p.x);
                right=Math.max(right,p.x);
                top=Math.min(top,p.y);
                bottom=Math.max(bottom,p.y);
                if (select && !features.containsKey(p.gene)) continue;
                Feature f=features.computeIfAbsent(p.gene,k->new Feature());
                f.observed++;
                if (view!=null && !view.contains(p)) continue;
                if (p.qv>=20) f.high++;
                else f.low++;
            }
        }
        table.check();
        if (rows==0) throw new IOException("Supply at least one decoded transcript");
        if (view==null) {
            if (left==right) { left-=.5; right+=.5; }
            if (top==bottom) { top-=.5; bottom+=.5; }
            view=new View(left,top,right,bottom);
        }
        long visible=0,low=0;
        int absent=0;
        try (var counts=CSVFormat.TDF.print(Files.newBufferedWriter(dir.resolve("counts.tsv")))) {
            counts.printRecord("feature_name","color","slide_total","view_q20","view_below_q20","displayed");
            int i=0;
            for (var entry:features.entrySet()) {
                Feature f=entry.getValue();
                f.color=i<PALETTE.length?PALETTE[i]:"hsl("+((i*137L)%360)+",75%,70%)";
                i++;
                if (f.observed==0) absent++;
                visible+=f.visible(showLow);
                low+=f.low;
                counts.printRecord(entry.getKey(),f.color,f.observed,f.high,f.low,f.visible(showLow));
            }
        }
        if (absent>0) warnings.add(absent+" selected features absent. Check names against counts.tsv and the slide.");
        if (visible==0) warnings.add("No visible transcripts. Check feature names, viewport and Q20 filtering.");
        if (features.size()>PALETTE.length) warnings.add("Many colours can be difficult to distinguish. Use --genes to focus the map.");
        render(table,dir,features,view,showLow,visible);
        table.check();
        m.put("input_sha256",table.sha256());
        m.put("coordinates","micrometres, top-left origin, y increases downwards");
        m.put("view_um",List.of(view.left,view.top,view.right,view.bottom));
        m.put("qv_threshold",20);
        m.put("show_low",showLow);
        m.put("input_rows",rows);
        m.put("view_below_q20",low);
        m.put("displayed",visible);
        m.put("feature_count",features.size());
    }

    private static String xml(String s) {
        return s.replace("&","&amp;").replace("<","&lt;").replace(">","&gt;")
                .replace("\"","&quot;").replace("'","&apos;");
    }

    private static String shortName(String s) {
        return s.codePointCount(0,s.length())<=18?s:s.substring(0,s.offsetByCodePoints(0,17))+"…";
    }

    private static String value(double x) {
        return String.format(Locale.ROOT,"%.5g",x).replaceFirst("(\\.\\d*?)0+(?=e|$)","$1").replaceFirst("\\.(?=e|$)","");
    }

    private static void render(Pin table,Path dir,Map<String,Feature> features,View view,
                               boolean showLow,long visible) throws IOException {
        // Fit a 720 x 460 drawing area without independently stretching either physical axis.
        double width=view.right-view.left, height=view.bottom-view.top;
        double scale=Math.min(720/width,460/height);
        double unit=Math.pow(10,Math.floor(Math.log10(120/scale)));
        if (!(Double.isFinite(scale) && unit>0 && Double.isFinite(unit)))
            throw new IOException("Check the physical scale of the requested view");
        double bar=unit*(5*unit*scale<=120?5:2*unit*scale<=120?2:1);
        double x0=60+(720-width*scale)/2, y0=132+(460-height*scale)/2;
        long pageHeight=Math.max(706,230+30L*features.size());
        try (var svg=Files.newBufferedWriter(dir.resolve("map.svg"));
             var points=CSVFormat.TDF.print(Files.newBufferedWriter(dir.resolve("points.tsv")));
             var input=open(table.path(),COLUMNS)) {
            svg.write(String.format(Locale.ROOT,"""
                    <svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1200 %d" width="1200" height="%d"
                         font-family="Arial, sans-serif" fill="#e7f0f4" role="img" aria-labelledby="heading description">
                      <title id="heading">Xenium transcript map</title>
                      <desc id="description">Selected transcripts in micrometres. X increases to the right. Y increases downwards.</desc>
                      <rect width="1200" height="%d" fill="#102032"/>
                      <text x="44" y="35" font-size="13" letter-spacing="2" fill="#6edbcb">XENIUM  /  IN SITU</text>
                      <text x="44" y="75" font-size="32" font-weight="bold">Transcript map</text>
                      <text x="1156" y="48" text-anchor="end" font-size="24">%d visible</text>
                      <text x="1156" y="73" text-anchor="end" font-size="15" fill="#bdccd8">%s</text>
                      <rect x="44" y="102" width="752" height="520" rx="8" fill="#08131f"/>
                      <rect id="view" x="%s" y="%s" width="%s" height="%s" fill="#122538" stroke="#486279"/>
                      <text x="60" y="650" fill="#bdccd8" font-size="14">X  %s to %s µm     ·     Y  %s to %s µm</text>
                      <line id="scale" x1="60" x2="%s" y1="679" y2="679" data-um="%s" stroke="#e7f0f4" stroke-width="4"/>
                      <text x="%s" y="684" font-size="14">%s µm</text>
                      <text x="838" y="130" fill="#bdccd8" font-size="14">FEATURE</text>
                      <text x="1156" y="130" fill="#bdccd8" font-size="14" text-anchor="end">SHOWN</text>
                    """,pageHeight,pageHeight,pageHeight,visible,
                            showLow?"QV below 20 shown in grey":"QV ≥ 20",
                            x0,y0,width*scale,height*scale,value(view.left),value(view.right),value(view.top),
                            value(view.bottom),60+bar*scale,bar,72+bar*scale,value(bar)));
            long y=164;
            for (var entry:features.entrySet()) {
                Feature f=entry.getValue();
                svg.write(String.format(Locale.ROOT,"""
                          <g transform="translate(838 %d)">
                            <title>%s</title>
                            <rect y="-11" width="12" height="12" rx="3" fill="%s"/>
                            <text x="23" font-size="16">%s</text>
                            <text x="318" font-size="16" text-anchor="end">%d</text>
                          </g>
                        """,y,xml(entry.getKey()),f.color,xml(shortName(entry.getKey())),f.visible(showLow)));
                y+=30;
            }
            if (visible==0)
                svg.write("<text x=\"420\" y=\"362\" text-anchor=\"middle\">No visible transcripts</text>\n");
            svg.write("  <g id=\"points\">\n");
            points.printRecord("transcript_id","feature_name","x_location","y_location","qv","color");
            long emitted=0;
            for (var row:input) {
                Spot p=Spot.read(row);
                Feature f=features.get(p.gene);
                if (f==null || !view.contains(p) || (!showLow && p.qv<20)) continue;
                String color=p.qv<20?LOW:f.color;
                double cx=x0+(p.x-view.left)*scale, cy=y0+(p.y-view.top)*scale;
                points.printRecord(p.id,p.gene,p.x,p.y,p.qv,color);
                svg.write("    <circle cx=\""+cx+"\" cy=\""+cy+"\" r=\"2.15\" fill=\""+color+
                        "\" data-id=\""+xml(p.id)+"\" data-feature=\""+xml(p.gene)+"\"><title>"+
                        xml(p.gene)+" · "+xml(p.id)+" · ("+p.x+", "+p.y+") µm · QV "+p.qv+"</title></circle>\n");
                emitted++;
            }
            svg.write("  </g>\n</svg>\n");
            if (emitted!=visible) throw new IOException("Input changed between counting and rendering");
        }
    }
}
