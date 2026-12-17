/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Path;
import java.util.*;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

import java.io.Writer;
import java.nio.file.Files;
import jdistlib.Normal;

/** Numeric preparation and offline SVG rendering for paired association summaries. */
final class LocusComparePlot {
    private LocusComparePlot() {}
    private record Position(String chr,int bp) {}
    private record Score(long row,double p,double logp,Position position) {}
    private record Pair(String id,Score a,Score b,Position position) {}
    private static final String[] NAMES={"blue4","skyblue","darkgreen","orange","red","purple"};
    private static final String[] COLORS={"#00008b","#87ceeb","#006400","#ffa500","#ff0000","#a020f0"};
    private static final String[] LABELS={"0–0.2","0.2–0.4","0.4–0.6","0.6–0.8","0.8–1"};

    static void run(Path file,Path dir,Map<String,String> opts,Map<String,Object> meta,
                    List<String> warnings) throws IOException {
        Pin other=input(opts,"second");
        Pin ld=opts.containsKey("ld") ? input(opts,"ld") : null;
        String title1=opts.getOrDefault("title1","Study 1"), title2=opts.getOrDefault("title2","Study 2");
        if (title1.isBlank() || title2.isBlank() || title1.length()>40 || title2.length()>40)
            throw new IOException("Use nonempty study titles up to 40 characters");
        meta.put("second_sha256",other.sha256());
        String profile=opts.getOrDefault("profile","standard");
        if (!Set.of("standard","figure5f").contains(profile)) throw new IOException("Choose standard or figure5f");
        boolean fig=profile.equals("figure5f");
        meta.put("profile",profile);
        List<Pair> pairs;
        try (var exclusions=output(dir,"exclusions.tsv","study","row","id","reason")) {
            var a=read(file,1,opts,meta,warnings,exclusions);
            var b=read(other.path(),2,opts,meta,warnings,exclusions);
            pairs=join(a,b,warnings,exclusions);
            if (fig) {
                if (opts.containsKey("lead") || pairs.get(0).position==null ||
                        !opts.getOrDefault("metric1","p").equals("p") || !opts.getOrDefault("metric2","p").equals("p"))
                    throw new IOException("Figure 5f requires positions and raw P values with no lead override");
                pairs.sort(Comparator.comparingLong(v->v.a.row));
                var positions=new HashSet<Position>();
                int before=pairs.size();
                for (var it=pairs.iterator();it.hasNext();) {
                    Pair p=it.next();
                    if (!positions.add(p.position)) {
                        exclusions.printRecord("pair",p.a.row+","+p.b.row,p.id,"REPEATED_POSITION");
                        it.remove();
                    }
                }
                if (pairs.size()<before) warnings.add("Figure 5f kept the first pair at each position. Check exclusions.tsv.");
                if (pairs.stream().anyMatch(v->v.a.p*v.b.p==0))
                    warnings.add("Zero product in Figure 5f. The first minimum is retained, including ties due to underflow.");
            }
        }
        boolean raw=pairs.stream().allMatch(v->v.a.p>0 && v.b.p>0);
        String lead=opts.get("lead");
        if (lead==null) {
            Comparator<Pair> cmp=Comparator.comparingDouble(v->fig ? v.a.p*v.b.p : raw ? v.a.p+v.b.p : -(v.a.logp+v.b.logp));
            lead=Collections.min(pairs,cmp).id;
        }
        String selected=lead;
        if (pairs.stream().noneMatch(v->v.id.equals(selected)))
            throw new IOException("The requested lead is absent from the matched rows");
        meta.put("lead",lead);
        meta.put("lead_rule",opts.containsKey("lead") ? "supplied" : fig ? "min(p1*p2)" : raw ? "min(p1+p2)" : "max(logp1+logp2)");
        meta.put("matched_rows",pairs.size());
        meta.put("matched_ids",pairs.stream().map(Pair::id).distinct().count());
        meta.put("regional_panels",pairs.get(0).position!=null);
        Map<String,Double> values=Map.of();
        if (ld!=null) {
            meta.put("ld_sha256",ld.sha256());
            values=readLd(ld.path(),lead);
            ld.check();
            int missing=0;
            for (Pair v:pairs) if (!v.id.equals(lead) && !values.containsKey(v.id)) missing++;
            if (missing>0) warnings.add("LD unavailable for "+missing+" matched non-lead rows. Check SNP_A and SNP_B. Blue includes missing values.");
        } else warnings.add("LD was not supplied. Blue markers have unknown LD. Use --ld for measured values.");
        if (pairs.get(0).position==null) warnings.add("No coordinates supplied. For regional panels include chr and pos for one chromosome.");
        try (var t=output(dir,"matched.tsv","id","row1","row2","p1","p2","logp1","logp2",
                "chr","pos","r2","color","lead")) {
            for (Pair v:pairs) {
                Position loc=v.position;
                t.printRecord(v.id,v.a.row,v.b.row,rawValue(v.a),rawValue(v.b),v.a.logp,v.b.logp,
                        loc==null?"NA":loc.chr,loc==null?"NA":loc.bp,
                        values.containsKey(v.id)?values.get(v.id):"NA",NAMES[bin(v.id,lead,values)],v.id.equals(lead)?1:0);
            }
        }
        try (Writer w=Files.newBufferedWriter(dir.resolve("plot.svg"))) {
            draw(w,pairs,lead,values,title1,title2,ld!=null);
        }
        other.check();
    }

    private static Object rawValue(Score v) { return Double.isNaN(v.p)?"NA":v.p; }

    private static Map<String,List<Score>> read(Path file,int study,Map<String,String> opts,
            Map<String,Object> meta,List<String> warnings,VariantScoreAnalysis.TableWriter exclusions) throws IOException {
        var rows=new TreeMap<String,List<Score>>();
        String metric=opts.getOrDefault("metric"+study,"p");
        if (!Set.of("p","logp","z").contains(metric)) throw new IOException("Choose p, logp or z for each metric");
        int count=0,missing=0,zero=0;
        try (var table=open(file)) {
            var cols=table.getHeaderNames();
            String id=opts.getOrDefault("id"+study,cols.contains("id")?"id":"rsid");
            String value=opts.getOrDefault("value"+study,metric.equals("p") && !cols.contains("p")?"pval":metric);
            if (id.equals(value) || !cols.containsAll(List.of(id,value)))
                throw new IOException("Supply distinct identifier and score columns for study "+study);
            boolean region=cols.contains("chr");
            if (region!=cols.contains("pos")) throw new IOException("Supply both chr and pos in study "+study);
            meta.put("metric"+study,metric);
            meta.put("id"+study,id);
            meta.put("value"+study,value);
            for (var row:table) {
                count++;
                String key=field(row,id), s=field(row,value);
                xml(key);
                if (key.equals("NA") || s.equals("NA")) {
                    missing++;
                    exclusions.printRecord(study,row.getRecordNumber(),key,"MISSING");
                    continue;
                }
                Position loc=region?new Position(field(row,"chr"),positive(field(row,"pos"),"pos")):null;
                if (loc!=null && loc.chr.equals("NA")) throw new IOException("Missing chromosome in study "+study);
                double v=number(s,value), p=Double.NaN, logp;
                switch (metric) {
                    case "p" -> {
                        if (v<0 || v>1) throw new IOException("Expected P in [0,1] for study "+study);
                        p=v;
                        if (v==0) zero++;
                        logp=-Math.log10(v==0?Double.MIN_NORMAL:v);
                    }
                    case "z" -> logp=-(Normal.cumulative(-Math.abs(v),0,1,true,true)+Math.log(2))/Math.log(10);
                    default -> logp=v;
                }
                if (logp<0 || !Double.isFinite(logp) || logp>Double.MAX_VALUE/10)
                    throw new IOException("Require nonnegative logp within numerical range");
                rows.computeIfAbsent(key,k->new ArrayList<>()).add(new Score(row.getRecordNumber(),p,logp==0?0:logp,loc));
            }
        }
        meta.put("rows"+study,count);
        if (missing>0) warnings.add("Excluded "+missing+" NA rows from study "+study+". Check exclusions.tsv.");
        if (zero>0) warnings.add("Study "+study+" has "+zero+" zero P values. Displayed at -log10(Double.MIN_NORMAL). Supply logp for extreme tails.");
        return rows;
    }

    private static List<Pair> join(Map<String,List<Score>> a,Map<String,List<Score>> b,List<String> warnings,
                                   VariantScoreAnalysis.TableWriter exclusions) throws IOException {
        var pairs=new ArrayList<Pair>();
        var ids=new TreeSet<>(a.keySet());
        ids.addAll(b.keySet());
        int unmatched=0,repeated=0;
        String chr=null;
        for (String id:ids) {
            var left=a.get(id);
            var right=b.get(id);
            if (left==null || right==null) {
                for (Score s:left==null ? right : left) {
                    exclusions.printRecord(left==null?2:1,s.row,id,"UNMATCHED");
                    unmatched++;
                }
                continue;
            }
            if (left.size()>1 || right.size()>1) repeated++;
            if (pairs.size()+(long)left.size()*right.size()>1_000_000)
                throw new IOException("More than one million joined rows. Check repeated identifiers or select one region");
            Position loc=null;
            for (Score x:left) for (Score y:right) {
                Position pos=x.position==null?y.position:x.position;
                if (pos!=null) {
                    if ((loc!=null && !loc.equals(pos)) || (y.position!=null && !y.position.equals(pos)))
                        throw new IOException("Conflicting positions for "+id+". Check identifier and coordinate system");
                    if (chr!=null && !pos.chr.equals(chr)) throw new IOException("Regional panels require a single chromosome");
                    chr=pos.chr;
                    loc=pos;
                }
                pairs.add(new Pair(id,x,y,pos));
            }
        }
        if (pairs.isEmpty()) throw new IOException("No common identifiers with usable scores");
        if (unmatched>0) warnings.add("Excluded "+unmatched+" unmatched rows. Review exclusions.tsv and identifier formats.");
        if (repeated>0) warnings.add(repeated+" repeated matched identifiers. All row combinations retained. Check row1 and row2 before interpreting the plot.");
        return pairs;
    }

    private static Map<String,Double> readLd(Path file,String lead) throws IOException {
        var map=new HashMap<String,Double>();
        try (var data=open(file,"SNP_A","SNP_B","R2")) {
            for (var row:data) {
                if (!lead.equals(field(row,"SNP_A"))) continue;
                String id=field(row,"SNP_B");
                double r2=number(field(row,"R2"),"R2");
                if (r2<0 || r2>1 || map.putIfAbsent(id,r2)!=null)
                    throw new IOException("Supply one R2 in [0,1] per SNP_B for the selected lead");
            }
        }
        return map;
    }

    private static int bin(String id,String lead,Map<String,Double> values) {
        if (lead.equals(id)) return 5;
        double v=values.getOrDefault(id,0.0);
        return v<=.2?0:v<=.4?1:v<=.6?2:v<=.8?3:4;
    }

    private static String xml(String value) throws IOException {
        if (value.codePoints().anyMatch(c->Character.isISOControl(c) || c==0xffff || c==0xfffe))
            throw new IOException("Invalid character in plot label");
        return value.replace("&","&amp;").replace("<","&lt;").replace(">","&gt;")
                .replace("\"","&quot;").replace("'","&apos;");
    }
    private static String coord(double x) { return Double.toString(Math.rint(100*x)/100); }
    // Pick four evenly spaced labels and keep the top marker clear of the margin.
    private static double scale(double max) {
        double step=Math.max(.25,max*1.08/4);
        double unit=Math.pow(10,Math.floor(Math.log10(step)))/2;
        return 4*Math.ceil(step/unit)*unit;
    }
    private static String tick(double value) {
        if (value==0) return "0";
        if (Math.abs(value)<0.0001 || Math.abs(value)>=1000000)
            return String.format(Locale.ROOT,"%.2g",value);
        return java.math.BigDecimal.valueOf(value).setScale(5,java.math.RoundingMode.HALF_UP)
                .stripTrailingZeros().toPlainString();
    }
    private static void text(Writer w,double x,double y,String value,String anchor,int size,String color) throws IOException {
        w.write("<text x='"+coord(x)+"' y='"+coord(y)+"' text-anchor='"+anchor+"' font-size='"+size+
                "' fill='"+color+"'>"+xml(value)+"</text>\n");
    }
    private static void line(Writer w,double x,double y,double u,double v,String color) throws IOException {
        w.write("<path d='M"+coord(x)+" "+coord(y)+" L"+coord(u)+" "+coord(v)+"' stroke='"+color+"'/>\n");
    }
    private static String shortLabel(String s,int n) {
        return s.codePointCount(0,s.length())>n?s.substring(0,s.offsetByCodePoints(0,n-1))+"…":s;
    }

    private static final String INK="#172c41",MUTED="#516981",GRID="#dfe7ef";
    private record Panel(double x,double y,double width,double height,double min,double max,double top) {
        double px(double v) { return x+width*((v-min)/(max-min)); }
        double py(double v) { return y+height*(1-v/top); }

        void axes(Writer w,String horizontal,String vertical,boolean position) throws IOException {
            for (int i=0;i<=4;i++) {
                double v=top*(i/4.0), ordinate=py(v);
                line(w,x,ordinate,x+width,ordinate,GRID);
                text(w,x-10,ordinate+4,tick(v),"end",12,MUTED);
                double a=min+(max-min)*(i/4.0), abscissa=px(a);
                line(w,abscissa,y+height,abscissa,y+height+5,MUTED);
                text(w,abscissa,y+height+21,position ? Long.toString(Math.round(a)):tick(a),"middle",12,MUTED);
            }
            line(w,x,y,x,y+height,MUTED);
            line(w,x,y+height,x+width,y+height,MUTED);
            text(w,x+width/2,y+height+46,horizontal,"middle",14,INK);
            if (position) text(w,x,y-16,vertical,"start",15,INK);
            else {
                w.write("<g transform='translate(26 "+coord(y+height/2)+") rotate(-90)'>");
                text(w,0,0,vertical,"middle",14,INK);
                w.write("</g>");
            }
        }

        void mark(Writer w,double a,double b,String id,int bin) throws IOException {
            double u=px(a),v=py(b);
            String tag=bin==5?"path d='M"+coord(u)+" "+coord(v-7)+" l7 7 -7 7 -7 -7 z'":
                    "circle cx='"+coord(u)+"' cy='"+coord(v)+"' r='3.1'";
            w.write("<"+tag+" fill='"+COLORS[bin]+"' fill-opacity='"+(bin==5?"1":"0.75")+
                    "' stroke='"+(bin==5?"#431065":"#1a3752")+"' stroke-width='0.45'><title>"+xml(id)+
                    "</title></"+(bin==5?"path":"circle")+">\n");
        }
    }

    private static void draw(Writer w,List<Pair> pairs,String lead,Map<String,Double> values,
                             String title1,String title2,boolean hasLd) throws IOException {
        Position first=pairs.get(0).position;
        boolean region=first!=null;
        int width=region?1280:750;
        double top1=0,top2=0,min=Double.POSITIVE_INFINITY,max=0;
        for (Pair p:pairs) {
            top1=Math.max(top1,p.a.logp);
            top2=Math.max(top2,p.b.logp);
            if (region) {
                min=Math.min(min,p.position.bp);
                max=Math.max(max,p.position.bp);
            }
        }
        top1=scale(top1);
        top2=scale(top2);
        double pad=region?Math.max(2,Math.ceil(.04*(max-min))):0;
        Panel scatter=new Panel(102,139,590,457,0,top1,top2);
        Panel upper=null,lower=null;
        w.write("<svg xmlns='http://www.w3.org/2000/svg' width='"+width+"' height='736' viewBox='0 0 "+
                width+" 736' role='img' font-family='Arial, sans-serif'>\n<title>Association comparison</title>"+
                "<desc>"+pairs.size()+" paired rows. Highlighted identifier "+xml(lead)+
                "</desc><rect width='100%' height='100%' fill='white'/>\n");
        text(w,42,45,"Association comparison","start",25,INK);
        text(w,42,76,pairs.size()+" matched rows    /    Highlighted marker   "+shortLabel(lead,34),"start",15,MUTED);
        line(w,42,95,width-42,95,GRID);
        scatter.axes(w,title1+"   −log₁₀(P)",title2+"   −log₁₀(P)",false);
        if (region) {
            line(w,740,120,740,649,GRID);
            double lo=Math.max(0,min-pad);
            upper=new Panel(830,148,394,165,lo,max+pad,top1);
            lower=new Panel(830,431,394,165,lo,max+pad,top2);
            String xlabel="Chromosome "+shortLabel(first.chr,18)+"   /   position (bp)";
            upper.axes(w,xlabel,title1+"   −log₁₀(P)",true);
            lower.axes(w,xlabel,title2+"   −log₁₀(P)",true);
        }
        // Keep coincident lead markers visible by drawing them last.
        Pair label=null;
        for (int layer=0;layer<=5;layer++) {
            for (Pair p:pairs) {
                if (bin(p.id,lead,values)!=layer) continue;
                scatter.mark(w,p.a.logp,p.b.logp,p.id,layer);
                if (region) {
                    upper.mark(w,p.position.bp,p.a.logp,p.id,layer);
                    lower.mark(w,p.position.bp,p.b.logp,p.id,layer);
                }
                if (layer==5 && label==null) label=p;
            }
        }
        if (label!=null) {
            double x=scatter.px(label.a.logp),y=scatter.py(label.b.logp);
            boolean right=x>scatter.x+scatter.width/2;
            text(w,x+(right?-10:10),y-12,shortLabel(lead,24),right?"end":"start",13,"#69179c");
        }
        line(w,42,665,width-42,665,GRID);
        if (hasLd) {
            text(w,42,701,"LD r²","start",14,INK);
            for (int i=0;i<5;i++) {
                int x=114+101*i;
                w.write("<circle cx='"+x+"' cy='696' r='5' fill='"+COLORS[i]+"'/>");
                text(w,x+11,701,LABELS[i],"start",12,MUTED);
            }
            text(w,42,722,"Blue includes markers without a supplied LD value. Upper bounds are inclusive.","start",12,MUTED);
        } else text(w,42,703,"Blue markers have no supplied LD. The purple diamond marks the selected identifier.","start",14,MUTED);
        w.write("</svg>\n");
    }
}
