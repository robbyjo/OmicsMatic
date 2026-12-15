/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Comparator;
import java.util.List;
import java.util.Locale;
import java.util.Map;
import java.util.Set;

/** Descriptive ranking of a complete regional score table. */
final class IsafeRank {
    static final Set<String> OPTIONS = Set.of("scores","center","ld-column","out");
    private IsafeRank() {}

    private record Point(int source, int pos, double score, double daf, String chr, double ld) {}

    static void run(Map<String,String> options, Path dir, Map<String,Object> manifest,
                    List<String> warnings) throws Exception {
        int center = positive(FollowupSupport.required(options,"center"),"center");
        Path input = IsafeInputs.input(options,"scores",manifest);
        var points = new ArrayList<Point>();
        String score, chromosome = "", ld;
        try (var in = GwasE2gTsv.open(input)) {
            var header = GenomeStudioInputs.header(in,input);
            var fields = header.names();
            if (fields.containsKey("iSAFE") == fields.containsKey("SAFE"))
                throw new IOException("Supply exactly one score column named iSAFE or SAFE");
            score = fields.containsKey("iSAFE") ? "iSAFE" : "SAFE";
            if (!fields.containsKey("POS") || !fields.containsKey("DAF"))
                throw new IOException("Supply POS and DAF columns in the score table");
            ld = ldColumn(fields,options.get("ld-column"));
            try (var table = header.format().parse(in)) {
                for (var line : table) {
                    int row = points.size()+1;
                    if (line.size() != fields.size()) throw new IOException("Wrong column count on score row " + row);
                    int pos = positive(line.get(fields.get("POS")).strip(),"POS on score row " + row);
                    String chr = fields.containsKey("chr") ? line.get(fields.get("chr")).strip() : "";
                    if (fields.containsKey("chr") && (chr.isEmpty() || chr.equals(".") || chr.equalsIgnoreCase("NA")))
                        throw new IOException("Supply one chromosome for every row of the chr column");
                    if (!chromosome.isEmpty() && !chromosome.equals(chr))
                        throw new IOException("Score table contains multiple chromosomes. Supply one chromosome per ranking");
                    chromosome = chr;
                    double val = number(line.get(fields.get(score)),score,row,false);
                    double daf = number(line.get(fields.get("DAF")),"DAF",row,true);
                    double r2 = ld == null ? Double.NaN : number(line.get(fields.get(ld)),ld,row,true);
                    points.add(new Point(row,pos,val,daf,chr,r2));
                }
            }
        }
        if (points.isEmpty()) throw new IOException("Supply a score table with at least one data row");
        points.sort(Comparator.comparing((Point p) -> !Double.isFinite(p.score()))
                .thenComparing((Point p) -> p.score(),Comparator.reverseOrder()));
        var focal = new ArrayList<Map<String,Object>>();
        int finite = 0, focalUndefined = 0;
        try (var out = VariantScoreAnalysis.output(dir,"ranked.tsv","rank_min","rank_max","source_row",
                "POS","score","DAF","chr","r2")) {
            for (int start=0; start<points.size();) {
                Point first = points.get(start);
                boolean ranked = Double.isFinite(first.score());
                int end = start+1;
                while (end<points.size() && Double.compare(first.score(),points.get(end).score())==0) end++;
                for (int i=start; i<end; i++) {
                    Point p = points.get(i);
                    out.printRecord(ranked ? start+1 : "",ranked ? end : "",p.source(),p.pos(),
                            value(p.score()),value(p.daf()),p.chr(),ld==null ? "" : value(p.ld()));
                    if (p.pos()==center) {
                        if (ranked) focal.add(Map.of("source_row",p.source(),"rank_min",start+1,"rank_max",end,"score",p.score()));
                        else { focal.add(Map.of("source_row",p.source(),"score","NA")); focalUndefined++; }
                    }
                }
                if (ranked) finite = end;
                start = end;
            }
        }
        if (finite<points.size()) warnings.add((points.size()-finite)+" missing or nonfinite score(s) retained with blank ranks.");
        if (focal.isEmpty()) warnings.add("Focal position "+center+" is absent. Check the chromosome, build and input table.");
        if (focalUndefined>0) warnings.add(focalUndefined+" focal record(s) have an undefined score and rank.");
        if (focal.size()>1) warnings.add("Multiple source rows match the focal coordinate. Consult each source_row in ranked.tsv.");
        manifest.put("score_column",score); manifest.put("center",center); manifest.put("source_rows",points.size());
        manifest.put("finite_scores",finite); manifest.put("focal_rows",focal); manifest.put("focal_count",focal.size());
        if (!chromosome.isEmpty()) manifest.put("chromosome",chromosome);
        if (ld!=null) manifest.put("ld_column",ld);
        plot(dir.resolve("scores.svg"),points,score,chromosome,ld,center,finite);
    }

    private static String ldColumn(Map<String,Integer> fields,String choice) throws IOException {
        if (choice!=null) {
            if (!fields.containsKey(choice)) throw new IOException("Requested --ld-column is absent: "+choice);
            return choice;
        }
        var candidates=fields.keySet().stream().filter(s -> s.equals("r2") || s.startsWith("r2_")).sorted().toList();
        if (candidates.size()>1) throw new IOException("Multiple LD columns found. Choose --ld-column from "+candidates);
        return candidates.isEmpty() ? null : candidates.get(0);
    }

    private static int positive(String value,String field) throws IOException {
        try {
            int n=Integer.parseInt(value);
            if (n>0) return n;
        } catch (NumberFormatException ignored) {}
        throw new IOException("Supply a positive integer for "+field);
    }

    private static double number(String raw,String field,int row,boolean unit) throws IOException {
        String s=raw.strip();
        if (s.isEmpty() || s.equals(".") || s.equalsIgnoreCase("NA") || s.equalsIgnoreCase("N/A")
                || s.equalsIgnoreCase("nan") || s.matches("(?i)[+-]?inf(?:inity)?")) return Double.NaN;
        try {
            double v=Double.parseDouble(s);
            if (!Double.isFinite(v)) return Double.NaN;
            if (!unit || v>=0 && v<=1) return v==0 ? 0 : v;
        } catch (NumberFormatException ignored) {}
        throw new IOException("Invalid "+field+" on score row "+row+(unit ? ". Supply a value from 0 to 1 or NA" : ". Supply a number or NA"));
    }

    private static String value(double n) { return Double.isFinite(n) ? Double.toString(n) : "NA"; }
    private static String xml(String s) {
        return s.replace("&","&amp;").replace("<","&lt;").replace(">","&gt;").replace("\"","&quot;").replace("'","&apos;");
    }
    private static String f(double x) {return String.format(Locale.ROOT,"%.2f",x);}
    private static String ldColor(double r2) {
        if (!Double.isFinite(r2)) return "#a5aab1";
        int[][] ramp={{49,54,149},{69,117,180},{116,173,209},{253,174,97},{165,0,38}};
        double t=r2*(ramp.length-1);
        int left=Math.min((int)t,ramp.length-2);
        StringBuilder color=new StringBuilder("#");
        for (int j=0;j<3;j++) {
            int a=ramp[left][j],b=ramp[left+1][j];
            color.append(String.format(Locale.ROOT,"%02x",Math.round(a+(t-left)*(b-a))));
        }
        return color.toString();
    }

    private static void plot(Path file,List<Point> points,String score,String chromosome,String ld,int center,int finite)
            throws IOException {
        int min=center,max=center;
        double scale=0;
        for (Point p : points) {
            min=Math.min(min,p.pos()); max=Math.max(max,p.pos());
            if (Double.isFinite(p.score())) scale=Math.max(scale,Math.abs(p.score()));
        }
        if (scale==0) scale=1;
        double lo=Double.POSITIVE_INFINITY,hi=Double.NEGATIVE_INFINITY;
        for (Point p : points) if (Double.isFinite(p.score())) {
            lo=Math.min(lo,p.score()/scale); hi=Math.max(hi,p.score()/scale);
        }
        if (finite==0) {lo=0;hi=1;}
        double dx=(double)max-min;
        double cx=dx==0 ? 440 : 90+700*(center-(double)min)/dx;
        try (var out=Files.newBufferedWriter(file)) {
            out.write("<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"900\" height=\"470\" viewBox=\"0 0 900 470\" role=\"img\" aria-labelledby=\"title\"><title id=\"title\">"+score+" by genomic position</title>\n");
            out.write("<rect width=\"900\" height=\"470\" fill=\"white\"/><g font-family=\"sans-serif\" fill=\"#283343\" font-size=\"13\">\n");
            out.write("<text x=\"90\" y=\"28\" font-size=\"19\">"+score+" by genomic position</text>\n");
            out.write("<path d=\"M90 65 V350 H790\" fill=\"none\" stroke=\"#34404b\"/>\n");
            int yticks=lo==hi ? 1 : 5;
            for (int i=0;i<yticks;i++) {
                double t=yticks==1 ? .5 : i/4.0,y=350-285*t;
                double v=((1-t)*lo+t*hi)*scale;
                out.write("<path d=\"M87 "+f(y)+" H790\" stroke=\"#e1e5e8\"/><text x=\"82\" y=\""+f(y+4)+"\" text-anchor=\"end\">"+String.format(Locale.ROOT,"%.4g",v)+"</text>\n");
            }
            int xticks=dx==0 ? 1 : (int)Math.min(dx+1,5);
            for (int i=0;i<xticks;i++) {
                long pos=xticks==1 ? min : Math.round(min+dx*i/(xticks-1));
                double x=dx==0 ? 440 : 90+700*(pos-min)/dx;
                out.write("<text x=\""+f(x)+"\" y=\"372\" text-anchor=\"middle\">"+pos+"</text>\n");
            }
            out.write("<line x1=\""+f(cx)+"\" x2=\""+f(cx)+"\" y1=\"61\" y2=\"350\" stroke=\"#6e3b12\" stroke-dasharray=\"5 4\"/>");
            out.write("<text x=\""+f(cx)+"\" y=\"55\" text-anchor=\"middle\">Focal "+center+"</text>\n");
            for (Point p : points) if (Double.isFinite(p.score())) {
                double x=dx==0 ? 440 : 90+700*(p.pos()-(double)min)/dx;
                double y=lo==hi ? 207.5 : 350-285*(p.score()/scale-lo)/(hi-lo);
                out.write("<circle cx=\""+f(x)+"\" cy=\""+f(y)+"\" r=\"3.4\" fill=\""+(ld==null?"#315b88":ldColor(p.ld()))+"\" fill-opacity=\"0.78\"><title>POS "+p.pos()+", "+score+" "+p.score()+"</title></circle>\n");
            }
            if (finite==0) out.write("<text x=\"440\" y=\"207\" text-anchor=\"middle\">No finite scores</text>\n");
            out.write("<text x=\"440\" y=\"401\" text-anchor=\"middle\">Genomic position (bp)"+(chromosome.isEmpty()?"":" · "+xml(chromosome))+"</text>\n");
            if (ld!=null) {
                out.write("<text x=\"90\" y=\"438\">LD ("+xml(ld)+")</text>\n");
                for (int i=0;i<5;i++) {
                    int x=295+85*i;double r=i/4.0;
                    out.write("<circle cx=\""+x+"\" cy=\"434\" r=\"5\" fill=\""+ldColor(r)+"\"/><text x=\""+(x+10)+"\" y=\"438\">"+r+"</text>\n");
                }
                out.write("<circle cx=\"720\" cy=\"434\" r=\"5\" fill=\""+ldColor(Double.NaN)+"\"/><text x=\"730\" y=\"438\">NA</text>\n");
            }
            out.write("</g></svg>\n");
        }
    }
}
