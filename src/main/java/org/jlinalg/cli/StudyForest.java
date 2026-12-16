/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;
import static org.jlinalg.cli.AnalysisFileSupport.*;

/** Normal intervals on the supplied effect scale. Pool only when explicitly requested. */
final class StudyForest {
    private StudyForest() {}
    private static final double Z=1.959963984540054;
    private record Estimate(String group,double effect,double se,boolean pooled) {
        double lower() { return effect-Z*se; }
        double upper() { return effect+Z*se; }
        double weight(double minSe) { return (minSe/se)*(minSe/se); }
    }

    static void run(Path path, Path dir, Map<String,String> opts, Map<String,Object> manifest,
                    List<String> warnings) throws IOException {
        String method=opts.getOrDefault("pool","none");
        if (!Set.of("none","fixed").contains(method)) throw new IOException("Choose --pool none or fixed");
        var rows=new ArrayList<Estimate>();
        var groups=new HashSet<String>();
        double minSe=Double.POSITIVE_INFINITY;
        try (var table=open(path,"group","effect","se")) {
            for (var r : table) {
                String g=field(r,"group");
                if (g.codePoints().anyMatch(c -> Character.isISOControl(c) || c==0xfffe || c==0xffff)
                    || !groups.add(g) || g.length()>60)
                    throw new IOException("Use a unique printable group name of at most 60 characters per row");
                double se=number(field(r,"se"),"se");
                if (se<=0) throw new IOException("Use positive standard errors on the effect scale");
                rows.add(new Estimate(g,number(field(r,"effect"),"effect"),se,false));
                minSe=Math.min(minSe,se);
            }
        }
        if (rows.isEmpty()) throw new IOException("Provide at least one group");
        manifest.put("groups",rows.size());
        manifest.put("pool",method);
        double sum=0,mean=0;
        for (var e : rows) {
            double w=e.weight(minSe);
            if (w==0) throw new IOException("Check standard errors for incompatible scales");
            sum+=w;
            mean+=(e.effect-mean)*(w/sum);
        }
        if (method.equals("fixed")) {
            if (rows.size()<2) throw new IOException("Use two or more independent groups for fixed pooling");
            warnings.add("Fixed pooling assumes independent estimates of a common effect. Verify allele alignment, scale and sample overlap.");
            rows.add(new Estimate("Fixed effect",mean,minSe/Math.sqrt(sum),true));
        }
        double lo=0,hi=0;
        try (var out=VariantScoreAnalysis.output(dir,"results.tsv","group","effect","se","lower","upper","weight_fraction","pooled")) {
            for (var e : rows) {
                if (!(e.lower()<e.effect && e.effect<e.upper()))
                    throw new IOException("Cannot resolve confidence limits. Check effect and SE scales");
                lo=Math.min(lo,e.lower());
                hi=Math.max(hi,e.upper());
                out.printRecord(e.group,e.effect,e.se,e.lower(),e.upper(),e.pooled ? "NA" : e.weight(minSe)/sum,e.pooled);
            }
        }
        if (!Double.isFinite(hi-lo)) throw new IOException("Rescale effects and SEs before plotting");
        draw(dir.resolve("forest.svg"),rows,lo,hi,minSe);
    }

    private static String xml(String s) {
        return s.replace("&","&amp;").replace("<","&lt;").replace(">","&gt;");
    }

    private static void draw(Path file,List<Estimate> rows,double lo,double hi,double minSe) throws IOException {
        int bottom=46+rows.size()*32;
        int left=36+Math.max(16,rows.stream().mapToInt(e->e.group.length()).max().orElseThrow())*10;
        int right=left+410, width=right+390;
        java.util.function.DoubleUnaryOperator x=v->left+(v-lo)/(hi-lo)*410;
        try (var dest=Files.newBufferedWriter(file)) {
            var svg=new Formatter(dest,Locale.ROOT);
            svg.format("<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"%d\" height=\"%d\" font-family=\"sans-serif\" font-size=\"14\" fill=\"#18364c\">\n",width,bottom+55);
            svg.format("<title>Effects and 95%% confidence intervals</title><rect width=\"100%%\" height=\"100%%\" fill=\"white\"/>\n");
            svg.format("<text x=\"16\" y=\"23\" font-weight=\"bold\">Group</text><text x=\"%d\" y=\"23\" font-weight=\"bold\">Effect [95%% CI]</text>\n",right+24);
            svg.format("<path d=\"M%.4f 32 V%d M%d %d H%d\" stroke=\"#8194a0\"/>\n",x.applyAsDouble(0),bottom,left,bottom,right);
            for (int i=0;i<rows.size();i++) {
                Estimate e=rows.get(i);
                int y=48+32*i;
                double a=x.applyAsDouble(e.lower()), b=x.applyAsDouble(e.upper()), m=x.applyAsDouble(e.effect);
                svg.format("<g transform=\"translate(0,%d)\"><text x=\"16\" y=\"5\">%s</text>",y,xml(e.group));
                if (e.pooled) {
                    svg.format("<path d=\"M%.4f 0 L%.4f -8 L%.4f 0 L%.4f 8 Z\" fill=\"#ae4c16\"/>",a,m,b,m);
                } else {
                    double side=15*minSe/e.se;
                    svg.format("<path d=\"M%.4f 0 H%.4f\" stroke=\"#173e56\" stroke-width=\"2\"/>",a,b);
                    svg.format("<rect x=\"%.5f\" y=\"%.5f\" width=\"%.5f\" height=\"%.5f\" fill=\"#007c83\"/>",m-side/2,-side/2,side,side);
                }
                svg.format("<text x=\"%d\" y=\"5\">%.5g [%.5g, %.5g]</text></g>\n",right+24,e.effect,e.lower(),e.upper());
            }
            for (int i=0;i<=4;i++)
                svg.format("<text x=\"%.1f\" y=\"%d\" text-anchor=\"middle\">%.4g</text>",left+i*102.5,bottom+21,lo+(hi-lo)*(i/4.0));
            svg.format("<text x=\"%d\" y=\"%d\" text-anchor=\"middle\">Effect (input scale)</text></svg>\n",left+205,bottom+45);
            if (svg.ioException()!=null) throw svg.ioException();
        }
    }
}
