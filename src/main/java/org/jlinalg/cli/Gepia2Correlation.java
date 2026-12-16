/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.awt.Color;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashMap;
import java.util.LinkedHashMap;
import java.util.LinkedHashSet;
import java.util.List;
import java.util.Locale;
import java.util.Map;
import java.util.Set;
import javax.imageio.ImageIO;
import org.knowm.xchart.BitmapEncoder;
import org.knowm.xchart.XYChartBuilder;
import org.knowm.xchart.XYSeries;
import org.knowm.xchart.style.markers.SeriesMarkers;

/** Numerical Pearson and explicitly specified signature comparisons on a frozen cohort matrix. */
final class Gepia2Correlation {
    static final String HELP="""
            gepia2 correlate --expression MATRIX --pairs FILE --out NEW [--cohorts FILE] [--signatures FILE]
              [--input-scale supplied|tpm|log2-tpm-plus-one] [--gene-scale linear|log2p1] [--plots true|false]
            Expression TSV: exact features in rows, specimens in columns (plain or gzip). Pairs header: x, y.
            Optional cohort table: sample, cohort. Optional signatures: signature, feature (one member per row).
            Default supplied scale tests the literal numbers; declared TPM inputs support published mean-log signatures.
            For declared TPM, single features default to linear TPM for Pearson, and log2(TPM+1) for display.
            correlations.tsv contains raw, unadjusted two-sided P and log10(P) with pairwise complete counts.
            points.tsv retains contributing samples, analysis and plot coordinates; optional PNGs default to false.
            """;
    private Gepia2Correlation() {}

    static int run(String[] args,PrintStream out,PrintStream err) {
        if (args.length<=1 || Arrays.asList(args).contains("--help")) {out.print(HELP);return 0;}
        try {
            var opts=FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),Set.of("expression","pairs","cohorts",
                "signatures","input-scale","gene-scale","plots","out"));
            return VariantScoreAnalysis.execute("gepia2","correlate",opts,out,err,(work,m,w)->analyze(opts,work,m,w));
        } catch (Exception ex) {err.println("FAIL2. "+ex.getMessage());return 2;}
    }

    record Pair(String a,String b) {}
    record Values(double[] analysis,double[] display,String analysisUnit,String plotUnit) {}

    private static Path file(Map<String,String> o,String key,Map<String,Object> m) throws Exception {
        Path p=Path.of(FollowupSupport.required(o,key));
        if (!Files.isRegularFile(p)) throw new VariantScoreAnalysis.Unavailable("Supply the --"+key+" file.");
        m.put(key+"_sha256",FollowupSupport.hash(p));return p;
    }

    private static List<Pair> pairs(Path p,String first,String second) throws IOException {
        var data=new LinkedHashSet<Pair>();
        try (var in=IbdSegments.reader(p)) {
            if (!(first+"\t"+second).equals(in.readLine())) throw new IOException("Expected TSV header "+first+", "+second+" in "+p.getFileName());
            String line;
            while ((line=in.readLine())!=null) {
                String[] f=line.split("\t",-1);
                if (f.length!=2 || f[0].isBlank() || f[1].isBlank()) throw new IOException("Expected two nonempty fields in "+p.getFileName());
                if (!data.add(new Pair(f[0],f[1]))) throw new IOException("Repeated "+first+"/"+second+" row: "+line);
            }
        }
        if (data.isEmpty()) throw new IOException("No rows in "+p.getFileName());
        return List.copyOf(data);
    }

    private static Values values(String label,Map<String,List<String>> signatures,XenaMatrices.Expression table,String input,String geneScale)
        throws IOException {
        boolean signature=signatures.containsKey(label);
        List<String> names=signatures.getOrDefault(label,List.of(label));
        if (signature && table.selected().containsKey(label)) throw new IOException("Signature label also exists as a matrix feature: "+label);
        for (String name:names) if (!table.selected().containsKey(name)) return null;
        double[] values=new double[table.samples().size()],display=new double[values.length];
        for (int i=0;i<values.length;i++) {
            double sum=0,plot=0;
            for (String name:names) {
                double raw=table.selected().get(name)[i];
                if (Double.isNaN(raw)) {sum=Double.NaN;plot=Double.NaN;break;}
                if ("supplied".equals(input)) {sum=raw;plot=raw;continue;}
                if (raw<0) throw new IOException("Negative input on the declared "+input+" scale for "+name+", "+table.samples().get(i));
                double log=input.equals("tpm") ? Math.log1p(raw)/Math.log(2) : raw;
                plot+=log;
                if (signature || geneScale.equals("log2p1")) sum+=log;
                else {
                    double tpm=input.equals("tpm") ? raw : Math.expm1(raw*Math.log(2));
                    if (!Double.isFinite(tpm)) throw new IOException("Cannot represent decoded TPM for "+name);
                    sum+=tpm;
                }
            }
            values[i]=sum/names.size();display[i]=plot/names.size();
        }
        String displayUnit=input.equals("supplied") ? "supplied" : signature ? "mean log2(TPM+1)" : "log2(TPM+1)";
        String analysisUnit=signature || input.equals("supplied") || geneScale.equals("log2p1") ? displayUnit : "TPM";
        return new Values(values,display,analysisUnit,displayUnit);
    }

    private static void analyze(Map<String,String> o,Path work,Map<String,Object> m,List<String> warnings) throws Exception {
        String input=o.getOrDefault("input-scale","supplied"),scale=o.getOrDefault("gene-scale","linear");
        if (!Set.of("supplied","tpm","log2-tpm-plus-one").contains(input) || !Set.of("linear","log2p1").contains(scale))
            throw new IOException("Unknown input or gene scale.");
        if (input.equals("supplied") && (o.containsKey("signatures") || o.containsKey("gene-scale")))
            throw new IOException("Declare a TPM input scale for signatures or explicit scale conversion.");
        boolean plots=FollowupSupport.bool(o,"plots",false);
        List<Pair> targets=pairs(file(o,"pairs",m),"x","y");
        var signatures=new LinkedHashMap<String,List<String>>();
        if (o.containsKey("signatures")) for (Pair p:pairs(file(o,"signatures",m),"signature","feature"))
            signatures.computeIfAbsent(p.a(),k->new ArrayList<>()).add(p.b());
        var labels=new LinkedHashSet<String>();
        for (Pair p:targets) {labels.add(p.a());labels.add(p.b());}
        var features=new LinkedHashSet<>(labels);
        for (String k:labels) features.addAll(signatures.getOrDefault(k,List.of()));
        var table=XenaMatrices.expression(file(o,"expression",m),List.copyOf(features));
        if (table.duplicateSamples()>0 || table.duplicateSelectedRows()>0)
            throw new IOException("Duplicate expression specimen or selected feature. Supply a matrix with unambiguous IDs.");
        var vectors=new HashMap<String,Values>();
        for (String k:labels) vectors.put(k,values(k,signatures,table,input,scale));
        var cohorts=new LinkedHashMap<String,List<String>>();
        if (o.containsKey("cohorts")) {
            for (Pair p:pairs(file(o,"cohorts",m),"sample","cohort"))
                cohorts.computeIfAbsent(p.b(),k->new ArrayList<>()).add(p.a());
        } else cohorts.put("all",table.samples());
        var index=new HashMap<String,Integer>();
        for (int i=0;i<table.samples().size();i++) index.put(table.samples().get(i),i);
        m.put("input_scale",input);m.put("singleton_analysis_scale","supplied".equals(input) ? "supplied" : scale);
        m.put("pair_count",targets.size());m.put("cohort_count",cohorts.size());m.put("matrix_specimens",table.samples().size());
        m.put("test","Unadjusted, two-sided Pearson product moment on pairwise-complete specimen values; df=n-2");
        m.put("signature_members",signatures);
        int invalid=0,absentMembership=0,plotNo=0;
        try (var corr=VariantScoreAnalysis.output(work,"correlations.tsv","cohort","x","y","n","r","p_two_sided","log10_p","status",
                     "n_requested","n_in_matrix","n_incomplete","x_analysis_scale","y_analysis_scale","plot");
             var points=VariantScoreAnalysis.output(work,"points.tsv","cohort","x","y","sample","x_analysis","y_analysis","x_plot","y_plot");
             var missing=VariantScoreAnalysis.output(work,"unmatched.tsv","cohort","sample")) {
            for (var cohort:cohorts.entrySet()) {
                var matched=new ArrayList<Integer>();
                for (String sample:cohort.getValue()) {
                    Integer idx=index.get(sample);
                    if (idx==null) {missing.printRecord(cohort.getKey(),sample);absentMembership++;}
                    else matched.add(idx);
                }
                for (Pair p:targets) {
                    Values x=vectors.get(p.a()),y=vectors.get(p.b());
                    double[] a=new double[matched.size()],b=new double[a.length],px=new double[a.length],py=new double[a.length];
                    int n=0;
                    if (x!=null && y!=null) for (int i:matched) {
                        if (!Double.isFinite(x.analysis()[i]) || !Double.isFinite(y.analysis()[i])) continue;
                        a[n]=x.analysis()[i];b[n]=y.analysis()[i];px[n]=x.display()[i];py[n]=y.display()[i];
                        points.printRecord(cohort.getKey(),p.a(),p.b(),table.samples().get(i),a[n],b[n],px[n],py[n]);
                        n++;
                    }
                    var fit=x==null || y==null ? Gepia2Pearson.Result.missing("feature-absent") :
                        Gepia2Pearson.test(Arrays.copyOf(a,n),Arrays.copyOf(b,n));
                    if (!"ok".equals(fit.status())) invalid++;
                    String name="";
                    if (plots && n>0) {
                        name=String.format(Locale.ROOT,"scatter-%04d.png",++plotNo);
                        scatter(work.resolve(name),cohort.getKey(),p,x,y,Arrays.copyOf(px,n),Arrays.copyOf(py,n),fit);
                    }
                    corr.printRecord(cohort.getKey(),p.a(),p.b(),n,number(fit.r()),number(fit.p()),number(fit.log10P()),fit.status(),
                        cohort.getValue().size(),matched.size(),matched.size()-n,x==null ? "NA" : x.analysisUnit(),
                        y==null ? "NA" : y.analysisUnit(),name);
                }
            }
        }
        m.put("undefined_rows",invalid);m.put("absent_sample_memberships",absentMembership);m.put("scatterplots",plotNo);
        if (invalid>0) warnings.add(invalid+" pair/cohort rows have undefined Pearson statistics. See status, sample counts and missing feature identifiers.");
        if (absentMembership>0) warnings.add(absentMembership+" sample/cohort memberships were absent from the matrix. See unmatched.tsv.");
        var absent=features.stream().filter(k->!signatures.containsKey(k) && !table.selected().containsKey(k)).toList();
        m.put("absent_features",absent);
        if (!absent.isEmpty()) warnings.add("Missing expression feature IDs: "+String.join(", ",absent));
    }

    private static String number(double x) {return Double.isNaN(x) ? "NA" : Double.toString(x);}

    private static void scatter(Path path,String cohort,Pair pair,Values x,Values y,double[] a,double[] b,
                                Gepia2Pearson.Result fit) throws IOException {
        String r=Double.isFinite(fit.r()) ? String.format(Locale.ROOT,"%.4g",fit.r()) : "undefined";
        var chart=new XYChartBuilder().width(800).height(590).title(cohort+"   |   Pearson r = "+r)
            .xAxisTitle(pair.a()+" ("+x.plotUnit()+")").yAxisTitle(pair.b()+" ("+y.plotUnit()+")").build();
        chart.getStyler().setLegendVisible(false);chart.getStyler().setMarkerSize(5);
        var series=chart.addSeries("specimens",a,b);
        series.setXYSeriesRenderStyle(XYSeries.XYSeriesRenderStyle.Scatter);
        series.setMarker(SeriesMarkers.CIRCLE);series.setMarkerColor(new Color(33,102,140,155));
        if (!ImageIO.write(BitmapEncoder.getBufferedImage(chart),"png",path.toFile()))
            throw new IOException("No PNG writer available.");
    }
}
