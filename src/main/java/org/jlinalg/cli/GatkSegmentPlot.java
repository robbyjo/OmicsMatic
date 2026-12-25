/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;

import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** Measured points and posterior intervals, with separate accounting for the original R drawing order. */
final class GatkSegmentPlot {
    private GatkSegmentPlot() {}

    static final String HELP="""
        gatk-tools --method plot-modeled-segments --segments SAMPLE.modelFinal.seg
          [--ratios denoisedCR.tsv] [--hets SAMPLE.hets.tsv] [--sequence-dictionary display.dict]
          [--minimum-contig-length 1000000] [--maximum-copy-ratio 4|Infinity]
          [--point-size-copy-ratio 0.2] [--point-size-allele-fraction 0.4] --out NEW
          Provide ratios, selected heterozygous sites or both. Defaults to the model's SAM dictionary.
          Read WARNINGS.md, then open segments.html locally. Also writes SVG, PNG and numerical tables.
          The review chart draws each observation once. source-draws.tsv preserves GATK 4.1.9.0 R indexing.
          No LOH calls. Missing files skip with exit 3. Invalid data fail with exit 2.

        """;
    static final Set<String> OPTIONS=Set.of("method","out","segments","ratios","hets","sequence-dictionary",
            "minimum-contig-length","maximum-copy-ratio","point-size-copy-ratio","point-size-allele-fraction");
    enum Track { COPY_RATIO, ALT_FRACTION }
    record Axis(String name, long offset, int length) {}
    record Point(int segment, long x, double y) {}
    record Band(int segment, String kind, long left, long right, double lo, double median, double hi) {}
    record Panel(Track track, double max, double size, List<Point> points, List<Band> bands) {}
    private record Model(int index, String contig, int start, int end, int ratios, int sites,
                         double[] copy, double[] minor) {}
    private static final String NA="NA";

    static void plot(Map<String,String> o, Path dir, Path segments, Path ratios, Path hets, Path dictionary,
                     Map<String,Object> manifest, List<String> warnings) throws IOException {
        if (ratios==null && hets==null)
            throw new IOException("Provide --ratios, --hets or both. Use the genotyped .hets.tsv for this sample");
        int min=Integer.parseInt(o.getOrDefault("minimum-contig-length","1000000"));
        if (min<0) throw new IOException("Minimum contig length must be nonnegative");
        double ceiling=positive(o,"maximum-copy-ratio","4",true);
        double cs=positive(o,"point-size-copy-ratio","0.2",false);
        double as=positive(o,"point-size-allele-fraction","0.4",false);
        List<Model> models=new ArrayList<>();
        List<Panel> panels=new ArrayList<>();
        try (var input=new GatkCopyTable(segments,GatkCopyTable.MODEL);
             var points=output(dir,"points.tsv","track","segment","contig","start","end","position",
                     "genome_position","value","status");
             var draws=output(dir,"source-draws.tsv","track","segment","genome_position","value","draw");
             var boxes=output(dir,"posteriors.tsv","track","segment","contig","start","end",
                     "genome_start","genome_end","low","median","high");
             var axes=output(dir,"contigs.tsv","contig","offset","length")) {
            var display=axes(dictionary,input.contigs,min);
            for (Axis a:display.values()) axes.printRecord(a.name,a.offset,a.length);
            for (String[] row; (row=input.next())!=null;) {
                int n=input.integer(row[3]), k=input.integer(row[4]);
                input.quantiles(row,5,n,false);
                input.quantiles(row,8,k,true);
                double[] copy=new double[3], minor=new double[3];
                for (int j=0;j<3;j++) {
                    if (n>0) copy[j]=linear(row[5+j],input);
                    if (k>0) minor[j]=Double.parseDouble(row[8+j]);
                }
                models.add(new Model(models.size()+1,row[0],input.start,input.end,n,k,copy,minor));
            }
            if (models.isEmpty()) throw input.bad("No modeled segments");
            long hidden=models.stream().filter(s -> !display.containsKey(s.contig)).count();
            if (hidden==models.size()) throw input.bad("No segments on the displayed contigs. Check dictionary and minimum length");
            if (hidden>0) warnings.add(hidden+" segments are outside the display dictionary or minimum length. "
                    +"Review contigs.tsv before comparing regions.");
            var writer=new Writer(input,display,models,points,draws,boxes,warnings,manifest);
            if (ratios!=null) panels.add(writer.panel(Track.COPY_RATIO,ratios,ceiling,cs));
            if (hets!=null) panels.add(writer.panel(Track.ALT_FRACTION,hets,1,as));
            manifest.put("modeled_segments",models.size());
            manifest.put("hidden_segments",hidden);
            manifest.put("displayed_contigs",display.size());
            manifest.put("minimum_contig_length",min);
            manifest.put("source_indexing","GATK 4.1.9.0 PlotModeledSegments");
            warnings.add("Use points.tsv for observations. source-draws.tsv reproduces the R inclusive slice, "
                    +"which can draw the next point again with a different contig offset and ends with a missing row. "
                    +"The charts omit these extra draws. Check posterior coverage. Allelic imbalance does not establish LOH.");
            try (var out=output(dir,"axes.tsv","track","maximum")) {
                for (Panel panel:panels) out.printRecord(panel.track(),panel.max());
            }
            GatkSegmentChart.render(dir,List.copyOf(display.values()),panels,warnings);
        }
    }

    private static double positive(Map<String,String> o,String key,String fallback,boolean infinity) throws IOException {
        String raw=o.getOrDefault(key,fallback);
        if (infinity && raw.equals("Infinity")) return Double.POSITIVE_INFINITY;
        double v=Double.parseDouble(raw);
        if (!Double.isFinite(v) || v<=0 || (!infinity && v>100))
            throw new IOException("Use a finite positive --"+key+(infinity ? " or Infinity" : " up to 100"));
        return v;
    }

    private static double linear(String log,GatkCopyTable t) throws IOException {
        double x=Math.pow(2,Double.parseDouble(log));
        if (!Double.isFinite(x) || x==0) throw t.bad("Copy ratio outside representable linear range");
        return x;
    }

    private static Map<String,Axis> axes(Path path, Map<String,GatkCopyTable.Contig> source,int min) throws IOException {
        Map<String,Integer> requested=new LinkedHashMap<>();
        if (path==null) source.forEach((k,v) -> requested.put(k,v.size()));
        else try (var reader=Files.newBufferedReader(path)) {
            for (String line; (line=reader.readLine())!=null;) {
                if (!line.startsWith("@SQ\t")) {
                    if (!line.matches("@(HD|PG|CO|RG)\\t.*")) throw new IOException("Expected a SAM sequence dictionary");
                    continue;
                }
                String name=null;
                Integer length=null;
                for (String token:line.split("\t")) {
                    if (token.startsWith("SN:")) {
                        if (name!=null) throw new IOException("Duplicate SN in sequence dictionary");
                        name=token.substring(3);
                    }
                    if (token.startsWith("LN:")) {
                        if (length!=null) throw new IOException("Duplicate LN in sequence dictionary");
                        length=Integer.valueOf(token.substring(3));
                    }
                }
                if (name==null || length==null || !source.containsKey(name) || source.get(name).size()!=length
                        || requested.putIfAbsent(name,length)!=null)
                    throw new IOException("Supply distinct contigs matching the model names and lengths");
            }
        }
        long offset=0;
        Map<String,Axis> result=new LinkedHashMap<>();
        for (var e:requested.entrySet()) {
            String name=e.getKey();
            if (name.contains("CONTIG_DELIMITER") || name.chars().anyMatch(Character::isISOControl))
                throw new IOException("Unsupported display contig name");
            if (e.getValue()<min) continue;
            result.put(name,new Axis(name,offset,e.getValue()));
            offset=Math.addExact(offset,e.getValue());
            if (offset>9007199254740991L) throw new IOException("Axis exceeds exact display coordinates. Choose fewer contigs");
        }
        if (result.isEmpty()) throw new IOException("No contigs above the minimum. Check --minimum-contig-length");
        return result;
    }

    private record Writer(GatkCopyTable model,Map<String,Axis> display,List<Model> models,
                          VariantScoreAnalysis.TableWriter points,VariantScoreAnalysis.TableWriter draws,
                          VariantScoreAnalysis.TableWriter boxes,List<String> warnings,Map<String,Object> manifest) {
        Panel panel(Track track,Path path,double limit,double size) throws IOException {
            boolean copy=track==Track.COPY_RATIO;
            List<Point> dots=new ArrayList<>();
            List<Band> bands=new ArrayList<>();
            double maximum=0;
            int total=0, missing=0, off=0, overflow=0, extras=0;
            Model previous=null;
            try (var t=new GatkCopyTable(path,copy ? GatkCopyTable.RATIOS : GatkCopyTable.COUNTS)) {
                t.match(model.contigs,model.sample);
                for (Model s:models) {
                    int count=copy ? s.ratios : s.sites;
                    if (count==0) continue;
                    Axis a=display.get(s.contig);
                    for (int i=0;i<count;i++) {
                        String[] r=t.next();
                        if (r==null || !r[0].equals(s.contig))
                            throw t.bad("Point counts differ from modeled segments on "+s.contig+". Check sample and input track");
                        int pos=copy ? (int)Math.rint((t.start+(long)t.end)/2.0) : t.start;
                        double y=copy ? linear(r[3],t) : fraction(r);
                        // The R slice includes the next observation with the previous segment's offset.
                        if (i==0 && previous!=null) {
                            draw(track,previous,pos,y,"EXTRA");
                            extras++;
                        }
                        draw(track,s,pos,y,"OBSERVED");
                        total++;
                        if (copy) maximum=Math.max(maximum,y);
                        boolean outside=pos<s.start || pos>s.end;
                        if (outside) off++;
                        if (Double.isNaN(y)) missing++;
                        if (y>limit && a!=null) overflow++;
                        String status=Double.isNaN(y) ? "ZERO_DEPTH" : y>limit ? "ABOVE_MAX" : "OK";
                        if (outside) status+="|OUTSIDE_SEGMENT";
                        if (a==null) status+="|HIDDEN_CONTIG";
                        points.printRecord(track,s.index,s.contig,t.start,t.end,pos,
                                a==null ? NA : a.offset+pos,Double.isNaN(y) ? NA : y,status);
                        if (a!=null && Double.isFinite(y)) dots.add(new Point(s.index,a.offset+pos,y));
                    }
                    if (copy) band(s,"COPY_RATIO",s.copy,bands);
                    else {
                        band(s,"MINOR",s.minor,bands);
                        band(s,"MAJOR",new double[]{1-s.minor[2],1-s.minor[1],1-s.minor[0]},bands);
                    }
                    previous=s;
                }
                if (t.next()!=null || total==0)
                    throw t.bad("Empty or excess input. Match the track to the modeled point counts");
            }
            draws.printRecord(track,previous.index,NA,NA,"PAST_END");
            if (Double.isInfinite(limit)) limit=1.05*maximum;
            if (!Double.isFinite(limit) || limit<=0) throw new IOException("Check the copy-ratio display maximum");
            if (off>0) warnings.add(off+" "+track+" positions fall outside their declared segment. "
                    +"Review OUTSIDE_SEGMENT. Model point counts assign the segments in input order.");
            if (overflow>0) warnings.add(overflow+" copy ratios exceed the display maximum. "
                    +"Inspect ABOVE_MAX or choose --maximum-copy-ratio Infinity.");
            if (missing>0) warnings.add(missing+" sites have zero depth. Their allele fractions are missing and omitted from the plot.");
            if (dots.isEmpty()) warnings.add("No measured "+track+" points on the selected contigs. Review coverage.");
            manifest.put(track.name(),Map.of("observations",total,"outside_segment",off,"missing_depth",missing,
                    "above_maximum",overflow,"extra_source_draws",extras,"axis_max",limit,"point_size",size));
            return new Panel(track,limit,size,dots,bands);
        }

        private static double fraction(String[] row) {
            int alt=Integer.parseInt(row[3]);
            return alt/(double)(alt+Integer.parseInt(row[2]));
        }

        private void draw(Track track,Model s,int position,double value,String kind) throws IOException {
            Axis a=display.get(s.contig);
            draws.printRecord(track,s.index,a==null ? NA : a.offset+position,Double.isNaN(value) ? NA : value,kind);
        }

        private void band(Model s,String name,double[] q,List<Band> bands) throws IOException {
            Axis a=display.get(s.contig);
            boxes.printRecord(name,s.index,s.contig,s.start,s.end,a==null ? NA : a.offset+s.start,
                    a==null ? NA : a.offset+s.end,q[0],q[1],q[2]);
            if (a!=null) bands.add(new Band(s.index,name,a.offset+s.start,a.offset+s.end,q[0],q[1],q[2]));
        }
    }
}
