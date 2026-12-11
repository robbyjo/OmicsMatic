/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Path;
import java.util.*;

/** Single-ROI measurements from registered original marker and segmentation TIFFs. */
final class CytomapperMarkerReview {
    private CytomapperMarkerReview() { }
    private record Plane(String marker, Path file, int page) { }
    private record Bound(String marker, double min, double max) { }
    private static final class Cell {
        final int area;
        final Map<String,Double> gateMarkers = new HashMap<>();
        final double[] values;
        int used;
        Cell(int area) { this.area=area; values=new double[area]; }
    }

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || args.length == 1 && Set.of("help","--help","-h").contains(args[0])) {
            out.println("""
                cytomapper marker-review --mask LABELS.tif [--mask-page 1] --channels CHANNELS.tsv --out NEW
                  [--labels LABELS.tsv] [--gates GATES.tsv]
                Channels TSV: marker, image, page (tab-separated; paths relative to the sheet; one-based TIFF pages).
                Cell labels TSV: cell_id, phenotype. Gate TSV: phenotype, marker, min_inclusive, max_exclusive.
                Bounds of NA are open. Conditions within each gate are applied to raw per-cell marker medians.
                Zero is mask background. Outputs: markers.tsv, mask-labels.tsv, and gates.tsv when requested.""");
            return 0;
        }
        try {
            var opts=FollowupSupport.options(args,Set.of("mask","mask-page","channels","labels","gates","out"));
            return VariantScoreAnalysis.execute("cytomapper","marker-review",opts,out,err,
                    (dir,manifest,warnings) -> measure(opts,dir,manifest,warnings));
        } catch (IllegalArgumentException e) { err.println("FAIL2. "+e.getMessage()+". See cytomapper marker-review --help."); return 2; }
    }

    private static String field(GwasE2gTsv t, String name) throws IOException {
        String v=t.get(name);
        if (v.isBlank()) throw new IOException("Empty "+name+" on input row "+t.line());
        return v;
    }
    private static int positive(String text, String label) throws IOException {
        int value=Integer.parseInt(text);
        if (value<1) throw new IOException(label+" must be a positive integer");
        return value;
    }
    private static List<Plane> planes(Path sheet) throws IOException {
        var result=new ArrayList<Plane>();
        var names=new HashSet<String>();
        try (var t=new GwasE2gTsv(sheet,"marker","image","page")) {
            while (t.next()) {
                String name=field(t,"marker");
                if (!names.add(name)) throw new IOException("Duplicate marker "+name);
                result.add(new Plane(name,sheet.getParent().resolve(field(t,"image")).toRealPath(),positive(t.get("page"),"TIFF page")));
            }
        }
        if (result.isEmpty()) throw new IOException("No marker planes in "+sheet);
        return result;
    }
    private static Map<Integer,String> labels(Map<String,String> o) throws IOException {
        var labels=new TreeMap<Integer,String>();
        if (o.containsKey("labels")) {
            try (var t=new GwasE2gTsv(Path.of(o.get("labels")),"cell_id","phenotype")) {
                while (t.next()) {
                    int id=positive(t.get("cell_id"),"Cell ID");
                    if (labels.putIfAbsent(id,field(t,"phenotype"))!=null) throw new IOException("Repeated annotation for cell "+id);
                }
            }
        }
        return labels;
    }
    private static double limit(String s, double unbounded) throws IOException {
        if (s.equals("NA")) return unbounded;
        double d=Double.parseDouble(s);
        if (!Double.isFinite(d)) throw new IOException("Use a finite gate bound or NA");
        return d;
    }
    private static Map<String,List<Bound>> gates(Map<String,String> o, Set<String> markers) throws IOException {
        var result=new TreeMap<String,List<Bound>>();
        if (!o.containsKey("gates")) return result;
        try (var t=new GwasE2gTsv(Path.of(o.get("gates")),"phenotype","marker","min_inclusive","max_exclusive")) {
            while (t.next()) {
                String group=field(t,"phenotype"), marker=field(t,"marker");
                if (!markers.contains(marker)) throw new IOException("Gate references absent marker "+marker);
                var bounds=result.computeIfAbsent(group,k -> new ArrayList<>());
                if (bounds.stream().anyMatch(b -> b.marker.equals(marker))) throw new IOException("Repeated gate marker "+group+"/"+marker);
                double lo=limit(t.get("min_inclusive"),Double.NEGATIVE_INFINITY), hi=limit(t.get("max_exclusive"),Double.POSITIVE_INFINITY);
                if (lo>=hi || !Double.isFinite(lo) && !Double.isFinite(hi)) throw new IOException("Gate requires an ordered and informative interval for "+marker);
                bounds.add(new Bound(marker,lo,hi));
            }
        }
        if (result.isEmpty()) throw new IOException("Gate table has no conditions");
        return result;
    }

    private static void measure(Map<String,String> o, Path dir, Map<String,Object> manifest, List<String> warnings) throws IOException {
        Path maskFile=Path.of(FollowupSupport.required(o,"mask")).toRealPath();
        var mask=CellProfilerTiff.read(maskFile,FollowupSupport.integer(o,"mask-page",1,1,Integer.MAX_VALUE));
        int[] ids=mask.labels();
        var planes=planes(Path.of(FollowupSupport.required(o,"channels")).toRealPath());
        var markers=new HashSet<String>();
        for (Plane p:planes) markers.add(p.marker);
        var labels=labels(o);
        var gates=gates(o,markers);
        var gateMarkers=new HashSet<String>();
        for (var bounds:gates.values()) for (Bound b:bounds) gateMarkers.add(b.marker);
        var sizes=new TreeMap<Integer,Integer>();
        for (int id:ids) if (id!=0) sizes.merge(id,1,Integer::sum);
        var cells=new TreeMap<Integer,Cell>();
        sizes.forEach((id,size) -> cells.put(id,new Cell(size)));
        var all=new TreeSet<>(sizes.keySet()); all.addAll(labels.keySet());
        long maskOnly=0, annotationOnly=0;
        try (var out=VariantScoreAnalysis.output(dir,"mask-labels.tsv","cell_id","phenotype","mask_pixels","status")) {
            for (int id:all) {
                boolean inMask=sizes.containsKey(id), known=labels.containsKey(id);
                if (!inMask) annotationOnly++;
                if (!known) maskOnly++;
                out.printRecord(id,labels.getOrDefault(id,"NA"),sizes.getOrDefault(id,0),inMask?(known?"matched":"mask_only"):"annotation_only");
            }
        }
        if (o.containsKey("labels") && (maskOnly>0 || annotationOnly>0)) warnings.add(maskOnly+" mask cells have no phenotype and "+annotationOnly+
                " supplied annotations have no mask pixels. Check ROI identity and cell filtering in mask-labels.tsv.");
        if (sizes.isEmpty()) warnings.add("The mask contains only background. Check the mask and page.");
        var hashes=new LinkedHashMap<String,String>();
        try (var out=VariantScoreAnalysis.output(dir,"markers.tsv","cell_id","phenotype","marker","pixels","mean","median")) {
            for (Plane p:planes) {
                var image=CellProfilerTiff.read(p.file,p.page);
                if (mask.width()!=image.width() || mask.height()!=image.height()) throw new IOException("Unregistered dimensions for "+p.marker);
                hashes.put(p.marker,FollowupSupport.hash(p.file));
                double[] intensities=image.samples();
                for (Cell c:cells.values()) c.used=0;
                for (int i=0;i<ids.length;i++) {
                    if (ids[i]==0) continue;
                    if (!Double.isFinite(intensities[i])) throw new IOException("Nonfinite marker "+p.marker+" in cell "+ids[i]);
                    Cell c=cells.get(ids[i]);
                    c.values[c.used++]=intensities[i];
                }
                for (var entry:cells.entrySet()) {
                    Cell c=entry.getValue();
                    Arrays.sort(c.values);
                    double mean=Arrays.stream(c.values).average().orElseThrow();
                    double med=c.area%2==1 ? c.values[c.area/2] : 0.5*c.values[c.area/2-1]+0.5*c.values[c.area/2];
                    if (!Double.isFinite(mean)) throw new IOException("Nonfinite mean for "+p.marker+" in cell "+entry.getKey());
                    out.printRecord(entry.getKey(),labels.getOrDefault(entry.getKey(),"NA"),p.marker,c.area,mean,med);
                    if (gateMarkers.contains(p.marker)) c.gateMarkers.put(p.marker,med);
                }
            }
        }
        if (!gates.isEmpty()) {
            try (var out=VariantScoreAnalysis.output(dir,"gates.tsv","cell_id","phenotype","gate","in_gate")) {
                for (var entry:cells.entrySet()) for (var gate:gates.entrySet()) {
                    var medians=entry.getValue().gateMarkers;
                    boolean hit=gate.getValue().stream().allMatch(b -> medians.get(b.marker)>=b.min && medians.get(b.marker)<b.max);
                    out.printRecord(entry.getKey(),labels.getOrDefault(entry.getKey(),"NA"),gate.getKey(),hit);
                }
            }
        }
        var tables=new LinkedHashMap<String,String>();
        for (String key:List.of("channels","labels","gates")) {
            if (o.containsKey(key)) tables.put(key,FollowupSupport.hash(Path.of(o.get(key))));
        }
        manifest.put("table_sha256",tables);
        manifest.put("image_width",mask.width()); manifest.put("image_height",mask.height());
        manifest.put("mask_objects",sizes.size()); manifest.put("mask_only",maskOnly); manifest.put("annotation_only",annotationOnly);
        manifest.put("mask_sha256",FollowupSupport.hash(maskFile)); manifest.put("marker_files_sha256",hashes);
    }
}
