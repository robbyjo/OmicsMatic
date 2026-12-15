/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.*;
import java.util.*;
import org.apache.commons.csv.*;

/** Builds Figure 1C-style phenotype means, marker z scores and row annotations. */
final class ComplexHeatmapCells {
    private ComplexHeatmapCells() {}
    static final Set<String> OPTIONS=Set.of("input","markers","edges","phenotype-order","group-order","out");
    static final String HELP="""
            complexheatmap prepare-celltypes --input CELLS.tsv[.gz] --out NEW
              [--markers NAMES.txt] [--edges DIRECTED.tsv] [--phenotype-order NAMES.txt] [--group-order NAMES.txt]
              Columns: cell_id, phenotype, patient, group, area, neighbors, then expression markers.
              Instead of neighbors, supply --edges with from and to IDs. Outputs matrix.tsv, means.tsv,
              annotations.tsv and colors.tsv. Marker z-scores use equally weighted phenotype means.
            """;
    private static final List<String> META=List.of("cell_id","phenotype","patient","group","area","neighbors");

    private static final class Totals {
        long cells, groupKnown, degree;
        final double[] sums, errors;
        double area;
        final Set<String> patients=new HashSet<>();
        final Map<String,Long> indications=new HashMap<>();
        Totals(int n) { sums=new double[n];errors=new double[n]; }
        void add(int i,double x) {
            double y=x-errors[i], t=sums[i]+y;
            errors[i]=(t-sums[i])-y;sums[i]=t;
        }
    }

    private static boolean missing(String value) {
        return value.isBlank() || value.equals("NA") || value.equals("NaN") || value.equals(".");
    }
    private static double value(String text,String field) throws IOException {
        if(missing(text)) return Double.NaN;
        try {
            double x=Double.parseDouble(text);
            if(Double.isFinite(x)) return x;
        } catch(NumberFormatException ignored) {}
        throw new IOException("Invalid number in "+field+": "+text);
    }
    private static List<String> labels(Path file) throws IOException {
        var unique=new LinkedHashSet<String>();
        try(var r=FollowupSupport.textReader(file)) {
            String line;
            while((line=r.readLine())!=null)
                if(missing(line) || !unique.add(line)) throw new IOException("Blank or duplicate label in "+file);
        }
        if(unique.isEmpty()) throw new IOException("Empty name list "+file);
        return List.copyOf(unique);
    }
    private static List<String> order(Set<String> observed,Path file,boolean allowExtra) throws IOException {
        if(file==null) return new ArrayList<>(new TreeSet<>(observed));
        List<String> supplied=labels(file);
        if(!supplied.containsAll(observed) || (!allowExtra && supplied.size()!=observed.size()))
            throw new IOException("Order file does not match observed levels: "+file);
        return supplied;
    }
    private static CSVParser table(Path file) throws IOException {
        return CSVFormat.TDF.builder().setHeader().setSkipHeaderRecord(true).get().parse(FollowupSupport.textReader(file));
    }
    private static void headers(List<String> actual,List<String> required) throws IOException {
        if(actual.stream().anyMatch(String::isBlank) || new HashSet<>(actual).size()!=actual.size() || !actual.containsAll(required))
            throw new IOException("Require unique TSV headers including "+required);
    }
    private static void addEdges(Path file,Map<String,Totals> ids) throws IOException {
        try(var tab=table(file)) {
            var names=tab.getHeaderNames();headers(names,List.of("from","to"));
            for(var r:tab) {
                if(r.size()!=names.size()) throw new IOException("Invalid edge field count");
                String from=r.get("from"),to=r.get("to");
                if(!ids.containsKey(from) || !ids.containsKey(to)) throw new IOException("Unknown cell in directed edge "+from+" -> "+to);
                Totals source=ids.get(from);
                if(source!=null) source.degree=Math.incrementExact(source.degree);
            }
        }
    }

    static void run(Map<String,String> opts,Path out,Map<String,Object> manifest,List<String> warnings) throws IOException {
        Path input=Path.of(FollowupSupport.required(opts,"input"));
        Map<String,Path> files=new LinkedHashMap<>();files.put("input",input);
        for(String key:List.of("edges","markers","phenotype-order","group-order"))
            if(opts.containsKey(key)) files.put(key,Path.of(opts.get(key)));
        var hashes=new LinkedHashMap<String,String>();
        for(var f:files.entrySet()) hashes.put(f.getKey(),FollowupSupport.hash(f.getValue()));
        var groups=new HashMap<String,Totals>();
        var ids=new HashMap<String,Totals>();
        var indications=new TreeSet<String>();
        List<String> markers;
        long skipped=0,missingPatient=0,missingGroup=0;
        try(var tab=table(input)) {
            var h=tab.getHeaderNames();headers(h,META.subList(0,5));
            boolean degree=h.contains("neighbors");
            if(degree==files.containsKey("edges")) throw new IOException("Supply exactly one of the neighbors column and --edges");
            List<String> wanted=files.containsKey("markers")?labels(files.get("markers")):List.of();
            markers=h.stream().filter(s->!META.contains(s) && (wanted.isEmpty() || wanted.contains(s))).toList();
            if(markers.isEmpty()) throw new IOException("No measured marker columns");
            if(!wanted.isEmpty() && !markers.containsAll(wanted)) {
                var missing=new ArrayList<>(wanted);missing.removeAll(markers);
                warnings.add("Requested markers absent from the assay were excluded: "+String.join(", ",missing));
            }
            for(var r:tab) {
                if(r.size()!=h.size()) throw new IOException("Invalid field count at cell row "+r.getRecordNumber());
                String id=r.get("cell_id"),name=r.get("phenotype");
                if(missing(id) || ids.containsKey(id)) throw new IOException("Blank or duplicate cell identifier at row "+r.getRecordNumber());
                if(missing(name)) {ids.put(id,null);skipped++;continue;}
                var t=groups.computeIfAbsent(name,k->new Totals(markers.size()));
                ids.put(id,t);t.cells++;
                String patient=r.get("patient"),group=r.get("group");
                if(missing(patient)) missingPatient++; else t.patients.add(patient);
                if(missing(group)) missingGroup++;
                else {indications.add(group);t.indications.merge(group,1L,Long::sum);t.groupKnown++;}
                double area=value(r.get("area"),"area");
                if(area<0) throw new IOException("Negative cell area at row "+r.getRecordNumber());
                t.area+=area;
                if(degree) {
                    String n=r.get("neighbors");
                    try {
                        long k=Long.parseLong(n);if(k<0) throw new NumberFormatException();
                        t.degree=Math.addExact(t.degree,k);
                    } catch(NumberFormatException ex) {throw new IOException("Expected a nonnegative integer neighbor count at row "+r.getRecordNumber());}
                }
                for(int i=0;i<markers.size();i++) t.add(i,value(r.get(markers.get(i)),markers.get(i)));
            }
        }
        if(groups.isEmpty()) throw new IOException("No cells with a phenotype");
        if(files.containsKey("edges")) addEdges(files.get("edges"),ids);
        var phenos=order(groups.keySet(),files.get("phenotype-order"),false);
        var levels=order(indications,files.get("group-order"),true);
        var markerNames=new ArrayList<String>();markerNames.add("id");markerNames.addAll(markers);
        var annotations=new ArrayList<>(List.of("id","celltype_level2","n_cells","n_PID","area","n_neighbors"));
        annotations.addAll(levels);
        if(new HashSet<>(annotations).size()!=annotations.size() || markers.contains("id"))
            throw new IOException("Group or marker label collides with an output header");
        double[][] means=new double[phenos.size()][markers.size()];
        double[] center=new double[markers.size()], sd=new double[markers.size()];
        int[] n=new int[markers.size()];
        for(int i=0;i<phenos.size();i++) {
            Totals g=groups.get(phenos.get(i));
            for(int j=0;j<markers.size();j++) {
                double x=g.sums[j]/g.cells;
                means[i][j]=x;
                if(Double.isFinite(x)) {center[j]+=x;n[j]++;}
            }
        }
        for(int j=0;j<markers.size();j++) center[j]/=n[j];
        for(double[] row:means) for(int j=0;j<row.length;j++) {
            if(Double.isFinite(row[j])) {double d=row[j]-center[j];sd[j]+=d*d;}
        }
        for(int j=0;j<sd.length;j++) sd[j]=Math.sqrt(sd[j]/Math.max(1,n[j]-1));
        long nonfinite=0, missingAnnotations=0;
        try(var mean=VariantScoreAnalysis.output(out,"means.tsv",markerNames.toArray(String[]::new));
            var z=VariantScoreAnalysis.output(out,"matrix.tsv",markerNames.toArray(String[]::new));
            var anno=VariantScoreAnalysis.output(out,"annotations.tsv",annotations.toArray(String[]::new));
            var scale=VariantScoreAnalysis.output(out,"scaling.tsv","marker","phenotypes_with_mean","center","scale")) {
            for(int j=0;j<markers.size();j++) scale.printRecord(markers.get(j),n[j],num(center[j]),num(sd[j]));
            for(int i=0;i<phenos.size();i++) {
                String name=phenos.get(i);Totals g=groups.get(name);
                var m=new ArrayList<Object>();var s=new ArrayList<Object>();
                m.add(name);s.add(name);
                for(int j=0;j<markers.size();j++) {
                    double standardized=(means[i][j]-center[j])/sd[j];
                    if(!Double.isFinite(standardized)) nonfinite++;
                    m.add(num(means[i][j]));s.add(num(standardized));
                }
                mean.printRecord(m.toArray());z.printRecord(s.toArray());
                var vals=new ArrayList<Object>();
                vals.add(name);vals.add(name);vals.add(g.cells);vals.add(g.patients.size());
                vals.add(num(g.area/g.cells));vals.add((double)g.degree/g.cells);
                if(!Double.isFinite(g.area)) missingAnnotations++;
                for(String lev:levels) {
                    double share=(double)g.indications.getOrDefault(lev,0L)/g.groupKnown;
                    if(!Double.isFinite(share)) missingAnnotations++;
                    vals.add(num(share));
                }
                anno.printRecord(vals.toArray());
            }
        }
        Files.writeString(out.resolve("colors.tsv"), "value\tcolor\n-3\t#005f73\n0\t#ffffff\n3\t#ae2012\n");
        for(var f:files.entrySet()) if(!hashes.get(f.getKey()).equals(FollowupSupport.hash(f.getValue())))
            throw new IOException("Input changed during preparation: "+f.getKey());
        manifest.put("input_sha256",hashes);manifest.put("input_cells",ids.size());
        manifest.put("excluded_unassigned_cells",skipped);manifest.put("missing_patient",missingPatient);
        manifest.put("missing_group",missingGroup);manifest.put("phenotypes",phenos);manifest.put("markers",markers);
        manifest.put("group_proportion_columns",levels);manifest.put("missing_scaled_cells",nonfinite);
        manifest.put("neighborhood_degree","outgoing hits per cell, including repeated hits");
        if(skipped+missingPatient+missingGroup>0)
            warnings.add("Inspect manifest counts for unassigned phenotypes, missing patients and missing group labels. Group proportions use available group labels.");
        if(nonfinite+missingAnnotations>0)
            warnings.add(nonfinite+" scaled values and "+missingAnnotations+" annotations are undefined. Inspect means.tsv and scaling.tsv and select an explicit missing-value or clustering policy before drawing.");
    }
    private static String num(double value) {
        return Double.isFinite(value)?Double.toString(value):"NA";
    }
}
