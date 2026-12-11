/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.*;
import java.util.*;
import java.util.function.Predicate;

final class ImcRtoolsCells {
    record Cell(String id,String image,double[] xy,String type) {}
    final List<Cell> rows=new ArrayList<>();
    final Map<String,List<Cell>> images=new LinkedHashMap<>();
    final Map<String,Integer> index=new HashMap<>();

    static ImcRtoolsCells read(Path path,String typeColumn) throws IOException {
        var set=new ImcRtoolsCells();
        try (var in=new GwasE2gTsv(path,"cell_id","image","x","y",typeColumn)) {
            while (in.next()) {
                String id=in.get("cell_id"), image=in.get("image"), type=in.get(typeColumn);
                if (missing(id)||missing(image)||missing(type))
                    throw new IOException("Missing cell ID, image or phenotype on row "+in.line());
                double x=FollowupSupport.finite(in.get("x"),"x"), y=FollowupSupport.finite(in.get("y"),"y");
                if (set.index.putIfAbsent(id,set.rows.size())!=null) throw new IOException("Duplicate cell_id "+id);
                Cell c=new Cell(id,image,new double[]{x,y},type);
                set.rows.add(c);
                set.images.computeIfAbsent(image,k->new ArrayList<>()).add(c);
            }
        }
        if (set.rows.isEmpty()) throw new IOException("Input contains no cells");
        return set;
    }

    private static boolean missing(String s) {return s.isBlank() || s.equals("NA");}

    /** The historical minDistToCells default reports distances inside the target set as negative. */
    private static double[] signedDistance(List<Cell> cells,Predicate<Cell> target) {
        var yes=new ArrayList<double[]>();
        var no=new ArrayList<double[]>();
        for (Cell c:cells) (target.test(c) ? yes : no).add(c.xy);
        double[] out=new double[cells.size()];
        if (yes.isEmpty() || no.isEmpty()) {
            Arrays.fill(out,Double.NaN);
            return out;
        }
        var targets=new TissueSpatialIndex(yes.toArray(double[][]::new));
        var other=new TissueSpatialIndex(no.toArray(double[][]::new));
        for (int i=0;i<out.length;i++) {
            Cell c=cells.get(i);
            double d=target.test(c) ? 0 : targets.nearestDistance(c.xy);
            out[i]=d==0 ? -other.nearestDistance(c.xy) : d;
        }
        return out;
    }

    private static String format(double d) {return Double.isNaN(d) ? "NA" : Double.toString(d);}

    void distances(String label,Path work,List<String> warnings) throws IOException {
        long empty=0;
        try (var writer=VariantScoreAnalysis.output(work,"distances.tsv","cell_id","image","cell_type","target","signed_distance")) {
            for (var entry:images.entrySet()) {
                List<Cell> members=entry.getValue();
                double[] d=signedDistance(members,c->c.type.equals(label));
                if (Double.isNaN(d[0])) empty++;
                for (int i=0;i<d.length;i++) {
                    Cell c=members.get(i);
                    writer.printRecord(c.id,c.image,c.type,label,format(d[i]));
                }
            }
        }
        if (empty>0) warnings.add(empty+" images had zero or all cells of the target phenotype. Their distances are NA.");
    }

    void dyads(Path work,List<String> warnings) throws IOException {
        long replacements=0, undefined=0;
        try (var writer=VariantScoreAnalysis.output(work,"dyads.tsv","cell_id","image","cell_type","distance_to_DC","distance_to_CD8T",
                        "source_NA_replaced","CD8_DC_dyad","distance_to_dyad","distance_bin")) {
            for (List<Cell> members:images.values()) {
                double[] dc=signedDistance(members,c->c.type.equals("DC"));
                double[] cd8=signedDistance(members,c->c.type.equals("CD8T"));
                boolean[] replaced=new boolean[members.size()];
                var inDyad=new HashSet<String>();
                for (int i=0;i<members.size();i++) {
                    Cell c=members.get(i);
                    if (!c.type.equals("DC") && !c.type.equals("CD8T")) continue;
                    double d=c.type.equals("DC") ? cd8[i] : dc[i];
                    replaced[i]=Double.isNaN(d);
                    if (replaced[i]) replacements++;
                    if (replaced[i] || d<15) inDyad.add(c.id);
                }
                double[] d=signedDistance(members,c->inDyad.contains(c.id));
                if (Double.isNaN(d[0])) undefined++;
                for (int i=0;i<members.size();i++) {
                    Cell c=members.get(i);
                    String bin="NA";
                    if (Double.isFinite(d[i]))
                        bin=d[i]<=0 ? "(-Inf,0]" : d[i]<=15 ? "(0,15]" : d[i]<=30 ? "(15,30]" : "(30, Inf]";
                    writer.printRecord(c.id,c.image,c.type,format(dc[i]),format(cd8[i]),replaced[i],inDyad.contains(c.id),format(d[i]),bin);
                }
            }
        }
        if (replacements>0) warnings.add("The published figure script assigns TRUE to "+replacements+" indeterminate CD8/DC dyad labels. See source_NA_replaced.");
        if (undefined>0) warnings.add(undefined+" images had zero or all cells in dyads. Their signed distances and bins are NA.");
    }

    void neighbors(Path edges,Path work,Map<String,Object> manifest,List<String> warnings) throws IOException {
        var types=new TreeMap<String,Integer>();
        for (Cell c:rows) types.put(c.type,0);
        int col=0;
        for (var e:types.entrySet()) e.setValue(col++);
        var counts=new HashMap<Integer,Map<Integer,Integer>>();
        int[] degree=new int[rows.size()];
        long edgeCount=0;
        try (var input=new GwasE2gTsv(edges,"from","to")) {
            while (input.next()) {
                Integer from=index.get(input.get("from")), to=index.get(input.get("to"));
                if (from==null || to==null) throw new IOException("Unmatched cell ID in edge row "+input.line());
                Cell src=rows.get(from),dest=rows.get(to);
                if (!src.image.equals(dest.image)) throw new IOException("Edge crosses image boundaries on row "+input.line());
                counts.computeIfAbsent(from,k->new HashMap<>()).merge(types.get(dest.type),1,Integer::sum);
                degree[from]++;
                edgeCount++;
            }
        }
        var header=new ArrayList<String>(List.of("cell_id","image","degree"));
        for (String type:types.keySet()) header.add("phenotype:"+type);
        String[] headings=header.toArray(String[]::new);
        long isolated=0;
        try (var raw=VariantScoreAnalysis.output(work,"counts.tsv",headings);
             var normalized=VariantScoreAnalysis.output(work,"proportions.tsv",headings)) {
            for (int i=0;i<rows.size();i++) {
                Object[] result=new Object[headings.length]; Cell c=rows.get(i);
                result[0]=c.id;result[1]=c.image;result[2]=degree[i];
                if (degree[i]==0) isolated++;
                var observed=counts.getOrDefault(i,Map.of());
                for (int j=0;j<types.size();j++) result[j+3]=observed.getOrDefault(j,0);
                raw.printRecord(result);
                for (int j=0;j<types.size();j++) result[j+3]=degree[i]==0 ? 0.0 : (double)observed.getOrDefault(j,0)/degree[i];
                normalized.printRecord(result);
            }
        }
        manifest.put("directed_edges",edgeCount);
        manifest.put("isolated_cells",isolated);
        if (edgeCount==0) warnings.add("No supplied edge rows. Every cell has zero neighbors.");
    }
}
