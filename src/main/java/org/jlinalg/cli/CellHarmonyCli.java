/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** cellHarmony matching from prepared expression profiles and, for community alignment, supplied partitions. */
final class CellHarmonyCli {
    private CellHarmonyCli() {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length==0 || args[0].equals("--help") || Arrays.equals(args,new String[]{"match","--help"})) {
            out.println("""
                    cellharmony match --reference REF.tsv --query QUERY.tsv --mode community|centroid --cutoff R --out NEW
                    Use prepared, comparable marker values. Headers start with cell, partition, group
                    in REF and cell, partition, sample in QUERY, then matching gene names. Tab separators.
                    community needs existing reference and query partitions. centroid averages by group.
                    Set a minimum accepted Pearson correlation in [-1,1]. Check matches.tsv and WARNINGS.md.
                    --min-cells 10 controls the sample-by-group means only. No differential tests are run.
                    SKIP3 missing file. FAIL2 invalid input. See docs/literature/cellharmony.md.""");
            return 0;
        }
        try {
            if (!args[0].equals("match")) throw new IllegalArgumentException("Choose match");
            var opts=FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),
                    Set.of("reference","query","mode","cutoff","min-cells","out"));
            return VariantScoreAnalysis.execute("cellharmony","match",opts,out,err,
                    (dir,m,w)->match(opts,dir,m,w));
        } catch (Exception ex) {
            err.println("FAIL2. "+ex.getMessage()+". See cellharmony --help.");
            return 2;
        }
    }

    private record Cell(String name,String part,String label,double[] values) {}
    private record Data(List<String> genes,List<Cell> cells) {}
    private record Stratum(String sample,String group) {}

    private static Data load(Path file,boolean ref,List<String> target) throws IOException {
        var cells=new ArrayList<Cell>();
        var seen=new HashSet<String>();
        try (var reader=FollowupSupport.textReader(file)) {
            String line=reader.readLine();
            String prefix="cell\tpartition\t"+(ref?"group":"sample")+"\t";
            if (line==null || !line.startsWith(prefix)) throw new IOException("Expected header starting with "+prefix+"in "+file);
            var names=Arrays.asList(line.substring(prefix.length()).split("\t",-1));
            if (names.size()<3) throw new IOException("Supply at least three marker columns");
            var index=new HashMap<String,Integer>();
            for (int i=0;i<names.size();i++) {
                String name=names.get(i);
                if (name.isBlank() || !name.equals(name.strip()) || index.put(name,i+3)!=null)
                    throw new IOException("Supply unique, nonblank marker names without outer spaces in "+file);
            }
            if (target==null) target=names;
            if (names.size()!=target.size() || !index.keySet().containsAll(target))
                throw new IOException("Prepare the same set of shared markers for both profiles");
            int[] order=target.stream().mapToInt(index::get).toArray();
            while ((line=reader.readLine())!=null) {
                String[] a=line.split("\t",-1);
                if (a.length!=names.size()+3) throw new IOException("Wrong column count in "+file+" line "+(cells.size()+2));
                for (int k=0;k<3;k++) if (a[k].isBlank() || !a[k].equals(a[k].strip()) || a[k].contains("\""))
                    throw new IOException("Check cell, partition and group/sample IDs in "+file+" line "+(cells.size()+2));
                if (!seen.add(a[0])) throw new IOException("Duplicate cell "+a[0]+" in "+file);
                double[] x=new double[order.length];
                for (int k=0;k<x.length;k++) x[k]=FollowupSupport.finite(a[order[k]],"marker "+target.get(k)+" in "+a[0]);
                cells.add(new Cell(a[0],a[1],a[2],x));
            }
            if (cells.isEmpty()) throw new IOException("Supply profiles in "+file);
            return new Data(target,cells);
        }
    }

    private static double[] mean(List<Cell> cells) throws IOException {
        double[] x=new double[cells.get(0).values.length];
        for (Cell cell:cells) for (int i=0;i<x.length;i++) x[i]+=cell.values[i];
        for (int i=0;i<x.length;i++) {
            x[i]/=cells.size();
            if (!Double.isFinite(x[i])) throw new IOException("Mean overflow. Check expression magnitudes");
        }
        return x;
    }

    private static double[] unit(double[] x) {
        double scale=0;
        for (double v:x) scale=Math.max(scale,Math.abs(v));
        if (scale==0) return null;
        double[] z=new double[x.length];
        double mean=0;
        for (int i=0;i<x.length;i++) mean+=((x[i]/scale)-mean)/(i+1);
        double ss=0;
        for (int i=0;i<x.length;i++) {
            z[i]=x[i]/scale-mean;
            ss+=z[i]*z[i];
        }
        if (ss==0) return null;
        double norm=Math.sqrt(ss);
        for (int i=0;i<x.length;i++) z[i]/=norm;
        return z;
    }

    private static double rho(double[] x,double[] y) {
        if (x==null || y==null) return Double.NaN;
        double s=0;
        for (int i=0;i<x.length;i++) s+=x[i]*y[i];
        if (s>0.999999999999 && Arrays.equals(x,y)) return 1.0;
        return Math.min(1.0,Math.max(-1.0,s));
    }

    private static Map<String,List<Cell>> split(Data data,boolean byGroup) {
        Map<String,List<Cell>> groups=new LinkedHashMap<>();
        for (var c:data.cells) groups.computeIfAbsent(byGroup?c.label:c.part,k->new ArrayList<>()).add(c);
        return groups;
    }

    private static Map<String,double[]> centers(Map<String,List<Cell>> groups) throws IOException {
        var out=new LinkedHashMap<String,double[]>();
        for (var entry:groups.entrySet()) out.put(entry.getKey(),unit(mean(entry.getValue())));
        return out;
    }

    private static class Best {
        String id="";
        double score=Double.NEGATIVE_INFINITY;
        int ties;
        boolean undefined;
        void add(String key,double value,boolean lexical) {
            if (Double.isNaN(value)) undefined=true;
            else if (value>score) { id=key; score=value; ties=1; }
            else if (value==score) {
                ties++;
                if (lexical && key.compareTo(id)>0) id=key;
            }
        }
    }

    private static void match(Map<String,String> opts,Path dir,Map<String,Object> m,List<String> w) throws IOException {
        boolean community=switch (FollowupSupport.required(opts,"mode")) {
            case "community" -> true;
            case "centroid" -> false;
            default -> throw new IOException("Set --mode community or centroid");
        };
        double cutoff=FollowupSupport.finite(FollowupSupport.required(opts,"cutoff"),"cutoff");
        if (cutoff < -1 || cutoff > 1) throw new IOException("Set --cutoff between -1 and 1");
        int min=FollowupSupport.integer(opts,"min-cells",10,1,Integer.MAX_VALUE);
        Data ref=load(Path.of(FollowupSupport.required(opts,"reference")),true,null);
        Data query=load(Path.of(FollowupSupport.required(opts,"query")),false,ref.genes);
        var groups=split(ref,!community);
        if (!community && groups.size()<2) throw new IOException("Supply two or more reference groups for centroid classification");
        var centers=centers(groups);
        var cells=new HashMap<String,Cell>();
        var vectors=new HashMap<String,double[]>();
        if (community) for (Cell c:ref.cells) { cells.put(c.name,c); vectors.put(c.name,unit(c.values)); }
        var links=new LinkedHashMap<String,Best>();
        int ties=0,excluded=0,undefined=0,accepted=0;
        if (community) try (var table=output(dir,"partitions.tsv","query_partition","ref_partition","correlation","ties")) {
            for (var part:centers(split(query,false)).entrySet()) {
                var best=new Best();
                for (var e:centers.entrySet()) best.add(e.getKey(),rho(part.getValue(),e.getValue()),false);
                // numpy.argmax selects NaN, which then fails the original >= -1 check.
                if (!best.undefined) {
                    links.put(part.getKey(),best);
                    if (best.ties>1) ties++;
                }
                table.printRecord(part.getKey(),best.undefined?"":best.id,best.undefined?Double.NaN:best.score,best.undefined?0:best.ties);
            }
        }
        Map<Stratum,List<Cell>> strata=new LinkedHashMap<>();
        try (var table=output(dir,"matches.tsv","cell","sample","query_partition","ref_partition","reference","group","correlation","ties","accepted");
             var labels=output(dir,"assigned.tsv","cell","group");
             var scores=community?null:output(dir,"centroid-scores.tsv","cell","group","correlation")) {
            for (var q:query.cells) {
                Best best=new Best();
                String partition="",group="";
                double[] x=unit(q.values);
                if (community) {
                    var link=links.get(q.part);
                    if (link!=null) {
                        partition=link.id;
                        for (var c:groups.get(partition)) best.add(c.name,rho(x,vectors.get(c.name)),false);
                        if (best.ties>0) group=cells.get(best.id).label;
                    }
                } else {
                    for (var e:centers.entrySet()) {
                        double r=rho(x,e.getValue());
                        scores.printRecord(q.name,e.getKey(),r);
                        best.add(e.getKey(),r,true);
                    }
                    if (best.undefined) best=new Best();
                    group=best.id;
                }
                boolean valid=best.ties>0, keep=valid && best.score>=cutoff;
                if (!valid) undefined++;
                else if (!keep) excluded++;
                if (best.ties>1) ties++;
                if (keep) {
                    accepted++;
                    labels.printRecord(q.name,group);
                    strata.computeIfAbsent(new Stratum(q.label,group),k->new ArrayList<>()).add(q);
                }
                table.printRecord(q.name,q.label,q.part,partition,community?best.id:"",group,
                        valid?best.score:Double.NaN,best.ties,keep);
            }
        }
        int small=0;
        var header=new ArrayList<>(List.of("sample","group","cells"));
        header.addAll(query.genes);
        try (var summary=output(dir,"groups.tsv","sample","group","cells","eligible");
             var means=output(dir,"means.tsv",header.toArray(String[]::new))) {
            for (var e:strata.entrySet()) {
                var key=e.getKey();
                int count=e.getValue().size();
                summary.printRecord(key.sample,key.group,count,count>=min);
                if (count<min) { small++; continue; }
                var values=new ArrayList<Object>(List.of(key.sample,key.group,count));
                for (double v:mean(e.getValue())) values.add(v);
                means.printRecord(values.toArray());
            }
        }
        m.put("reference_cells",ref.cells.size()); m.put("query_cells",query.cells.size());
        m.put("accepted",accepted); m.put("below_cutoff",excluded); m.put("unassigned",undefined);
        m.put("ties",ties); m.put("eligible_groups",strata.size()-small);
        m.put("cutoff",cutoff); m.put("min_cells",min); m.put("markers",ref.genes.size());
        if (community && vectors.containsValue(null)) w.add("Constant reference cells cannot win a cell match. Check reference marker variation.");
        if (ties>0) w.add(ties+" tied matches or partition choices. Check tied rows and reference ordering.");
        if (excluded>0) w.add(excluded+" profiles below the supplied cutoff. Review matches.tsv before downstream analysis.");
        if (undefined>0) w.add(undefined+" profiles unassigned. Check constant marker vectors and centroids. Undefined correlations remain NaN.");
        if (small>0) w.add(small+" sample and population combinations below the minimum. Counts are in groups.tsv.");
        if (strata.size()==small) w.add("No groups qualified for means. Review group sizes, markers and matching thresholds.");
        w.add("Means summarize supplied marker values only. Do not treat these as differential tests. Confirm the normalization and the chosen cutoff.");
    }
}
