/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.jlinalg.embedding.Tsne;
import static org.jlinalg.cli.FollowupSupport.*;

/** A gene-by-sample expression table. Only selected rows are retained. */
record TsneGenes(List<String> samples, double[][] observations, List<String[]> features) {
    private record Gene(String id, double mad, double[] values) {}
    private static final Comparator<Gene> BEST = Comparator.comparingDouble(Gene::mad).reversed()
            .thenComparing(Gene::id);

    private static double median(double[] x) {
        Arrays.sort(x);
        int m=x.length/2;
        return (x.length & 1)==1 ? x[m] : .5*x[m-1] + .5*x[m];
    }

    static double mad(double[] values) {
        double[] x=values.clone();
        double center=median(x);
        for (int j=0; j<x.length; j++) x[j]=Math.abs(x[j]-center);
        double mad=median(x);
        if (!Double.isFinite(mad)) throw new IllegalArgumentException("Nonfinite absolute deviation. Check expression scale.");
        return mad;
    }

    private static void id(Set<String> seen, String value, String kind) {
        if (value.isBlank() || !value.equals(value.strip()) || !seen.add(value))
            throw new IllegalArgumentException("Blank, padded or duplicate "+kind);
    }

    private static Set<String> readIds(Path file) throws IOException {
        Set<String> ids=new LinkedHashSet<>();
        try (var in=textReader(file)) {
            if (!"gene_id".equals(in.readLine())) throw new IOException("Gene list needs a gene_id header");
            for (String line; (line=in.readLine())!=null;) {
                if (line.indexOf('\t')>=0) throw new IOException("Use one gene_id per line");
                id(ids,line,"gene identifier in list");
            }
        }
        if (ids.isEmpty()) throw new IOException("The supplied gene list is empty");
        return ids;
    }

    static TsneGenes select(Path input, Map<String,String> o, Tsne.Metric metric,
                            Map<String,Object> info, List<String> warnings) throws IOException {
        boolean ranked=o.containsKey("top-mad");
        if (ranked==o.containsKey("gene-list") || !ranked && o.containsKey("exclude-genes"))
            throw new IllegalArgumentException("Choose --top-mad N [--exclude-genes FILE] or --gene-list FILE");
        String[] annotations=o.containsKey("gene-annotations")
                ? required(o,"gene-annotations").split(",",-1) : new String[0];
        int start=1+annotations.length;
        info.put("annotation_columns",List.of(annotations));
        String key=ranked ? "exclude-genes" : "gene-list";
        Path file=o.containsKey(key) ? Path.of(required(o,key)) : null;
        String fingerprint=file==null ? null : hash(file);
        Set<String> list=file==null ? Set.of() : readIds(file);
        if (file!=null) {
            if (!hash(file).equals(fingerprint)) throw new IOException("Gene list changed during read");
            info.put("gene_list_sha256",fingerprint);
        }
        if (ranked && file==null) warnings.add("No gene exclusions applied. Supply --exclude-genes for a reviewed exclusion list.");
        int count=ranked ? integer(o,"top-mad",0,1,10000) : list.size();
        var heap=new PriorityQueue<Gene>(BEST.reversed());
        var fixed=new HashMap<String,Gene>();
        var seen=new HashSet<String>();
        var samples=new LinkedHashSet<String>();
        int excluded=0;
        double bestOmitted=-1;
        try (var in=textReader(input)) {
            String line=in.readLine();
            if (line==null) throw new IOException("Empty expression matrix");
            String[] header=line.split("\t",-1);
            if (!header[0].equals("gene_id")) throw new IOException("Expected gene_id and one column per sample");
            var names=new HashSet<String>();
            for (String name : header) id(names,name,"column name");
            for (int k=0; k<annotations.length; k++) {
                if (k+1>=header.length || !annotations[k].equals(header[k+1]))
                    throw new IOException("--gene-annotations must match columns immediately after gene_id, in order");
            }
            Tsne.checkSize(header.length-start,count,metric);
            for (int i=start; i<header.length; i++) id(samples,header[i],"sample identifier");
            while ((line=in.readLine())!=null) {
                String[] row=line.split("\t",-1);
                if (row.length!=header.length) throw new IOException("Wrong field count in gene row "+(seen.size()+1));
                id(seen,row[0],"gene identifier in matrix");
                double[] values=new double[samples.size()];
                for (int j=0; j<values.length; j++) values[j]=finite(row[j+start],"expression");
                if (!ranked) {
                    if (list.contains(row[0])) fixed.put(row[0],new Gene(row[0],mad(values),values));
                } else if (list.contains(row[0])) {
                    excluded++;
                } else {
                    heap.add(new Gene(row[0],mad(values),values));
                    if (heap.size()>count) bestOmitted=Math.max(bestOmitted,heap.remove().mad);
                }
            }
        }
        List<Gene> chosen;
        if (ranked) {
            if (heap.size()!=count) throw new IOException("Too few eligible genes for --top-mad");
            if (excluded<list.size()) warnings.add((list.size()-excluded)+" excluded IDs were absent. Check identifier versions.");
            if (bestOmitted==heap.element().mad) warnings.add("MAD tie at the cutoff. Gene ID order resolved the tie.");
            chosen=heap.stream().sorted(BEST).toList();
        } else {
            if (fixed.size()!=count) throw new IOException((count-fixed.size())+" requested genes missing. Check gene ID versions.");
            chosen=list.stream().map(fixed::get).toList();
        }
        info.put("gene_selection",ranked ? "descending raw MAD, then gene ID" : "supplied order");
        info.put("matrix_genes",seen.size());
        info.put("excluded_genes",excluded);
        double[][] x=new double[samples.size()][count];
        List<String[]> features=new ArrayList<>();
        for (int j=0; j<count; j++) {
            Gene g=chosen.get(j);
            features.add(new String[]{Integer.toString(j+1),g.id,Double.toString(g.mad)});
            for (int i=0; i<x.length; i++) x[i][j]=g.values[i];
        }
        return new TsneGenes(List.copyOf(samples),x,features);
    }
}
