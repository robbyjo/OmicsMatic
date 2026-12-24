/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.Path;
import java.util.*;
import org.apache.commons.csv.CSVRecord;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.*;

/** SIRI matrices and spatial filters for one tissue, keyed to the genotyped donor roster. */
final class RetentionTissue {
    record Event(double[] response,RetentionLeads lead) {}
    private final Map<String,NavigableMap<Long,List<Event>>> events=new HashMap<>();
    private final Map<String,NavigableMap<Integer,Integer>> masks=new HashMap<>();
    final List<Event> passing=new ArrayList<>();
    final Set<String> contigs=new HashSet<>();
    final List<String> names=new ArrayList<>();
    final double[][] cov;
    private final boolean body;
    private int rows;

    RetentionTissue(Pin matrix,Path out,Map<String,String> opts,Map<String,Object> manifest,List<String> warnings) throws IOException {
        String measure=FollowupSupport.required(opts,"measure");
        if (!Set.of("junction","body").contains(measure)) throw new IOException("Use --measure junction or body");
        body=measure.equals("body");
        var samples=input(opts,"samples");
        try (var roster=open(samples.path(),"column","sample")) {
            var seen=new HashSet<String>();
            for (var row:roster) {
                var id=field(row,"sample");
                if (!id.equals(id.strip()) || !seen.add(id) || positive(field(row,"column"),"column")!=names.size()+1)
                    throw new IOException("Use unique samples in contiguous SIRI column order starting at 1");
                names.add(id);
            }
        }
        samples.check();
        manifest.put("samples_sha256",samples.sha256());
        manifest.put("samples",names.size());manifest.put("measure",measure);
        if (names.size()<70) throw new Unavailable("P193 requires at least 70 genotyped donors in one tissue");
        cov=opts.containsKey("covariates") ? covariates(input(opts,"covariates"),manifest) : null;
        if (!opts.containsKey("indels")) throw new Unavailable("Supply the tissue's annotated indel exclusions in --indels BED");
        var bed=input(opts,"indels");
        indexBed(bed.path());
        bed.check();
        manifest.put("indels_sha256",bed.sha256());
        var identifiers=new HashSet<String>();
        String inc=body?"Inclusion_counts_with_intron_body":"Inclusion_counts";
        String pi=body?"PI_JunctionIntron":"PI_Junction";
        String length=body?"Intron_body_length":"Inclusion_length";
        try (var table=open(matrix.path(),"Intron_id","Chr","Start","End","Attributes",inc,"Skipping_counts",pi,length,"Skipping_length");
             var filtered=output(out,"filter.tsv","intron","mean_inc","mean_skip","q10","q90","finite_pi","depth_20","pass","reason")) {
            for (var row:table) {
                String id=field(row,"Intron_id");
                if (!identifiers.add(id)) throw new IOException("Duplicate SIRI identifier "+id);
                rows++;
                screen(row,inc,pi,length,filtered);
            }
        }
        if (rows==0) throw new IOException("Empty SIRI table");
        if (masks.isEmpty()) warnings.add("The supplied BED contains no intervals. Verify that the indel annotation is complete.");
        else if (Collections.disjoint(masks.keySet(),contigs)) throw new IOException("No shared contigs between BED and SIRI. Check assembly and names");
        else if (!masks.keySet().containsAll(contigs)) warnings.add("Some SIRI contigs have no entries in the BED. Check chromosome names and mask coverage.");
        manifest.put("introns",rows);manifest.put("eligible_introns",passing.size());
        if (passing.isEmpty()) warnings.add("No intron passed the tissue filters. Check filter.tsv before interpreting the empty scan.");
    }

    private double[][] covariates(Pin file,Map<String,Object> manifest) throws IOException {
        var rows=new HashMap<String,double[]>();
        try (var table=open(file.path(),"sample")) {
            var cols=new ArrayList<>(table.getHeaderNames());
            cols.remove("sample");
            if (cols.isEmpty() || cols.size()>=names.size()-2) throw new IOException("Check covariate count and residual degrees of freedom");
            manifest.put("covariate_columns",cols);
            for (var row:table) {
                double[] v=new double[cols.size()];
                for (int i=0;i<v.length;i++) {
                    String val=field(row,cols.get(i));
                    v[i]=val.equals("NA") ? Double.NaN : number(val,cols.get(i));
                }
                if (rows.put(field(row,"sample"),v)!=null) throw new IOException("Duplicate covariate sample");
            }
        }
        file.check();
        if (rows.size()!=names.size() || !rows.keySet().containsAll(names))
            throw new IOException("Match the covariate sample IDs to this tissue exactly");
        manifest.put("covariates_sha256",file.sha256());
        return names.stream().map(rows::get).toArray(double[][]::new);
    }

    private void indexBed(Path path) throws IOException {
        try (var in=FollowupSupport.textReader(path)) {
            for (String line;(line=in.readLine())!=null;) {
                if (line.startsWith("#") || line.isBlank()) continue;
                String[] f=line.split("\t",4);
                if (f.length<3 || f[0].isBlank()) throw new IOException("Expected tab-separated BED chrom, start, end");
                int start=Integer.parseInt(f[1]),end=Integer.parseInt(f[2]);
                if (start<0 || start>=end) throw new IOException("Check zero-based half-open BED coordinates");
                masks.computeIfAbsent(f[0],k->new TreeMap<>()).merge(start,end,Math::max);
            }
        }
        // Prefix maxima retain longer containing intervals when a shorter interval ends first.
        for (var index:masks.values()) {
            int maximum=0;
            for (var entry:index.entrySet()) {
                maximum=Math.max(maximum,entry.getValue());
                entry.setValue(maximum);
            }
        }
    }

    private boolean overlaps(String chrom,int start,int end) {
        var map=masks.get(chrom);
        var last=map==null?null:map.lowerEntry(end);
        return last!=null && last.getValue()>=start;
    }

    static double quantile(double[] sorted,int n,double q) {
        if (n==0) return Double.NaN;
        double x=(n-1)*q;
        int left=(int)x;
        double a=x-left;
        if (a==0 || sorted[left]==sorted[left+1]) return sorted[left];
        return (1-a)*sorted[left]+a*sorted[left+1];
    }

    private String[] vector(CSVRecord row,String field) throws IOException {
        var values=field(row,field).split(",",-1);
        if (values.length!=names.size()) throw new IOException("Wrong sample count in "+field+" at record "+row.getRecordNumber());
        return values;
    }

    private void screen(CSVRecord row,String inc,String pi,String length,TableWriter report) throws IOException {
        String id=field(row,"Intron_id"),chrom=field(row,"Chr"),type=field(row,"Attributes");
        int from=positive(field(row,"Start"),"Start"),to=positive(field(row,"End"),"End");
        if (from>to || !Set.of("U","E","I","EI").contains(type))
            throw new IOException("Unexpected SIRI annotation or interval at "+id);
        contigs.add(chrom);
        String[] a=vector(row,inc),b=vector(row,"Skipping_counts"),v=vector(row,pi);
        long ilen=Long.parseLong(field(row,length)),slen=Long.parseLong(field(row,"Skipping_length"));
        if (ilen<1 || slen<1) throw new IOException("Nonpositive SIRI denominator at "+id);
        int n=names.size(),finite=0,usable=0;
        double[] values=new double[n],y=new double[n];
        Arrays.fill(y,Double.NaN);
        long sumA=0,sumB=0;
        for (int i=0;i<n;i++) {
            long included=Long.parseLong(a[i]),skipped=Long.parseLong(b[i]);
            if (included<0 || skipped<0) throw new IOException("Negative SIRI support at "+id);
            long depth=Math.addExact(included,skipped);
            sumA=Math.addExact(sumA,included);
            sumB=Math.addExact(sumB,skipped);
            if (depth==0 && v[i].equals("NA")) continue;
            double fraction=number(v[i],pi);
            double num=(double)included/ilen;
            double expected=num/(num+(double)skipped/slen);
            if (depth==0 || fraction<0 || fraction>1 || Math.abs(expected-fraction)>1e-9)
                throw new IOException("PI and counts disagree at "+id+" column "+(i+1)+". Supply unrounded SIRI fractions");
            values[finite++]=fraction;
            if (depth>=20) {
                y[i]=fraction;
                usable++;
            }
        }
        Arrays.sort(values,0,finite);
        double low=quantile(values,finite,.1),high=quantile(values,finite,.9);
        var reasons=new StringJoiner(",");
        if (!type.equals("U")) reasons.add("not_U");
        if (overlaps(chrom,from,to)) reasons.add("indel");
        if (sumA<2L*n) reasons.add("inclusion");
        if (sumB<2L*n) reasons.add("skipping");
        if (Math.addExact(sumA,sumB)<10L*n) reasons.add("total");
        if (!(high-low>=.10)) reasons.add("spread");
        boolean pass=reasons.length()==0;
        report.printRecord(id,(double)sumA/n,(double)sumB/n,finite==0?"NA":low,finite==0?"NA":high,
                finite,usable,pass?1:0,pass?"ok":reasons.toString());
        if (!pass) return;
        var e=new Event(y,new RetentionLeads(id,from,to));
        events.computeIfAbsent(chrom,k->new TreeMap<>()).computeIfAbsent(e.lead.center2,k->new ArrayList<>()).add(e);
        passing.add(e);
    }

    Collection<List<Event>> near(String chr,int pos) {
        var map=events.get(chr);
        long delta=2L*RetentionLeads.FLANK;
        return map==null?List.of():map.subMap(2L*pos-delta,true,2L*pos+delta,true).values();
    }
}
