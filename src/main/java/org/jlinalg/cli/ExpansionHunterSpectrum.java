/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.ExpansionHunterCli.*;

final class ExpansionHunterSpectrum {
    private static final List<String> MOTIFS=List.of("ggt","gac","agt","cgc");
    private record Group(String original,long count,double reported) {}
    private ExpansionHunterSpectrum() {}
    static void run(Map<String,String> opt,Path work,Map<String,Object> manifest,List<String> warnings) throws IOException {
        Path file=input(opt,"input",manifest);
        List<Group> rows=new ArrayList<>();
        Map<Integer,Long> histogram=new TreeMap<>();
        long total=0;
        long[] carriers=new long[4],copies=new long[4];
        List<String> names;
        try(var in=FollowupSupport.textReader(file)) {
            names=header(in.readLine(),"variation","count","reported_percent","length","ggt","gac","agt","cgc");
            if(names.contains("computed_percent") || names.contains("computed_minus_reported")) throw new IOException("Input already has a computed output field");
            for(String line;(line=in.readLine())!=null;) {
                String[] f=line.split("\t",-1);
                if(f.length!=names.size() || f[names.indexOf("variation")].isBlank()) throw new IOException("Invalid class row "+(rows.size()+1));
                long n=count(f[names.indexOf("count")],"count");
                int length=Math.toIntExact(count(f[names.indexOf("length")],"length"));
                String shown=f[names.indexOf("reported_percent")];
                double percent=(shown.equals(".") || shown.isBlank())?Double.NaN:Double.parseDouble(shown);
                if(!(shown.equals(".") || shown.isBlank()) && !(percent>=0 && percent<=100)) throw new IOException("Reported percentage must be in [0,100]");
                total=Math.addExact(total,n);
                histogram.merge(length,n,Math::addExact);
                for(int m=0;m<MOTIFS.size();m++) {
                    long k=count(f[names.indexOf(MOTIFS.get(m))],MOTIFS.get(m));
                    if(k>0) carriers[m]=Math.addExact(carriers[m],n);
                    copies[m]=Math.addExact(copies[m],Math.multiplyExact(k,n));
                }
                rows.add(new Group(line,n,percent));
            }
        }
        long denominator=opt.containsKey("denominator")?count(opt.get("denominator"),"denominator"):total;
        if(denominator<total) throw new IOException("Declared denominator is smaller than the sum of class counts");
        if(denominator>total) warnings.add("WARNING. Class counts account for "+total+" of "+denominator+" alleles. The difference of "+(denominator-total)+" remains unassigned. Inspect the published table and its denominator.");
        try(var classes=Files.newBufferedWriter(work.resolve("classes.tsv"));
            var lengths=Files.newBufferedWriter(work.resolve("lengths.tsv"));
            var motifs=Files.newBufferedWriter(work.resolve("motifs.tsv"))) {
            classes.write(String.join("\t",names)+"\tcomputed_percent\tcomputed_minus_reported\n");
            for(Group row:rows) {
                Double pct=denominator==0?null:100.0*row.count/denominator;
                classes.write(row.original+"\t");
                write(classes,pct,(pct==null || Double.isNaN(row.reported))?null:pct-row.reported);
            }
            write(lengths,"length","alleles","percent");
            for(var e:histogram.entrySet()) write(lengths,e.getKey(),e.getValue(),denominator==0?null:100.0*e.getValue()/denominator);
            write(motifs,"motif","alleles_with_motif","motif_copies","allele_percent");
            for(int m=0;m<MOTIFS.size();m++)
                write(motifs,MOTIFS.get(m).toUpperCase(Locale.ROOT),carriers[m],copies[m],denominator==0?null:100.0*carriers[m]/denominator);
        }
        var observed=histogram.entrySet().stream().filter(e->e.getValue()>0).map(Map.Entry::getKey).toList();
        try(var out=Files.newBufferedWriter(work.resolve("summary.tsv"))) {
            write(out,"classes","alleles","min_length","max_length","denominator","unaccounted_alleles");
            write(out,rows.size(),total,observed.isEmpty()?null:observed.get(0),observed.isEmpty()?null:observed.get(observed.size()-1),denominator,denominator-total);
        }
        if(denominator==0) warnings.add("WARNING. No alleles in the supplied classes. Percentages are undefined.");
        manifest.put("classes",rows.size());manifest.put("allele_denominator",denominator);
    }
}
