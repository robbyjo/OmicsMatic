/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPInputStream;

/** Single-locus diploid trio comparison following Locityper's trio_conc.py (v0.18.0). */
final class LocityperTrio {
    private LocityperTrio() {}

    static BufferedReader reader(Path file) throws IOException {
        var raw = Files.newInputStream(file);
        try {
            var stream = file.toString().endsWith(".gz") ? new GZIPInputStream(raw) : raw;
            return new BufferedReader(new InputStreamReader(stream, StandardCharsets.UTF_8));
        } catch (IOException e) { raw.close(); throw e; }
    }

    private record Distance(long edits, long bases) {
        Distance plus(Distance d) {
            return new Distance(Math.addExact(edits,d.edits), Math.addExact(bases,d.bases));
        }
        double divergence() { return (double) edits / bases; }
        String fields() {
            double div = divergence();
            String qv = edits == 0 ? "inf" : String.format(Locale.ROOT,"%.9f",-10 * Math.log10(div));
            return String.format(Locale.ROOT,"%d\t%d\t%.9f\t%s",edits,bases,div,qv);
        }
    }
    private record Pair(String a, String b) {
        static Pair of(String a, String b) { return a.compareTo(b) <= 0 ? new Pair(a,b) : new Pair(b,a); }
    }
    private static Map<Pair,Distance> distances(Path file) throws IOException {
        var result = new HashMap<Pair,Distance>();
        try (var in = reader(file)) {
            for (String line; (line=in.readLine())!=null;) {
                if (line.startsWith("#") || line.isBlank()) continue;
                String[] f=line.split("\t",-1);
                if (f.length<12) throw new IOException("Truncated PAF record in "+file);
                int matchesColumn=f[9].equals("+") ? 10 : 9; // Legacy Locityper PAF has an extra strand field.
                long aligned=Long.parseLong(f[matchesColumn+1]), matches=Long.parseLong(f[matchesColumn]);
                if (aligned<=0 || matches<0 || matches>aligned) throw new IOException("Invalid aligned length or match count for "+f[0]+" and "+f[5]);
                store(result,Pair.of(f[0],f[5]),new Distance(aligned-matches,aligned));
                store(result,Pair.of(f[0],f[0]),new Distance(0,Long.parseLong(f[1])));
                store(result,Pair.of(f[5],f[5]),new Distance(0,Long.parseLong(f[6])));
            }
        }
        if (result.isEmpty()) throw new IOException("Supply a nonempty panel PAF");
        return result;
    }
    private static void store(Map<Pair,Distance> map, Pair pair, Distance value) throws IOException {
        Distance prior=map.putIfAbsent(pair,value);
        if (value.bases<=0 || prior!=null && !prior.equals(value)) throw new IOException("Inconsistent PAF distance or length for "+pair);
    }

    @FunctionalInterface private interface Row { void accept(String[] fields) throws IOException; }
    private static void rows(Path path, List<String> columns, Row operation) throws IOException {
        try (var in=reader(path)) {
            int[] indices=null;
            for (String line; (line=in.readLine())!=null;) {
                if (line.startsWith("#") || line.isBlank()) continue;
                String[] fields=line.split("\t",-1);
                if (indices==null) {
                    List<String> header=Arrays.asList(fields);
                    indices=new int[columns.size()];
                    for (int i=0;i<indices.length;i++) {
                        indices[i]=header.indexOf(columns.get(i));
                        if (indices[i]<0 || header.lastIndexOf(columns.get(i))!=indices[i]) throw new IOException("Missing or repeated column "+columns.get(i)+" in "+path);
                    }
                } else {
                    String[] selected=new String[indices.length];
                    for (int i=0;i<indices.length;i++) {
                        if (indices[i]>=fields.length || fields[indices[i]].isEmpty()) throw new IOException("Missing "+columns.get(i)+" in "+path);
                        selected[i]=fields[indices[i]];
                    }
                    operation.accept(selected);
                }
            }
            if (indices==null) throw new IOException("Missing TSV header in "+path);
        }
    }
    private static Distance require(Map<Pair,Distance> panel,String a,String b) throws IOException {
        Distance found=panel.get(Pair.of(a,b));
        if (found==null) throw new IOException("Missing PAF distance between "+a+" and "+b+". Supply the complete panel alignment for this locus.");
        return found;
    }
    private record Assignment(String childM,String mother,String childF,String father,Distance maternal,Distance paternal,Distance total) {}
    private static Assignment best(String[] child,String[] mother,String[] father,Map<Pair,Distance> panel) throws IOException {
        Assignment best=null;
        for (int i=0;i<8;i++) {
            String a=child[i&1], b=mother[(i>>1)&1], c=child[1-(i&1)], d=father[i>>2];
            Distance m=require(panel,a,b), f=require(panel,c,d), combined=m.plus(f);
            if (best==null || combined.divergence()<best.total.divergence()) best=new Assignment(a,b,c,d,m,f,combined);
        }
        return best;
    }
    private static String match(String a,String b) { return a+(a.equals(b) ? "=" : "~")+b; }

    static void run(Path calls,Path pedigree,Path paf,String locus,Path dest,Path warnings,Map<String,Object> manifest) throws IOException {
        var panel=distances(paf);
        Map<String,String[]> predictions=new HashMap<>();
        rows(calls,List.of("sample","locus","genotype"),f->{
            if (!locus.equals(f[1])) return;
            String[] alleles=f[2].split(",",-1);
            if (!f[2].equals("*") && (alleles.length!=2 || Arrays.stream(alleles).anyMatch(a->a.isBlank() || a.equals("*"))))
                throw new IOException("Invalid diploid genotype for "+f[0]);
            if (predictions.putIfAbsent(f[0],alleles)!=null) throw new IOException("Duplicate genotype for "+f[0]+" at "+locus);
        });
        if (predictions.isEmpty()) throw new IOException("No genotype rows for "+locus+". Check the spelling and calls table.");
        int[] assessed={0}, skipped={0};
        Set<String> children=new HashSet<>();
        try (var writer=Files.newBufferedWriter(dest)) {
            writer.write("locus\tindiv\tmother\tfather\tquery_type\tedit\tsize\tdiv\tqv\texpl\n");
            rows(pedigree,List.of("Individual ID","Maternal ID","Paternal ID"),f->{
                if (f[1].equals("0") || f[2].equals("0")) return;
                if (!children.add(f[0])) throw new IOException("Duplicate pedigree trio for "+f[0]);
                String[] child=predictions.get(f[0]), mother=predictions.get(f[1]), father=predictions.get(f[2]);
                if(child==null || mother==null || father==null || child.length!=2 || mother.length!=2 || father.length!=2) { skipped[0]++; return; }
                Assignment a=best(child,mother,father,panel);
                String prefix=locus+"\t"+String.join("\t",f)+"\t";
                writer.write(prefix+"hap\t"+a.maternal.fields()+"\t"+match(a.childM,a.mother)+"\n");
                writer.write(prefix+"hap\t"+a.paternal.fields()+"\t"+match(a.childF,a.father)+"\n");
                writer.write(prefix+"gt\t"+a.total.fields()+"\t*\n");
                assessed[0]++;
            });
        }
        manifest.put("trios_compared",assessed[0]); manifest.put("trios_missing_calls",skipped[0]);
        if (assessed[0]==0 || skipped[0]>0) Files.writeString(warnings,"# Trio coverage\n\nCompared "+assessed[0]+" trios at "+locus+". Skipped "+skipped[0]+" trios with an absent or uncalled family member. Check the sample IDs and coverage of the calls table.\n");
    }
}
