/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.tribble.readers.TabixReader;
import java.io.*;
import java.nio.file.*;
import java.util.*;

/** Read a coordinate-matched forward-strand VCF, including overlapping deletion alleles. */
final class GwasHarmoniserReference implements AutoCloseable {
    record Variant(String chrom, int pos, String id, String ref, String alt, String af) {
        String variantId() { return chrom + "_" + pos + "_" + ref + "_" + alt; }
    }
    record Match(String strand, int code, Variant variant) {}
    private record Record(String chrom, int pos, int end, String id, String ref, String[] alts, String[] af) {}
    private static final class Contig {
        final ArrayList<Record> rows = new ArrayList<>();
        int[] maxEnd;
        void finish() {
            rows.sort(Comparator.comparingInt(Record::pos));
            maxEnd = new int[rows.size()];
            int end = 0;
            for (int i=0; i<rows.size(); i++) maxEnd[i] = end = Math.max(end,rows.get(i).end);
        }
        List<Record> at(int pos) {
            int lo=0, hi=rows.size();
            while (lo<hi) {
                int mid=(lo+hi)>>>1;
                if (maxEnd[mid]<pos) lo=mid+1;
                else hi=mid;
            }
            ArrayList<Record> hits=new ArrayList<>();
            for (int i=lo; i<rows.size() && rows.get(i).pos<=pos; i++)
                if (rows.get(i).end>=pos) hits.add(rows.get(i));
            return hits;
        }
    }

    private final Map<String,Contig> contigs = new HashMap<>();
    private final TabixReader index;
    private final String afTag;

    GwasHarmoniserReference(Path path, String afTag) throws IOException {
        this.afTag=afTag;
        if (Files.isRegularFile(Path.of(path+".tbi"))) {
            index=new TabixReader(path.toString());
            return;
        }
        index=null;
        boolean header=false;
        try (var in=FollowupSupport.textReader(path)) {
            for (String s; (s=in.readLine())!=null;) {
                if (s.startsWith("##")) continue;
                if (s.startsWith("#CHROM\tPOS\tID\tREF\tALT\t")) { header=true; continue; }
                if (s.isBlank()) continue;
                if (!header) throw new IOException("Reference must be a VCF with #CHROM, POS, ID, REF and ALT");
                Record row=parse(s);
                contigs.computeIfAbsent(row.chrom,k->new Contig()).rows.add(row);
            }
        }
        if (!header) throw new IOException("Reference VCF header is missing");
        contigs.values().forEach(Contig::finish);
    }

    private Record parse(String s) throws IOException {
        String[] f=s.split("\\t",9);
        if (f.length<8) throw new IOException("Malformed reference VCF row");
        int pos=Integer.parseInt(f[1]);
        if (pos<1) throw new IOException("VCF positions must be one-based");
        int end=Math.addExact(pos,Math.max(0,f[3].length()-1));
        String[] af={};
        for (String entry:f[7].split(";")) {
            if (entry.startsWith("END=") && !entry.equals("END=.")) end=Math.max(end,Integer.parseInt(entry.substring(4)));
            if (entry.startsWith(afTag+"=")) af=entry.substring(afTag.length()+1).split(",",-1);
        }
        return new Record(f[0],pos,end,f[2],f[3].toUpperCase(Locale.ROOT),f[4].toUpperCase(Locale.ROOT).split(",",-1),af);
    }

    private List<Record> query(String chrom,int pos) throws IOException {
        if (index==null) {
            Contig c=contigs.get(chrom);
            return c==null ? List.of() : c.at(pos);
        }
        if (!index.getChromosomes().contains(chrom)) return List.of();
        var it=index.query(chrom,pos-1,pos);
        var list=new ArrayList<Record>();
        if (it!=null) for (String s; (s=it.next())!=null;) list.add(parse(s));
        return list;
    }

    static String reverseComplement(String allele) {
        StringBuilder rc=new StringBuilder(allele.length());
        for (int i=allele.length()-1;i>=0;i--) {
            rc.append(switch (allele.charAt(i)) { case 'A' -> 'T'; case 'C' -> 'G'; case 'G' -> 'C'; case 'T' -> 'A'; default -> 'N'; });
        }
        return rc.toString();
    }
    private static boolean pair(String a,String b,String ref,String alt) {
        return (a.equals(ref) && b.equals(alt)) || (a.equals(alt) && b.equals(ref));
    }
    Match match(String chromosome,String location,String id,String effect,String other) throws IOException {
        int pos;
        try { pos=Integer.parseInt(location); } catch (NumberFormatException e) { return new Match("invalid",14,null); }
        if (pos<=0 || chromosome.isBlank() || effect.equals(other) || !dna(effect) || !dna(other))
            return new Match("invalid",14,null);
        String reverseA=reverseComplement(effect), reverseB=reverseComplement(other);
        List<List<Variant>> records=new ArrayList<>();
        for (Record row:query(chromosome,pos)) {
            ArrayList<Variant> compatible=new ArrayList<>();
            for (int i=0;i<row.alts.length;i++) {
                String alt=row.alts[i];
                if (!pair(effect,other,row.ref,alt) && !pair(reverseA,reverseB,row.ref,alt)) continue;
                String af=row.af.length==row.alts.length ? row.af[i] : row.af.length>0 ? row.af[0] : "#NA";
                compatible.add(new Variant(row.chrom,row.pos,row.id,row.ref,alt,af));
            }
            if (!compatible.isEmpty()) records.add(compatible);
        }
        if (records.size()>1) records.removeIf(alts->!alts.get(0).id.equals(id));
        if (records.isEmpty()) return new Match("unmatched",15,null);
        if (records.size()!=1 || records.get(0).size()!=1) return new Match("unmatched",16,null);
        Variant v=records.get(0).get(0);
        String strand=effect.equals(reverseB) ? "palindromic" : pair(reverseA,reverseB,v.ref,v.alt) ? "reverse" : "forward";
        return new Match(strand,0,v);
    }
    private static boolean dna(String s) {
        if (s.isEmpty()) return false;
        for (int i=0;i<s.length();i++) if ("ACGT".indexOf(s.charAt(i))<0) return false;
        return true;
    }
    @Override public void close() { if (index!=null) index.close(); }
}
