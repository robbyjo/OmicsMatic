/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;
import static org.jlinalg.cli.FollowupSupport.textReader;

/** Index only requested diploid records. Never choose among duplicate IDs. */
final class LdScreenPanel {
    record Locus(String chrom,int pos,String ref,String alt) {}
    record Site(Locus locus,byte[] calls,int[] phase) {
        boolean samePhase(Site other) {
            if (phase==null && other.phase==null) return true;
            for (int i=0;i<calls.length;i++) {
                if ((calls[i]!=1 && calls[i]!=2) || (other.calls[i]!=1 && other.calls[i]!=2)) continue;
                int a=phase==null?-1:phase[i],b=other.phase==null?-1:other.phase[i];
                if (a!=b) return false;
            }
            return true;
        }
    }
    record Marker(String status,Site site) {}
    private final Map<String,Marker> index=new HashMap<>();
    int individuals;
    Marker marker(String id) { return index.getOrDefault(id,new Marker("missing",null)); }
    Site site(String id) { return marker(id).site(); }

    LdScreenPanel(Path input,Set<String> wanted,Set<String> keep,boolean phased) throws IOException {
        int[] columns=null;
        int width=0;
        Set<Locus> loci=new HashSet<>(), repeated=new HashSet<>();
        try (var in=textReader(input)) {
            for (String line;(line=in.readLine())!=null;) {
                if (line.startsWith("##") && columns==null) continue;
                if (line.startsWith("#CHROM\t")) {
                    if (columns!=null) throw new IOException("Duplicate VCF header");
                    if (!line.startsWith("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t"))
                        throw new IOException("Expected the nine fixed VCF fields followed by samples");
                    String[] header=line.split("\t",-1);
                    columns=VcftoolsCli.sampleColumns(header,keep);
                    individuals=columns.length;
                    width=header.length;
                    continue;
                }
                if (columns==null || line.startsWith("#")) throw new IOException("Check the #CHROM header");
                int first=line.indexOf('\t'),second=line.indexOf('\t',first+1),third=line.indexOf('\t',second+1);
                if (first<=0 || second<=first+1 || third<=second+1) throw new IOException("Malformed VCF record");
                String[] ids=line.substring(second+1,third).split(";",-1);
                boolean match=false;
                for (String id:ids) if (wanted.contains(id)) {match=true;break;}
                if (!match) continue;
                String[] fields=line.split("\t",-1);
                if (fields.length!=width) throw new IOException("Wrong VCF width at "+fields[2]);
                int pos=Integer.parseInt(fields[1]);
                if (pos<1 || fields[0].isBlank() || fields[0].equals(".")) throw new IOException("Invalid VCF locus");
                Marker record;
                if (fields[4].contains(",")) record=new Marker("multiallelic",null);
                else if (!fields[3].matches("[ACGTacgt]+") || !fields[4].matches("[ACGTacgt]+")
                        || fields[3].equalsIgnoreCase(fields[4])) record=new Marker("unsupported_alleles",null);
                else {
                    Locus locus=new Locus(fields[0],pos,fields[3].toUpperCase(Locale.ROOT),fields[4].toUpperCase(Locale.ROOT));
                    if (!loci.add(locus)) repeated.add(locus);
                    record=new Marker("ok",parse(locus,columns,fields,phased));
                }
                for (String id:ids) if (wanted.contains(id)) {
                    if (index.putIfAbsent(id,record)!=null) index.put(id,new Marker("ambiguous",null));
                }
            }
        }
        if (columns==null) throw new IOException("Missing #CHROM header");
        if (!repeated.isEmpty()) index.replaceAll((id,m)->m.site!=null && repeated.contains(m.site.locus)
                ?new Marker("ambiguous",null):m);
    }

    private static Site parse(Locus locus,int[] columns,String[] fields,boolean phased) throws IOException {
        String id=fields[2];
        var format=Arrays.asList(fields[8].split(":",-1));
        int gt=format.indexOf("GT"),ps=format.indexOf("PS");
        if (gt<0 || new HashSet<>(format).size()!=format.size()) throw new IOException("Check GT and FORMAT at "+id);
        byte[] calls=new byte[columns.length];
        int[] phase=phased && ps>=0?new int[calls.length]:null;
        if (phase!=null) Arrays.fill(phase,-1);
        for (int i=0;i<calls.length;i++) {
            String cell=fields[columns[i]];
            String[] parts=format.size()==1?null:cell.split(":",-1);
            String value=parts==null?cell:gt<parts.length?parts[gt]:"";
            if (value.equals(".") || value.equals("./.") || value.equals(".|.")) {calls[i]=-1;continue;}
            calls[i]=VcftoolsCli.parseGt(value,phased?org.jlinalg.genetics.DiploidPairLd.Estimator.HAPLOTYPE
                    :org.jlinalg.genetics.DiploidPairLd.Estimator.GENOTYPE,id);
            if (phase!=null && ps<parts.length && !parts[ps].equals(".")) {
                phase[i]=Integer.parseInt(parts[ps]);
                if (phase[i]<0) throw new IOException("Expected a nonnegative phase set at "+id);
            }
        }
        return new Site(locus,calls,phase);
    }
}
