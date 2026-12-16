/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.variant.variantcontext.Genotype;
import htsjdk.variant.vcf.VCFFileReader;
import java.io.*;
import java.nio.file.*;
import java.util.*;

/** Unrelated diploid regional panels for the Broad 4.2 pair statistic. */
final class HaploviewNativeInput {
    record Marker(String id,String chrom,int pos,String ref,String alt,byte[] calls) {}
    final List<Marker> markers=new ArrayList<>();
    final List<String> samples=new ArrayList<>();
    int partialCalls, nonBiallelic;
    private HaploviewNativeInput() {}

    static HaploviewNativeInput read(Map<String,String> o,String chrom,boolean phased) throws IOException {
        Set<String> keepSamples=roster(o,"samples"), keepMarkers=roster(o,"markers");
        var result=new HaploviewNativeInput();
        if(o.containsKey("vcf")){
            if(o.containsKey("ped") || o.containsKey("map"))throw new IOException("Choose VCF or PED and MAP input");
            result.vcf(file(o,"vcf"),chrom,keepSamples,keepMarkers,phased);
        } else {
            if(phased) throw new IOException("PED allele order does not encode phase; provide a phased VCF");
            result.ped(file(o,"ped"),file(o,"map"),chrom,keepSamples,keepMarkers);
        }
        if(keepSamples!=null && !new HashSet<>(result.samples).containsAll(keepSamples))
            throw new IOException("A requested sample is absent. Match VCF sample IDs or PED individual IDs exactly");
        var names=new HashSet<String>();
        for(var m:result.markers) if(!names.add(m.id())) throw new IOException("Duplicate marker ID "+m.id()+"; provide unique marker names");
        if(keepMarkers!=null && !names.containsAll(keepMarkers))
            throw new IOException("A requested marker is absent or is not a biallelic SNP on "+chrom);
        if(result.samples.isEmpty() || result.markers.isEmpty()) throw new IOException("No selected samples or biallelic SNPs on "+chrom);
        result.markers.sort(Comparator.comparingInt(Marker::pos));
        return result;
    }

    static Path file(Map<String,String> o,String key)throws IOException {
        Path f=Path.of(FollowupSupport.required(o,key));
        if(!Files.isRegularFile(f))throw new NoSuchFileException(f.toString());
        return f;
    }
    private static Set<String> roster(Map<String,String> o,String key)throws IOException {
        if(!o.containsKey(key))return null;
        var ids=new LinkedHashSet<String>();
        try(var r=FollowupSupport.textReader(file(o,key))){
            for(String text;(text=r.readLine())!=null;){
                String id=text.strip(); if(id.isEmpty() || !ids.add(id))throw new IOException("Blank or repeated ID in --"+key);
            }
        }
        if(ids.isEmpty())throw new IOException("Empty --"+key);
        return ids;
    }

    private void vcf(Path file,String chrom,Set<String> keepSamples,Set<String> keepMarkers,boolean phased)throws IOException {
        try(var vcf=new VCFFileReader(file,false);var it=vcf.iterator()){
            for(String id:vcf.getFileHeader().getGenotypeSamples())
                if(keepSamples==null || keepSamples.contains(id))samples.add(id);
            String[] phaseBlocks=new String[samples.size()];
            while(it.hasNext()){
                var v=it.next();if(!v.getContig().equals(chrom))continue;
                String id=v.hasID()?v.getID():chrom+":"+v.getStart()+":"+v.getReference().getDisplayString()+":"+String.join(",",v.getAlternateAlleles().stream().map(a->a.getDisplayString()).toList());
                if(keepMarkers!=null && !keepMarkers.contains(id))continue;
                if(!v.isBiallelic() || !v.isSNP() || !base(v.getReference().getDisplayString()) || !base(v.getAlternateAllele(0).getDisplayString())){
                    nonBiallelic++;continue;
                }
                byte[] row=new byte[samples.size()];
                for(int i=0;i<row.length;i++){
                    Genotype g=v.getGenotype(samples.get(i));row[i]=-1;
                    if(g==null || !g.isAvailable())throw new IOException("GT hard calls are required at "+id+"; dosage-only input cannot establish diploid alleles");
                    if(g.isNoCall())continue;
                    if(g.getPloidy()!=2)throw new IOException("Expected diploid calls at "+id+" for "+samples.get(i));
                    if(g.isMixed()){partialCalls++;continue;}
                    if(phased && g.isHet()){
                        if(!g.isPhased())throw new IOException("Unphased heterozygote at "+id+" in "+samples.get(i));
                        Object ps=g.getAnyAttribute("PS");String block=ps==null?".":ps.toString();
                        if(phaseBlocks[i]!=null && !phaseBlocks[i].equals(block))
                            throw new IOException("Phase-set change in "+samples.get(i)+" at "+id+"; restrict to one phase block or use unphased EM");
                        phaseBlocks[i]=block;
                    }
                    row[i]=(byte)(2*v.getAlleleIndex(g.getAllele(0))+v.getAlleleIndex(g.getAllele(1)));
                }
                markers.add(new Marker(id,chrom,v.getStart(),v.getReference().getDisplayString(),v.getAlternateAllele(0).getDisplayString(),row));
            }
        }
    }

    private void ped(Path ped,Path map,String chrom,Set<String> keepSamples,Set<String> keepMarkers)throws IOException {
        var mapRows=new ArrayList<String[]>();var chosen=new ArrayList<Integer>();
        try(var in=FollowupSupport.textReader(map)){
            for(String line;(line=in.readLine())!=null;){
                var s=line.strip().split("\\s+");if(s.length!=4)throw new IOException("Expected four PLINK MAP fields");
                if(s[0].equals(chrom) && (keepMarkers==null || keepMarkers.contains(s[1]))) chosen.add(mapRows.size());
                mapRows.add(s);
            }
        }
        var people=new ArrayList<byte[]>();var ids=new HashSet<String>();
        try(var in=FollowupSupport.textReader(ped)){
            for(String line;(line=in.readLine())!=null;){
                var s=line.strip().split("\\s+");
                if(s.length!=6+2*mapRows.size())throw new IOException("PED requires six metadata fields and two alleles per MAP row");
                if(keepSamples!=null && !keepSamples.contains(s[1]))continue;
                if(!ids.add(s[1]))throw new IOException("PED individual ID must be unique among selected samples: "+s[1]);
                if(!s[2].equals("0") || !s[3].equals("0"))throw new IOException("Selected PED records contain a parental relationship. Use haploview call-original with the intact pedigree for family phasing or supply unrelated founders");
                samples.add(s[1]);byte[] calls=new byte[2*chosen.size()];
                for(int j=0;j<chosen.size();j++){
                    int offset=6+2*chosen.get(j);
                    calls[2*j]=letter(s[offset]);calls[2*j+1]=letter(s[offset+1]);
                }
                people.add(calls);
            }
        }
        for(int j=0;j<chosen.size();j++){
            String[] mapRow=mapRows.get(chosen.get(j));byte[] observed=new byte[2];int alleles=0;
            byte[] calls=new byte[people.size()];Arrays.fill(calls,(byte)-1);
            for(int i=0;i<people.size();i++){
                byte a=people.get(i)[2*j],b=people.get(i)[2*j+1];
                if(a==0 || b==0){if(a!=b)partialCalls++;continue;}
                for(byte value:new byte[]{a,b}){
                    if(value!=observed[0] && value!=observed[1]){
                        if(alleles==2)throw new IOException("More than two observed alleles at "+mapRow[1]);
                        observed[alleles++]=value;
                    }
                }
                calls[i]=(byte)((a==observed[0]?0:2)+(b==observed[0]?0:1));
            }
            int pos=Integer.parseInt(mapRow[3]);if(pos<1)throw new IOException("MAP position must be positive at "+mapRow[1]);
            markers.add(new Marker(mapRow[1],chrom,pos,observed[0]==0?".":Character.toString(observed[0]),
                    observed[1]==0?".":Character.toString(observed[1]),calls));
        }
    }
    private static boolean base(String s){return s.length()==1 && "ACGT".contains(s);}
    private static byte letter(String s)throws IOException {
        return switch(s.toUpperCase(Locale.ROOT)){
            case "0","."->0;case "1","A"->65;case "2","C"->67;case "3","G"->71;case "4","T"->84;
            default->throw new IOException("Unknown PED allele "+s+"; supply A/C/G/T, 1/2/3/4 or missing 0");
        };
    }
}
