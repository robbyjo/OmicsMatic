/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;

/** Check upstream positional inputs and independently establish each ancestry's expected variant set. */
final class PrsCsxInputs {
    static final List<String> POPULATIONS=List.of("AFR","AMR","EAS","EUR","SAS");
    record Study(String pop,int n,Path file) {}
    static final class Variant {
        final int chr, targetPosition;
        final String ea,oa;
        int referencePosition,available,expected;
        Variant(int chr,int position,String ea,String oa) { this.chr=chr;targetPosition=position;this.ea=ea;this.oa=oa; }
        boolean matches(String a,String b) {
            if (!isBase(a)||!isBase(b)) return false;
            return pair(a,b)||pair(b,a)||pair(complement(a),complement(b))||pair(complement(b),complement(a));
        }
        boolean pair(String a,String b) { return ea.equals(a)&&oa.equals(b); }
    }
    final List<Study> studies=new ArrayList<>();
    final Map<String,Variant> variants=new HashMap<>();
    final Set<Integer> chromosomes;
    final String panel;
    final Map<Path,String> hashes=new LinkedHashMap<>();
    final Map<String,Integer> expectedCounts=new LinkedHashMap<>();
    long positionDifferences;

    PrsCsxInputs(Path manifest,Path bim,Path ref,Set<Integer> chromosomes) throws IOException {
        this.chromosomes=chromosomes;
        List<String> panels=List.of("1kg","ukbb").stream().filter(p->Files.isRegularFile(ref.resolve("snpinfo_mult_"+p+"_hm3"))).toList();
        check(panels.size()==1,"Reference directory must contain exactly one of the 1kg and ukbb SNP information files");
        panel=panels.get(0);
        try(var in=Files.newBufferedReader(record(manifest))) {
            check("pop\tn_gwas\tsumstats".equals(in.readLine()),"Manifest header must be pop<TAB>n_gwas<TAB>sumstats");
            Set<String> pops=new HashSet<>();
            for(String line;(line=in.readLine())!=null;) {
                String[] f=line.split("\t",-1);
                check(f.length==3 && POPULATIONS.contains(f[0]) && pops.add(f[0]),"Invalid or duplicate manifest population: "+line);
                int n=Integer.parseInt(f[1]);
                check(n>0&&!f[2].isBlank(),"Each population needs a positive GWAS sample size and a summary file");
                Path file=manifest.resolveSibling(f[2]).toAbsolutePath().normalize();
                check(!file.toString().contains(","),"Upstream cannot represent a comma in a summary file path");
                studies.add(new Study(f[0],n,file));
            }
        }
        check(studies.size()>=2,"Supply at least two discovery populations");
        try(var in=Files.newBufferedReader(record(bim))) {
            for(String line;(line=in.readLine())!=null;) {
                String[] f=fields(line);
                check(f.length>=6,"BIM requires six PLINK fields");
                int chr;
                try { chr=Integer.parseInt(f[0]); } catch(NumberFormatException e) { continue; }
                if(!chromosomes.contains(chr))continue;
                check(!variants.containsKey(f[1]),"Ambiguous repeated target variant: "+f[1]);
                int pos=Integer.parseInt(f[3]);
                check(pos>0,"Invalid target position for "+f[1]);
                variants.put(f[1],new Variant(chr,pos,f[4],f[5]));
            }
        }
        check(!variants.isEmpty(),"No target BIM variants on the requested chromosomes");
        Path info=ref.resolve("snpinfo_mult_"+panel+"_hm3");
        try(var in=Files.newBufferedReader(record(info))) {
            String[] hdr=fields(Objects.toString(in.readLine(),""));
            check(hdr.length==15 && hdr[0].equals("CHR") && hdr[1].equals("SNP") && hdr[2].equals("BP") &&
                hdr[3].equals("A1") && hdr[4].equals("A2"),"Unexpected reference SNP header");
            for(int i=0;i<5;i++)check(hdr[5+i].equals("FRQ_"+POPULATIONS.get(i))&&hdr[10+i].equals("FLP_"+POPULATIONS.get(i)),"Reference ancestry column order differs");
            for(String line;(line=in.readLine())!=null;) {
                String[] f=fields(line);
                check(f.length==15,"Invalid reference SNP row");
                Variant v=variants.get(f[1]);
                if(v==null || v.chr!=Integer.parseInt(f[0]))continue;
                check(v.referencePosition==0,"Duplicate reference SNP "+f[1]);
                v.referencePosition=Integer.parseInt(f[2]);
                if(!v.matches(f[3],f[4]))continue;
                if(v.referencePosition!=v.targetPosition)positionDifferences++;
                for(int i=0;i<studies.size();i++) {
                    int pop=POPULATIONS.indexOf(studies.get(i).pop());
                    double frequency=Double.parseDouble(f[5+pop]);
                    check(Double.isFinite(frequency)&&frequency>=0&&frequency<=1,"Invalid reference frequency for "+f[1]);
                    if(frequency>0)v.available|=1<<i;
                }
            }
        }
        for(int i=0;i<studies.size();i++) {
            Study study=studies.get(i); int mask=1<<i;
            for(int chr:chromosomes) {
                Path file=ref.resolve("ldblk_"+panel+"_"+study.pop.toLowerCase(Locale.ROOT)).resolve("ldblk_"+panel+"_chr"+chr+".hdf5");
                record(file);
                expectedCounts.put(study.pop+"/"+chr,0);
            }
            try(var in=Files.newBufferedReader(record(study.file))) {
                String[] h=fields(Objects.toString(in.readLine(),""));
                check(h.length==5&&h[0].equals("SNP")&&h[1].equals("A1")&&h[2].equals("A2")&&
                    Set.of("BETA","OR").contains(h[3])&&Set.of("P","SE").contains(h[4]),"Expected SNP A1 A2 BETA|OR P|SE in "+study.file);
                for(String line;(line=in.readLine())!=null;) {
                    String[] f=fields(line);
                    check(f.length==5,"Unexpected summary column count in "+study.file);
                    Variant v=variants.get(f[0]);
                    if(v==null || (v.available&mask)==0 || !v.matches(f[1],f[2]))continue;
                    check((v.expected&mask)==0,"Repeated eligible SNP "+f[0]+" in "+study.file);
                    double effect=Double.parseDouble(f[3]),uncertainty=Double.parseDouble(f[4]);
                    check(Double.isFinite(effect)&&(!h[3].equals("OR")||effect>0)&&Double.isFinite(uncertainty)&&
                        (h[4].equals("SE")?uncertainty>0:uncertainty>=0&&uncertainty<=1),"Invalid GWAS effect or uncertainty for "+f[0]);
                    v.expected|=mask;
                    expectedCounts.merge(study.pop+"/"+v.chr,1,Integer::sum);
                }
            }
        }
        for(var entry:expectedCounts.entrySet())check(entry.getValue()>0,"No ancestry-matched, allele-compatible SNPs for "+entry.getKey());
    }

    private Path record(Path file) throws IOException {
        check(Files.isRegularFile(file)&&Files.isReadable(file),"Missing or unreadable input "+file);
        if(!hashes.containsKey(file))hashes.put(file,FollowupSupport.hash(file));
        return file;
    }

    void recheck() throws IOException {
        for(var e:hashes.entrySet())check(e.getValue().equals(FollowupSupport.hash(e.getKey())),"Input changed during fit: "+e.getKey());
    }

    private static boolean isBase(String s){return s.length()==1&&"ACGT".contains(s);}
    private static String complement(String s){return switch(s){case "A"->"T";case "T"->"A";case "G"->"C";default->"G";};}
    private static final java.util.regex.Pattern SPACE=java.util.regex.Pattern.compile("\\s+");
    static String[] fields(String line){return SPACE.split(line.trim());}
    static void check(boolean ok,String msg)throws IOException{if(!ok)throw new IOException(msg);}
}
