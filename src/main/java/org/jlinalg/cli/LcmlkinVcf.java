/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.HashSet;
import java.util.List;

/** Checks the biallelic diploid form accepted by the 2015 lcMLkin VCF reader. */
final class LcmlkinVcf {
    record Panel(List<String> samples,long rows,long polymorphic) { }
    private LcmlkinVcf() { }

    static Panel inspect(Path vcf,String scale) throws IOException {
        List<String> samples=null;long rows=0,polymorphic=0;
        try(var r=Files.newBufferedReader(vcf)) {
            for(String line;(line=r.readLine())!=null;) {
                if(line.startsWith("##"))continue;
                String[] v=line.split("\t",-1);
                if(line.startsWith("#CHROM\t")) {
                    if(samples!=null || v.length<10 || !v[8].equals("FORMAT"))throw new IOException("Invalid or duplicated VCF sample header");
                    samples=List.copyOf(Arrays.asList(v).subList(9,v.length));
                    if(samples.contains("") || new HashSet<>(samples).size()!=samples.size())throw new IOException("Choose unique nonempty VCF sample names");
                    continue;
                }
                if(samples==null || v.length!=samples.size()+9)throw new IOException("Missing #CHROM header or malformed VCF row "+(rows+1));
                coordinates(v[0],v[1],v[3],v[4],rows+1);rows++;
                List<String> format=Arrays.asList(v[8].split(":",-1));int gt=format.indexOf("GT");
                String field=scale.equals("phred")?"PL":"GL";int gl=format.indexOf(field);
                if(gt<0 || gl<0)throw new IOException("Every SNP requires GT and "+field+" for --likelihood-scale "+scale+". Check row "+rows);
                boolean ref=false,alt=false;
                for(int j=9;j<v.length;j++) {
                    String[] sample=v[j].split(":",-1);
                    if(gt>=sample.length || gl>=sample.length)throw new IOException("Missing sample GT or "+field+" at row "+rows);
                    String call=sample[gt];
                    if(call.equals("./.") || call.equals(".|."))continue;
                    if(call.length()!=3 || "/|".indexOf(call.charAt(1))<0 ||
                            "01".indexOf(call.charAt(0))<0 || "01".indexOf(call.charAt(2))<0)
                        throw new IOException("Use diploid biallelic GT or ./. for a complete missing genotype at row "+rows);
                    ref|=call.indexOf('0')>=0;alt|=call.indexOf('1')>=0;
                    String[] ls=sample[gl].split(",",-1);
                    if(ls.length!=3)throw new IOException("Expected exactly three "+field+" likelihoods per called genotype at row "+rows);
                    for(String s:ls) {
                        if(s.equals("."))continue;
                        double n;
                        try{n=Double.parseDouble(s);}catch(NumberFormatException ex){throw new IOException("Non-numeric likelihood at row "+rows,ex);}
                        if(!Double.isFinite(n) || (!scale.equals("log") && n<0))
                            throw new IOException("Invalid "+scale+" likelihood at row "+rows+". Check raw versus log10 GL or phred PL encoding");
                    }
                }
                if(!ref && !alt)throw new IOException("No called diploid GT at row "+rows+". Remove all-missing sites before running lcMLkin");
                if(ref && alt)polymorphic++;
            }
        }
        if(samples==null)throw new IOException("Missing the tab-delimited #CHROM header with sample IDs");
        if(rows==0)throw new VariantScoreAnalysis.Unavailable("No SNP rows. Check the input, selected sites and aligned read coverage");
        return new Panel(samples,rows,polymorphic);
    }
    static long targets(Path sites) throws IOException {
        long n=0;
        try(var r=Files.newBufferedReader(sites)) {
            for(String s;(s=r.readLine())!=null;) {
                String[] v=s.split("\t",-1);
                if(v.length!=4)throw new IOException("Expected four tab-separated site columns, without a header, at line "+(n+1));
                coordinates(v[0],v[1],v[2],v[3],++n);
            }
        }
        if(n==0)throw new VariantScoreAnalysis.Unavailable("No SNP targets. Supply CHR POS REF ALT in tab-separated columns");
        return n;
    }
    private static void coordinates(String chrom,String pos,String ref,String alt,long row) throws IOException {
        try {
            if(chrom.isEmpty() || Long.parseLong(pos)<1 || ref.length()!=1 || alt.length()!=1 ||
                    "ACGT".indexOf(ref.charAt(0))<0 || "ACGT".indexOf(alt.charAt(0))<0 || ref.equals(alt))
                throw new IllegalArgumentException();
        } catch(IllegalArgumentException ex){throw new IOException("Require a one-based biallelic A/C/G/T SNP at row "+row,ex);}
    }
}
