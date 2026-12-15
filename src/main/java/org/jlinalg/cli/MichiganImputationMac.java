/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.math.BigDecimal;
import java.math.MathContext;
import java.nio.file.*;
import java.nio.file.attribute.BasicFileAttributes;
import java.util.*;
import java.util.regex.Pattern;

/** P152's UK Biobank array rule on a selected set of samples and a supplied MACH r-squared. */
final class MichiganImputationMac {
    static final Set<String> OPTIONS=Set.of("out","vcf","samples","mac-source","quality-field");
    private static final List<String> FIXED=List.of("#CHROM","POS","ID","REF","ALT","QUAL","FILTER","INFO","FORMAT");
    private static final Pattern BASES=Pattern.compile("[ACGTacgt]+");
    private static final Set<String> OWN_INFO=Set.of("AC","AN","AF","NS","MICH_ALT_SUM","MICH_AN","MICH_MAC");
    private static final BigDecimal R2_LIMIT=new BigDecimal("0.3"), MAC_LIMIT=BigDecimal.valueOf(5);
    private MichiganImputationMac() {}

    static void run(Map<String,String> opt,Path out,Map<String,Object> manifest,List<String> warnings) throws IOException {
        String mode=FollowupSupport.required(opt,"mac-source");
        if (!mode.equals("gt") && !mode.equals("ds")) throw new IOException("--mac-source must be gt or ds");
        String quality=opt.getOrDefault("quality-field","R2");
        if (!quality.matches("[A-Za-z_][A-Za-z0-9_.]*") || OWN_INFO.contains(quality))
            throw new IOException("Choose a distinct scalar INFO field containing the supplied MACH imputation quality");
        Path file=Path.of(FollowupSupport.required(opt,"vcf"));
        if (!Files.isRegularFile(file)) throw new VariantScoreAnalysis.Unavailable("Restore the imputed VCF specified by --vcf");
        var initial=Files.readAttributes(file,BasicFileAttributes.class);
        Set<String> wanted=null;
        if (opt.containsKey("samples")) {
            Path list=Path.of(opt.get("samples"));
            if (!Files.isRegularFile(list)) throw new VariantScoreAnalysis.Unavailable("Restore the sample list");
            wanted=new HashSet<>();
            for (String id:Files.readAllLines(list)) {
                if (id.isBlank() || !wanted.add(id)) throw new IOException("The sample list has a blank or duplicate ID");
            }
            if (wanted.isEmpty()) throw new IOException("The sample list is empty");
            manifest.put("samples_file_sha256",FollowupSupport.hash(list));
        }
        var totals=new LinkedHashMap<String,Long>();
        long records=0,retained=0,unknownPloidy=0;
        try(var r=FollowupSupport.textReader(file);var v=Files.newBufferedWriter(out.resolve("filtered.vcf"));
            var sites=VariantScoreAnalysis.output(out,"sites.tsv","chrom","pos","id","ref","alt","quality","alt_sum",
                    "allele_number","mac","usable_samples","missing_samples","decision")) {
            String line=r.readLine();
            if (line==null || !line.startsWith("##fileformat=VCFv4.")) throw new IOException("Expected a VCFv4 header");
            v.write(line);v.newLine();
            while((line=r.readLine())!=null && line.startsWith("##")) {
                // Retain only declarations applicable to the projected sample columns and record fields.
                if(line.startsWith("##contig=")||line.startsWith("##FORMAT=")||line.startsWith("##FILTER=")
                        ||line.startsWith("##reference=")) {v.write(line);v.newLine();}
            }
            if(line==null) throw new IOException("Missing #CHROM header");
            String[] header=line.split("\t",-1);
            if(header.length<=9 || !Arrays.asList(header).subList(0,9).equals(FIXED))
                throw new IOException("Expected a genotype VCF with the nine fixed columns and named samples");
            List<Integer> selected=new ArrayList<>();
            Set<String> seen=new HashSet<>();
            for(int i=9;i<header.length;i++) {
                if(header[i].isBlank() || !seen.add(header[i])) throw new IOException("Duplicate or blank VCF sample ID");
                if(wanted==null || wanted.contains(header[i])) selected.add(i);
            }
            if(wanted!=null && selected.size()!=wanted.size()) throw new IOException("At least one requested sample is absent from the VCF header");
            infoHeaders(v,quality);writeRow(v,header,selected);
            manifest.put("input_samples",header.length-9);manifest.put("selected_samples",selected.size());
            while((line=r.readLine())!=null) {
                records++;
                String[] t=line.split("\t",-1);
                if(t.length!=header.length) throw new IOException("Inconsistent VCF column count at variant record "+records);
                String locus=t[0]+":"+t[1];
                if(t[0].isBlank() || !t[1].matches("[1-9][0-9]*")) throw new IOException("Invalid VCF coordinate at record "+records);
                boolean supported=BASES.matcher(t[3]).matches() && BASES.matcher(t[4]).matches() && !t[3].equalsIgnoreCase(t[4]);
                BigDecimal score=supported ? quality(t[7],quality,locus) : null;
                Counts counts=new Counts();
                if(supported) {
                    List<String> fmt=Arrays.asList(t[8].split(":",-1));
                    if(fmt.contains("") || new HashSet<>(fmt).size()!=fmt.size()) throw new IOException("Duplicate or empty FORMAT tag at "+locus);
                    int gt=fmt.indexOf("GT"), ds=fmt.indexOf("DS");
                    for(int i:selected) counts.add(t[i],gt,ds,mode,locus);
                }
                unknownPloidy+=counts.unknownPloidy;
                String decision=decision(supported,score,counts);
                totals.merge(decision,1L,Long::sum);
                sites.printRecord(t[0],t[1],t[2],t[3],t[4],format(score),counts.an==0?"NA":format(counts.alt),
                        counts.an,format(counts.mac()),counts.usable,selected.size()-counts.usable,decision);
                if(decision.equals("retained")) {
                    retained++; t[7]=counts.info(quality,score);writeRow(v,t,selected);
                }
            }
        }
        if(records==0) throw new IOException("VCF contains no data records");
        try(var summary=VariantScoreAnalysis.output(out,"summary.tsv","metric","value")) {
            summary.printRecord("records",records);summary.printRecord("retained_records",retained);
            summary.printRecord("excluded_records",records-retained);
            summary.printRecord("dosages_omitted_unknown_ploidy",unknownPloidy);
            for(var t:totals.entrySet()) if(!t.getKey().equals("retained")) summary.printRecord(t.getKey(),t.getValue());
        }
        manifest.put("mac_source",mode);manifest.put("supplied_quality_field",quality);
        manifest.put("vcf_sha256",FollowupSupport.hash(file));manifest.put("retained_sites",retained);
        var after=Files.readAttributes(file,BasicFileAttributes.class);
        if(initial.size()!=after.size() || !initial.lastModifiedTime().equals(after.lastModifiedTime())
                || !Objects.equals(initial.fileKey(),after.fileKey())) throw new IOException("Input VCF changed during processing");
        if(unknownPloidy>0) warnings.add("Omitted "+unknownPloidy+" observed DS values with unspecified GT ploidy. Supply the original genotype encoding.");
        if(retained==0) warnings.add("No variants passed both strict thresholds. Inspect sites.tsv for the measured counts, quality and reasons.");
    }

    private static final class Counts {
        long gtAN,gtAC,gtNS,an,usable,unknownPloidy;
        BigDecimal alt=BigDecimal.ZERO;
        void add(String sample,int gtIndex,int dsIndex,String mode,String locus) throws IOException {
            String[] f=sample.split(":",-1);
            String gt=value(f,gtIndex);
            int ploidy=0,called=0,copies=0;
            if(!gt.equals(".")) {
                String[] alleles=gt.split("[/|]",-1);
                ploidy=alleles.length;
                for(String a:alleles) {
                    if(a.equals(".")) continue;
                    if(!a.equals("0") && !a.equals("1")) throw new IOException("Invalid biallelic GT at "+locus);
                    called++;if(a.equals("1")) copies++;
                }
            }
            gtAN+=called;gtAC+=copies;if(called>0) gtNS++;
            if(mode.equals("gt")) {
                if(called>0) {an+=called;alt=alt.add(BigDecimal.valueOf(copies));usable++;}
                return;
            }
            String ds=value(f,dsIndex);
            if(ds.equals(".")) return;
            BigDecimal dosage=decimal(ds,locus);
            if(dosage.signum()<0 || (ploidy>0 && dosage.compareTo(BigDecimal.valueOf(ploidy))>0))
                throw new IOException("DS outside encoded GT ploidy at "+locus);
            if(ploidy==0) {unknownPloidy++;return;}
            an+=ploidy;alt=alt.add(dosage);usable++;
        }
        BigDecimal mac() {return an==0?null:alt.min(BigDecimal.valueOf(an).subtract(alt));}
        String info(String name,BigDecimal score) {
            String af=gtAN==0?".":format(BigDecimal.valueOf(gtAC).divide(BigDecimal.valueOf(gtAN),MathContext.DECIMAL64));
            return name+"="+format(score)+";AC="+gtAC+";AN="+gtAN+";AF="+af+";NS="+gtNS+
                    ";MICH_ALT_SUM="+format(alt)+";MICH_AN="+an+";MICH_MAC="+format(mac());
        }
    }
    private static String decision(boolean supported,BigDecimal score,Counts c) {
        if(!supported) return "unsupported_alleles";
        List<String> reasons=new ArrayList<>(2);
        if(score==null) reasons.add("missing_quality");
        else if(score.compareTo(R2_LIMIT)<=0) reasons.add("quality_le_0.3");
        if(c.an==0) reasons.add("no_usable_calls");
        else if(c.mac().compareTo(MAC_LIMIT)<=0) reasons.add("mac_le_5");
        return reasons.isEmpty()?"retained":String.join("+",reasons);
    }
    private static String value(String[] sample,int i) {return i<0 || i>=sample.length?".":sample[i];}
    private static String format(BigDecimal x) {return x==null?"NA":x.stripTrailingZeros().toPlainString();}
    private static BigDecimal decimal(String text,String locus) throws IOException {
        try {
            BigDecimal n=new BigDecimal(text);
            if(n.scale() < -1024 || n.scale()>1024) throw new NumberFormatException();
            return n;
        } catch(NumberFormatException e) {throw new IOException("Malformed scalar value at "+locus);}
    }
    private static BigDecimal quality(String info,String key,String locus) throws IOException {
        BigDecimal result=null;boolean found=false;
        for(String entry:info.split(";")) {
            int eq=entry.indexOf('=');
            if(!key.equals(eq<0?entry:entry.substring(0,eq))) continue;
            if(found || eq<0) throw new IOException("Duplicate or nonscalar quality field at "+locus);
            found=true;String raw=entry.substring(eq+1);
            if(raw.equals(".")) continue;
            result=decimal(raw,locus);
            if(result.signum()<0 || result.compareTo(BigDecimal.ONE)>0) throw new IOException("MACH quality outside [0,1] at "+locus);
        }
        return result;
    }
    private static void writeRow(BufferedWriter writer,String[] fields,List<Integer> selected) throws IOException {
        for(int i=0;i<9;i++) {if(i>0) writer.write('\t'); writer.write(fields[i]);}
        for(int i:selected) {writer.write('\t');writer.write(fields[i]);}
        writer.newLine();
    }
    private static void infoHeaders(BufferedWriter v,String quality) throws IOException {
        v.write("##INFO=<ID="+quality+",Number=1,Type=Float,Description=\"Input imputation quality before subsetting\">\n");
        v.write("##INFO=<ID=AC,Number=A,Type=Integer,Description=\"Selected called ALT allele count\">\n");
        v.write("##INFO=<ID=AN,Number=1,Type=Integer,Description=\"Selected called allele number\">\n");
        v.write("##INFO=<ID=AF,Number=A,Type=Float,Description=\"Selected called ALT allele frequency\">\n");
        v.write("##INFO=<ID=NS,Number=1,Type=Integer,Description=\"Selected samples with any called GT allele\">\n");
        v.write("##INFO=<ID=MICH_ALT_SUM,Number=1,Type=Float,Description=\"Selected GT or DS ALT sum used for the MAC filter\">\n");
        v.write("##INFO=<ID=MICH_AN,Number=1,Type=Integer,Description=\"Allele denominator used for the MAC filter\">\n");
        v.write("##INFO=<ID=MICH_MAC,Number=1,Type=Float,Description=\"Minor allele count used for the MAC filter\">\n");
    }
}
