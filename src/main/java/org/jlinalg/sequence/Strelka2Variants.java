/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.sequence;

import htsjdk.samtools.SAMSequenceDictionary;
import htsjdk.samtools.reference.IndexedFastaSequenceFile;
import htsjdk.variant.variantcontext.*;
import htsjdk.variant.vcf.*;
import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.security.*;
import java.util.*;

/** Complete original Strelka2 somatic VCF contracts and explicitly labelled
 * tier1 count fractions. No random-forest, likelihood, VAF or filtering refit.
 * Every record and original NORMAL/TUMOR namespace is retained unchanged.
 */
public final class Strelka2Variants {
    private Strelka2Variants() { }
    public enum Kind { SNV, INDEL }
    public record ForcedSite(String contig,int position) {
        public ForcedSite {if(contig==null||contig.isEmpty()||position<1)throw new IllegalArgumentException("Literal positive one-based forced site required");}
    }
    public record Summary(Kind kind,long records,long passedRecords,long filteredRecords,
            long finiteNumericValues,long tierPairs,long tier1Fractions,long zeroTier1Denominators,
            long referenceOnlyForcedRecords,long missingAlternateFractions,
            List<String> samples,Map<String,Long> filterCounts,String canonicalRecordsSha256) {
        public Summary {samples=List.copyOf(samples);filterCounts=Map.copyOf(filterCounts);}
    }
    /** Source-recommended count formula, not a directly reported fitted AF.
     * SNVs use REF/ALT+'U'; indels use TAR/TIR; only tier1 (first pair entry).
     * The denominator is ref+alt, not DP. A missing ALT or zero denominator is
     * unavailable; an original forced reference-only row never gets AF=0.
     */
    public static OptionalDouble tier1Fraction(VariantContext variant,String sample,Kind kind) {
        var genotype=variant.getGenotype(sample);if(genotype==null)throw new IllegalArgumentException("Missing literal original sample column");
        if(variant.getNAlleles()==1) {
            for(String field:kind==Kind.SNV?List.of("AU","CU","GU","TU"):List.of("TAR","TIR","TOR"))pair(genotype,field);
            return OptionalDouble.empty();
        }
        if(variant.getNAlleles()!=2)throw new IllegalArgumentException("Original qualified somatic count formula requires a biallelic or reference-only forced record");
        String ref=kind==Kind.SNV?variant.getReference().getBaseString()+"U":"TAR";
        String alt=kind==Kind.SNV?variant.getAlternateAllele(0).getBaseString()+"U":"TIR";
        return SomaticPaperCriteria.alleleDepthFraction(pair(genotype,ref)[0],pair(genotype,alt)[0]);
    }
    private static List<?> values(Object value) {
        if(value instanceof List<?> list)return list;
        if(value!=null&&value.getClass().isArray()) {var list=new ArrayList<Object>();for(int i=0;i<java.lang.reflect.Array.getLength(value);i++)list.add(java.lang.reflect.Array.get(value,i));return list;}
        return Arrays.asList(String.valueOf(value).split(",",-1));
    }
    private static long integer(Object value) {
        String text=String.valueOf(value);if(!text.matches("[0-9]+"))throw new IllegalArgumentException("Missing/nonintegral/negative original count; no repair");
        return Long.parseLong(text);
    }
    private static long[] pair(Genotype genotype,String field) {
        if(!genotype.hasExtendedAttribute(field))throw new IllegalArgumentException("Original somatic FORMAT count pair missing: "+field);
        var v=values(genotype.getExtendedAttribute(field));if(v.size()!=2)throw new IllegalArgumentException("Original somatic count field must retain both tiers: "+field);
        return new long[]{integer(v.get(0)),integer(v.get(1))};
    }
    private static MessageDigest digest(){try{return MessageDigest.getInstance("SHA-256");}catch(NoSuchAlgorithmException impossible){throw new AssertionError(impossible);}}
    private static long finite(Object value) {
        long count=0;for(Object item:values(value)) {
            if(String.valueOf(item).equals("."))continue;
            double number=Double.parseDouble(String.valueOf(item));if(!Double.isFinite(number))throw new IllegalArgumentException("Nonfinite original INFO/FORMAT annotation; no repair");count++;
        }
        return count;
    }
    public static Summary inspect(Path vcf,Path fasta,SAMSequenceDictionary reference,Kind kind,
            boolean empiricalScoringEnabled,long maximumRecords,long maximumFileBytes,Runnable cancellation)throws IOException {
        return inspect(vcf,fasta,reference,kind,empiricalScoringEnabled,Set.of(),maximumRecords,maximumFileBytes,cancellation);
    }
    public static Summary inspect(Path vcf,Path fasta,SAMSequenceDictionary reference,Kind kind,
            boolean empiricalScoringEnabled,Set<ForcedSite> declaredForcedSites,long maximumRecords,long maximumFileBytes,Runnable cancellation)throws IOException {
        Objects.requireNonNull(declaredForcedSites);
        if(maximumRecords<0||maximumFileBytes<1||reference==null||reference.isEmpty())throw new IllegalArgumentException("Complete reference and explicit whole-file capacities required");
        if(Files.size(vcf)>maximumFileBytes)throw new IOException("Complete original somatic VCF exceeds file capacity; no prefix admitted");
        long records=0,passed=0,numeric=0,pairs=0,fractions=0,zero=0,referenceOnlyRecords=0,missingAlternates=0;var filters=new TreeMap<String,Long>();var hash=digest();int previousContig=-1,previousPosition=-1;
        try(var reader=new VCFFileReader(vcf,false);var bases=new IndexedFastaSequenceFile(fasta)) {
            var header=reader.getFileHeader();
            if(!header.getGenotypeSamples().equals(List.of("NORMAL","TUMOR")))throw new IOException("Original Strelka2 NORMAL/TUMOR sample namespace/order differs; no relabelling allowed");
            var dictionary=header.getSequenceDictionary();if(dictionary==null||dictionary.size()!=reference.size())throw new IOException("Complete somatic VCF/reference contig population differs");
            for(int i=0;i<reference.size();i++) {
                var a=dictionary.getSequence(i);var b=reference.getSequence(i);
                if(!a.getSequenceName().equals(b.getSequenceName())||a.getSequenceLength()!=b.getSequenceLength())throw new IOException("Literal somatic VCF/reference contig names, lengths or order differ");
            }
            var encoder=new VCFEncoder(header,false,false);
            try(var iterator=reader.iterator()){while(iterator.hasNext()) {
                cancellation.run();if(records==maximumRecords)throw new IOException("Complete original somatic VCF exceeds record capacity; no prefix admitted");
                var variant=iterator.next();int contig=reference.getSequenceIndex(variant.getContig());
                if(variant.hasLog10PError()&&!Double.isFinite(variant.getLog10PError()))throw new IOException("Nonfinite original somatic QUAL");
                if(contig<0||variant.getStart()<1||variant.getEnd()>reference.getSequence(contig).getSequenceLength())throw new IOException("Original somatic variant outside literal complete reference");
                if(contig<previousContig||contig==previousContig&&variant.getStart()<previousPosition)throw new IOException("Original somatic VCF is not coordinate ordered");previousContig=contig;previousPosition=variant.getStart();
                boolean referenceOnly=variant.getNAlleles()==1;
                if(referenceOnly) {
                    if(!declaredForcedSites.contains(new ForcedSite(variant.getContig(),variant.getStart())))throw new IOException("Original reference-only record lacks an explicitly declared forced site; no row discarded or ALT invented");
                    referenceOnlyRecords++;
                }else {
                    if(variant.getNAlleles()!=2||variant.getAlternateAllele(0).isSymbolic()||variant.getAlternateAllele(0).isNoCall()||variant.getAlternateAllele(0).equals(Allele.SPAN_DEL))throw new IOException("Unqualified original somatic allele/count model; no allele removed or split");
                    boolean snv=variant.getReference().length()==1&&variant.getAlternateAllele(0).length()==1;
                    if((kind==Kind.SNV)!=snv||kind==Kind.INDEL&&variant.getReference().length()==variant.getAlternateAllele(0).length())throw new IOException("Original record does not match declared SNV/indel output class");
                }
                int end=Math.addExact(variant.getStart(),variant.getReference().length()-1);
                if(end>variant.getEnd()||!new String(bases.getSubsequenceAt(variant.getContig(),variant.getStart(),end).getBases(),StandardCharsets.US_ASCII).equalsIgnoreCase(variant.getReference().getBaseString()))throw new IOException("Original somatic REF allele differs from literal complete FASTA");
                if(!variant.hasAttribute("SOMATIC")||!variant.hasAttribute(kind==Kind.SNV?"QSS_NT":"QSI_NT"))throw new IOException("Missing critical original somatic status/score");
                integer(variant.getAttribute(kind==Kind.SNV?"QSS_NT":"QSI_NT"));
                if(empiricalScoringEnabled&&!variant.hasAttribute("SomaticEVS"))throw new IOException("Original enabled empirical scoring lacks its critical SomaticEVS field");
                if(variant.hasAttribute("SomaticEVS")) {
                    var evs=variant.getAttributeAsDoubleList("SomaticEVS",Double.NaN);
                    if(evs.size()!=1||!Double.isFinite(evs.get(0))||evs.get(0)<0)throw new IOException("Invalid/nonfinite original empirical somatic score");
                }
                for(var entry:variant.getAttributes().entrySet()) {
                    var info=header.getInfoHeaderLine(entry.getKey());if(info==null)throw new IOException("Undeclared original somatic INFO field");
                    if(info.getType()==VCFHeaderLineType.Float)numeric=Math.addExact(numeric,finite(entry.getValue()));
                    if(info.getType()==VCFHeaderLineType.Integer)for(Object value:values(entry.getValue()))if(!String.valueOf(value).equals("."))integer(value);
                }
                for(String sample:header.getGenotypeSamples()) {
                    var g=variant.getGenotype(sample);if(g==null||!g.hasDP()||g.getDP()<0)throw new IOException("Original somatic sample lacks a valid DP");
                    for(var entry:g.getExtendedAttributes().entrySet()) {
                        var format=header.getFormatHeaderLine(entry.getKey());if(format==null)throw new IOException("Undeclared original somatic FORMAT field");
                        if(format.getType()==VCFHeaderLineType.Float)numeric=Math.addExact(numeric,finite(entry.getValue()));
                        if(format.getType()==VCFHeaderLineType.Integer)for(Object value:values(entry.getValue()))if(!String.valueOf(value).equals("."))integer(value);
                    }
                    for(String field:kind==Kind.SNV?List.of("AU","CU","GU","TU"):List.of("TAR","TIR","TOR")){pair(g,field);pairs++;}
                    if(referenceOnly){tier1Fraction(variant,sample,kind);missingAlternates++;}
                    else if(tier1Fraction(variant,sample,kind).isPresent())fractions++;else zero++;
                }
                if(!variant.filtersWereApplied())throw new IOException("Original somatic FILTER was not applied");
                if(!variant.isFiltered()){passed++;filters.merge("PASS",1L,Math::addExact);}else for(String filter:variant.getFilters())filters.merge(filter,1L,Math::addExact);
                hash.update((encoder.encode(variant)+"\n").getBytes(StandardCharsets.UTF_8));records++;
            }}
            return new Summary(kind,records,passed,records-passed,numeric,pairs,fractions,zero,referenceOnlyRecords,missingAlternates,header.getGenotypeSamples(),filters,HexFormat.of().formatHex(hash.digest()));
        }catch(RuntimeException bad){throw new IOException("Complete original Strelka2 somatic record/reference/count/finite contract refused; preserve all raw bytes",bad);}
    }
}
