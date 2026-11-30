/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.sequence;

import htsjdk.samtools.reference.IndexedFastaSequenceFile;
import htsjdk.variant.variantcontext.VariantContext;
import htsjdk.variant.variantcontext.VariantContextBuilder;
import htsjdk.variant.vcf.*;
import java.io.IOException;
import java.lang.reflect.Array;
import java.nio.file.Path;
import java.util.*;

/** Complete streaming Mutect2/FilterMutectCalls output contracts.
 * Verifies integrity and selected source-output semantics, not an independent
 * assembly, likelihood, genotype, contamination or somatic-filter model refit.
 */
public final class Mutect2Variants {
    private Mutect2Variants() { }

    public record Summary(long records,long alternateAlleles,long passedRecords,long filteredRecords,
            long genotypeAlleleFractions,long missingGenotypeAlleleFractions,long finiteNumericValues,
            long depthFractionDifferences,List<String> samples,Map<String,Long> filterCounts) {
        public Summary {samples=List.copyOf(samples);filterCounts=Map.copyOf(filterCounts);}
    }
    public record Limits(long records,int alternateAllelesPerRecord,long fileBytes) {
        public Limits {if(records<1||alternateAllelesPerRecord<1||fileBytes<1)throw new IllegalArgumentException("Require positive complete Mutect2 file/record/allele capacities");}
    }

    /** All records are streamed in original order. Filtered output must retain every
     * original variant, sample, genotype and preexisting annotation. Extra source
     * filter annotations and FILTER labels are allowed and remain in the raw VCF.
     * AF and AD/(ref AD + all alt AD) are intentionally not assumed equivalent.
     */
    public static Summary inspect(Path referenceFasta,Path unfilteredVcf,Path filteredVcf,
            Set<String> expectedSamples,Limits limits,Runnable cancellation)throws IOException {
        Objects.requireNonNull(expectedSamples);Objects.requireNonNull(limits);Objects.requireNonNull(cancellation);
        if(expectedSamples.isEmpty()||expectedSamples.stream().anyMatch(x->x==null||x.isBlank()))throw new IllegalArgumentException("Declare complete literal expected sample identities");
        Path reference=physical(referenceFasta,limits.fileBytes()),unfiltered=physical(unfilteredVcf,limits.fileBytes()),filtered=physical(filteredVcf,limits.fileBytes());
        FastaIndexes.validate(reference,Path.of(reference+".fai"));
        var geometry=FastaIndexes.build(reference);var lengths=new LinkedHashMap<String,Long>();
        for(var entry:geometry)lengths.put(entry.getContig(),entry.getSize());
        try(var fasta=new IndexedFastaSequenceFile(reference);var before=new VCFFileReader(unfiltered,false);var after=new VCFFileReader(filtered,false)) {
            VCFHeader originalHeader=before.getFileHeader(),finalHeader=after.getFileHeader();
            if(!new HashSet<>(originalHeader.getGenotypeSamples()).equals(expectedSamples)||!originalHeader.getGenotypeSamples().equals(finalHeader.getGenotypeSamples()))throw new IOException("Complete Mutect2 sample identities/order differ");
            header(originalHeader,lengths);header(finalHeader,lengths);var encoder=new VCFEncoder(originalHeader,true,false);
            long records=0,alts=0,passed=0,refused=0,afs=0,missing=0,numeric=0,depthDifferences=0;int previousContig=-1,previousStart=-1;
            var filters=new TreeMap<String,Long>();var contigs=new ArrayList<>(lengths.keySet());
            try(var a=before.iterator();var b=after.iterator()) {
                while(a.hasNext()) {
                    cancellation.run();if(records==limits.records())throw new IOException("Complete Mutect2 record capacity exceeded; no prefix admitted");
                    if(!b.hasNext())throw new IOException("FilterMutectCalls omitted original records");
                    VariantContext v=a.next(),w=b.next();int ci=contigs.indexOf(v.getContig());
                    if(ci<0||ci<previousContig||ci==previousContig&&v.getStart()<previousStart)throw new IOException("Mutect2 record order/reference contig differs");
                    previousContig=ci;previousStart=v.getStart();
                    if(v.getAlternateAlleles().isEmpty()||v.getAlternateAlleles().size()>limits.alternateAllelesPerRecord())throw new IOException("Complete Mutect2 alternate-allele population invalid or exceeds capacity");
                    for(var allele:v.getAlternateAlleles())if(allele.isSymbolic()&&!allele.getDisplayString().equals("*"))throw new IOException("Ordinary Mutect2 variants required; symbolic/gVCF allele is not qualified");
                    if(v.getStart()<1||v.getEnd()>lengths.get(v.getContig()))throw new IOException("Mutect2 reference interval outside complete literal FASTA");
                    String bases=new String(fasta.getSubsequenceAt(v.getContig(),v.getStart(),v.getEnd()).getBases(),java.nio.charset.StandardCharsets.US_ASCII);
                    if(!bases.equalsIgnoreCase(v.getReference().getBaseString()))throw new IOException("Mutect2 REF allele differs from complete supplied FASTA");
                    var retainedAttributes=new HashMap<String,Object>();
                    for(String key:v.getAttributes().keySet()) {
                        if(!w.hasAttribute(key))throw new IOException("FilterMutectCalls omitted original annotation: "+key);
                        retainedAttributes.put(key,w.getAttribute(key));
                    }
                    String original=encoder.encode(new VariantContextBuilder(v).passFilters().make());
                    String retained=encoder.encode(new VariantContextBuilder(w).passFilters().attributes(retainedAttributes).make());
                    if(!original.equals(retained))throw new IOException("FilterMutectCalls changed original variants/genotypes/annotations or record order");
                    numeric=Math.addExact(numeric,numeric(v,originalHeader));numeric=Math.addExact(numeric,numeric(w,finalHeader));
                    List<String> tlod=values(v.getAttribute("TLOD",null));
                    if(tlod.size()!=v.getAlternateAlleles().size()||tlod.stream().anyMatch(x->x.equals(".")))throw new IOException("Complete finite per-alternate Mutect2 TLOD required");
                    for(String t:tlod)finite(t,"TLOD");
                    for(var genotype:v.getGenotypes()) {
                        if(!genotype.hasAD()||genotype.getAD().length!=v.getNAlleles()||!genotype.hasDP()||genotype.getDP()<0)throw new IOException("Mutect2 genotype requires complete nonnegative AD and DP");
                        long depth=0;for(int count:genotype.getAD()){if(count<0)throw new IOException("Negative Mutect2 AD");depth=Math.addExact(depth,count);}
                        List<String> fractions=values(genotype.getExtendedAttribute("AF",null));
                        if(fractions.isEmpty()||fractions.size()==1&&fractions.get(0).equals(".")){missing=Math.addExact(missing,v.getAlternateAlleles().size());continue;}
                        if(fractions.size()!=v.getAlternateAlleles().size())throw new IOException("Mutect2 AF vector does not cover all alternate alleles");
                        for(int i=0;i<fractions.size();i++) {
                            if(fractions.get(i).equals(".")){missing++;continue;}
                            double af=finite(fractions.get(i),"AF");if(af<0||af>1)throw new IOException("Mutect2 fitted AF outside [0,1]");afs++;
                            if(depth>0&&af!=(double)genotype.getAD()[i+1]/depth)depthDifferences++;
                        }
                    }
                    if(!w.filtersWereApplied())throw new IOException("FilterMutectCalls left FILTER unassessed");
                    if(w.isFiltered()){refused++;for(String filter:w.getFilters())filters.merge(filter,1L,Math::addExact);}else{passed++;filters.merge("PASS",1L,Math::addExact);}
                    records++;alts=Math.addExact(alts,v.getAlternateAlleles().size());
                }
                if(b.hasNext())throw new IOException("FilterMutectCalls added records");
            }
            return new Summary(records,alts,passed,refused,afs,missing,numeric,depthDifferences,originalHeader.getGenotypeSamples(),filters);
        }catch(RuntimeException e){throw new IOException("MUTECT2 NATIVE FAIL2: invalid/incomplete output or capacity; retain original outputs, diagnose before NEW analysis",e);}
    }

    private static Path physical(Path supplied,long maximum)throws IOException {
        Path p=supplied.toAbsolutePath().normalize();
        if(!java.nio.file.Files.isRegularFile(p,java.nio.file.LinkOption.NOFOLLOW_LINKS)||!p.toRealPath().equals(p)||java.nio.file.Files.size(p)>maximum)throw new IOException("Canonical complete Mutect2 file required within declared capacity: "+p);
        return p;
    }
    private static void header(VCFHeader h,Map<String,Long> reference)throws IOException {
        var dictionary=h.getSequenceDictionary();
        if(dictionary==null||dictionary.size()!=reference.size())throw new IOException("Complete Mutect2 reference dictionary required");
        int index=0;for(var entry:reference.entrySet()) {
            var s=dictionary.getSequence(index++);
            if(!s.getSequenceName().equals(entry.getKey())||s.getSequenceLength()!=entry.getValue())throw new IOException("Mutect2 dictionary differs from complete literal FASTA");
        }
        if(h.getInfoHeaderLine("TLOD")==null||h.getFormatHeaderLine("AF")==null||h.getFormatHeaderLine("AD")==null||h.getFormatHeaderLine("DP")==null)throw new IOException("Original Mutect2 numeric annotation schema missing");
    }
    private static long numeric(VariantContext v,VCFHeader h)throws IOException {
        long count=0;
        for(var row:v.getAttributes().entrySet()) {
            var field=h.getInfoHeaderLine(row.getKey());
            if(field!=null&&field.getType()==VCFHeaderLineType.Float)for(String value:values(row.getValue()))if(!value.equals(".")){finite(value,row.getKey());count++;}
        }
        for(var genotype:v.getGenotypes())for(var row:genotype.getExtendedAttributes().entrySet()) {
            var field=h.getFormatHeaderLine(row.getKey());
            if(field!=null&&field.getType()==VCFHeaderLineType.Float)for(String value:values(row.getValue()))if(!value.equals(".")){finite(value,row.getKey());count++;}
        }
        return count;
    }
    private static double finite(String value,String name)throws IOException {
        try {double x=Double.parseDouble(value);if(!Double.isFinite(x))throw new NumberFormatException("nonfinite");return x;}
        catch(NumberFormatException bad){throw new IOException("Nonfinite/invalid original Mutect2 numeric annotation "+name+": "+value,bad);}
    }
    private static List<String> values(Object value) {
        if(value==null)return List.of();var result=new ArrayList<String>();
        if(value instanceof Collection<?> list)for(Object x:list)result.addAll(values(x));
        else if(value.getClass().isArray())for(int i=0;i<Array.getLength(value);i++)result.addAll(values(Array.get(value,i)));
        else result.addAll(Arrays.asList(value.toString().split(",",-1)));
        return result;
    }
}
