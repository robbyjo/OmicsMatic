/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.sequence;
import htsjdk.samtools.SAMSequenceDictionary;
import htsjdk.samtools.reference.IndexedFastaSequenceFile;
import htsjdk.variant.variantcontext.VariantContext;
import htsjdk.variant.vcf.*;
import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Path;
import java.security.*;
import java.util.*;

/** Whole VCF/reference scan and independent complete per-contig index replay.
 * This checks returned record populations, not an independent index-format proof
 * for every possible subinterval, or population/reference-build certification.
 */
public final class IndexedVariantPopulation {
    private IndexedVariantPopulation() { }
    private static MessageDigest digest(){try{return MessageDigest.getInstance("SHA-256");}catch(NoSuchAlgorithmException impossible){throw new AssertionError(impossible);}}
    public static Map<String,Object> inspect(Path vcf,Path fasta,SAMSequenceDictionary reference,
            boolean requireAlleleFrequencies,long maximumRecords,Runnable cancellation)throws IOException {
        if(reference==null||reference.isEmpty()||maximumRecords<1)throw new IllegalArgumentException("Complete reference and positive whole-resource record capacity required");
        var expected=new LinkedHashMap<String,MessageDigest>();var counts=new TreeMap<String,Long>();
        for(var sequence:reference.getSequences()){expected.put(sequence.getSequenceName(),digest());counts.put(sequence.getSequenceName(),0L);}
        long records=0,alleles=0,frequencies=0;
        try(var bases=new IndexedFastaSequenceFile(fasta);var reader=new VCFFileReader(vcf,true)) {
            var header=reader.getFileHeader();var encoder=new VCFEncoder(header,true,false);
            if(requireAlleleFrequencies&&(header.getInfoHeaderLine("AF")==null||header.getInfoHeaderLine("AF").getType()!=VCFHeaderLineType.Float))throw new IOException("Complete germline resource requires declared finite per-alternate INFO/AF; no AF is invented");
            try(var iterator=reader.iterator()){while(iterator.hasNext()) {
                cancellation.run();if(records==maximumRecords)throw new IOException("Complete supplied VCF resource/output exceeds record capacity; no subset admitted");
                VariantContext v=iterator.next();var contig=reference.getSequence(v.getContig());
                if(contig==null||v.getStart()<1||v.getEnd()>contig.getSequenceLength())throw new IOException("Supplied indexed VCF record is outside the full literal reference");
                int referenceEnd=Math.addExact(v.getStart(),v.getReference().length()-1);
                if(referenceEnd>contig.getSequenceLength()||referenceEnd>v.getEnd())throw new IOException("Invalid indexed VCF REF span");
                String actual=new String(bases.getSubsequenceAt(v.getContig(),v.getStart(),referenceEnd).getBases(),StandardCharsets.US_ASCII);
                if(!actual.equalsIgnoreCase(v.getReference().getBaseString()))throw new IOException("Supplied indexed VCF REF differs from complete literal FASTA");
                if(requireAlleleFrequencies) {
                    if(!v.hasAttribute("AF"))throw new IOException("Supplied germline resource has missing AF; supply exact complete qualified resource or retain refusal");
                    var af=v.getAttributeAsDoubleList("AF",Double.NaN);
                    if(af.size()!=v.getAlternateAlleles().size())throw new IOException("Complete germline AF vector must cover every alternate allele");
                    for(double value:af){if(!Double.isFinite(value)||value<0||value>1)throw new IOException("Invalid/nonfinite germline resource AF; no repair/renormalization");frequencies++;}
                }
                expected.get(v.getContig()).update((encoder.encode(v)+"\n").getBytes(StandardCharsets.UTF_8));counts.merge(v.getContig(),1L,Math::addExact);records++;alleles=Math.addExact(alleles,v.getAlternateAlleles().size());
            }}
            for(var contig:reference.getSequences()) {
                cancellation.run();var observed=digest();long count=0;
                try(var query=reader.query(contig.getSequenceName(),1,contig.getSequenceLength())) {while(query.hasNext()) {
                    cancellation.run();if(++count>maximumRecords)throw new IOException("Complete indexed VCF query exceeds record capacity");
                    observed.update((encoder.encode(query.next())+"\n").getBytes(StandardCharsets.UTF_8));
                }}
                if(count!=counts.get(contig.getSequenceName())||!Arrays.equals(observed.digest(),expected.get(contig.getSequenceName()).digest()))throw new IOException("VCF index does not reproduce complete ordered per-contig records: "+contig.getSequenceName());
            }
            return Map.of("records",records,"alternate_alleles",alleles,"finite_germline_AF_values",frequencies,
                    "per_contig_records",counts,"germline_AF_required",requireAlleleFrequencies,"complete_per_contig_index_population_verified",true,"all_REF_alleles_match_literal_FASTA",true,
                    "every_possible_subinterval_index_proven",false);
        }catch(RuntimeException bad){throw new IOException("Complete indexed VCF population/reference/AF contract refused; preserve whole inputs and diagnose",bad);}
    }
}
