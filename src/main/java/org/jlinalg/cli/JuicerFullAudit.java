/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;
import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.NextflowFiles.*;

/** Whole original reference/index, FASTQ/SAM, fragment, duplicate and raw-map checks. */
final class JuicerFullAudit {
    private JuicerFullAudit(){ }
    static final Map<String,String> MOTIFS=Map.of("HindIII","AAGCTT","DpnII","GATC","MboI","GATC");
    static Map<String,Object> run(HicProOriginalFiles original,JuicerRequest.Request request,Path reports,Runnable check)throws IOException {
        Files.createDirectory(reports);var c=request.capacity();Path fasta=original.file("reference/fasta/"+request.fasta().getFileName()),sizes=original.file("reference/sizes/"+request.sizes().getFileName());
        if(!pin(fasta,c.fileBytes(),check).equals(pin(request.fasta(),c.fileBytes(),check))||!pin(sizes,c.fileBytes(),check).equals(pin(request.sizes(),c.fileBytes(),check)))throw new IOException("Complete original source reference differs from requested input capture");
        var reference=HicProData.reference(fasta,sizes,c,check);
        var index=JuicerIndexAudit.audit(fasta,fasta,new JuicerIndexAudit.Limits(c.fileBytes(),c.decodedBytes(),c.lineBytes(),Math.min(c.decodedBytes(),0x7fffffffffL),c.bins(),(int)Math.min(c.fragments(),Integer.MAX_VALUE)),check);
        writeJson(reports.resolve("whole-reference-index.json"),index.report());
        var sites=sites(fasta,original.file("restriction-sites/"+request.genome()+"_"+request.enzyme()+".txt"),request.enzyme(),reference,c,check);
        var libraries=new LinkedHashMap<String,Object>();long pairs=0;Path names=reports.resolve("all-original-read-names.txt");
        try(var output=Files.newBufferedWriter(names,StandardCharsets.UTF_8,StandardOpenOption.CREATE_NEW)){
            for(var library:request.libraries()){
                Path first=original.file("sample/fastq/"+library.first().getFileName()),second=original.file("sample/fastq/"+library.second().getFileName());
                if(!pin(first,c.fileBytes(),check).equals(pin(library.first(),c.fileBytes(),check))||!pin(second,c.fileBytes(),check).equals(pin(library.second(),c.fileBytes(),check)))throw new IOException("Complete original source FASTQ capture differs from requested library");
                var limits=new BwaMem2Fastq.Limits(c.fileBytes(),c.decodedBytes(),c.lineBytes(),c.lineBytes(),Math.multiplyExact(c.reads(),2),c.decodedBytes());
                try(var reads=new BwaMem2Fastq.Inputs(first,second,limits,check)){
                    BwaMem2Fastq.Read read;while((read=reads.next())!=null){check.run();output.write(read.sourceName());output.write('\n');}pairs=Math.addExact(pairs,reads.fragments);if(pairs>c.reads())throw new IOException("Entire Juicer cohort exceeds declared paired-read capacity");
                }
                Path sam=original.file("sample/splits/"+library.prefix()+library.suffix()+".sam");
                var audit=JuicerSamAudit.audit(sam,first,second,fasta,index,limits,new JuicerSamAudit.Limits(c.fileBytes(),c.decodedBytes(),c.lineBytes(),Math.multiplyExact(c.reads(),8)),new JuicerSamAudit.Settings(false),check);libraries.put(library.prefix(),audit);
            }
        }
        writeJson(reports.resolve("all-library-alignments.json"),libraries);
        Path sorted=original.file("sample/aligned/merged_sort.txt"),contactNames=reports.resolve("all-source-contact-names.txt");long fragmentRows=0;
        try(var lines=new HicProIo.Lines(sorted,c,false,check);var output=Files.newBufferedWriter(contactNames,StandardCharsets.UTF_8,StandardOpenOption.CREATE_NEW)){
            String line;while((line=lines.next())!=null){
                check.run();if(++fragmentRows>c.reads())throw new IOException("Complete source contact population exceeds declared capacity");String[] f=line.strip().split("[ \\t]+",-1);if(f.length!=16)throw new IOException("Missing original full long contact fields");
                for(int offset:new int[]{0,4}){
                    int[] vector=sites.get(f[offset+1]);if(vector==null)throw new IOException("Original contact lacks its literal restriction-site chromosome");int position=position(f[offset+2]),fragment=position(f[offset+3]);
                    int lo=0,hi=vector.length;while(lo<hi){int mid=(lo+hi)>>>1;if(vector[mid]<=position)lo=mid+1;else hi=mid;}if(lo!=fragment)throw new IOException("Original source fragment index differs from every complete restriction position");
                }
                output.write(f[14]);output.write('\n');output.write(f[15]);output.write('\n');
            }
        }
        var membership=HicProRows.subset(names,contactNames,reports.resolve("complete-name-membership"),c,check);
        var dedup=JuicerDedupAudit.audit(sorted,original.file("sample/aligned/merged_nodups.txt"),original.file("sample/aligned/dups.txt"),original.file("sample/aligned/opt_dups.txt"),request.exact(),c,check);writeJson(reports.resolve("all-duplicate-decisions.json"),dedup);
        var maps=new LinkedHashMap<String,Object>();boolean admitted=true,nonempty=true;
        for(String name:List.of("inter.hic","inter_30.hic")){
            var audit=JuicerMapsAudit.audit(original.file("sample/aligned/merged_nodups.txt"),original.file("sample/aligned/"+name),reference.sizes(),name.equals("inter.hic")?1:30,c,reports.resolve(name),check);
            if(!List.of(2500000,1000000,500000,250000,100000,50000,25000,10000,5000,1000).equals(audit.get("base_pair_resolutions"))||!List.of().equals(audit.get("fragment_resolutions"))||!"Juicer Tools Version 1.19.02".equals(audit.get("source_software"))||!(original.sourceRoot+"/reference/sizes/"+request.sizes().getFileName()).equals(audit.get("original_genome_id")))throw new IOException("Original complete default .hic grid, software or explicit reference binding differs");
            maps.put(name,audit);admitted&=Boolean.TRUE.equals(audit.get("normalizations_admitted"));nonempty&=((Number)audit.get("accepted_rows")).longValue()>0&&((Number)audit.get("all_raw_cells_bitwise_reaggregated")).longValue()>0;
        }
        var result=new LinkedHashMap<String,Object>();result.put("whole_paired_reads",pairs);result.put("whole_reference_contigs",reference.sizes().size());result.put("whole_reference_bases",reference.bases());result.put("all_libraries",libraries);result.put("complete_fragment_rows",fragmentRows);result.put("complete_contact_name_membership",membership);result.put("all_duplicate_decisions",dedup);result.put("maps",maps);result.put("raw_maps_nonempty",nonempty);result.put("normalizations_admitted",admitted);result.put("native_normalization_refit",false);result.put("native_chimeric_classification_or_mapping_optimality_proved",false);
        writeJson(reports.resolve("native-full-audit.json"),result);return Collections.unmodifiableMap(result);
    }
    private static int position(String text)throws IOException {try{int n=Integer.parseInt(text);if(n<0)throw new IOException("Nonnegative original restriction coordinate required");return n;}catch(NumberFormatException bad){throw new IOException("Original restriction coordinate overflow",bad);}}
    static Map<String,int[]> sites(Path fasta,Path siteFile,String enzyme,HicProData.Reference reference,HicProRequest.Capacity c,Runnable check)throws IOException {
        String motif=MOTIFS.get(enzyme);if(motif==null)throw new IOException("Unqualified original restriction motif");var sites=new LinkedHashMap<String,int[]>();long positions=0;
        try(var lines=new HicProIo.Lines(siteFile,c,false,check)){
            String line;while((line=lines.next())!=null){String[] f=line.strip().split("[ \\t]+",-1);if(f.length<2||!reference.sizes().containsKey(f[0])||sites.containsKey(f[0]))throw new IOException("Whole original restriction-site population/name differs");
                int[] vector=new int[f.length-1];for(int i=0;i<vector.length;i++){if(++positions>c.fragments())throw new IOException("Entire original restriction-site population exceeds capacity");vector[i]=position(f[i+1]);if(vector[i]<1||i>0&&vector[i]<=vector[i-1])throw new IOException("Original motif/terminal positions are not strictly increasing");}sites.put(f[0],vector);
            }
        }
        if(!sites.keySet().equals(reference.sizes().keySet()))throw new IOException("Entire original restriction/reference chromosome population differs");
        String name=null,tail="";long bases=0;int consumed=0;var seen=new HashSet<String>();
        try(var lines=new HicProIo.Lines(fasta,c,true,check)){
            String line;while((line=lines.next())!=null){
                check.run();if(line.startsWith(">")){
                    if(name!=null)terminal(name,bases,consumed,sites);name=HicProData.firstWord(line.substring(1));if(!sites.containsKey(name)||!seen.add(name))throw new IOException("Original FASTA/restriction identifier differs");bases=0;consumed=0;tail="";
                }else{
                    if(name==null){if(line.isBlank())continue;throw new IOException("Sequence before original FASTA header");}String sequence=tail+line.strip().toUpperCase(Locale.ROOT);int start=0,found;
                    while((found=sequence.indexOf(motif,start))>=0){long p=bases-tail.length()+found+1;int[] expected=sites.get(name);if(consumed>=expected.length-1||expected[consumed++]!=p)throw new IOException("Original HindIII/DpnII/MboI generator differs from complete native motif positions");start=found+1;}
                    bases=Math.addExact(bases,line.strip().length());tail=sequence.substring(Math.max(0,sequence.length()-motif.length()+1));
                }
            }
        }
        if(name==null)throw new IOException("Empty original FASTA");terminal(name,bases,consumed,sites);if(!seen.equals(sites.keySet()))throw new IOException("Missing complete original FASTA/site contigs");return Collections.unmodifiableMap(sites);
    }
    private static void terminal(String name,long bases,int consumed,Map<String,int[]> sites)throws IOException {
        int[] vector=sites.get(name);if(consumed!=vector.length-1||vector[vector.length-1]!=bases)throw new IOException("Original terminal restriction position or whole motif population differs");
    }
}
