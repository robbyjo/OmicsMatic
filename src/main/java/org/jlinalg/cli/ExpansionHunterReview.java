/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.ExpansionHunterCli.*;

final class ExpansionHunterReview {
    final BufferedWriter repeats, histograms, smalls;
    final Set<String> samples = new HashSet<>();
    long repeatCount, smallCount, noCalls, partial;
    private ExpansionHunterReview(BufferedWriter repeats, BufferedWriter histograms, BufferedWriter smalls) {
        this.repeats=repeats; this.histograms=histograms; this.smalls=smalls;
    }
    void disposition(String gt) throws IOException {
        switch(status(gt)) {
            case "NO_CALL" -> noCalls++;
            case "PARTIAL" -> partial++;
        }
    }
    static String status(String genotype) throws IOException {
        String[] alleles=genotype.split("[/|]",-1);
        int absent=0;
        for(String a:alleles) {
            if(a.equals(".")) absent++;
            else count(a,"genotype allele");
        }
        return absent==0?"CALLED":absent==alleles.length?"NO_CALL":"PARTIAL";
    }
    static void run(Map<String,String> opt,Path work,Map<String,Object> manifest,List<String> warnings) throws IOException {
        List<String> modes=List.of("json","json-list","vcf").stream().filter(opt::containsKey).toList();
        if(modes.size()!=1) throw new IOException("Supply one of --json, --json-list and --vcf");
        String mode=modes.get(0);
        Path file=input(opt,mode,manifest).toAbsolutePath().normalize();
        try(var repeats=Files.newBufferedWriter(work.resolve("repeats.tsv"));
            var histograms=Files.newBufferedWriter(work.resolve("histograms.tsv"));
            var smalls=Files.newBufferedWriter(work.resolve("small-variants.tsv"));
            var summary=Files.newBufferedWriter(work.resolve("summary.tsv"))) {
            var tables=new ExpansionHunterReview(repeats,histograms,smalls);
            write(repeats,"sample","locus_id","variant_id","chrom","start0","end0","motif","reference_copies","expected_ploidy","gt","repcn","repci","so","adsp","adfl","adir","coverage","filter","status");
            write(histograms,"sample","locus_id","variant_id","evidence","units","reads");
            write(smalls,"sample","locus_id","variant_id","reference_region","subtype","ploidy","coverage","read_length","ref_reads","alt_reads","gt","original_ref_status","original_alt_status","original_ref_log10_lr","original_alt_log10_lr","filter","dst","rpl","status","vcf_pos","vcf_ref","vcf_alt");
            if(mode.equals("vcf")) ExpansionHunterVcf.read(file,tables);
            else if(mode.equals("json")) ExpansionHunterJson.read(file,tables);
            else {
                var sources=new LinkedHashMap<String,String>();
                var paths=new HashSet<Path>();
                try(var in=FollowupSupport.textReader(file)) {
                    String line;
                    while((line=in.readLine())!=null) {
                        if(line.isBlank() || line.startsWith("#")) continue;
                        Path path=file.getParent().resolve(line).normalize().toRealPath();
                        if(!paths.add(path)) throw new IOException("Duplicate JSON shard "+line);
                        sources.put(line,FollowupSupport.hash(path));
                        try { ExpansionHunterJson.read(path,tables); }
                        catch(IOException|RuntimeException e) {throw new IOException("Invalid ExpansionHunter JSON in "+line+": "+e.getMessage(),e);}
                    }
                }
                if(paths.isEmpty()) throw new IOException("Empty JSON shard list");
                manifest.put("json_files_sha256",sources);
            }
            write(summary,"samples","repeat_variants","small_variants","called","partial","no_call");
            write(summary,tables.samples.size(),tables.repeatCount,tables.smallCount,
                    tables.repeatCount+tables.smallCount-tables.partial-tables.noCalls,tables.partial,tables.noCalls);
            if(tables.noCalls>0 || tables.partial>0)
                warnings.add("Review includes "+tables.noCalls+" uncalled and "+tables.partial+" partially called sample variants. Inspect status and available coverage.");
            if(tables.repeatCount+tables.smallCount==0) warnings.add("The input contains no variant findings.");
        }
    }
}
