/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.math.BigDecimal;
import java.nio.file.*;
import java.util.*;

/** P078 ascertainment and exact-allele merge for unphased IBDseq detection. */
final class IbdseqPanelPrepare {
    private IbdseqPanelPrepare() {}
    static final String HELP = """
        ibdseq prepare-panel --study STUDY.vcf[.gz] --reference REFERENCE.vcf[.gz] --out NEW
            [--af-field AF] [--info-field INFO] [--min-maf 0.01] [--min-info 0.8]
            [--transversions true|false]
            Uses the chosen study INFO fields, strict MAF and imputation-quality cutoffs,
            and identical chromosome, position, REF and ALT. Supply reference samples of
            the desired ancestry. Distinct sample IDs and diploid GTs are required.
            panel.vcf contains study samples first, followed by reference samples.
            panel-summary.tsv records skipped variants and the final panel size.
        """;
    private static final List<String> COLUMNS = List.of("#CHROM","POS","ID","REF","ALT","QUAL","FILTER","INFO","FORMAT");
    private record Locus(String chromosome, int position) {}
    private static final class Candidate {
        final String id, ref, alt, genotypeFields;
        boolean sawLocus, matched;
        Candidate(String[] row, String calls) {
            id=row[2]; ref=row[3]; alt=row[4]; genotypeFields=calls;
        }
    }
    private static final class Vcf implements AutoCloseable {
        final BufferedReader reader;
        final List<String> samples, contigs = new ArrayList<>();
        final Set<String> seenChromosomes = new HashSet<>();
        String chromosome;
        int position;
        long rows;
        Vcf(Path path) throws IOException {
            reader=GwasE2gTsv.open(path);
            try {
                String line;
                while ((line=reader.readLine())!=null && line.startsWith("##")) {
                    if (line.startsWith("##contig=<")) contigs.add(line);
                }
                if (line==null) throw new IOException("Missing #CHROM header in " + path.getFileName());
                var header=List.of(line.split("\t",-1));
                if (header.size()<10 || !header.subList(0,9).equals(COLUMNS))
                    throw new IOException("Expected a tab-separated diploid VCF with FORMAT and sample columns in " + path.getFileName());
                samples=List.copyOf(header.subList(9,header.size()));
                if (samples.stream().anyMatch(String::isBlank) || new HashSet<>(samples).size()!=samples.size())
                    throw new IOException("Blank or duplicate VCF sample name in " + path.getFileName());
            } catch (IOException | RuntimeException ex) { reader.close(); throw ex; }
        }
        String[] next() throws IOException {
            String line=reader.readLine();
            if (line==null) return null;
            rows++;
            String[] row=line.split("\t",10);
            if (row.length!=10 || row[0].isBlank()) throw new IOException("Malformed VCF row " + rows);
            int bp=Integer.parseInt(row[1]);
            if (!row[0].equals(chromosome)) {
                if (!seenChromosomes.add(row[0])) throw new IOException("Chromosome reappears after its final record: " + row[0]);
                chromosome=row[0]; position=0;
            }
            if (bp<1 || bp<position) throw new IOException("VCF positions must be positive and ordered within chromosome " + chromosome);
            position=bp;
            return row;
        }
        @Override public void close() throws IOException { reader.close(); }
    }
    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length==1 && Set.of("-h","--help").contains(args[0])) { out.print(HELP); return 0; }
        try {
            var opts=FollowupSupport.options(args,Set.of("study","reference","af-field","info-field","min-maf","min-info","transversions","out"));
            return VariantScoreAnalysis.execute("IBDseq","prepare-panel",opts,out,err,(dir,manifest,warnings)->{
                Path study=SpageCli.input(opts,"study",manifest), ref=SpageCli.input(opts,"reference",manifest);
                String af=opts.getOrDefault("af-field","AF"), info=opts.getOrDefault("info-field","INFO");
                if (!af.matches("[A-Za-z_][A-Za-z0-9_.]*") || !info.matches("[A-Za-z_][A-Za-z0-9_.]*") || af.equals(info))
                    throw new IOException("Supply distinct valid study INFO keys for allele frequency and imputation quality");
                BigDecimal maf=new BigDecimal(opts.getOrDefault("min-maf","0.01")), quality=new BigDecimal(opts.getOrDefault("min-info","0.8"));
                if (maf.signum()<0 || maf.compareTo(new BigDecimal("0.5"))>0 || quality.signum()<0 || quality.compareTo(BigDecimal.ONE)>0) throw new IOException("MAF threshold must be in [0,0.5], quality threshold in [0,1]");
                boolean tv=FollowupSupport.bool(opts,"transversions",false);
                prepare(study,ref,dir,manifest,warnings,af,info,maf,quality,tv);
                if (!manifest.get("study_sha256").equals(FollowupSupport.hash(study)) || !manifest.get("reference_sha256").equals(FollowupSupport.hash(ref)))
                    throw new IOException("A VCF changed while assembling the panel");
            });
        } catch (IllegalArgumentException ex) { err.println("FAIL2. "+ex.getMessage()+". See ibdseq prepare-panel --help."); return 2; }
    }
    private static String calls(String[] row, int sampleCount) throws IOException {
        List<String> format=List.of(row[8].split(":",-1));
        int gt=format.indexOf("GT");
        if (gt<0 || gt!=format.lastIndexOf("GT")) throw new IOException("Missing or duplicate GT field at "+row[0]+":"+row[1]);
        String[] samples=row[9].split("\t",-1);
        if (samples.length!=sampleCount) throw new IOException("VCF sample column count differs from its header");
        for (int i=0;i<samples.length;i++) {
            String[] data=samples[i].split(":",gt+2);
            if (gt>=data.length) throw new IOException("Missing GT subfield at "+row[0]+":"+row[1]);
            String value=data[gt];
            if (value.length()!=3 || "01.".indexOf(value.charAt(0))<0 || "/|".indexOf(value.charAt(1))<0 || "01.".indexOf(value.charAt(2))<0)
                throw new IOException("Expected a biallelic diploid GT (use ./. for a missing diploid genotype) at "+row[0]+":"+row[1]);
            samples[i]=value;
        }
        return String.join("\t",samples);
    }
    private static boolean base(String allele) { return allele.length()==1 && "ACGT".indexOf(allele.charAt(0))>=0; }
    private static boolean transition(String r,String a) { return Set.of("AG","GA","CT","TC").contains(r+a); }
    private static BigDecimal number(String value) {
        return value.equals(".") ? null : new BigDecimal(value);
    }
    private static void prepare(Path study, Path reference, Path dir, Map<String,Object> manifest, List<String> warnings,
                                String af, String info, BigDecimal maf, BigDecimal quality, boolean tv) throws IOException {
        Map<Locus,List<Candidate>> eligible=new HashMap<>();
        var counts=new LinkedHashMap<String,Long>();
        for (String name:List.of("nonbiallelic_or_non_snp","transition_excluded","missing_frequency","missing_quality",
                "frequency_at_or_below_cutoff","quality_at_or_below_cutoff","study_variants_passing_filters",
                "ordered_alleles_mismatched","locus_absent_from_reference","matched_variants")) counts.put(name,0L);
        try (var input=new Vcf(study);var panel=new Vcf(reference);var output=Files.newBufferedWriter(dir.resolve("panel.vcf"))) {
            if (!Collections.disjoint(input.samples,panel.samples)) throw new IOException("Study and reference sample IDs overlap");
            for (String[] r;(r=input.next())!=null;) {
                if (!base(r[3]) || !base(r[4]) || r[3].equals(r[4])) { counts.merge("nonbiallelic_or_non_snp",1L,Long::sum); continue; }
                if (tv && transition(r[3],r[4])) { counts.merge("transition_excluded",1L,Long::sum); continue; }
                BigDecimal freq=null, score=null;
                boolean hasFreq=false,hasScore=false;
                for (String token:r[7].split(";")) {
                    int split=token.indexOf('=');
                    if (split<0) continue;
                    String key=token.substring(0,split);
                    if (key.equals(af)) {
                        if (hasFreq) throw new IOException("Duplicate study INFO key "+af);
                        freq=number(token.substring(split+1));hasFreq=true;
                    } else if (key.equals(info)) {
                        if (hasScore) throw new IOException("Duplicate study INFO key "+info);
                        score=number(token.substring(split+1));hasScore=true;
                    }
                }
                if (freq==null) { counts.merge("missing_frequency",1L,Long::sum); continue; }
                if (freq.signum()<0 || freq.compareTo(BigDecimal.ONE)>0) throw new IOException("Allele frequency outside [0,1] at "+r[0]+":"+r[1]);
                if (score==null) { counts.merge("missing_quality",1L,Long::sum); continue; }
                if (freq.min(BigDecimal.ONE.subtract(freq)).compareTo(maf)<=0) { counts.merge("frequency_at_or_below_cutoff",1L,Long::sum); continue; }
                if (score.compareTo(quality)<=0) { counts.merge("quality_at_or_below_cutoff",1L,Long::sum); continue; }
                var locus=new Locus(r[0],input.position);
                var alternatives=eligible.computeIfAbsent(locus,ignored->new ArrayList<>());
                for (var c:alternatives) if (c.ref.equals(r[3]) && c.alt.equals(r[4])) throw new IOException("Duplicate passing study allele at "+locus);
                alternatives.add(new Candidate(r,calls(r,input.samples.size())));
                counts.merge("study_variants_passing_filters",1L,Long::sum);
            }
            output.write("##fileformat=VCFv4.2\n");
            for (String contig:panel.contigs) {output.write(contig);output.write('\n');}
            output.write("##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n");
            output.write(String.join("\t",COLUMNS)+"\t"+String.join("\t",input.samples)+"\t"+String.join("\t",panel.samples)+"\n");
            for (String[] r;(r=panel.next())!=null;) {
                var candidates=eligible.get(new Locus(r[0],panel.position));
                if (candidates==null) continue;
                for (var c:candidates) {
                    c.sawLocus=true;
                    if (!r[3].equals(c.ref) || !r[4].equals(c.alt)) continue;
                    if (c.matched) throw new IOException("Duplicate matching reference allele at "+r[0]+":"+r[1]);
                    output.write(String.join("\t",r[0],r[1],c.id,c.ref,c.alt,".",".",".","GT",c.genotypeFields,calls(r,panel.samples.size())));
                    output.write('\n');c.matched=true;counts.merge("matched_variants",1L,Long::sum);
                }
            }
            for (var list:eligible.values()) for (var c:list) if (!c.matched)
                counts.merge(c.sawLocus?"ordered_alleles_mismatched":"locus_absent_from_reference",1L,Long::sum);
            counts.put("study_records",input.rows);counts.put("reference_records",panel.rows);
            counts.put("study_samples",(long)input.samples.size());counts.put("reference_samples",(long)panel.samples.size());
        }
        try (var summary=VariantScoreAnalysis.output(dir,"panel-summary.tsv","metric","value")) {
            for (var entry:counts.entrySet()) summary.printRecord(entry.getKey(),entry.getValue());
        }
        manifest.put("counts",counts);manifest.put("frequency_field",af);manifest.put("quality_field",info);
        manifest.put("strict_min_maf",maf.toPlainString());manifest.put("strict_min_info",quality.toPlainString());manifest.put("transversions_only",tv);
        if (counts.get("matched_variants")==0) warnings.add("No eligible variants matched. Check INFO keys, strict cutoffs, assembly, chromosome names and ordered alleles.");
        if (counts.get("ordered_alleles_mismatched")>0) warnings.add("Skipped loci with discordant ordered REF/ALT alleles. Check the two reference builds and variant normalization.");
    }
}
