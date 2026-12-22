/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;

import static org.jlinalg.cli.SevenBridgesNrdReport.*;
import org.jlinalg.cli.AnalysisFileSupport.Pin;

/** Native implementation of the R047 Table S2 chromosome report aggregation. */
final class SevenBridgesNrd {
    private SevenBridgesNrd() {}
    private static final String STATS = "type\tmatch_RR\tmatch_RA\tmatch_AA\tmismatch_RR\tmismatch_RA\tmismatch_AA"
            +"\tdiscordant\tinformative\tnrd_fraction\tsource_percent\tsource_r2\n";

    static int run(String[] args, PrintStream out, PrintStream err) {
        var opts=FollowupSupport.options(args,Set.of("out","input","metrics"));
        return VariantScoreAnalysis.execute("seven-bridges-qc","nrd",Map.of("out",FollowupSupport.required(opts,"out")),
                out,err,(dir,meta,warnings)->combine(opts,dir,meta,warnings));
    }

    private static void verify(Pin pin) throws IOException {
        pin.check();
        if (!pin.sha256().equals(FollowupSupport.hash(pin.path()))) throw new IOException("File content changed during analysis");
        pin.check();
    }

    private static void combine(Map<String,String> opts, Path dir, Map<String,Object> meta,
                                List<String> warnings) throws IOException {
        if (opts.getOrDefault("input","").isBlank())
            throw new VariantScoreAnalysis.Unavailable("Supply --input reports.tsv");
        Pin input=AnalysisFileSupport.input(opts,"input");
        Pin metrics=opts.containsKey("metrics") ? AnalysisFileSupport.input(opts,"metrics") : null;
        meta.put("study","R047");
        meta.put("method","Table S2 parse_bcftools_stats v0, native reconstruction for bcftools 1.9");
        meta.put("reports_manifest_sha256",input.sha256());
        var totals=new LinkedHashMap<String,EnumMap<Kind,Counts>>();
        var seen=new HashMap<String,BitSet>();
        var chromosomes=new LinkedHashMap<String,Integer>();
        var spellings=new HashMap<String,String>();
        var hashes=new HashSet<String>();
        var calls=new HashMap<String,String>();
        try (var in=FollowupSupport.textReader(input.path());
             var sources=Files.newBufferedWriter(dir.resolve("sources.tsv"));
             var chr=Files.newBufferedWriter(dir.resolve("chromosomes.tsv"));
             var pooled=Files.newBufferedWriter(dir.resolve("samples.tsv"));
             var table=Files.newBufferedWriter(dir.resolve("concordance.tsv"))) {
            if (!"chromosome\treport".equals(in.readLine())) throw new IOException("Expected tab-separated header chromosome and report");
            sources.write("line\tchromosome\tsamples\tsha256\n");
            chr.write("sample\tchromosome\t"+STATS);
            pooled.write("sample\tchromosomes\t"+STATS);
            table.write("sample\tscope\tchromosome\ttype");
            for (String a:GENOTYPES) for (String b:GENOTYPES) table.write("\t"+a+"_to_"+b);
            table.write("\n");
            int line=1;
            for (String text; (text=in.readLine())!=null;) {
                line++;
                String[] f=text.split("\t",-1);
                if (f.length!=2 || !validId(f[0]) || f[1].isBlank())
                    throw new IOException("Give one chromosome and report path at line "+line);
                String chrom=f[0];
                String key=chrom.toUpperCase(Locale.ROOT).replaceFirst("^CHR","").replaceFirst("^0+(?=[0-9]+$)","");
                if (key.isEmpty() || !chrom.equals(spellings.computeIfAbsent(key,k->chrom)))
                    throw new IOException("Use a consistent chromosome label at line "+line);
                int index=chromosomes.computeIfAbsent(chrom,k->chromosomes.size());
                Pin report=Pin.read(input.path().resolveSibling(f[1]).normalize());
                if (!hashes.add(report.sha256())) throw new IOException("Duplicate report content at line "+line);
                var records=read(report.path());
                verify(report);
                sources.write(line+"\t"+chrom+"\t"+records.size()+"\t"+report.sha256()+"\n");
                for (var entry:records.entrySet()) {
                    String sample=entry.getKey();
                    BitSet bits=seen.computeIfAbsent(sample,k->new BitSet());
                    if (bits.get(index)) throw new IOException("Repeated sample for chromosome at line "+line);
                    bits.set(index);
                    var sum=totals.computeIfAbsent(sample,k->pair());
                    for (var variant:entry.getValue().entrySet()) {
                        Kind kind=variant.getKey();
                        Counts counts=variant.getValue();
                        sum.get(kind).add(counts);
                        chr.write(sample+"\t"+chrom+"\t"+kind+"\t"+counts.fields()+"\n");
                        table.write(sample+"\tchromosome\t"+chrom+"\t"+kind+counts.table()+"\n");
                    }
                }
            }
            if (totals.isEmpty()) throw new IOException("Supply at least one report after the header");
            for (var entry:totals.entrySet()) {
                String sample=entry.getKey();
                if (seen.get(sample).cardinality()!=chromosomes.size())
                    throw new IOException("Incomplete sample roster. Include each sample once per listed chromosome");
                for (var variant:entry.getValue().entrySet()) {
                    Kind kind=variant.getKey();
                    Counts counts=variant.getValue();
                    pooled.write(sample+"\t"+chromosomes.size()+"\t"+kind+"\t"+counts.fields()+"\n");
                    table.write(sample+"\tpooled\t-\t"+kind+counts.table()+"\n");
                    if (kind==Kind.SNP) calls.put(sample,SevenBridgesQc.identity(counts.discordant(),counts.informative()));
                }
            }
        } catch (ArithmeticException overflow) {
            throw new IOException("Genotype count overflow. Check counts and duplicate inputs",overflow);
        }
        verify(input);
        meta.put("samples",totals.size());
        meta.put("chromosomes",new ArrayList<>(chromosomes.keySet()));
        meta.put("reports",hashes.size());
        if (metrics!=null) {
            meta.put("metrics_sha256",metrics.sha256());
            meta.put("metrics_rows",SevenBridgesQcCli.analyze(metrics.path(),dir,warnings,calls));
            verify(metrics);
        }
        int missing=Collections.frequency(calls.values(),"MISSING");
        if (missing>0) warnings.add("MISSING SNP NRD ("+missing+"). No informative SNP comparisons. Check sample matching and shared sites before accepting identity.");
        warnings.add("Inspect informative counts. A dash in nrd_fraction indicates no evidence even when the report shows 0.000. "
                +"Confirm the chromosome list, file order and matched samples. Use --metrics only for main-phase array SNP reports. "
                +"This local reconstruction cannot verify the original hosted parser or data. Keep sample files private.");
    }
}
