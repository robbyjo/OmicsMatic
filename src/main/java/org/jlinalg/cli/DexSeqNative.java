/* Copyright (C) 2026 JLinAlg contributors. SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.DexSeqTables.*;

/** Native DEXSeq count construction and exact gene-level statistics, plus P201 transcript-usage summaries. */
final class DexSeqNative {
    private DexSeqNative() { }
    static final String HELP="""
        dexseq prepare-counts (--counts TSV | --count-files TSV) --out NEW
            [--alternative-counts TSV] [--flattened-gff GFF] [--round-counts false] [--normalize false]
        dexseq per-gene-qvalue --results TSV [--p-column pvalue] --out NEW
        dexseq usage (--abundance TSV | --fractions TSV) --samples TSV --reference LABEL --test LABEL --out NEW
        dexseq switches --results TSV [--alpha 0.05 --min-dif 0.1] --out NEW
        Matrix columns: gene_id, feature_id, then sample IDs. HTSeq list: sample_id, path.
        """;
    static final String SOURCE="847ca9b8fec10d109175501051311f6cca1453d7";

    static int run(String[] args,PrintStream out,PrintStream err) {
        try {
            String op=args[0]; var allowed=new HashSet<>(switch(op) {
                case "prepare-counts" -> Set.of("counts","count-files","alternative-counts","flattened-gff","round-counts","normalize");
                case "per-gene-qvalue" -> Set.of("results","p-column");
                case "usage" -> Set.of("abundance","fractions","samples","reference","test");
                case "switches" -> Set.of("results","alpha","min-dif");
                default -> throw new IllegalArgumentException("Unknown native DEXSeq command "+op);
            });
            allowed.add("out");
            var o=FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),allowed);
            int[] code={0};List<String> warnings=new ArrayList<>();
            FollowupSupport.externalTransaction(o,"dexseq "+op,(stage,manifest)->{
                var products=Files.createDirectory(stage.resolve("products"));
                try {
                    Map<String,String> hashes=new TreeMap<>();
                    for(String key:List.of("counts","count-files","alternative-counts","flattened-gff","results","abundance","fractions","samples")) {
                        if(o.containsKey(key)) hashes.put(key,FollowupSupport.hash(input(o,key)));
                    }
                    manifest.put("input_sha256",hashes);manifest.put("source_commit",SOURCE);
                    switch(op) {
                        case "prepare-counts" -> DexSeqCounts.run(o,products,manifest,warnings);
                        case "per-gene-qvalue" -> geneQ(o,products,manifest,warnings);
                        case "usage" -> DexSeqUsage.usage(o,products,manifest,warnings);
                        case "switches" -> DexSeqUsage.switches(o,products,manifest,warnings);
                        default -> throw new AssertionError(op);
                    }
                } catch(NoSuchFileException missing) {
                    code[0]=3;warnings.add("SKIP3. Missing input "+missing.getFile()+". Restore that file and rerun with a new output directory.");
                } catch(IllegalArgumentException | IOException e) {
                    code[0]=2;warnings.add("FAIL2. "+e.getMessage()+". Correct the named input or option and rerun with a new output directory.");
                }
                if(code[0]==0) {
                    // Let a publication failure abort the outer transaction, including any files already moved.
                    try(var created=Files.list(products)) {
                        for(Path p:created.toList()) Files.move(p,stage.resolve(p.getFileName()));
                    }
                }
                FollowupSupport.removeTree(products);
                String state=code[0]==3?"skipped":code[0]==2?"failed":warnings.isEmpty()?"completed":"completed-with-warnings";
                manifest.put("analysis_status",state);
                Files.writeString(stage.resolve("analysis-status.json"),"{\"status\":\""+state+"\",\"exit_code\":"+code[0]+"}\n");
                if(!warnings.isEmpty()) Files.writeString(stage.resolve("WARNINGS.md"),"# DEXSeq "+state+"\n\n"+String.join("\n\n",warnings)+"\n");
            });
            for(String warning:warnings) err.println(warning);
            if(code[0]==0) out.println("Wrote "+op+" outputs to "+o.get("out"));
            return code[0];
        } catch(Exception e) {
            err.println("FAIL2. "+e.getMessage()+". Check dexseq --help and choose a new output directory.");return 2;
        }
    }

    private static final class Gene {
        int tested;
        double min=1;
        void add(double p) {tested++;min=Math.min(min,p);}
    }
    /** DEXSeq::perGeneQValueExact, including the literal power expression and distinct threshold denominator. */
    private static void geneQ(Map<String,String> o,Path dir,Map<String,Object> manifest,List<String> warnings) throws IOException {
        Map<String,Gene> genes=new TreeMap<>();
        Set<Id> observed=new HashSet<>();int excluded=0;
        try(var r=FollowupSupport.textReader(input(o,"results"))) {
            Header h=new Header(r.readLine());
            int g=h.find("groupID","gene_id"),f=h.find("featureID","feature_id"),a=h.find("padj");
            int v=h.find(o.getOrDefault("p-column","pvalue"));
            for(String line;(line=r.readLine())!=null;) {
                var row=h.row(line); Id key=new Id(id(row[g]),id(row[f]));
                if(!observed.add(key)) throw new IllegalArgumentException("Duplicate result row "+key);
                if(Double.isNaN(probability(row[a]))) {excluded++;continue;}
                double p=probability(row[v]);
                if(!Double.isFinite(p)) throw new IllegalArgumentException("Missing tested "+h.names.get(v)+" for "+key);
                genes.computeIfAbsent(key.gene(),k->new Gene()).add(p);
            }
        }
        TreeMap<Double,Integer> ranks=new TreeMap<>();Map<Integer,Integer> sizes=new TreeMap<>();
        for(Gene g:genes.values()) {ranks.merge(g.min,1,Integer::sum);sizes.merge(g.tested,1,Integer::sum);}
        // R's mapply simplifies the numerator to a vector for a single theta. rowSums then fails.
        if(ranks.size()<2) throw new IllegalArgumentException("DEXSeq 1.58.0 exact per-gene q values require at least two distinct tested gene minima; supply the complete unfiltered DEXSeqResults table");
        Map<Double,Double> qs=new HashMap<>();int denom=0;
        try(var t=Files.newBufferedWriter(dir.resolve("thresholds.tsv"))) {
            t.write("theta\tgenes_at_or_below\texpected_false_positives\tqvalue\n");
            for(var rank:ranks.entrySet()) {
                double theta=rank.getKey(),sum=0,correction=0;
                for(var k:sizes.entrySet()) {
                    double term=k.getValue()*(1-Math.pow(1-theta,k.getKey()));
                    double y=term-correction,temp=sum+y;
                    correction=(temp-sum)-y;sum=temp;
                }
                denom+=rank.getValue();double q=Math.min(1,sum/denom);qs.put(theta,q);
                t.write(number(theta)+"\t"+denom+"\t"+number(sum)+"\t"+number(q)+"\n");
            }
        }
        try(var out=Files.newBufferedWriter(dir.resolve("gene-qvalues.tsv"))) {
            out.write("groupID\ttested_features\tmin_pvalue\tqvalue\n");
            for(var e:genes.entrySet()) {
                Gene g=e.getValue();out.write(e.getKey()+"\t"+g.tested+"\t"+number(g.min)+"\t"+number(qs.get(g.min))+"\n");
            }
        }
        if(excluded>0) warnings.add("DEXSeq excluded "+excluded+" features with missing padj from the tested gene sizes and minima.");
        manifest.put("input_features",observed.size());manifest.put("excluded_features",excluded);manifest.put("tested_genes",genes.size());
    }
}
