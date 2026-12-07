/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.DexSeqTables.*;

/** P154 staar_replication.R and aggPvalsToGene's Bonferroni pathway. */
final class StaarMaskCorrection {
    private StaarMaskCorrection() {}
    private record Key(String trait,String gene) {}
    private static final class Group {
        int masks;
        double minimum=1;
        void add(double p) { masks++; minimum=Math.min(minimum,p); }
        double adjusted() {return Math.min(1,minimum*masks);}
    }
    static void run(Map<String,String> o,Path out,Map<String,Object> manifest,List<String> warnings) throws IOException {
        double alpha=FollowupSupport.finite(o.getOrDefault("alpha","0.05"),"alpha");
        if (alpha<=0 || alpha>1) throw new IllegalArgumentException("Specify 0 < --alpha <= 1");
        Integer fixed=o.containsKey("tested-genes") ? Integer.valueOf(o.get("tested-genes")) : null;
        if (fixed!=null && fixed<1) throw new IllegalArgumentException("--tested-genes must be a positive integer");
        Map<Key,Group> groups=new LinkedHashMap<>();
        Set<List<String>> unique=new HashSet<>();
        String bound=o.get("eac-lower-bound-column");
        int duplicates=0, lowEac=0, missingP=0;
        try (var r=FollowupSupport.textReader(input(o,"results"))) {
            Header h=new Header(r.readLine());
            int gene=h.find("gene"), mask=h.find("mask"), p=h.find("pval"), e=bound==null ? h.find("EAC","CAF") : h.find(bound);
            int trait=h.optional("trait");
            if (trait<0) trait=h.optional("Trait");
            if (trait<0) trait=h.optional("phenotype");
            for (String line;(line=r.readLine())!=null;) {
                String[] f=h.row(line);
                String name=trait<0 ? o.getOrDefault("trait-label","trait") : f[trait];
                if (name.isBlank() || f[gene].isBlank() || f[mask].isBlank()) throw new IllegalArgumentException("Empty trait, gene or mask label");
                double eac=value(f[e],true), pv=probability(f[p]);
                if (bound!=null && !(eac>=10)) throw new IllegalArgumentException("Cannot establish EAC eligibility from lower bound "+f[e]+" for "+f[gene]+"/"+f[mask]+". Supply exact EAC or restrict the input to certified rows.");
                // The deposited R input is typed. Normalize the two numeric columns before full-row distinct().
                f[e]=number(eac);f[p]=number(pv);
                if (!unique.add(List.of(f))) {duplicates++;continue;}
                if (!(eac>=10)) {lowEac++;continue;}
                if (Double.isNaN(pv)) missingP++;
                groups.computeIfAbsent(new Key(name,f[gene]),k->new Group()).add(pv);
            }
        }
        if (unique.isEmpty()) throw new IllegalArgumentException("Empty mask results table");
        Map<String,Integer> tested=new TreeMap<>();
        for (var e:groups.entrySet()) {
            tested.putIfAbsent(e.getKey().trait,0);
            if (!Double.isNaN(e.getValue().minimum)) tested.merge(e.getKey().trait,1,Integer::sum);
        }
        if (fixed!=null && tested.values().stream().anyMatch(v->v>fixed))
            throw new IllegalArgumentException("--tested-genes is smaller than the observed number of testable genes");
        try (var w=Files.newBufferedWriter(out.resolve("gene-tests.tsv"))) {
            w.write("trait\tgene\teligible_mask_rows\tminimum_mask_p\tgene_p\ttested_genes\tadjusted_p\tsignificant\n");
            for (var e:groups.entrySet()) {
                var g=e.getValue(); int n=fixed==null ? tested.get(e.getKey().trait) : fixed;
                double p=g.adjusted(), adj=Math.min(1,p*n);
                w.write(e.getKey().trait+"\t"+e.getKey().gene+"\t"+g.masks+"\t"+number(g.minimum)+"\t"+number(p)+"\t"+n+"\t"+number(adj)+"\t"+(Double.isNaN(adj)?"NA":Boolean.toString(adj<alpha))+"\n");
            }
        }
        if (bound!=null) warnings.add("EAC eligibility was certified from the supplied "+bound+" lower bound. Adjusted values describe only the supplied genes and mask rows, subject to the selected tested-gene denominator.");
        if (duplicates>0) warnings.add("Removed "+duplicates+" duplicate full result rows before correction, as in the study script.");
        if (lowEac>0) warnings.add("Excluded "+lowEac+" mask rows with EAC below 10 or missing. Review the input EAC and retained mask counts.");
        if (missingP>0) warnings.add(missingP+" eligible mask rows have missing P values. The source takes the per-gene minimum without removing missing values. Review the original fits for the affected genes.");
        if (groups.isEmpty()) warnings.add("No gene had an eligible mask. Check EAC and the reported trait.");
        manifest.put("eac_lower_bound_column",bound);
        manifest.put("observed_testable_genes_by_trait",tested); manifest.put("fixed_tested_genes",fixed);
        manifest.put("family_wise_alpha",alpha); manifest.put("exact_duplicate_rows",duplicates);
        manifest.put("excluded_eac_rows",lowEac); manifest.put("eligible_missing_p_rows",missingP);
    }
}
