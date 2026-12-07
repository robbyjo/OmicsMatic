/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.RareEffectTables.*;

final class RareEffectReports {
    private RareEffectReports() {}
    private record Trait(String kind,String pheno) {}
    private record Key(Trait trait,String gene) {}
    private static final class Gene {
        final Set<String> ids = new HashSet<>();
        double[] h2;
        int rows, repeated, positive, negative, zero, invalidBeta, invalidPEV;
        double maxAbs;
    }

    static void summarize(Path h2,Path effects,Path products,Map<String,Object> manifest,List<String> warnings) throws IOException {
        var genes = new LinkedHashMap<Key,Gene>();
        archive(h2,"h2",List.of("pheno","gene","LoF","mis","syn","signed_h2"),(kind,header,f) -> {
            Key key = new Key(new Trait(kind,field(header,f,"pheno")),field(header,f,"gene"));
            var g = new Gene();
            if (genes.putIfAbsent(key,g) != null) throw new IOException("Repeated heritability record " + key);
            g.h2 = new double[4];
            int i = 0;
            for (String name : List.of("LoF","mis","syn","signed_h2")) g.h2[i++] = numeric(field(header,f,name));
        });
        archive(effects,"variant_effect",List.of("pheno","gene","variant","beta","PEV"),(kind,header,f) -> {
            Key key = new Key(new Trait(kind,field(header,f,"pheno")),field(header,f,"gene"));
            Gene g = genes.computeIfAbsent(key,k -> new Gene());
            if (!g.ids.add(field(header,f,"variant"))) g.repeated++;
            g.rows++;
            double beta = numeric(field(header,f,"beta"));
            double pev = numeric(field(header,f,"PEV"));
            if (!Double.isFinite(beta)) g.invalidBeta++;
            else {
                if (beta == 0) g.zero++;
                else if (beta > 0) g.positive++;
                else g.negative++;
                g.maxAbs = Math.max(g.maxAbs,Math.abs(beta));
            }
            if (!Double.isFinite(pev) || pev < 0) g.invalidPEV++;
        });
        record Ranked(Key key,Gene g) {}
        var traits = new LinkedHashMap<Trait,List<Ranked>>();
        genes.forEach((key,g) -> traits.computeIfAbsent(key.trait(),k -> new ArrayList<>()).add(new Ranked(key,g)));
        long effectsTotal = 0, inconsistent = 0, incomplete = 0, repeated = 0, invalidEffects = 0;
        try (var geneOut = Files.newBufferedWriter(products.resolve("genes.tsv"));
             var traitOut = Files.newBufferedWriter(products.resolve("traits.tsv"))) {
            geneOut.write("trait_type\tpheno\tgene\trank_abs_signed_h2\tLoF\tmis\tsyn\tsigned_h2\tabs_h2_minus_component_sum\teffect_rows\tunique_markers\tlof_UR\tmis_UR\tsyn_UR\tpositive_beta\tnegative_beta\tzero_beta\tnonfinite_beta\tinvalid_PEV\tmax_abs_beta\n");
            traitOut.write("trait_type\tpheno\tgene_records\teffect_rows\tpositive_signed_h2\tnegative_signed_h2\tzero_signed_h2\n");
            for (var entry : traits.entrySet()) {
                List<Ranked> group = entry.getValue();
                group.sort(Comparator.<Ranked>comparingDouble(r -> rankedMagnitude(r.g())).reversed().thenComparing(r -> r.key().gene()));
                int pos = 0, neg = 0, zero = 0, rank = 0;
                long rows = 0;
                double previous = Double.NaN;
                Trait t = entry.getKey();
                for (int i = 0; i < group.size(); i++) {
                    Ranked record = group.get(i);
                    Gene g = record.g();
                    double[] v = g.h2 == null ? new double[]{Double.NaN,Double.NaN,Double.NaN,Double.NaN} : g.h2;
                    double gap = Math.abs(v[3]) - (v[0] + v[1] + v[2]);
                    if (!Double.isFinite(gap) || Math.abs(gap) > 1e-10 || Math.min(v[0],Math.min(v[1],v[2])) < 0) inconsistent++;
                    if (g.rows == 0 || g.h2 == null) incomplete++;
                    repeated += g.repeated;
                    invalidEffects += g.invalidBeta + g.invalidPEV;
                    rows += g.rows;
                    double abs = rankedMagnitude(g);
                    if (abs != previous) rank = i + 1;
                    previous = abs;
                    if (Double.isFinite(v[3])) { if (v[3] > 0) pos++; else if (v[3] < 0) neg++; else zero++; }
                    line(geneOut,t.kind(),t.pheno(),record.key().gene(),Double.isFinite(v[3]) ? rank : "NA",
                        v[0],v[1],v[2],v[3],gap,g.rows,g.ids.size(),g.ids.contains("lof_UR"),g.ids.contains("mis_UR"),
                        g.ids.contains("syn_UR"),g.positive,g.negative,g.zero,g.invalidBeta,g.invalidPEV,g.rows > g.invalidBeta ? g.maxAbs : "NA");
                }
                effectsTotal += rows;
                line(traitOut,t.kind(),t.pheno(),group.size(),rows,pos,neg,zero);
            }
        }
        if (traits.isEmpty()) throw new IOException("No data rows in the published tables");
        manifest.put("trait_records",traits.size());
        manifest.put("trait_gene_records",genes.size());
        manifest.put("effect_rows",effectsTotal);
        manifest.put("component_check_absolute_tolerance",1e-10);
        if (inconsistent > 0) warnings.add("Check the signed heritability and unsigned components for " + inconsistent + " records in genes.tsv.");
        if (incomplete > 0) warnings.add("Incomplete gene joins: " + incomplete + ". Check both archive versions.");
        if (repeated > 0 || invalidEffects > 0) warnings.add("Repeated marker rows: " + repeated + ". Nonfinite betas or negative/nonfinite PEVs: " + invalidEffects + ". Inspect the source before using effects.");
    }

    private static double rankedMagnitude(Gene g) {
        return g.h2 != null && Double.isFinite(g.h2[3]) ? Math.abs(g.h2[3]) : Double.NEGATIVE_INFINITY;
    }

    static void line(Writer out,Object... values) throws IOException {
        for (int i = 0; i < values.length; i++) {
            if (i != 0) out.write('\t');
            out.write(values[i].toString());
        }
        out.write('\n');
    }
}
