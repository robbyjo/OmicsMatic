/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;

/** Study-table entry points for published disorder-level summaries and overlap components. */
final class MixerStudy {
    private MixerStudy() { }
    static int eligibility(Path input, Path dir, double threshold, List<String> warnings) throws IOException {
        MixerArchitecture.nonnegative(threshold,"threshold");
        String basic = "trait\tn_eff\th2\toverride_reason";
        String published = "trait\tn_eff\th2\treported_product\toverride_reason";
        Set<String> traits = new HashSet<>();
        int exceptions = 0, discordant = 0;
        try (var in=FollowupSupport.textReader(input); var out=Files.newBufferedWriter(dir.resolve("eligibility.tsv"))) {
            String header = in.readLine();
            boolean direct = published.equals(header);
            if (!direct && !basic.equals(header)) throw new IllegalArgumentException("Expected columns " + basic + " with optional reported_product before override_reason");
            out.write("trait\tn_eff\th2\tcomputed_product\treported_product\tdecision_product\tthreshold\tthreshold_pass\tselected\toverride_reason\n");
            for (String line; (line=in.readLine())!=null;) {
                String[] f=line.split("\t",-1);
                if (f.length!=(direct?5:4) || f[0].isBlank() || !traits.add(f[0]))
                    throw new IllegalArgumentException("Malformed or duplicate eligibility row: " + line);
                double n=FollowupSupport.finite(f[1],"n_eff"), h=MixerArchitecture.nonnegative(Double.parseDouble(f[2]),"h2");
                if (n<=0) throw new IllegalArgumentException("n_eff must be positive");
                double product=FollowupSupport.finite(Double.toString(n*h),"computed product");
                String reported=direct?f[3]:"", reason=f[f.length-1];
                double chosen=reported.isBlank()?product:MixerArchitecture.nonnegative(Double.parseDouble(reported),"reported product");
                boolean pass=chosen>threshold, override=!reason.isBlank();
                if (pass!=(product>threshold)) discordant++;
                if (!pass && override) exceptions++;
                FollowupSupport.row(out,new String[]{f[0],f[1],f[2],Double.toString(product),reported,Double.toString(chosen),
                        Double.toString(threshold),Boolean.toString(pass),Boolean.toString(pass||override),reason});
            }
        }
        if (traits.isEmpty()) throw new IllegalArgumentException("Empty eligibility table");
        if (discordant>0) warnings.add("For "+discordant+" traits the published product and product of the supplied marginals fall on different sides of the threshold. The decision uses the published product.");
        if (exceptions>0) warnings.add(exceptions+" traits passed by explicit exception. Inspect override_reason before interpreting these fits.");
        return traits.size();
    }

    static int overlap(Path input, Path dir, List<String> warnings) throws IOException {
        String header="trait1\ttrait2\tunique1\tunique2\tshared\trho_beta";
        Set<List<String>> pairs=new HashSet<>();
        int degenerate=0;
        try (var in=FollowupSupport.textReader(input); var out=Files.newBufferedWriter(dir.resolve("overlap.tsv"))) {
            if (!header.equals(in.readLine())) throw new IllegalArgumentException("Expected "+header);
            out.write(header+"\ttotal1\ttotal2\tdice\trg\tfraction_concordant_within_shared\tshared_over_trait1\tshared_over_trait2\n");
            for (String line; (line=in.readLine())!=null;) {
                String[] f=line.split("\t",-1);
                if (f.length!=6 || f[0].isBlank() || f[1].isBlank() || f[0].equals(f[1]))
                    throw new IllegalArgumentException("Invalid trait pair: "+line);
                var pair=f[0].compareTo(f[1])<0?List.of(f[0],f[1]):List.of(f[1],f[0]);
                if (!pairs.add(pair)) throw new IllegalArgumentException("Duplicate trait pair: "+pair);
                var o=MixerArchitecture.overlap(Double.parseDouble(f[2]),Double.parseDouble(f[3]),Double.parseDouble(f[4]),Double.parseDouble(f[5]));
                if (o.total1()==0 || o.total2()==0) degenerate++;
                out.write(line+"\t"+o.total1()+"\t"+o.total2()+"\t"+o.dice()+"\t"+o.rg()+"\t"+o.concordant()+"\t"+o.sharedOverTrait1()+"\t"+o.sharedOverTrait2()+"\n");
            }
        }
        if (pairs.isEmpty()) throw new IllegalArgumentException("Empty overlap table");
        if (degenerate>0) warnings.add("Zero marginal components left ratios undefined for "+degenerate+" pairs. Inspect total1 and total2.");
        return pairs.size();
    }
}
