/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;

final class GsaMixerPartition {
    private static final String[] HEADER = {"GO","NGENES","h2","se_h2","h2_base","h2_frac","se_h2_frac","h2_base_frac","enrich","se_enrich","snps"};
    private GsaMixerPartition() { }

    static void run(Map<String,String> options, Path dir, Map<String,Object> manifest, List<String> warnings) throws IOException {
        int padding = FollowupSupport.integer(options,"extend-bp",10000,0,1_000_000_000);
        var regions = new GsaMixerRegions(GsaMixerNative.input(options,"sets"),padding);
        var excluded = excluded(options.getOrDefault("exclude-ranges","[]"));
        int drawCount;
        long variants = 0, masked = 0;
        try (var full = table(options,"full-snps"); var base = table(options,"baseline-snps");
             var bim = FollowupSupport.textReader(GsaMixerNative.input(options,"bim"));
             var draws = options.containsKey("draws") ? table(options,"draws") : null) {
            full.require("chrnumvec","h2vec","mafvec");
            base.require("chrnumvec","h2vec","mafvec");
            List<String> drawColumns = new ArrayList<>();
            if (draws != null) {
                draws.require("SNP");
                drawColumns.addAll(draws.columns());
                drawColumns.remove("SNP");
                if (drawColumns.isEmpty()) throw draws.invalid("Expected at least one posterior h2 draw after SNP");
            }
            drawCount = drawColumns.size();
            float[] posterior = new float[drawCount];
            for (String line; (line = bim.readLine()) != null;) {
                if (line.isBlank()) continue;
                String[] fields = line.strip().split("\\s+");
                if (fields.length != 6) throw new IllegalArgumentException("Expected six BIM fields at variant " + (variants + 1));
                if (!full.next() || !base.next() || (draws != null && !draws.next()))
                    throw new IllegalArgumentException("BIM and model input lengths differ at " + fields[1]);
                int chr = GsaMixerRegions.chromosome(fields[0]);
                checkModel(full,chr,fields[1]);
                checkModel(base,chr,fields[1]);
                long coordinate = chr * GsaMixerRegions.OFFSET + GsaMixerRegions.position(fields[3]);
                double maf = full.number("mafvec");
                if (!(maf >= 0 && maf <= 1) || base.number("mafvec") != maf)
                    throw full.invalid("MAF missing, invalid or inconsistent between models at " + fields[1]);
                double h2 = finite(full,"h2vec"), h2Base = finite(base,"h2vec");
                boolean mask = false;
                for (var range : excluded) {
                    if (coordinate >= range.start() && coordinate < range.end()) { mask = true; break; }
                }
                if (mask) masked++;
                if (draws != null) {
                    if (!draws.get("SNP").equals(fields[1])) throw draws.invalid("Draw and BIM SNP differ at " + fields[1]);
                    for (int i = 0; i < drawCount; i++) {
                        float value = (float)finite(draws,drawColumns.get(i));
                        posterior[i] = mask ? 0f : value;
                    }
                }
                float alleleFrequency = (float)maf;
                float heterozygosity = 2f * alleleFrequency * (1f - alleleFrequency);
                for (var group : regions.memberships(coordinate))
                    group.accumulate(chr,mask ? 0f : (float)h2,h2Base,heterozygosity,posterior);
                variants++;
            }
            if (full.next() || base.next() || (draws != null && draws.next()))
                throw new IllegalArgumentException("The model or posterior draw file has rows beyond the BIM");
            if (variants == 0) throw new IllegalArgumentException("Empty BIM");
            regions.finish(drawCount);
        }
        String requested = options.getOrDefault("all-genes","coding_genes");
        String reference = regions.groups.containsKey(requested) ? requested : "base";
        if (!reference.equals(requested)) warnings.add("Reference set " + requested + " is absent. The original fallback uses the intergenic base category.");
        if (drawCount == 0) warnings.add("Posterior per-SNP h² draws were unavailable. SE columns are undefined. Supply --draws to estimate uncertainty.");
        double[] total = regions.groups.get(reference).sum;
        int undefined = 0;
        try (var output = Files.newBufferedWriter(dir.resolve("partition.tsv"))) {
            FollowupSupport.row(output,HEADER);
            for (var entry : regions.groups.entrySet()) {
                GsaMixerRegions.Group group = entry.getValue();
                double[] h = group.sum;
                double se = populationSd(h,3);
                double frac = h[0] / total[0], baseFrac = h[1] / total[1], seFrac = se / total[0];
                double enrich = frac / baseFrac;
                if (!Double.isFinite(enrich)) undefined++;
                FollowupSupport.row(output,new String[]{entry.getKey(),entry.getKey().equals("base") ? "" : Long.toString(group.geneRows),
                    str(h[0]),str(se),str(h[1]),str(frac),str(seFrac),str(baseFrac),str(enrich),str(seFrac / baseFrac),str(h[2])});
            }
        }
        if (undefined > 0) warnings.add(undefined + " categories have nonfinite enrichment. Inspect full and baseline h² and their reference totals before interpreting them.");
        manifest.put("variants",variants); manifest.put("masked_full_model_variants",masked);
        manifest.put("reference_set",reference); manifest.put("gene_window_bp",padding);
        manifest.put("posterior_draws",drawCount); manifest.put("categories",regions.groups.size());
    }

    private static String str(double value) { return Double.toString(value); }
    private static GsaMixerTable table(Map<String,String> opts, String name) throws IOException {
        return new GsaMixerTable(GsaMixerNative.input(opts,name),false);
    }
    private static void checkModel(GsaMixerTable model, int chr, String snp) {
        if (GsaMixerRegions.chromosome(model.get("chrnumvec")) != chr || (model.has("SNP") && !model.get("SNP").equals(snp)))
            throw model.invalid("Model and BIM reference order disagree at " + snp);
    }
    private static double finite(GsaMixerTable t, String column) {
        double v = t.number(column);
        if (!Double.isFinite(v)) throw t.invalid("Nonfinite model input in " + column);
        return v;
    }
    private static double populationSd(double[] values, int offset) {
        if (values.length == offset) return Double.NaN;
        double mean = 0, ss = 0;
        for (int i = offset; i < values.length; i++) {
            double delta = values[i] - mean;
            mean += delta / (i-offset+1);
            ss += delta * (values[i] - mean);
        }
        return Math.sqrt(ss / (values.length-offset));
    }
    private static List<GsaMixerRegions.Span> excluded(String input) {
        var ranges = new ArrayList<GsaMixerRegions.Span>();
        for (String raw : input.split(",")) {
            String s = raw.strip().toUpperCase(Locale.ROOT).replace("CHR","");
            if (s.equals("[]") || s.isEmpty()) continue;
            if (s.equals("MHC")) s = "6:25-35MB";
            if (s.equals("APOE")) s = "19:45-46MB";
            long factor = s.endsWith("KB") ? 1000 : s.endsWith("MB") ? 1_000_000 : 1;
            if (factor > 1) s = s.substring(0,s.length()-2);
            String[] f = s.split("[:-]",-1);
            if (f.length != 3) throw new IllegalArgumentException("Invalid excluded range " + raw);
            long offset = GsaMixerRegions.chromosome(f[0]) * GsaMixerRegions.OFFSET;
            long start = Math.multiplyExact(GsaMixerRegions.position(f[1]),factor);
            long end = Math.multiplyExact(GsaMixerRegions.position(f[2]),factor);
            if (end < start || end >= GsaMixerRegions.OFFSET) throw new IllegalArgumentException("Invalid excluded range " + raw);
            ranges.add(new GsaMixerRegions.Span(offset + start,offset + end + 1));
        }
        return ranges;
    }
}
