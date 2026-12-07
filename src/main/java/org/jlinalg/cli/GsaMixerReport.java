/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.math.*;
import java.nio.file.*;
import java.util.*;

/** The v2.1.1 process_gsa_mixer_output.py ST5, ST7 and ST9 transformations. */
final class GsaMixerReport {
    private static final List<String> ORDER = List.of("GO","GENE","NGENES","enrich","se_enrich","MIXER_AIC","loglike_diff","loglike_df",
            "MIXER_P","MIXER_Q","MIXER_FDR","MAGMA_P","MAGMA_RANK","h2","se_h2","h2_frac","se_h2_frac","h2_base_frac","se_h2_base_frac",
            "excl_GENE","excl_enrich","se_excl_enrich","GENE_LIST");
    private static final Set<String> H2 = Set.of("h2","se_h2","h2_frac","se_h2_frac","h2_base_frac","se_h2_base_frac");
    private static final Set<String> SCORE = Set.of("MIXER_AIC","loglike_diff","enrich","se_enrich","excl_enrich","se_excl_enrich");
    private static final Set<String> P = Set.of("MAGMA_P","MIXER_P","MIXER_Q","MIXER_FDR");

    private static final class LeaveOut {
        final List<String> genes = new ArrayList<>();
        double smallest = Double.NaN;
        String selected = "", error = "";
        void add(String gene, double estimate, String se) {
            genes.add(gene);
            if (!Double.isNaN(estimate) && (Double.isNaN(smallest) || estimate < smallest)) {
                smallest = estimate; selected = gene; error = se;
            }
        }
    }

    private GsaMixerReport() { }

    static boolean isGoSet(String name) {
        return !name.contains("_excl_") && (name.startsWith("GOMF_") || name.startsWith("GOBP_") || name.startsWith("GOCC_") || name.startsWith("SYNGO_"));
    }

    static Map<String,List<Double>> magma(Path source, String key) throws IOException {
        var result = new LinkedHashMap<String,List<Double>>();
        try (var t = new GsaMixerTable(source,true)) {
            t.require(key,"P");
            while (t.next()) result.computeIfAbsent(t.get(key),k -> new ArrayList<>()).add(GsaMixerTable.probability(t.get("P")));
        }
        if (result.isEmpty()) throw new IllegalArgumentException("No MAGMA results in " + source);
        return result;
    }

    static void run(Map<String,String> opts, Path dir, Map<String,Object> manifest, List<String> warnings) throws IOException {
        var magmaSets = magma(GsaMixerNative.input(opts,"magma-sets"),"FULL_NAME");
        var magmaGenes = magma(GsaMixerNative.input(opts,"magma-genes"),"GENE");
        String mode = opts.getOrDefault("prune-mode","original");
        if (!Set.of("original","listed").contains(mode)) throw new IllegalArgumentException("--prune-mode must be original or listed");
        Set<String> excluded = new HashSet<>();
        if (opts.containsKey("pruned")) {
            Path path = GsaMixerNative.input(opts,"pruned");
            if (mode.equals("listed")) excluded.addAll(GsaMixerSelect.readNames(path));
            else {
                // Source passes a DataFrame to Series.isin: iterating the DataFrame yields its column names.
                try (var t = new GsaMixerTable(path,false)) { excluded.addAll(t.columns()); }
                warnings.add("The tagged original applies column names from the pruning file as exclusion labels. Use --prune-mode listed to exclude the identifiers on its data lines.");
            }
        }
        List<Map<String,String>> model = new ArrayList<>();
        Map<String,LeaveOut> leaveOut = new HashMap<>();
        Set<String> inputColumns = new LinkedHashSet<>();
        double total = Double.NaN, baseTotal = Double.NaN;
        boolean coding = false;
        try (var t = new GsaMixerTable(GsaMixerNative.input(opts,"enrichment"),false)) {
            t.require("GO","NGENES","h2","h2_base","enrich","loglike_diff","loglike_df");
            String seH = t.column("se_h2","h2_std"), seE = t.column("se_enrich","enrich_std");
            for (String c : t.columns()) inputColumns.add(canonical(c));
            while (t.next()) {
                String name = t.get("GO");
                if (name.isBlank()) throw t.invalid("Empty GO identifier");
                int sep = name.indexOf("_excl_");
                if (sep >= 0) {
                    if (sep == 0 || sep + 6 == name.length() || name.indexOf("_excl_",sep+6) >= 0) throw t.invalid("Malformed leave-one-gene-out label " + name);
                    leaveOut.computeIfAbsent(name.substring(0,sep),k -> new LeaveOut()).add(name.substring(sep+6),t.number("enrich"),t.get(seE));
                } else if (name.equals("coding_genes")) {
                    if (!coding) { total = t.number("h2"); baseTotal = t.number("h2_base"); coding = true; }
                } else if (!name.equals("base")) {
                    var row = new LinkedHashMap<String,String>();
                    for (String c : t.columns()) row.put(canonical(c),t.get(c));
                    row.put("se_h2",t.get(seH));
                    if (!row.containsKey("MIXER_AIC"))
                        row.put("MIXER_AIC",Double.toString(2 * (t.number("loglike_diff") - t.number("loglike_df"))));
                    model.add(row);
                }
            }
        }
        if (!coding) throw new IllegalArgumentException("Missing coding_genes row required by the original report");
        if (total == 0 || baseTotal == 0 || !Double.isFinite(total) || !Double.isFinite(baseTotal))
            warnings.add("The coding_genes full or baseline h² denominator is zero or nonfinite. Inspect normalized fractions before using them.");
        var st5 = new ArrayList<Map<String,String>>(); var st7 = new ArrayList<Map<String,String>>(); var st9 = new ArrayList<Map<String,String>>();
        int pruned = 0;
        for (var r : model) {
            String name = r.get("GO");
            r.put("h2_frac",Double.toString(number(r,"h2") / total));
            r.put("se_h2_frac",Double.toString(number(r,"se_h2") / total));
            r.put("h2_base_frac",Double.toString(number(r,"h2_base") / baseTotal));
            r.remove("h2_base"); r.remove("snps");
            boolean set = isGoSet(name);
            if (set && (excluded.contains(name) || !(number(r,"NGENES") >= 5))) { pruned++; continue; }
            if (set) {
                LeaveOut loo = leaveOut.get(name);
                if (loo != null) {
                    loo.genes.sort(Comparator.naturalOrder());
                    r.put("GENE_LIST",String.join(" ",loo.genes));
                    r.put("excl_GENE",loo.selected);
                    r.put("excl_enrich",Double.toString(loo.smallest));
                    r.put("se_excl_enrich",loo.error);
                }
            } else {
                r.remove("GO"); r.remove("NGENES"); r.put("GENE",name);
            }
            for (double p : (set ? magmaSets : magmaGenes).getOrDefault(name,List.of(Double.NaN))) {
                var joined = new LinkedHashMap<>(r);
                joined.put("MAGMA_P",Double.toString(p));
                if (set && p < 0.05 / magmaSets.size()) st5.add(joined);
                if (number(r,"MIXER_AIC") > 0) (set ? st7 : st9).add(joined);
            }
        }
        st5.sort(Comparator.comparingDouble(row -> number(row,"MAGMA_P")));
        for (int i = 0; i < st5.size(); i++) st5.get(i).put("MAGMA_RANK",Integer.toString(i+1));
        inputColumns.removeAll(List.of("h2_base","snps"));
        var setCols = new LinkedHashSet<>(inputColumns);
        setCols.addAll(List.of("MIXER_AIC","MAGMA_P","h2_frac","se_h2_frac","h2_base_frac","excl_GENE","excl_enrich","se_excl_enrich","GENE_LIST"));
        var cols5 = new LinkedHashSet<>(setCols); cols5.add("MAGMA_RANK"); cols5.removeAll(List.of("h2","se_h2","MIXER_AIC","loglike_diff","loglike_df"));
        var cols7 = new LinkedHashSet<>(setCols); cols7.removeAll(List.of("h2","se_h2","MAGMA_P"));
        var cols9 = new LinkedHashSet<>(inputColumns); cols9.removeAll(List.of("GO","NGENES","MAGMA_P")); cols9.addAll(List.of("GENE","MIXER_AIC","h2_frac","se_h2_frac","h2_base_frac"));
        sheet(dir,"ST5",cols5,st5,"enrich"); sheet(dir,"ST7",cols7,st7,"enrich"); sheet(dir,"ST9",cols9,st9,"MIXER_AIC");
        GsaMixerWorkbook.write(dir);
        if (st5.isEmpty()) warnings.add("No gene set passed the MAGMA Bonferroni threshold.");
        manifest.put("tested_magma_sets",magmaSets.size()); manifest.put("prune_mode",mode); manifest.put("sets_pruned_or_below_five_genes",pruned);
        manifest.put("ST5_rows",st5.size()); manifest.put("ST7_rows",st7.size()); manifest.put("ST9_rows",st9.size());
    }

    private static String canonical(String c) {
        return switch (c) { case "h2_std" -> "se_h2"; case "enrich_std" -> "se_enrich"; case "loglike_aic" -> "MIXER_AIC"; default -> c; };
    }

    private static double number(Map<String,String> row, String c) { return GsaMixerTable.numberValue(row.getOrDefault(c,"")); }

    private static void sheet(Path dir, String name, Set<String> columns, List<Map<String,String>> rows, String sort) throws IOException {
        var header = new LinkedHashSet<>(ORDER);
        header.retainAll(columns); header.addAll(columns);
        rows.sort(Comparator.comparingDouble(r -> Double.isNaN(number(r,sort)) ? Double.POSITIVE_INFINITY : -number(r,sort)));
        try (var out = Files.newBufferedWriter(dir.resolve(name + ".tsv"))) {
            FollowupSupport.row(out,header.toArray(String[]::new));
            for (var r : rows) {
                String[] cells = new String[header.size()];
                int i = 0;
                for (String c : header) cells[i++] = format(c,r.getOrDefault(c,""));
                FollowupSupport.row(out,cells);
            }
        }
    }

    private static String format(String c, String value) {
        if (value.isBlank() || value.equalsIgnoreCase("nan")) return "";
        if (H2.contains(c) || SCORE.contains(c) || P.contains(c)) {
            double x = GsaMixerTable.numberValue(value);
            if (Double.isNaN(x)) return "";
            if (!Double.isFinite(x)) return x > 0 ? "inf" : "-inf";
            if (P.contains(c)) return String.format(Locale.ROOT,"%.2e",x);
            int digits = H2.contains(c) ? 6 : 2;
            var bd = new BigDecimal(Math.abs(x)).setScale(digits,RoundingMode.HALF_EVEN);
            String sign = Double.doubleToRawLongBits(x) < 0 ? "-" : "";
            return sign + String.format(Locale.ROOT,"%," + "." + digits + "f",bd);
        }
        if (c.equals("NGENES") || c.equals("loglike_df")) {
            double x = GsaMixerTable.numberValue(value);
            if (Double.isFinite(x) && x == Math.rint(x)) return Long.toString((long)x);
        }
        return value;
    }
}
