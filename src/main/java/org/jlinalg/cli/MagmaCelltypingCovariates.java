/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashMap;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Locale;
import java.util.Map;

/** Human CTD gene-property and top-decile gene-set inputs for MAGMA.Celltyping 2.0.15. */
final class MagmaCelltypingCovariates {
    private MagmaCelltypingCovariates() {}

    private record Gene(String symbol, String entrez) {}

    private static List<Gene> mappedGenes(Path path, MagmaSpecificityMatrix matrix,
                                          List<String> warnings) throws IOException {
        var seenSymbols = new HashSet<String>();
        var seenEntrez = new HashSet<String>();
        var mapped = new ArrayList<Gene>();
        int duplicateSymbols = 0, duplicateEntrez = 0;
        try (var reader = FollowupSupport.textReader(path)) {
            String header = reader.readLine();
            var fields = header == null ? List.<String>of() : List.of(header.split("\t",-1));
            int symbol = fields.indexOf("hgnc_symbol"), entrez = fields.indexOf("entrez");
            if (symbol < 0 || entrez < 0 || fields.size() != new HashSet<>(fields).size())
                throw new IOException("The gene map needs distinct hgnc_symbol and entrez columns");
            for (String line; (line = reader.readLine()) != null;) {
                String[] row = line.split("\t",-1);
                if (row.length != fields.size()) throw new IOException("Invalid gene map row in " + path);
                if (!matrix.geneRows().containsKey(row[symbol])) continue;
                if (!seenSymbols.add(row[symbol])) { duplicateSymbols++; continue; }
                if (row[entrez].isBlank() || row[entrez].equals("NA")) throw new IOException("Missing mapped Entrez ID for " + row[symbol]);
                if (!seenEntrez.add(row[entrez])) { duplicateEntrez++; continue; }
                mapped.add(new Gene(row[symbol],row[entrez]));
            }
        }
        if (mapped.size() < 100) throw new IOException("Fewer than 100 unique genes mapped to human Entrez IDs. Check species, HGNC row labels and gene map");
        if (duplicateSymbols+duplicateEntrez > 0) warnings.add("Kept the first mapping in source order for "
                + duplicateSymbols + " duplicate symbol rows and " + duplicateEntrez + " duplicate Entrez rows.");
        int missing = matrix.geneRows().size()-seenSymbols.size();
        if (missing > 0) warnings.add(missing + " matrix genes have no supplied HGNC mapping and were excluded. Verify the mapping version.");
        return mapped;
    }

    private static List<Integer> writeCovariates(Path path, MagmaSpecificityMatrix matrix, List<Gene> genes,
                                                  List<String> warnings) throws IOException {
        var columns = new ArrayList<Integer>();
        var removed = new ArrayList<String>();
        var seen = new HashSet<String>();
        seen.add("ENTREZ");
        for (int col=0; col<matrix.cells().size(); col++) {
            String cell = matrix.cells().get(col);
            if (seen.add(cell.toUpperCase(Locale.ROOT))) columns.add(col);
            else removed.add(cell);
        }
        if (!removed.isEmpty()) warnings.add("Dropped case-insensitive duplicate covariate columns: " + String.join(", ",removed) + ". Review CTD labels.");
        try (var writer = Files.newBufferedWriter(path)) {
            writer.write("entrez");
            for (int col : columns) writer.write("\t" + matrix.cells().get(col));
            writer.write("\n");
            for (Gene gene : genes) {
                writer.write(gene.entrez());
                double[] row = matrix.data()[matrix.geneRows().get(gene.symbol())];
                for (int col : columns) writer.write("\t" + (int)row[col]);
                writer.write("\n");
            }
        }
        return columns;
    }

    private static int writeSets(Path path, MagmaSpecificityMatrix deciles, List<Gene> genes) throws IOException {
        int entries = 0;
        // EWCE::fix_celltype_names also processes the first label, "entrez".
        var counts = new HashMap<String,Integer>();
        counts.put("entrez",1);
        try (var writer = Files.newBufferedWriter(path)) {
            for (int col=0; col<deciles.cells().size(); col++) {
                String base = deciles.cells().get(col).replaceAll("[-. /]","_").replaceAll("_+","_");
                int count = counts.getOrDefault(base,0);
                writer.write(count == 0 ? base : base + "." + count);
                counts.put(base,count+1);
                for (Gene gene : genes) {
                    if (deciles.data()[deciles.geneRows().get(gene.symbol())][col] == 10) {
                        writer.write(" " + gene.entrez());
                        entries++;
                    }
                }
                writer.write("\n");
            }
        }
        return entries;
    }

    static Map<String,Object> run(Map<String,String> opts, Path out, Map<String,String> hashes,
                                  List<String> warnings) throws IOException {
        int bins = FollowupSupport.integer(opts,"bins",40,2,10000);
        boolean raw = opts.containsKey("specificity");
        if (raw && (opts.containsKey("quantiles") || opts.containsKey("deciles")) ||
                !raw && !(opts.containsKey("quantiles") && opts.containsKey("deciles")))
            throw new IOException("Supply --specificity or both --quantiles and --deciles");
        MagmaSpecificityMatrix quantiles, deciles;
        if (raw) {
            var specificity = MagmaSpecificityMatrix.read(MagmaCelltypingNative.input(opts,"specificity",hashes),0);
            quantiles = specificity.binned(bins);
            deciles = bins == 10 ? quantiles : specificity.binned(10);
        } else {
            quantiles = MagmaSpecificityMatrix.read(MagmaCelltypingNative.input(opts,"quantiles",hashes),bins);
            deciles = MagmaSpecificityMatrix.read(MagmaCelltypingNative.input(opts,"deciles",hashes),10);
            if (!quantiles.cells().equals(deciles.cells()) || !quantiles.geneRows().keySet().equals(deciles.geneRows().keySet()))
                throw new IOException("Quantile and decile matrices must have the same genes and ordered cell-type labels");
        }
        quantiles.reportSparse(bins,warnings);
        if (deciles != quantiles) deciles.reportSparse(10,warnings);
        var genes = mappedGenes(MagmaCelltypingNative.input(opts,"gene-map",hashes),quantiles,warnings);
        var columns = writeCovariates(out.resolve("gene-covariates.tsv"),quantiles,genes,warnings);
        int memberships = writeSets(out.resolve("top-decile.sets"),deciles,genes);
        var audit = new LinkedHashMap<String,Object>();
        audit.put("source", "MAGMA.Celltyping 2.0.15");
        audit.put("input_genes",quantiles.geneRows().size());
        audit.put("mapped_genes",genes.size());
        audit.put("covariate_columns",columns.size());
        audit.put("top_decile_sets",deciles.cells().size());
        audit.put("memberships",memberships);
        audit.put("number_of_bins",bins);
        return audit;
    }
}
