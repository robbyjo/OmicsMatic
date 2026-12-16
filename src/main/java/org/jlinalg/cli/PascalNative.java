/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;

final class PascalNative {
    private PascalNative() {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        String op = args.length == 0 ? "" : args[0];
        if (args.length <= 1 || Arrays.asList(args).contains("--help") || Arrays.asList(args).contains("-h")) {
            if (!op.equals("gene-sum")) out.println("pascal pathway --scores GENES.tsv --sets PATHWAYS.gmt --out NEW [--sets-encoding utf-8|iso-8859-1] [--background all|sets] [--fusion-distance-bp BP --meta-scores META.tsv]. Use -1 to disable fusion. Use iso-8859-1 for a supplied Latin-1 library, including the 2012/2013 public BaderLab Reactome GMTs.");
            if (!op.equals("pathway")) out.println("pascal gene-sum --variants GENE_SNPS.tsv --ld GENE_LD.tsv --out NEW. Explicit variant membership and signed genotype correlations.");
            return 0;
        }
        try {
            Set<String> allowed = switch (op) {
                case "pathway" -> Set.of("scores","sets","sets-encoding","out","fusion-distance-bp","meta-scores","background");
                case "gene-sum" -> Set.of("variants","ld","out");
                default -> throw new IOException("Unknown Pascal operation " + op);
            };
            Map<String,String> options = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length), allowed);
            return VariantScoreAnalysis.execute("Pascal",op,options,out,err,(dir,manifest,warnings) -> {
                if (op.equals("pathway")) PascalPathway.run(options,dir,manifest,warnings);
                else PascalGeneSum.run(options,dir,manifest,warnings);
            });
        } catch (Exception ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See pascal --help.");
            return 2;
        }
    }

    static Path input(Map<String,String> options, String key) throws IOException {
        Path p = Path.of(FollowupSupport.required(options,key));
        if (!Files.isRegularFile(p)) throw new VariantScoreAnalysis.Unavailable("Missing --" + key + " file " + p);
        return p;
    }

    static Map<String,Integer> header(String first, String... required) throws IOException {
        if (first == null) throw new IOException("Empty input table");
        String[] fields = first.split("\\t",-1);
        var indexes = new HashMap<String,Integer>();
        for (int i=0;i<fields.length;i++) {
            if (fields[i].isEmpty() || indexes.put(fields[i],i) != null) throw new IOException("Blank or duplicate table header");
        }
        if (!indexes.keySet().containsAll(List.of(required))) throw new IOException("Required columns: " + String.join(", ",required));
        return indexes;
    }
}
