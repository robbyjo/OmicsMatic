/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.Path;
import java.util.*;
import org.apache.commons.csv.CSVFormat;
import org.jlinalg.cli.VariantScoreAnalysis.TableWriter;

/** Native REMETA 0.9.0 merge and a separate replay of P127 Supplementary Table 1. */
public final class RemetaMerge {
    private RemetaMerge() {}
    private static final String HELP = """
            remeta score --studies TSV --trait NAME --set-list FILE --anno-file FILE --mask-def FILE --out NEW
              Compute quantitative burden, SKAT, SKATO-ACAT, ACATV and GENE_P from cohort HTPv4 scores
              and ld-deflate text. See remeta score --help and docs/literature/remeta-score.md.
            remeta merge --htp FILE [FILE ...] --genep-def GROUPS --out NEW
              Supply position-sorted HTPv4 tables (.gz accepted). GROUPS lines: group mask1,mask2
              Optional: --include-sbat true, --burden-model NAME, --acatv-model NAME, --skato-model NAME.
              Results combine masks within test and then tests within gene, trait, cohort and group.
              Check results.tsv, merged.htp.tsv.gz, analysis-status.json and WARNINGS.md.
            remeta merge --p127 TABLE.csv --out NEW
              Recompute GENE_P from published family P values and compare both study columns.
              This does not calculate association scores or fit a conditional model.
            Use susie-tools condition-list to select conditioning IDs from supplied credible sets.
            SKIP3 restore missing files. FAIL2 resolve the reported issue and retry in a new directory.
            See docs/literature/remeta/README.md for data requirements and validation limits.
            """;
    private static final Set<String> OPTIONS = Set.of("genep-def","include-sbat","burden-model",
            "acatv-model","skato-model","out","p127");
    private static final List<String> FAMILY = List.of("ACATV-ACAT","BURDEN-ACAT","SKATO-ACAT");

    public static int run(String[] args, PrintStream out, PrintStream err) {
        try {
            var flags = Arrays.stream(args).filter(x -> !x.equals("--no-log") && !x.equals("--no-config")).toList();
            if (!flags.isEmpty() && flags.get(0).equals("score"))
                return RemetaScores.run(flags.subList(1, flags.size()), out, err);
            if (flags.isEmpty() || flags.contains("--help") || flags.contains("-h")) {
                out.print(HELP);
                return 0;
            }
            if (!flags.get(0).equals("merge")) throw new IllegalArgumentException("Use remeta score or remeta merge");
            var inputs = new ArrayList<String>();
            var options = new ArrayList<String>();
            for (int i = 1; i < flags.size(); i++) {
                if (!flags.get(i).equals("--htp")) { options.add(flags.get(i)); continue; }
                int start = inputs.size();
                while (i+1 < flags.size() && !flags.get(i+1).startsWith("--")) inputs.add(flags.get(++i));
                if (start == inputs.size()) throw new IllegalArgumentException("--htp requires files");
            }
            var opts = FollowupSupport.options(options.toArray(String[]::new),OPTIONS);
            for (int i = 0; i < inputs.size(); i++) opts.put("htp"+(i+1),inputs.get(i));
            return VariantScoreAnalysis.execute("remeta","merge",opts,out,err,(dir,manifest,warnings) -> {
                manifest.put("reference","REMETA v0.9.0");
                try (var table = VariantScoreAnalysis.output(dir,"results.tsv","gene","trait","cohort",
                        "group","model","n_inputs","p","log10p","reported_p","delta_log10p","chr","pos")) {
                    if (opts.containsKey("p127")) {
                        if (opts.size() != 2) throw new IOException("Use --p127 and --out alone");
                        article(opts,table,manifest,warnings);
                    } else {
                        if (inputs.isEmpty()) throw new IOException("Supply --htp files or --p127");
                        RemetaHtp.merge(opts,inputs.size(),dir,table,manifest,warnings);
                    }
                }
            });
        } catch (IllegalArgumentException e) {
            err.println("FAIL2. " + e.getMessage() + ". See remeta merge --help.");
            return 2;
        }
    }

    private record Key(String gene, String trait, String cohort) {}
    private record Published(String raw, double log) {}

    private static void article(Map<String,String> opts, TableWriter table, Map<String,Object> manifest,
                                List<String> warnings) throws IOException {
        var pin = PhmTables.input(opts,"p127");
        var all = new LinkedHashMap<Key,Map<String,Published>>();
        try (var input = FollowupSupport.textReader(pin.path());
             var records = CSVFormat.DEFAULT.builder().setHeader().setSkipHeaderRecord(true).get().parse(input)) {
            if (!records.getHeaderNames().equals(List.of("Name","Trait","Model","Pval.remeta","Pval.standard")))
                throw new IOException("Expected the five columns of P127 Supplementary Table 1");
            for (var row : records) {
                String gene = PhmTables.field(row,"Name"), trait = PhmTables.field(row,"Trait");
                String model = PhmTables.field(row,"Model");
                if (!FAMILY.contains(model) && !model.equals("GENE_P"))
                    throw new IOException("Unknown Table 1 model " + model);
                for (String cohort : List.of("remeta","standard")) {
                    var key = new Key(gene,trait,cohort);
                    var tests = all.computeIfAbsent(key,k -> new HashMap<>());
                    String raw = PhmTables.field(row,"Pval."+cohort);
                    if (tests.putIfAbsent(model,new Published(raw,RemetaAcat.read(raw,""))) != null)
                        throw new IOException("Duplicate " + model + " for " + key);
                }
            }
        }
        if (all.isEmpty()) throw new IOException("Supply at least one complete gene and trait");
        int differences = 0;
        for (var entry : all.entrySet()) {
            var key = entry.getKey();
            var tests = entry.getValue();
            if (tests.size() != 4) throw new IOException("Incomplete family or missing reported GENE_P for " + key);
            double log = RemetaAcat.combine(FAMILY.stream().map(m -> tests.get(m).log).toList());
            Published original = tests.get("GENE_P");
            double delta = log-original.log;
            if (Math.abs(delta) > 1e-4) differences++;
            table.printRecord(key.gene,key.trait,key.cohort,"P127","GENE_P",FAMILY.size(),
                    RemetaAcat.probability(log),log,original.raw,delta,".",".");
        }
        pin.check();
        manifest.put("article_sha256",pin.sha256());
        manifest.put("gene_trait_pairs",all.size()/2);
        manifest.put("abs_delta_log10p_above_1e_4",differences);
        if (differences > 0) warnings.add(differences + " recomputed values differ by more than 0.0001 on the "
                + "-log10(P) scale. Preserve the reported values and inspect the original full-precision inputs.");
    }
}
