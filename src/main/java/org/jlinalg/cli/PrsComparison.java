/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Path;
import java.util.*;
import org.apache.commons.csv.CSVRecord;
import static org.jlinalg.cli.AnalysisFileSupport.*;

/** Compare validation statistics for several score models on the same traits. */
final class PrsComparison {
    private PrsComparison() {}

    static final String HELP = """
            prs-validation compare --input TSV --models BASE,ALT[,ALT...] --out NEW
              Supply panel, metric, trait, model, estimate. Use auc, r2 or partial_r2 as fractions.
              Compare only matched traits in a common validation cohort and adjustment panel.
              Include every requested model once per trait. Missing rows and NA skip the trait
              for all models in that panel and metric. Check ranks.tsv for the reason.
              models.tsv reports average ranks and wins. pairs.tsv reports all later minus earlier
              contrasts, paired t tests across traits, and mean ratios over positive baselines.
              Inspect WARNINGS.md. Overlapping traits can invalidate the nominal t reference.
              SKIP3 means restore missing inputs. After FAIL2 correct the data and choose a new folder.
              See docs/literature/prs-comparison.md for R037 and interpretation.
            """;

    private record Group(String panel, String metric) {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        var options = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),Set.of("input","models","out"));
        return VariantScoreAnalysis.execute("prs-validation","compare",options,out,err,
                (dir,manifest,warnings) -> analyze(options,dir,manifest,warnings));
    }

    private static String label(String s, String name) throws IOException {
        if (s.isBlank() || s.equals("NA") || !s.equals(s.strip()) || s.chars().anyMatch(Character::isISOControl))
            throw new IOException("Invalid " + name + ". Supply an exact, nonempty label");
        return s;
    }

    private static double value(CSVRecord row) throws IOException {
        String s = field(row,"estimate");
        if (s.equals("NA")) return Double.NaN;
        if (s.matches("[-+0-9.eE]+")) {
            double x = number(s,"estimate");
            if (x >= 0 && x <= 1 && (x != 0 || new java.math.BigDecimal(s).signum() == 0))
                return x == 0 ? 0 : x;
        }
        throw new IOException("Use fractions in [0,1] or NA at row " + row.getRecordNumber());
    }

    private static void analyze(Map<String,String> options, Path dir, Map<String,Object> manifest, List<String> warnings)
            throws IOException {
        var names = List.of(FollowupSupport.required(options,"models").split(",",-1));
        Map<String,Integer> index = new LinkedHashMap<>();
        for (String model : names) {
            if (index.put(label(model,"model"),index.size()) != null)
                throw new IOException("Duplicate model in --models");
        }
        if (names.size()<2) throw new IOException("Supply at least two models in comparison order");
        Pin pin = input(options,"input");
        var panels = new LinkedHashMap<Group,PrsPanel>();
        int records = 0;
        try (var table = open(pin.path(),"panel","metric","trait","model","estimate")) {
            for (var row : table) {
                String panel = label(field(row,"panel"),"panel"), trait = label(field(row,"trait"),"trait");
                String metric = field(row,"metric"), model = field(row,"model");
                if (!Set.of("auc","r2","partial_r2").contains(metric))
                    throw new IOException("Expected auc, r2 or partial_r2 at row " + row.getRecordNumber());
                Integer col = index.get(model);
                if (col == null) throw new IOException("Model " + model + " missing from --models");
                panels.computeIfAbsent(new Group(panel,metric), g -> new PrsPanel(panel,metric,names))
                        .put(trait,col,value(row));
                records++;
            }
        }
        if (records == 0) throw new IOException("Supply one or more traits with validation estimates");
        pin.check();
        int excluded = 0, included = 0;
        try (var ranks = VariantScoreAnalysis.output(dir,"ranks.tsv",PrsPanel.RANKS.split(" "));
             var models = VariantScoreAnalysis.output(dir,"models.tsv",PrsPanel.MODELS.split(" "));
             var pairs = VariantScoreAnalysis.output(dir,"pairs.tsv",PrsPanel.PAIRS.split(" "))) {
            for (PrsPanel group : panels.values()) {
                group.write(ranks,models,pairs,warnings);
                excluded += group.skipped();
                included += group.count();
            }
        }
        manifest.put("input_sha256",pin.sha256());
        manifest.put("model_order",names);
        manifest.put("records",records);
        manifest.put("panels_by_metric",panels.size());
        manifest.put("complete_traits_by_panel",included);
        manifest.put("skipped_traits_by_panel",excluded);
        if (excluded>0) warnings.add("SKIPPED " + excluded
                + " incomplete traits across panels. Restore missing rows or estimates identified in ranks.tsv.");
        warnings.add("Confirm matching trait definitions, validation samples, adjustment sets and scales."
                + " Each paired t test uses traits as independent observations. Correlated traits may violate this"
                + " assumption. P values are nominal and intervals describe the mean difference across traits."
                + " For paired participant-level AUC inference use prs-validation evaluate with predictions.");
    }
}
