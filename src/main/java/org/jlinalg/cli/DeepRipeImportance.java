/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.*;
import java.util.*;

/** Reproduce the P154 normalization of released split-level mean absolute SHAP values. */
final class DeepRipeImportance {
    private DeepRipeImportance() { }

    static final List<String> FEATURES=List.of(
            "MAF_MB","CADD_raw","sift_score","polyphen_score","Consequence_splice_acceptor_variant",
            "Consequence_splice_donor_variant","Consequence_stop_gained","Consequence_frameshift_variant",
            "Consequence_stop_lost","Consequence_start_lost","Consequence_inframe_insertion","Consequence_inframe_deletion",
            "Consequence_missense_variant","Consequence_protein_altering_variant","Consequence_splice_region_variant",
            "condel_score","DeepSEA_PC_1","DeepSEA_PC_2","DeepSEA_PC_3","DeepSEA_PC_4","DeepSEA_PC_5","DeepSEA_PC_6",
            "PrimateAI_score","AbSplice_DNA","DeepRipe_plus_QKI_lip_hg2","DeepRipe_plus_QKI_clip_k5",
            "DeepRipe_plus_KHDRBS1_clip_k5","DeepRipe_plus_ELAVL1_parclip","DeepRipe_plus_TARDBP_parclip",
            "DeepRipe_plus_HNRNPD_parclip","DeepRipe_plus_MBNL1_parclip","DeepRipe_plus_QKI_parclip",
            "SpliceAI_delta_score","alphamissense");
    private static final Map<String,String> LABELS=Map.of(
            "DeepRipe_plus_QKI_lip_hg2","RBP-QKI1","DeepRipe_plus_QKI_clip_k5","RBP-QKI2",
            "DeepRipe_plus_KHDRBS1_clip_k5","RBP-KHDRBS1","DeepRipe_plus_ELAVL1_parclip","RBP-ELAVL1",
            "DeepRipe_plus_TARDBP_parclip","RBP-TARDBP","DeepRipe_plus_HNRNPD_parclip","RBP-HNRNPD",
            "DeepRipe_plus_MBNL1_parclip","RBP-MBNL1","DeepRipe_plus_QKI_parclip","RBP-QKI3");
    private record Score(double raw,Double published) { }

    static Map<String,Object> run(Path input,Path out) throws IOException {
        var splits=new LinkedHashMap<String,Map<String,Score>>();
        try(var reader=FollowupSupport.textReader(input)) {
            String header=reader.readLine();
            if(header==null) throw new IOException("Empty split-level feature-importance table");
            var columns=Arrays.asList(header.split("\\t",-1));
            if(!columns.containsAll(List.of("split","feature","score")) || new HashSet<>(columns).size()!=columns.size())
                throw new IOException("Supply distinct split, feature and score columns; released_relative is optional");
            int id=columns.indexOf("split"), feature=columns.indexOf("feature"), score=columns.indexOf("score");
            int relative=columns.indexOf("released_relative");
            String line;
            while((line=reader.readLine())!=null) {
                if(line.isBlank()) continue;
                String[] row=line.split("\\t",-1);
                if(row.length!=columns.size()) throw new IOException("Unexpected split-table field count");
                String name=DeepRipeStudy.required(row[id],"split ID");
                if(!FEATURES.contains(row[feature])) throw new IOException("Unknown P154 feature "+row[feature]);
                double raw=Double.parseDouble(row[score]);
                if(!Double.isFinite(raw) || raw<0) throw new IOException("Expected nonnegative, finite mean absolute SHAP score");
                Double reported=relative<0 || row[relative].equalsIgnoreCase("NaN") ? null : DeepRipeStudy.probability(row[relative]);
                var values=splits.computeIfAbsent(name,k->new HashMap<>());
                if(values.putIfAbsent(row[feature],new Score(raw,reported))!=null)
                    throw new IOException("Duplicate feature "+row[feature]+" in split "+name);
            }
        }
        if(splits.isEmpty()) throw new IOException("No supplied feature importance splits");
        double[] means=new double[FEATURES.size()];
        var warnings=new ArrayList<String>();
        double maxDifference=0;
        int comparisons=0;
        try(var writer=Files.newBufferedWriter(out.resolve("split-importance.tsv"))) {
            DeepRipeStudy.row(writer,"split","source_axis","feature","raw_score","split_max","relative_to_split_max","released_relative");
            for(var entry:splits.entrySet()) {
                var values=entry.getValue();
                if(values.size()!=FEATURES.size()) {
                    var absent=new ArrayList<>(FEATURES);absent.removeAll(values.keySet());
                    throw new IOException("Incomplete P154 denominator in split "+entry.getKey()+". Missing "+absent);
                }
                double max=values.values().stream().mapToDouble(Score::raw).max().orElseThrow();
                if(max==0) warnings.add("All 34 scores are zero for "+entry.getKey()+". Relative split importances are undefined.");
                for(int i=0;i<FEATURES.size();i++) {
                    String column=FEATURES.get(i);
                    Score value=values.get(column);
                    means[i]+=value.raw;
                    Double ratio=max==0 ? null : value.raw/max;
                    if(value.published!=null && ratio!=null) {
                        comparisons++;
                        maxDifference=Math.max(maxDifference,Math.abs(ratio-value.published));
                    }
                    DeepRipeStudy.row(writer,entry.getKey(),Integer.toString(i+1),column,Double.toString(value.raw),
                            Double.toString(max),DeepRipeStudy.asText(ratio),DeepRipeStudy.asText(value.published));
                }
            }
        }
        for(int i=0;i<means.length;i++) means[i]/=splits.size();
        double max=Arrays.stream(means).max().orElseThrow();
        if(max==0) warnings.add("All feature means are zero. Quantitative panel normalization is undefined.");
        if(maxDifference>1e-12) warnings.add("Supplied released_relative values differ from recomputed split normalization by up to "+maxDifference+". Check the original numeric precision and feature order.");
        try(var writer=Files.newBufferedWriter(out.resolve("feature-importance.tsv"))) {
            DeepRipeStudy.row(writer,"source_axis","feature","split_count","mean_raw_score","max_mean_all_34","relative_importance",
                    "included_in_quantitative_panel","deepripe_plot_label");
            for(int i=0;i<FEATURES.size();i++) {
                String feature=FEATURES.get(i);
                DeepRipeStudy.row(writer,Integer.toString(i+1),feature,Integer.toString(splits.size()),Double.toString(means[i]),
                        Double.toString(max),max==0?"NA":Double.toString(means[i]/max),
                        Boolean.toString(!feature.startsWith("Consequence_")),LABELS.getOrDefault(feature,""));
            }
        }
        return Map.of("splits",splits.size(),"features",FEATURES.size(),"deepripe_features",LABELS.size(),
                "released_relative_values_compared",comparisons,"max_absolute_difference",maxDifference,
                "scope","Importance of inputs to the fitted DeepRVAT models, aggregated from supplied split-level SHAP values.","warnings",warnings);
    }
}
