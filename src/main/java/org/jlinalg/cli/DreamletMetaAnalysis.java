/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;
import org.jlinalg.compute.BackendPolicy;
import org.jlinalg.inference.AssociationStatistics;
import org.jlinalg.meta.MetaAnalysis;
import org.jlinalg.meta.MetaAnalysisOptions;
import org.jlinalg.meta.MetaStudy;

final class DreamletMetaAnalysis {
    private DreamletMetaAnalysis() { }

    private record Group(String feature, String assay) { }

    static void write(Path input, Path output) throws IOException {
        DelimitedData data = DelimitedData.read(input);
        int study = data.column("study"), feature = data.column("ID"), assay = data.column("assay");
        int effect = data.column("logFC"), statistic = data.column("t");
        var groups = new TreeMap<Group,Map<String,MetaStudy>>(Comparator.comparing(Group::feature).thenComparing(Group::assay));
        for (String[] fields : data.rows()) {
            Group key = new Group(fields[feature],fields[assay]);
            if (key.feature.isBlank() || key.assay.isBlank() || fields[study].isBlank())
                throw new IOException("Missing study, ID or assay in meta-analysis input.");
            double beta = Double.parseDouble(fields[effect]);
            double t = Double.parseDouble(fields[statistic]);
            double se = beta / t;
            if (!Double.isFinite(t) || !Double.isFinite(se) || !(se > 0) || !Double.isFinite(se * se) || se * se == 0)
                throw new IOException("Require finite positive logFC/t and representable sampling variance for " + key + ".");
            var estimates = groups.computeIfAbsent(key,unused -> new LinkedHashMap<>());
            if (estimates.putIfAbsent(fields[study],new MetaStudy(fields[study],beta,se)) != null)
                throw new IOException("Duplicate study for " + key + ". Separate contrasts before pooling.");
        }
        if (groups.isEmpty()) throw new IOException("No study effects to combine.");
        try (var out = Files.newBufferedWriter(output)) {
            FollowupSupport.row(out,new String[]{"ID","assay","estimate","std.error","statistic","p.value","n.studies","method"});
            for (var entry : groups.entrySet()) {
                var estimates = List.copyOf(entry.getValue().values());
                AssociationStatistics stats;
                if (estimates.size() == 1) {
                    MetaStudy s = estimates.get(0);
                    stats = AssociationStatistics.normal(new double[]{s.effectSize()},new double[]{s.standardError()});
                } else {
                    stats = MetaAnalysis.fit(estimates,MetaAnalysisOptions.fixedEffect(),BackendPolicy.CPU).associationStatistics();
                }
                FollowupSupport.row(out,new String[]{entry.getKey().feature,entry.getKey().assay,
                        Double.toString(stats.beta()[0]),Double.toString(stats.standardErrors()[0]),
                        Double.toString(stats.statistics()[0]),Double.toString(stats.pValues()[0]),
                        Integer.toString(estimates.size()),"FE"});
            }
        }
    }
}
